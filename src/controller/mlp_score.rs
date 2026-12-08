// File: mlp_score.rs
//! MLP-score and its E-value for per-match results (folddisco-NN).
//!
//! The MLP-score is a learned score of one match, computed from the match itself and from
//! statistics of the query's whole hit list (14 features, `FEATURE_NAMES`). Its E-value is the
//! expected number of chance hits with at least this score in the query's hit list:
//!
//!   E = N_query * P_null(score)
//!
//! `P_null` is fitted on searches against a side-chain-shuffled AlphaFold DB (one null over all
//! motif lengths: empirical body + generalized Pareto tail), `N_query` is the number of scored hits
//! of the query. Both model files are produced by `export_for_folddisco.py` and embedded below;
//! `--mlp-model DIR` loads `folddisco_mlp_v1.txt` and `folddisco_evalue_v1.txt` from DIR instead.
//!
//! The features must be computed exactly as in training (`folddisco_features.py`):
//! only matches with 2..=32 matched residues and finite IDF and TM-score are scored, a missing
//! RMSD counts as 999, and every query-level statistic is taken over those scored matches.
//! Scores therefore depend on the hit list, so they are computed before any user filter.

use rayon::prelude::*;
use rustc_hash::FxHashMap as HashMap;

use super::result::MatchResult;

const MODEL_TXT: &str = include_str!("model/folddisco_mlp_v1.txt");
const EVALUE_TXT: &str = include_str!("model/folddisco_evalue_v1.txt");
pub const MODEL_FILE: &str = "folddisco_mlp_v1.txt";
pub const EVALUE_FILE: &str = "folddisco_evalue_v1.txt";

pub const N_FEATURES: usize = 14;
/// Model input order; must equal the `features` line of the model file.
pub const FEATURE_NAMES: [&str; N_FEATURES] = [
    "z_idf", "idf_pct", "gap_to_top", "coverage", "z_tm",
    "log_idf", "log_idf_per_L", "rmsd_c", "rmsd_missing", "tm",
    "log_nhits", "q_log_idf_mean", "q_log_idf_sd", "q_log_idf_max",
];
/// Matched-residue range the model and the null were built on.
pub const MIN_NODES: usize = 2;
pub const MAX_NODES: usize = 32;
const RMSD_MISSING: f64 = 999.0;
const RMSD_CLIP: f64 = 10.0;
const P_FLOOR: f64 = 1e-300;
const LN_EPS: f32 = 1e-5;

// ── model file parsing ───────────────────────────────────────────────────────

/// Records of a model file: `name ndim dims... values...` per line, `#` comments,
/// plus the `features` line.
struct Records {
    arrays: HashMap<String, (Vec<usize>, Vec<f64>)>,
    features: Vec<String>,
}

fn parse_records(text: &str, what: &str) -> Result<Records, String> {
    let mut arrays = HashMap::default();
    let mut features = Vec::new();
    for (lineno, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut tok = line.split_whitespace();
        let name = tok.next().unwrap().to_string();
        let err = |m: &str| format!("{} line {}: {} ({})", what, lineno + 1, m, name);
        if name == "features" {
            let n: usize = tok.next().ok_or_else(|| err("missing count"))?.parse().map_err(|_| err("bad count"))?;
            features = tok.map(|s| s.to_string()).collect();
            if features.len() != n {
                return Err(err("feature count does not match"));
            }
            continue;
        }
        let ndim: usize = tok.next().ok_or_else(|| err("missing ndim"))?.parse().map_err(|_| err("bad ndim"))?;
        let mut dims = Vec::with_capacity(ndim);
        for _ in 0..ndim {
            dims.push(tok.next().ok_or_else(|| err("missing dim"))?.parse::<usize>().map_err(|_| err("bad dim"))?);
        }
        let values: Vec<f64> = tok.map(|s| s.parse::<f64>()).collect::<Result<_, _>>().map_err(|_| err("bad value"))?;
        let expected: usize = dims.iter().product();
        if values.len() != expected {
            return Err(err(&format!("{} values, expected {}", values.len(), expected)));
        }
        arrays.insert(name, (dims, values));
    }
    Ok(Records { arrays, features })
}

impl Records {
    fn get(&self, name: &str, dims: &[usize]) -> Result<Vec<f64>, String> {
        let (d, v) = self.arrays.get(name).ok_or_else(|| format!("model file lacks '{}'", name))?;
        if d.as_slice() != dims {
            return Err(format!("'{}' has shape {:?}, expected {:?}", name, d, dims));
        }
        Ok(v.clone())
    }
    fn get_f32(&self, name: &str, dims: &[usize]) -> Result<Vec<f32>, String> {
        Ok(self.get(name, dims)?.into_iter().map(|x| x as f32).collect())
    }
    fn scalar(&self, name: &str) -> Result<f64, String> {
        Ok(self.get(name, &[])?[0])
    }
}

// ── MLP ──────────────────────────────────────────────────────────────────────

struct Linear { w: Vec<f32>, b: Vec<f32>, n_in: usize, n_out: usize }

impl Linear {
    fn load(r: &Records, tag: &str, n_out: usize, n_in: usize) -> Result<Self, String> {
        Ok(Self {
            w: r.get_f32(&format!("{}_weight", tag), &[n_out, n_in])?,
            b: r.get_f32(&format!("{}_bias", tag), &[n_out])?,
            n_in, n_out,
        })
    }
    fn forward(&self, x: &[f32], out: &mut [f32]) {
        for o in 0..self.n_out {
            let row = &self.w[o * self.n_in..(o + 1) * self.n_in];
            out[o] = self.b[o] + row.iter().zip(x).map(|(w, v)| w * v).sum::<f32>();
        }
    }
}

struct LayerNorm { g: Vec<f32>, b: Vec<f32> }

impl LayerNorm {
    fn load(r: &Records, tag: &str, n: usize) -> Result<Self, String> {
        Ok(Self { g: r.get_f32(&format!("{}_weight", tag), &[n])?, b: r.get_f32(&format!("{}_bias", tag), &[n])? })
    }
    /// LayerNorm followed by ReLU, in place
    fn forward_relu(&self, x: &mut [f32]) {
        let n = x.len() as f32;
        let mean = x.iter().sum::<f32>() / n;
        let var = x.iter().map(|v| (v - mean) * (v - mean)).sum::<f32>() / n;
        let inv = 1.0 / (var + LN_EPS).sqrt();
        for (i, v) in x.iter_mut().enumerate() {
            *v = ((*v - mean) * inv * self.g[i] + self.b[i]).max(0.0);
        }
    }
}

/// score = net(x) + skip(x), x = (features - mu) / sd
pub struct MlpModel {
    mu: Vec<f32>, sd: Vec<f32>,
    l1: Linear, ln1: LayerNorm, l2: Linear, ln2: LayerNorm, l3: Linear, skip: Linear,
}

impl MlpModel {
    pub fn from_text(text: &str) -> Result<Self, String> {
        let r = parse_records(text, MODEL_FILE)?;
        if r.features != FEATURE_NAMES {
            return Err(format!("model features {:?} differ from the ones folddisco computes {:?}",
                               r.features, FEATURE_NAMES));
        }
        let h1 = r.arrays.get("l1_bias").map(|(d, _)| d[0]).ok_or("model file lacks 'l1_bias'")?;
        let h2 = r.arrays.get("l2_bias").map(|(d, _)| d[0]).ok_or("model file lacks 'l2_bias'")?;
        Ok(Self {
            mu: r.get_f32("mu", &[N_FEATURES])?,
            sd: r.get_f32("sd", &[N_FEATURES])?,
            l1: Linear::load(&r, "l1", h1, N_FEATURES)?, ln1: LayerNorm::load(&r, "ln1", h1)?,
            l2: Linear::load(&r, "l2", h2, h1)?,         ln2: LayerNorm::load(&r, "ln2", h2)?,
            l3: Linear::load(&r, "l3", 1, h2)?,
            skip: Linear::load(&r, "skip", 1, N_FEATURES)?,
        })
    }

    /// Raw logit (the MLP-score) of one feature vector (unstandardised)
    pub fn forward(&self, features: &[f32; N_FEATURES]) -> f32 {
        let mut x = [0f32; N_FEATURES];
        for i in 0..N_FEATURES {
            x[i] = (features[i] - self.mu[i]) / self.sd[i];
        }
        let mut h1 = vec![0f32; self.l1.n_out];
        self.l1.forward(&x, &mut h1);
        self.ln1.forward_relu(&mut h1);
        let mut h2 = vec![0f32; self.l2.n_out];
        self.l2.forward(&h1, &mut h2);
        self.ln2.forward_relu(&mut h2);
        let (mut out, mut skip) = ([0f32; 1], [0f32; 1]);
        self.l3.forward(&h2, &mut out);
        self.skip.forward(&x, &mut skip);
        out[0] + skip[0]
    }
}

// ── E-value ──────────────────────────────────────────────────────────────────

/// Null survival of the MLP-score: empirical body table below `u`, GPD tail above.
pub struct EValueModel {
    u: f64, q: f64, xi: f64, sigma: f64,
    body_s: Vec<f64>, body_logp: Vec<f64>,
    /// Hits per query of the reference search (SCOPe40); kept for reference
    pub m_eff: f64,
}

impl EValueModel {
    pub fn from_text(text: &str) -> Result<Self, String> {
        let r = parse_records(text, EVALUE_FILE)?;
        let n = r.arrays.get("body_s").map(|(d, _)| d[0]).ok_or("E-value file lacks 'body_s'")?;
        let m = Self {
            u: r.scalar("u")?, q: r.scalar("q")?, xi: r.scalar("xi")?, sigma: r.scalar("sigma")?,
            body_s: r.get("body_s", &[n])?, body_logp: r.get("body_logp", &[n])?,
            m_eff: r.scalar("m_eff")?,
        };
        if n < 2 || m.body_s.windows(2).any(|w| w[1] < w[0]) {
            return Err("E-value body table must be ascending with at least two points".to_string());
        }
        Ok(m)
    }

    /// GPD survival of an exceedance y >= 0 (scipy.stats.genpareto.sf)
    fn gpd_sf(&self, y: f64) -> f64 {
        if self.xi.abs() < 1e-12 {
            (-y / self.sigma).exp()
        } else {
            let t = 1.0 + self.xi * y / self.sigma;
            if t <= 0.0 { 0.0 } else { t.powf(-1.0 / self.xi) }
        }
    }

    /// P_null(S >= s)
    pub fn pvalue(&self, s: f64) -> f64 {
        if !s.is_finite() {
            return if s > 0.0 { 0.0 } else { 1.0 };
        }
        if s >= self.u {
            return self.q * self.gpd_sf(s - self.u);
        }
        // np.interp(s, body_s, body_logp, left=0, right=log q)
        let (xs, ys) = (&self.body_s, &self.body_logp);
        let logp = if s < xs[0] {
            0.0
        } else if s > xs[xs.len() - 1] {
            self.q.ln()
        } else {
            let j = xs.partition_point(|&x| x <= s).clamp(1, xs.len() - 1);
            let (x0, x1, y0, y1) = (xs[j - 1], xs[j], ys[j - 1], ys[j]);
            if x1 > x0 { y0 + (y1 - y0) * (s - x0) / (x1 - x0) } else { y1 }
        };
        logp.exp()
    }

    /// E = n_hits * P_null(s), floored at 1e-300
    pub fn evalue(&self, s: f64, n_hits: f64) -> f64 {
        (n_hits * self.pvalue(s)).max(P_FLOOR)
    }
}

// ── features ─────────────────────────────────────────────────────────────────

/// What a match contributes to the features
#[derive(Clone, Copy, Debug)]
pub struct MatchInput {
    pub nodes: f64,
    pub idf: f64,
    pub rmsd: f64,
    pub tm: f64,
}

impl MatchInput {
    pub fn from_match(m: &MatchResult) -> Self {
        Self { nodes: m.node_count as f64, idf: m.idf as f64, rmsd: m.rmsd as f64, tm: m.metrics.tm_score as f64 }
    }
    /// Scored only inside the range and with finite IDF and TM-score (as in training)
    pub fn scorable(&self) -> bool {
        self.nodes >= MIN_NODES as f64 && self.nodes <= MAX_NODES as f64 && self.idf.is_finite() && self.tm.is_finite()
    }
}

/// mean and population sd (+1e-9) as in folddisco_features._group_stats
fn mean_sd(v: &[f64]) -> (f64, f64) {
    let n = v.len().max(1) as f64;
    let mean = v.iter().sum::<f64>() / n;
    let var = v.iter().map(|x| x * x).sum::<f64>() / n - mean * mean;
    (mean, var.max(0.0).sqrt() + 1e-9)
}

/// Features of every match of ONE query (all inputs scorable). Same definitions and order as
/// folddisco_features.build_features; `query_len` = number of query residues.
pub fn compute_features(inputs: &[MatchInput], query_len: usize) -> Vec<[f32; N_FEATURES]> {
    let n = inputs.len();
    if n == 0 {
        return Vec::new();
    }
    let idf: Vec<f64> = inputs.iter().map(|m| m.idf).collect();
    let tm: Vec<f64> = inputs.iter().map(|m| m.tm).collect();
    let li: Vec<f64> = idf.iter().map(|x| x.max(0.0).ln_1p()).collect();
    let (idf_mean, idf_sd) = mean_sd(&idf);
    let (tm_mean, tm_sd) = mean_sd(&tm);
    let (li_mean, li_sd) = mean_sd(&li);
    let idf_max = idf.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let li_max = li.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    // percentile of IDF: ascending rank / (n - 1). Tied IDFs (often thousands of hits) share
    // their average rank, so a hit's score does not depend on the arbitrary order of the hit
    // list. Training ranked ties by file order; the average is that rank's expected value.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| idf[a].partial_cmp(&idf[b]).unwrap_or(std::cmp::Ordering::Equal));
    let mut pct = vec![0f64; n];
    let denom = ((n as f64) - 1.0).max(1.0);
    let mut start = 0;
    while start < n {
        let mut end = start + 1;
        while end < n && idf[order[end]] == idf[order[start]] {
            end += 1;
        }
        let avg_rank = (start + end - 1) as f64 / 2.0;
        for &i in &order[start..end] {
            pct[i] = avg_rank / denom;
        }
        start = end;
    }
    let lq = (query_len.max(1)) as f64;
    let log_nhits = (n as f64).ln_1p();
    inputs.iter().enumerate().map(|(i, m)| {
        let missing = !m.rmsd.is_finite() || m.rmsd >= RMSD_MISSING;
        let f = [
            (idf[i] - idf_mean) / idf_sd,                           // z_idf
            pct[i],                                                 // idf_pct
            (idf_max - idf[i]) / (idf_max + 1e-9),                  // gap_to_top
            m.nodes / lq,                                           // coverage
            (tm[i] - tm_mean) / tm_sd,                              // z_tm
            li[i],                                                  // log_idf
            (idf[i].max(0.0) / m.nodes.max(1.0)).ln_1p(),           // log_idf_per_L
            if missing { RMSD_CLIP } else { m.rmsd.min(RMSD_CLIP) }, // rmsd_c
            if missing { 1.0 } else { 0.0 },                        // rmsd_missing
            tm[i],                                                  // tm
            log_nhits,                                              // log_nhits
            li_mean, li_sd, li_max,                                 // q_log_idf_mean / sd / max
        ];
        let mut out = [0f32; N_FEATURES];
        for k in 0..N_FEATURES {
            out[k] = if f[k].is_finite() { f[k] as f32 } else { 0.0 };   // nan_to_num
        }
        out
    }).collect()
}

// ── scorer ───────────────────────────────────────────────────────────────────

pub struct MlpScorer {
    pub model: MlpModel,
    pub evalue: EValueModel,
}

impl MlpScorer {
    /// Embedded model, or the two files in `dir`
    pub fn load(dir: Option<&str>) -> Result<Self, String> {
        let (m, e) = match dir {
            None => (MODEL_TXT.to_string(), EVALUE_TXT.to_string()),
            Some(d) => {
                let read = |f: &str| std::fs::read_to_string(std::path::Path::new(d).join(f))
                    .map_err(|e| format!("cannot read {}/{}: {}", d, f, e));
                (read(MODEL_FILE)?, read(EVALUE_FILE)?)
            }
        };
        Ok(Self { model: MlpModel::from_text(&m)?, evalue: EValueModel::from_text(&e)? })
    }

    /// (MLP-score, E-value) for the inputs of one query; NaN for matches that are not scored
    pub fn score_inputs(&self, inputs: &[MatchInput], query_len: usize) -> Vec<(f32, f64)> {
        let idx: Vec<usize> = (0..inputs.len()).filter(|&i| inputs[i].scorable()).collect();
        let sub: Vec<MatchInput> = idx.iter().map(|&i| inputs[i]).collect();
        let feats = compute_features(&sub, query_len);
        let logits: Vec<f32> = feats.par_iter().map(|f| self.model.forward(f)).collect();
        let n_hits = idx.len() as f64;
        let mut out = vec![(f32::NAN, f64::NAN); inputs.len()];
        for (k, &i) in idx.iter().enumerate() {
            out[i] = (logits[k], self.evalue.evalue(logits[k] as f64, n_hits));
        }
        out
    }

    /// Fill `mlp_score` (probability, 0-1) and `evalue` (from the raw logit) of every match of
    /// one query, in place
    pub fn score_matches(&self, matches: &mut [(usize, MatchResult)], query_len: usize) {
        let inputs: Vec<MatchInput> = matches.iter().map(|(_, m)| MatchInput::from_match(m)).collect();
        let scores = self.score_inputs(&inputs, query_len);
        for ((_, m), (s, e)) in matches.iter_mut().zip(scores) {
            m.mlp_score = logit_to_probability(s);
            m.evalue = e;
        }
    }
}

/// MLP-score as printed: sigmoid of the raw logit, 0-1. The E-value null is fitted on the raw
/// logit; the sigmoid is monotone, so ranks and E-values are the same either way. NaN stays NaN.
pub fn logit_to_probability(logit: f32) -> f32 {
    (1.0 / (1.0 + (-(logit as f64)).exp())) as f32
}

/// Best MLP-score and smallest E-value of each structure (key of the result tuple), from its
/// scored matches; structures without a scored match are absent.
pub fn best_per_structure(matches: &[(usize, MatchResult)]) -> HashMap<usize, (f32, f64)> {
    let mut best: HashMap<usize, (f32, f64)> = HashMap::default();
    for (k, m) in matches {
        if !m.mlp_score.is_finite() {
            continue;
        }
        let e = best.entry(*k).or_insert((f32::NEG_INFINITY, f64::INFINITY));
        e.0 = e.0.max(m.mlp_score);
        e.1 = e.1.min(m.evalue);
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tied IDFs share their average rank, so the hit order does not change any score
    #[test]
    fn scores_do_not_depend_on_hit_order() {
        let m = |idf: f64, tm: f64| MatchInput { nodes: 3.0, idf, rmsd: 0.5, tm };
        let hits = vec![m(5.0, 0.9), m(1.5, 0.3), m(1.5, 0.6), m(1.5, 0.4), m(3.0, 0.7), m(1.5, 0.2)];
        let f = compute_features(&hits, 3);
        // the four tied hits (ranks 0..3) all get rank 1.5 of 5
        for i in [1, 2, 3, 5] {
            assert!((f[i][1] - 0.3).abs() < 1e-6, "idf_pct {}", f[i][1]);
        }
        let scorer = MlpScorer::load(None).unwrap();
        let a = scorer.score_inputs(&hits, 3);
        let mut rev = hits.clone();
        rev.reverse();
        let mut b = scorer.score_inputs(&rev, 3);
        b.reverse();
        for (x, y) in a.iter().zip(b.iter()) {
            assert_eq!(x.0, y.0);
            assert_eq!(x.1, y.1);
        }
    }

    /// Printed MLP-score is the sigmoid of the logit; unscored stays NaN
    #[test]
    fn printed_score_is_a_probability() {
        assert!((logit_to_probability(0.0) - 0.5).abs() < 1e-7);
        assert!((logit_to_probability(1.1436) - 0.758_334).abs() < 1e-5);
        assert!(logit_to_probability(-50.0) >= 0.0 && logit_to_probability(50.0) <= 1.0);
        assert!(logit_to_probability(f32::NAN).is_nan());
    }

    /// The embedded model and null reproduce the scores Python computes (export_for_folddisco.py)
    #[test]
    fn embedded_model_matches_python() {
        let text = include_str!("model/mlp_test_vectors.tsv");
        let mut lines = text.lines();
        let qlen: usize = lines.next().unwrap().trim_start_matches("# query_len").trim().parse().unwrap();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let col = |name: &str| header.iter().position(|h| *h == name).unwrap();
        let (cl, ci, cr, ct, cs, ce) = (col("L"), col("idf"), col("rmsd"), col("tm_score"), col("mlp_score"), col("e_value"));
        let mut inputs = Vec::new();
        let mut expected = Vec::new();
        for line in lines {
            let f: Vec<&str> = line.split('\t').collect();
            let num = |i: usize| f[i].parse::<f64>().unwrap_or(f64::NAN);
            inputs.push(MatchInput { nodes: num(cl), idf: num(ci), rmsd: num(cr), tm: num(ct) });
            expected.push((num(cs), num(ce)));
        }
        let scorer = MlpScorer::load(None).unwrap();
        let got = scorer.score_inputs(&inputs, qlen);
        let mut checked = 0;
        for (i, ((s, e), (es, ee))) in got.iter().zip(&expected).enumerate() {
            if es.is_nan() {
                assert!(s.is_nan() && e.is_nan(), "row {}: should not be scored", i);
                continue;
            }
            assert!((*s as f64 - es).abs() < 1e-3, "row {}: MLP-score {} vs Python {}", i, s, es);
            let (le, lee) = (e.max(1e-300).log10(), ee.max(1e-300).log10());
            assert!((le - lee).abs() < 0.01 * lee.abs().max(1.0), "row {}: log10 E {} vs Python {}", i, le, lee);
            checked += 1;
        }
        assert!(checked > 0);
    }

    /// The embedded null gives the same P_null as Python over the body and the tail
    #[test]
    fn null_survival_matches_python() {
        let ev = EValueModel::from_text(EVALUE_TXT).unwrap();
        let text = include_str!("model/evalue_test_vectors.tsv");
        for line in text.lines().skip(1) {
            let f: Vec<f64> = line.split('\t').map(|x| x.parse().unwrap()).collect();
            let (s, p) = (f[0], f[1]);
            let got = ev.pvalue(s);
            assert!((got - p).abs() <= 1e-9 + 1e-6 * p, "P_null({}) = {} vs Python {}", s, got, p);
        }
    }

    #[test]
    fn evalue_survival_is_monotone_and_floored() {
        let ev = EValueModel::from_text(EVALUE_TXT).unwrap();
        let mut prev = 1.0;
        for k in 0..400 {
            let s = -20.0 + k as f64 * 0.1;
            let p = ev.pvalue(s);
            assert!(p <= prev + 1e-12 && p >= 0.0, "P not monotone at {}", s);
            prev = p;
        }
        assert_eq!(ev.pvalue(f64::NEG_INFINITY), 1.0);
        assert!(ev.evalue(1e9, 1000.0) >= 1e-300);
    }

    #[test]
    fn unscorable_matches_get_nan() {
        let scorer = MlpScorer::load(None).unwrap();
        let inputs = [
            MatchInput { nodes: 1.0, idf: 10.0, rmsd: 0.5, tm: 0.8 },        // too short
            MatchInput { nodes: 40.0, idf: 10.0, rmsd: 0.5, tm: 0.8 },       // too long
            MatchInput { nodes: 3.0, idf: 10.0, rmsd: 0.5, tm: f64::NAN },   // no TM-score
            MatchInput { nodes: 3.0, idf: 10.0, rmsd: f64::NAN, tm: 0.8 },   // RMSD missing: scored
        ];
        let out = scorer.score_inputs(&inputs, 3);
        assert!(out[0].0.is_nan() && out[1].0.is_nan() && out[2].0.is_nan());
        assert!(out[3].0.is_finite() && out[3].1.is_finite());
    }
}