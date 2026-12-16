//! Predictions for the measured duplexes of `validation/` (`thermo.md` 7).
//!
//! Watkins et al. 2011, Supplementary Tables S1 (measured, 1/Tm method) and S2 (their own
//! predictions): RNA/DNA hybrids of 8-11 bp with and without one internal rA.dA, rC.dC, rG.dG
//! or rU.dT mismatch, 1 M NaCl, Tm at 1e-4 M total strands. These duplexes were part of the
//! data the Watkins mismatch parameters were fitted on.

use crate::{tm, Alignment, Conditions, Model};

/// One measured duplex and the predictions for it.
#[derive(Debug, Clone)]
pub struct WatkinsRow {
    /// RNA 5'->3'.
    pub rna: String,
    /// DNA 3'->5' aligned under the RNA (rows printed 5'->3' are reversed).
    pub dna: String,
    /// `control`, `rA.dA`, `rC.dC`, `rG.dG`, `rU.dT`.
    pub group: String,
    pub from_sugimoto2000: bool,
    /// Measured (S1, 1/Tm method).
    pub dg37: f64,
    pub tm_c: f64,
    /// Watkins' own prediction (S2), for mismatch duplexes.
    pub watkins_dg37: Option<f64>,
    pub watkins_tm_c: Option<f64>,
}

/// Total strand concentration of the Tm values in Tables S1 and S2.
pub const WATKINS_CT: f64 = 1e-4;

/// The two-state rows of Table S1 (the 3 non-two-state duplexes and the one rU.dT duplex whose
/// printed strands do not pair as a single mismatch are left out), with the S2 predictions.
pub fn watkins2011() -> Vec<WatkinsRow> {
    let text = crate::params::VALIDATION_FILES[0].1;
    let t: toml::Table = text.parse().expect("the validation file parses");
    let s2: Vec<&toml::Table> = t["s2"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_table())
        .collect();
    let f = |t: &toml::Table, k: &str| t.get(k).and_then(|v| v.as_float());
    let mut out = vec![];
    for r in t["s1"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_table())
    {
        let group = r["group"].as_str().unwrap().to_string();
        if group == "non_two_state" {
            continue;
        }
        let note = r.get("orientation_note").and_then(|v| v.as_str());
        let rna = r["rna"].as_str().unwrap().to_string();
        let mut dna = r["dna"].as_str().unwrap().to_string();
        match note {
            Some(n) if n.contains("printed 5'->3'") => dna = dna.chars().rev().collect(),
            Some(_) => continue,
            None => {}
        }
        let tmm = r["tm_method"].as_table().unwrap();
        let w = s2.iter().find(|s| {
            s["rna"].as_str() == r["rna"].as_str() && s["dna"].as_str() == r["dna"].as_str()
        });
        out.push(WatkinsRow {
            rna,
            dna,
            group,
            from_sugimoto2000: r
                .get("from_sugimoto2000")
                .and_then(|v| v.as_bool())
                .unwrap_or(false),
            dg37: f(tmm, "dG37").unwrap(),
            tm_c: f(tmm, "Tm_C").unwrap(),
            watkins_dg37: w.and_then(|w| f(w, "dG37_pred")),
            watkins_tm_c: w.and_then(|w| f(w, "Tm_pred_C")),
        });
    }
    out
}

/// The predicted dG37 and Tm (C, at [`WATKINS_CT`]) of a row under a model at 1 M Na+.
pub fn predict(model: &Model, row: &WatkinsRow) -> (f64, f64) {
    let eng = model
        .at(Conditions::default())
        .expect("default conditions are valid");
    let e = eng
        .evaluate(&Alignment::parse(&row.rna, &row.dna).expect("validation strands"))
        .expect("validation duplexes pair");
    (e.dg, tm(&e, WATKINS_CT))
}

/// Pairs (mismatch row, control row) where the control is the mismatch duplex with the
/// mismatched column removed: the measured ddG of the mismatch does not depend on the
/// Watson-Crick set except for the one stack it replaces.
pub fn with_controls(rows: &[WatkinsRow]) -> Vec<(usize, usize)> {
    let mut out = vec![];
    for (i, r) in rows.iter().enumerate() {
        if r.group == "control" {
            continue;
        }
        let comp =
            |a: char, b: char| matches!((a, b), ('A', 'T') | ('U', 'A') | ('G', 'C') | ('C', 'G'));
        let cols: Vec<usize> = r
            .rna
            .chars()
            .zip(r.dna.chars())
            .enumerate()
            .filter(|(_, (a, b))| !comp(*a, *b))
            .map(|(k, _)| k)
            .collect();
        if cols.len() != 1 {
            continue;
        }
        let k = cols[0];
        let drop = |s: &str| -> String {
            s.chars()
                .enumerate()
                .filter(|(j, _)| *j != k)
                .map(|(_, c)| c)
                .collect()
        };
        let (rna, dna) = (drop(&r.rna), drop(&r.dna));
        if let Some(j) = rows
            .iter()
            .position(|c| c.group == "control" && c.rna == rna && c.dna == dna)
        {
            out.push((i, j));
        }
    }
    out
}

/// Mean absolute error and root mean square error.
pub fn mae_rmse(errors: &[f64]) -> (f64, f64) {
    let n = errors.len() as f64;
    let mae = errors.iter().map(|e| e.abs()).sum::<f64>() / n;
    let rmse = (errors.iter().map(|e| e * e).sum::<f64>() / n).sqrt();
    (mae, rmse)
}
