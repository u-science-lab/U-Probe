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

// ---------------------------------------------------------------------------------------
// LNA in one strand: Owczarzy et al. 2011, Supporting Information Tables S2 and S4
// (`thermo.md` 18.5). The measurements are not in the repository: they are read from the
// melting cache that `tests/data/melting/fetch.py` fills.
// ---------------------------------------------------------------------------------------

/// The file of the melting cache with Tables S2 and S4 of Owczarzy 2011.
pub const LNA_CACHE_FILE: &str = "bi200904e.tsv";

/// One duplex of Table S2 (the 53 validation duplexes, 1 M Na+, 4 uM) or S4 (11 duplexes of
/// earlier papers with one strand 89-100 % LNA): an LNA-carrying strand with its DNA
/// complement.
#[derive(Debug, Clone)]
pub struct LnaRow {
    /// `LNA-S2` or `LNA-S4`.
    pub panel: String,
    pub id: String,
    /// 5'->3', `+` before each LNA nucleotide.
    pub strand: String,
    /// Total strand concentration, mol/L.
    pub ct_m: f64,
    /// Na+, mol/L.
    pub na_m: f64,
    /// Measured Tm, C.
    pub tm_c: f64,
    /// The Tm the paper predicts with its own parameters, C.
    pub paper_tm_c: f64,
}

/// The melting cache: `UPL_MELTING_CACHE`, else `~/.cache/uprobe/melting`.
pub fn melting_cache() -> Option<std::path::PathBuf> {
    std::env::var_os("UPL_MELTING_CACHE")
        .map(std::path::PathBuf::from)
        .or_else(|| std::env::home_dir().map(|p| p.join(".cache/uprobe/melting")))
}

/// The rows of [`LNA_CACHE_FILE`] in the melting cache; `None` when the file is not there
/// (run `python3 crates/upl-thermo/tests/data/melting/fetch.py` from `compiler/`).
pub fn owczarzy2011_lna() -> Option<Vec<LnaRow>> {
    let path = melting_cache()?.join(LNA_CACHE_FILE);
    match std::fs::read_to_string(&path) {
        Ok(text) => Some(parse_owczarzy2011_lna(&text)),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => panic!("{}: {e}", path.display()),
    }
}

/// The rows of the text of [`LNA_CACHE_FILE`].
pub fn parse_owczarzy2011_lna(text: &str) -> Vec<LnaRow> {
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    assert_eq!(
        lines.next(),
        Some("panel\tid\tlna_strand_5to3\tct_uM\tmono_mM\ttm_C\ttm_pred_C"),
        "the header of {LNA_CACHE_FILE}"
    );
    lines
        .map(|line| {
            let c: Vec<&str> = line.split('\t').collect();
            let &[panel, id, strand, ct, mono, tm_c, pred] = c.as_slice() else {
                panic!("{LNA_CACHE_FILE}: {line}")
            };
            let f = |s: &str| -> f64 { s.parse().unwrap_or_else(|_| panic!("{line}")) };
            LnaRow {
                panel: panel.into(),
                id: id.into(),
                strand: strand.into(),
                ct_m: f(ct) * 1e-6,
                na_m: f(mono) * 1e-3,
                tm_c: f(tm_c),
                paper_tm_c: f(pred),
            }
        })
        .collect()
}

/// dH (kcal/mol) and dS (kcal/(mol K)) at 1 M Na+ of an LNA-carrying strand (`+` notation)
/// with its DNA complement, summed as Owczarzy 2011 do (Eq. 13-15): the printed dH and dS of
/// SantaLucia 1998 for the initiation by terminal pair and for every doublet without LNA,
/// the printed dH and dS of Table 2 for every doublet with one. This is a check of the
/// transcription, not the model: [`crate::Engine::evaluate_lna`] takes the entropy of the
/// DNA terms from dH and dG37 like every other evaluation (`thermo.md` 18.5).
pub fn owczarzy2011_printed_sums(strand: &str) -> (f64, f64) {
    let (seq, mask) = crate::parse_lna(strand).expect("an LNA strand");
    let c = crate::encode(&seq).expect("an LNA strand");
    let d = crate::params::db();
    let sl = "dna_nn_santalucia1998";
    let (mut dh, mut ds) = (0.0, 0.0);
    for end in [c[0], c[c.len() - 1]] {
        let v = d.need(
            sl,
            if end == 0 || end == 3 {
                "init_AT"
            } else {
                "init_GC"
            },
        );
        dh += v.dh().unwrap();
        ds += v.get("dS").unwrap();
    }
    let l = |x: u8| b"ACGT"[x as usize] as char;
    for i in 0..c.len() - 1 {
        let (x, y) = (c[i], c[i + 1]);
        let (h, s) = if mask[i] || mask[i + 1] {
            let plus = |on: bool| if on { "+" } else { "" };
            let key = format!(
                "{}{}{}{}/{}{}",
                plus(mask[i]),
                l(x),
                plus(mask[i + 1]),
                l(y),
                l(3 - x),
                l(3 - y)
            );
            let v = d.need(crate::LNA_NN_SET, &key);
            (v.dh().unwrap(), v.get("dS").unwrap())
        } else {
            crate::lna::base_stack(x, y)
        };
        dh += h;
        ds += s;
    }
    (dh, ds * 1e-3)
}

/// The Tm (C) Owczarzy 2011 predict for a row: [`owczarzy2011_printed_sums`], the two-state
/// Tm of two different strands at the row's concentration, then Owczarzy 2004 Eq. 22 from
/// 1 M Na+ to the row's Na+ (Table S4, footnote a).
pub fn owczarzy2011_printed_tm(row: &LnaRow) -> f64 {
    let (dh, ds) = owczarzy2011_printed_sums(&row.strand);
    let (seq, _) = crate::parse_lna(&row.strand).expect("an LNA strand");
    let gc = seq
        .iter()
        .filter(|b| matches!(b.to_ascii_uppercase(), b'G' | b'C'))
        .count();
    let fgc = gc as f64 / seq.len() as f64;
    let inv = (ds + crate::R * (row.ct_m / 4.0).ln()) / dh;
    let model = Model::new(crate::Spec::dna());
    1.0 / (inv + model.owczarzy.mono(row.na_m, fgc)) - crate::KELVIN
}

/// The energy of a row under a model (a DNA/DNA one), through the engine: the perfect duplex
/// of the strand with its complement, the LNA mask on the strand, at 37 C and the row's Na+.
pub fn predict_lna(model: &Model, row: &LnaRow) -> crate::Energy {
    let (seq, mask) = crate::parse_lna(&row.strand).expect("an LNA strand");
    let eng = model
        .at(Conditions {
            monovalent_m: row.na_m,
            strand_m: row.ct_m,
            ..Conditions::default()
        })
        .expect("valid conditions");
    eng.evaluate_lna(
        &Alignment::perfect(&seq).expect("an LNA strand"),
        &crate::LnaColumns::perfect(&mask),
    )
    .expect("a perfect duplex")
}
