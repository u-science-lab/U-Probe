//! Every `[[checks]]` entry of the parameter files, recomputed from the embedded data: the
//! worked examples of the papers. A check recorded with `status = "fail"` (an inconsistency
//! of the paper, or a model error against a measurement) must still fail.

use crate::model::{Model, Spec};
use crate::params::{db, Check, ParamSet};
use crate::{tm, Energy, Flags, KELVIN};

/// The value a check computes, or None for a quantity no handler knows.
fn compute(set: &ParamSet, c: &Check) -> Option<f64> {
    let d = db();
    match c.quantity.as_str() {
        "dG37" | "dH" | "dS" => {
            let mut sum = 0.0;
            for t in &c.terms {
                let v = if let Some(x) = t.literal {
                    x
                } else {
                    let s = t.set.as_deref().unwrap_or(&set.id);
                    let key = t.key.as_deref().expect("a term with a key or a literal");
                    let v = d
                        .value(s, key)
                        .unwrap_or_else(|| panic!("{}: unknown term {s}:{key}", c.id));
                    let field = t.field.as_deref().unwrap_or(&c.quantity);
                    v.get(field)
                        .or_else(|| v.get(&format!("{field}_derived")))
                        .unwrap_or_else(|| panic!("{}: {s}:{key} has no {field}", c.id))
                };
                sum += v * t.count;
            }
            Some(sum)
        }
        "Tm_C" => {
            // sh2004_eq3_tm_example: TM = dH x 1000 / (dS + R ln(CT/4)) - 273.15 with the
            // printed dH -43.5 kcal/mol, dS -122.5 e.u., CT 0.4 mM, through crate::tm.
            assert_eq!(c.id, "sh2004_eq3_tm_example");
            let e = Energy {
                dh: -43.5,
                ds: -122.5e-3,
                dg_formamide: 0.0,
                dg: 0.0,
                temperature_c: 37.0,
                self_complementary: false,
                pairs: 0,
                terms: vec![],
                flags: Flags::NONE,
            };
            Some(tm(&e, 0.0004))
        }
        "inv_Tm_correction" => {
            assert_eq!(c.id, "owczarzy2008_worked_example");
            let m = Model::new(Spec::dna());
            Some(m.owczarzy.mixed(0.005, 0.0015, 0.6, 20.0))
        }
        "Tm_C_vs_measured" => {
            // Owczarzy 2004 Table 2 rows: Eq. 22 from the measured Tm at 1.02 M to 69 mM.
            let (tm1, fgc) = match c.id.as_str() {
                "owczarzy2004_table2_GCGAGCGACAGGTTACTTGGCTGAT" => (80.1, 0.56),
                "owczarzy2004_table2_TTATGTATTAAGTTATATAGTAGTAGTAGT" => (66.6, 0.20),
                "owczarzy2004_table2_ATCAATCATA" => (33.6, 0.20),
                _ => return None,
            };
            let m = Model::new(Spec::dna());
            let o = m.owczarzy;
            let inv = 1.0 / (tm1 + KELVIN) + o.mono(0.069, fgc) - o.mono(1.02, fgc);
            Some(1.0 / inv - KELVIN)
        }
        "exp(-dG_ini/(R*T))*10^log10_Po" => {
            let g = |k: &str| d.need("formamide_yilmaz2012", k);
            let dg = g("dG_ini").get("dG42").unwrap();
            let r = g("R").number().unwrap();
            let t = g("T").number().unwrap();
            let po = g("log10_Po").number().unwrap();
            Some((-dg / (r * t)).exp() * 10f64.powf(po))
        }
        "Po_nM" => {
            let po = d
                .need("formamide_yilmaz2012", "log10_Po_M1")
                .number()
                .unwrap();
            Some(10f64.powf(po) * 1e9)
        }
        _ => None,
    }
}

#[test]
fn every_parameter_check_reproduces() {
    let mut n = 0;
    let mut failing = vec![];
    for set in &db().sets {
        for c in &set.checks {
            let v = compute(set, c)
                .unwrap_or_else(|| panic!("{}: no handler for quantity {}", c.id, c.quantity));
            let passes = (v - c.expected).abs() <= c.tolerance + 1e-9;
            assert_eq!(
                passes,
                c.status == "pass",
                "{}:{}: computed {v} vs expected {} +- {} but status is {:?}",
                set.id,
                c.id,
                c.expected,
                c.tolerance,
                c.status
            );
            if let Some(rec) = c.computed {
                // The recorded value is rounded; the recomputation must agree with it.
                let tol = (rec.abs() * 1e-3).max(0.006);
                assert!(
                    (v - rec).abs() <= tol,
                    "{}:{}: computed {v} vs recorded {rec}",
                    set.id,
                    c.id
                );
            }
            if !passes {
                failing.push(c.id.clone());
            }
            n += 1;
        }
    }
    assert_eq!(n, 61, "number of parameter checks");
    failing.sort();
    // The recorded paper errors and model errors (MISSING.md), still failing.
    assert_eq!(
        failing,
        [
            "banerjee2020_s3_reprint_rAA_dS",
            "owczarzy2004_table2_ATCAATCATA",
            "sh2004_eq14_intact_duplex",
            "watkins_trimer_UAA",
        ]
    );
}

#[test]
fn compiled_tables_agree_with_the_review() {
    // SantaLucia & Hicks 2004 Table 2 (dG37 only) compiles the Allawi/Peyret dimers; Table 3
    // compiles Bommarito 2000. The model takes dH/dS from the primary papers, so every dG37
    // must agree.
    let d = db();
    let sh = d.set("dna_santaluciahicks2004").unwrap();
    let m = Model::new(Spec::dna());
    for v in &sh.values {
        let b: Vec<u8> = v.key.bytes().collect();
        match v.kind.as_str() {
            "mismatch_stack" => {
                let c: Vec<u8> = b
                    .iter()
                    .filter(|&&x| x != b'/')
                    .map(|&x| crate::base(x).unwrap())
                    .collect();
                let p = m.dna[crate::model::ix4(c[0], c[1], c[2], c[3])].unwrap();
                assert!((p.dg - v.dg37().unwrap()).abs() < 1e-9, "{}", v.key);
            }
            "dangle5" => {
                // "XA/.T"
                let k = crate::model::ix3(
                    crate::base(b[0]).unwrap(),
                    crate::base(b[1]).unwrap(),
                    crate::base(b[4]).unwrap(),
                );
                let p = m.dangle5[k].unwrap();
                assert!((p.dg - v.dg37().unwrap()).abs() < 1e-9, "{}", v.key);
                assert!((p.dh - v.dh().unwrap()).abs() < 1e-9, "{}", v.key);
            }
            "dangle3" => {
                // "AX/T."
                let k = crate::model::ix3(
                    crate::base(b[0]).unwrap(),
                    crate::base(b[1]).unwrap(),
                    crate::base(b[3]).unwrap(),
                );
                let p = m.dangle3[k].unwrap();
                assert!((p.dg - v.dg37().unwrap()).abs() < 1e-9, "{}", v.key);
                assert!((p.dh - v.dh().unwrap()).abs() < 1e-9, "{}", v.key);
            }
            _ => {}
        }
    }
    // Every Watson-Crick and single-mismatch DNA stack is present (16 + 48 x 2 orientations).
    let n = m.dna.iter().filter(|p| p.is_some()).count();
    assert_eq!(n, 16 + 96 + 4); // GT/TG and TG/GT are their own rotations
    assert_eq!(m.dangle5.iter().filter(|p| p.is_some()).count(), 16);
    assert_eq!(m.dangle3.iter().filter(|p| p.is_some()).count(), 16);
    assert_eq!(m.bulge1.iter().filter(|p| p.is_some()).count(), 40);
}
