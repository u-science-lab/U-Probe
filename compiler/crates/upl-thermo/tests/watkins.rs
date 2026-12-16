//! RNA/DNA predictions against the measured Watkins et al. 2011 duplexes (`thermo.md` 7.2), and
//! the `[[checks]]` of the validation file.

use upl_thermo::validation::{mae_rmse, predict, watkins2011, with_controls};
use upl_thermo::{HybridMismatches, HybridSet, Model, Spec};

fn errors(spec: Spec, mismatched_only: bool) -> (Vec<f64>, Vec<f64>) {
    let model = Model::new(spec);
    let rows = watkins2011();
    let mut dg = vec![];
    let mut tm = vec![];
    for r in rows
        .iter()
        .filter(|r| !mismatched_only || r.group != "control")
    {
        let (g, t) = predict(&model, r);
        dg.push(g - r.dg37);
        tm.push(t - r.tm_c);
    }
    (dg, tm)
}

fn spec(h: HybridSet, m: HybridMismatches) -> Spec {
    Spec {
        hybrid: h,
        hybrid_mismatches: m,
        ..Spec::rna()
    }
}

#[test]
fn rows_and_controls() {
    let rows = watkins2011();
    assert_eq!(rows.len(), 64);
    assert_eq!(rows.iter().filter(|r| r.group == "control").count(), 11);
    assert_eq!(rows.iter().filter(|r| r.watkins_dg37.is_some()).count(), 53);
    assert_eq!(with_controls(&rows).len(), 37);
}

#[test]
fn table_of_the_specification() {
    // thermo.md 7.2 (all 64 duplexes, dG37 MAE / RMSE, Tm MAE).
    for (h, m, mae, rmse, tm_mae) in [
        (
            HybridSet::Sugimoto1995,
            HybridMismatches::Watkins2011,
            0.50,
            0.63,
            2.3,
        ),
        (
            HybridSet::Banerjee2020OneMolar,
            HybridMismatches::Watkins2011,
            0.43,
            0.53,
            1.8,
        ),
        (
            HybridSet::Banerjee2020,
            HybridMismatches::Watkins2011,
            1.42,
            1.52,
            6.3,
        ),
        (
            HybridSet::Sugimoto1995,
            HybridMismatches::DnaStandIn,
            0.69,
            0.83,
            3.6,
        ),
    ] {
        let (dg, tm) = errors(spec(h, m), false);
        let (a, b) = mae_rmse(&dg);
        let (c, _) = mae_rmse(&tm);
        assert!((a - mae).abs() < 0.006, "{h:?} {m:?} MAE {a}");
        assert!((b - rmse).abs() < 0.006, "{h:?} {m:?} RMSE {b}");
        assert!((c - tm_mae).abs() < 0.06, "{h:?} {m:?} Tm MAE {c}");
    }
}

#[test]
fn default_rna_set_is_the_best_fit() {
    // Decision 4 of the design: the default RNA/DNA set is the one that fits the measured data
    // best (RMSE of dG37 over all duplexes, measured mismatches from Watkins 2011).
    let best = [
        HybridSet::Sugimoto1995,
        HybridSet::Banerjee2020,
        HybridSet::Banerjee2020OneMolar,
    ]
    .into_iter()
    .min_by(|&x, &y| {
        let r = |h| mae_rmse(&errors(spec(h, HybridMismatches::Watkins2011), false).0).1;
        r(x).total_cmp(&r(y))
    })
    .unwrap();
    assert_eq!(Spec::rna().hybrid, best);
    assert_eq!(Spec::rna().hybrid_mismatches, HybridMismatches::Watkins2011);
    // The measured mismatches beat the DNA stand-in on every set.
    for h in [HybridSet::Sugimoto1995, HybridSet::Banerjee2020OneMolar] {
        let w = mae_rmse(&errors(spec(h, HybridMismatches::Watkins2011), true).0).1;
        let d = mae_rmse(&errors(spec(h, HybridMismatches::DnaStandIn), true).0).1;
        assert!(w < d, "{h:?}: {w} vs {d}");
    }
}

#[test]
fn validation_file_checks() {
    // The group averages printed under Table S2, recomputed from its rows; three printed
    // averages disagree with the rows (MISSING.md) and stay failing.
    let text = upl_thermo::params::VALIDATION_FILES[0].1;
    let t: toml::Table = text.parse().unwrap();
    let s2: Vec<&toml::Table> = t["s2"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_table())
        .collect();
    let mut n = 0;
    for c in t["checks"].as_array().unwrap() {
        let c = c.as_table().unwrap();
        let id = c["id"].as_str().unwrap();
        let q = c["quantity"].as_str().unwrap();
        let field = q.strip_prefix("mean_abs_dev_").unwrap();
        // "watkins2011_s2_avgdev_rGdG_dG37" -> group "rG.dG".
        let g = id.split('_').nth(3).unwrap();
        let group = format!("{}.{}", &g[..2], &g[2..]);
        let (pk, ek) = match field {
            "Tm_C" => ("Tm_pred_C".to_string(), "Tm_expt_C".to_string()),
            f => (format!("{f}_pred"), format!("{f}_expt")),
        };
        let devs: Vec<f64> = s2
            .iter()
            .filter(|r| r["group"].as_str() == Some(group.as_str()))
            .map(|r| (r[&pk].as_float().unwrap() - r[&ek].as_float().unwrap()).abs())
            .collect();
        let mean = devs.iter().sum::<f64>() / devs.len() as f64;
        let expected = c["expected"].as_float().unwrap();
        let tol = c["tolerance"].as_float().unwrap();
        let pass = (mean - expected).abs() <= tol + 1e-9;
        assert_eq!(
            pass,
            c["status"].as_str() == Some("pass"),
            "{id}: {mean} vs {expected}"
        );
        let computed = c["computed"].as_float().unwrap();
        assert!(
            (mean - computed).abs() < 0.001,
            "{id}: {mean} vs {computed}"
        );
        n += 1;
    }
    assert_eq!(n, 12);
}
