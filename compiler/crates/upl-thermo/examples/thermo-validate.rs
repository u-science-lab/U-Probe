//! The RNA/DNA validation table of `thermo.md` 7: predicted vs measured dG37 and Tm of the
//! Watkins et al. 2011 duplexes, per parameter set and per mismatch type.
//!
//!     cargo run --release -p upl-thermo --example thermo-validate

use upl_thermo::validation::{mae_rmse, predict, watkins2011, with_controls};
use upl_thermo::{HybridMismatches, HybridSet, Model, Spec};

fn main() {
    let rows = watkins2011();
    let groups = ["control", "rA.dA", "rC.dC", "rG.dG", "rU.dT"];
    println!(
        "{} two-state duplexes ({} controls, {} with one mismatch); 1 M NaCl, Tm at 1e-4 M",
        rows.len(),
        rows.iter().filter(|r| r.group == "control").count(),
        rows.iter().filter(|r| r.group != "control").count()
    );
    println!();
    println!("| WC set | mismatches | group | n | dG37 MAE | dG37 RMSE | Tm MAE | Tm RMSE |");
    println!("|---|---|---|---|---|---|---|---|");
    for (hname, hset) in [
        ("Sugimoto 1995", HybridSet::Sugimoto1995),
        (
            "Banerjee 2020 (0.1 M, salt to 1 M)",
            HybridSet::Banerjee2020,
        ),
        ("Banerjee 2020 S3 (1 M)", HybridSet::Banerjee2020OneMolar),
    ] {
        for (mname, mm) in [
            ("Watkins 2011", HybridMismatches::Watkins2011),
            ("DNA stand-in", HybridMismatches::DnaStandIn),
        ] {
            let model = Model::new(Spec {
                hybrid: hset,
                hybrid_mismatches: mm,
                ..Spec::rna()
            });
            let preds: Vec<(f64, f64)> = rows.iter().map(|r| predict(&model, r)).collect();
            let show = |label: &str, sel: &dyn Fn(&str) -> bool| {
                let idx: Vec<usize> = (0..rows.len()).filter(|&i| sel(&rows[i].group)).collect();
                if mm == HybridMismatches::DnaStandIn && label == "control" {
                    return;
                }
                let dg: Vec<f64> = idx.iter().map(|&i| preds[i].0 - rows[i].dg37).collect();
                let t: Vec<f64> = idx.iter().map(|&i| preds[i].1 - rows[i].tm_c).collect();
                let (a, b) = mae_rmse(&dg);
                let (c, d) = mae_rmse(&t);
                println!(
                    "| {hname} | {mname} | {label} | {} | {a:.2} | {b:.2} | {c:.1} | {d:.1} |",
                    idx.len()
                );
            };
            for g in groups {
                show(g, &|x: &str| x == g);
            }
            show("all mismatched", &|x: &str| x != "control");
            show("all", &|_| true);
        }
    }
    // ddG of the mismatch against its control duplex (independent of the WC set except for
    // the one stack the mismatch replaces).
    let pairs = with_controls(&rows);
    println!();
    println!(
        "Mismatch ddG37 = dG37(mismatch duplex) - dG37(control), {} pairs:",
        pairs.len()
    );
    println!();
    println!("| WC set | mismatches | n | ddG37 MAE | ddG37 RMSE |");
    println!("|---|---|---|---|---|");
    for (hname, hset) in [
        ("Sugimoto 1995", HybridSet::Sugimoto1995),
        ("Banerjee 2020 S3 (1 M)", HybridSet::Banerjee2020OneMolar),
    ] {
        for (mname, mm) in [
            ("Watkins 2011", HybridMismatches::Watkins2011),
            ("DNA stand-in", HybridMismatches::DnaStandIn),
        ] {
            let model = Model::new(Spec {
                hybrid: hset,
                hybrid_mismatches: mm,
                ..Spec::rna()
            });
            let e: Vec<f64> = pairs
                .iter()
                .map(|&(i, j)| {
                    let pred = predict(&model, &rows[i]).0 - predict(&model, &rows[j]).0;
                    pred - (rows[i].dg37 - rows[j].dg37)
                })
                .collect();
            let (a, b) = mae_rmse(&e);
            println!("| {hname} | {mname} | {} | {a:.2} | {b:.2} |", e.len());
        }
    }
    println!();
    // Watkins' own predictions (S2) against the same measurements, and our reproduction.
    let model = Model::new(Spec {
        hybrid: HybridSet::Sugimoto1995,
        ..Spec::rna()
    });
    let w: Vec<usize> = (0..rows.len())
        .filter(|&i| rows[i].watkins_dg37.is_some())
        .collect();
    let dg: Vec<f64> = w
        .iter()
        .map(|&i| rows[i].watkins_dg37.unwrap() - rows[i].dg37)
        .collect();
    let t: Vec<f64> = w
        .iter()
        .map(|&i| rows[i].watkins_tm_c.unwrap() - rows[i].tm_c)
        .collect();
    let (a, b) = mae_rmse(&dg);
    let (c, d) = mae_rmse(&t);
    println!(
        "| Watkins 2011 S2 (their predictions) | | all mismatched | {} | {a:.2} | {b:.2} | {c:.1} | {d:.1} |",
        w.len()
    );
    println!();
    let mut ddg = vec![];
    let mut dtm = vec![];
    for &i in &w {
        let (g, tm) = predict(&model, &rows[i]);
        ddg.push(g - rows[i].watkins_dg37.unwrap());
        dtm.push(tm - rows[i].watkins_tm_c.unwrap());
        if (g - rows[i].watkins_dg37.unwrap()).abs() > 1.0 {
            println!(
                "  differs from S2: {} / {} ({}): ours {g:.2} vs {:.2}",
                rows[i].rna,
                rows[i].dna,
                rows[i].group,
                rows[i].watkins_dg37.unwrap()
            );
        }
    }
    let (a, b) = mae_rmse(&ddg);
    let (c, d) = mae_rmse(&dtm);
    let mx = ddg.iter().fold(0f64, |m, x| m.max(x.abs()));
    let mxt = dtm.iter().fold(0f64, |m, x| m.max(x.abs()));
    println!(
        "Reproduction of Watkins S2 predictions (Sugimoto 1995 + Watkins 2011), {} duplexes: dG37 MAE {a:.3} RMSE {b:.3} max {mx:.2}; Tm MAE {c:.2} RMSE {d:.2} max {mxt:.2}",
        w.len()
    );
}
