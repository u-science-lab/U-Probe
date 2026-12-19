//! Offline measured-data benchmark. See spec/thermo.md section 14.
use std::collections::BTreeMap;
use upl_thermo::validation::{mae_rmse, watkins2011, WATKINS_CT};
use upl_thermo::{
    tm, Alignment, Conditions, DnaSet, FormamideModel, HybridMismatches, HybridSet, Model,
    SaltModel, Spec, Target,
};

struct Row {
    panel: String,
    top: String,
    bottom: String,
    group: String,
    conditions: Conditions,
    measured: f64,
    dg: Option<f64>,
}

fn append_panel(rows: &mut Vec<Row>, data: &str, count: usize) {
    let before = rows.len();
    for line in data.lines().filter(|s| !s.starts_with('#')).skip(1) {
        let cols: Vec<_> = line.split('\t').collect();
        let &[panel, top, ct, mono, mg, fa, t, g] = cols.as_slice() else {
            panic!("{line}")
        };
        let bottom = top
            .chars()
            .map(|b| match b {
                'A' => 'T',
                'T' | 'U' => 'A',
                'C' => 'G',
                'G' => 'C',
                _ => panic!("{line}"),
            })
            .collect();
        rows.push(Row {
            panel: panel.into(),
            top: top.into(),
            bottom,
            group: "control".into(),
            conditions: Conditions {
                strand_m: ct.parse::<f64>().unwrap() * 1e-6,
                monovalent_m: mono.parse::<f64>().unwrap() * 1e-3,
                magnesium_m: mg.parse::<f64>().unwrap() * 1e-3,
                formamide_pct: fa.parse().unwrap(),
                ..Conditions::default()
            },
            measured: t.parse().unwrap(),
            dg: (g != "NA").then(|| g.parse().unwrap()),
        });
    }
    assert_eq!(rows.len() - before, count);
}

fn rows() -> Vec<Row> {
    let mut rows = Vec::new();
    append_panel(
        &mut rows,
        include_str!("../tests/data/melting/hybrid.tsv"),
        78,
    );
    let cache = std::env::var_os("UPL_MELTING_CACHE")
        .map(std::path::PathBuf::from)
        .or_else(|| std::env::home_dir().map(|p| p.join(".cache/uprobe/melting")));
    for (file, panels, count) in [
        ("bi034621r.tsv", "DSC", 162),
        ("bi702363u.tsv", "UV and MIX", 661),
        ("formamide.tsv", "FA-D and FA-H", 9),
    ] {
        if let Some(dir) = &cache {
            let path = dir.join(file);
            match std::fs::read_to_string(&path) {
                Ok(data) => {
                    append_panel(&mut rows, &data, count);
                    continue;
                }
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => panic!("{}: {e}", path.display()),
            }
        }
        eprintln!("Skipping {panels} (missing {file}). Run python3 crates/upl-thermo/tests/data/melting/fetch.py from compiler/.");
    }
    rows.extend(watkins2011().into_iter().map(|r| Row {
        panel: "MM".into(),
        top: r.rna,
        bottom: r.dna,
        group: r.group,
        conditions: Conditions {
            strand_m: WATKINS_CT,
            ..Conditions::default()
        },
        measured: r.tm_c,
        dg: Some(r.dg37),
    }));
    rows
}

#[derive(Default)]
struct Errors {
    tm: Vec<f64>,
    dg: Vec<f64>,
    shift: Vec<f64>,
}

fn show(set: &str, panel: &str, group: &str, metric: &str, errors: &[f64]) {
    if errors.is_empty() {
        return;
    }
    let (mae, rmse) = mae_rmse(errors);
    let n = errors.len();
    let bias = errors.iter().sum::<f64>() / n as f64;
    let max = errors.iter().map(|x| x.abs()).fold(0., f64::max);
    println!("{set}\t{panel}\t{group}\t{metric}\t{n}\t{mae:.2}\t{rmse:.2}\t{bias:.2}\t{max:.2}");
}

fn evaluate(rows: &[Row], set: &str, spec: Spec, half_ct: bool) {
    let model = Model::new(spec);
    let mut groups = BTreeMap::new();
    for r in rows {
        let dna = matches!(r.panel.as_str(), "UV" | "DSC" | "MIX" | "FA-D");
        let fa = r.panel.starts_with("FA");
        if dna != (spec.target == Target::Dna)
            || (!fa && (spec.formamide == FormamideModel::YilmazM1 || half_ct))
            || (r.panel != "MM" && spec.hybrid_mismatches == HybridMismatches::DnaStandIn)
        {
            continue;
        }
        let mut c = r.conditions;
        if half_ct {
            c.strand_m /= 2.;
        }
        let a = Alignment::parse(&r.top, &r.bottom).unwrap();
        let e = model.at(c).unwrap().evaluate(&a).unwrap();
        let err = tm(&e, c.strand_m) - r.measured;
        assert!(err.is_finite() && e.dg.is_finite());
        let shift = if c.formamide_pct > 0. {
            let blank = rows
                .iter()
                .find(|b| b.panel == r.panel && b.top == r.top && b.conditions.formamide_pct == 0.)
                .unwrap();
            let zero = model
                .at(Conditions {
                    formamide_pct: 0.,
                    ..c
                })
                .unwrap()
                .evaluate(&a)
                .unwrap();
            Some(err - (tm(&zero, c.strand_m) - blank.measured))
        } else {
            None
        };
        let n = r.top.len();
        let gc = r.top.matches(['G', 'C']).count() * 100;
        let bin = if gc < 40 * n {
            "<40"
        } else if gc <= 60 * n {
            "40-60"
        } else {
            ">60"
        };
        for group in [
            "all".into(),
            format!("nt={n}"),
            format!("GC={bin}"),
            format!("pair={}", r.group),
            format!(
                "mono={}+Mg={}",
                c.monovalent_m * 1000.,
                c.magnesium_m * 1000.
            ),
            format!("FA={}", c.formamide_pct),
        ]
        .into_iter()
        .map(|g| (r.panel.as_str(), g))
        .chain([("pooled", "all".into())])
        {
            let stats = groups.entry(group).or_insert_with(Errors::default);
            stats.tm.push(err);
            stats.dg.extend(r.dg.map(|g| e.dg - g));
            stats.shift.extend(shift);
        }
    }
    for ((panel, group), s) in groups {
        show(set, panel, &group, "Tm", &s.tm);
        show(set, panel, &group, "dG37", &s.dg);
        show(set, panel, &group, "shift", &s.shift);
    }
}

fn main() {
    let rows = rows();
    println!("model\tpanel\tgroup\tmetric\tn\tMAE\tRMSE\tbias\tmax_abs");
    for (name, base) in [
        ("D04", Spec::dna()),
        (
            "D98",
            Spec {
                dna: DnaSet::SantaLucia1998,
                ..Spec::dna()
            },
        ),
        ("S3", Spec::rna()),
        (
            "H95",
            Spec {
                hybrid: HybridSet::Sugimoto1995,
                ..Spec::rna()
            },
        ),
        (
            "H100",
            Spec {
                hybrid: HybridSet::Banerjee2020,
                ..Spec::rna()
            },
        ),
    ] {
        if name == "D04" {
            evaluate(&rows, "D04-default", base, false);
        }
        for (code, salt) in [("L", SaltModel::SantaLucia1998), ("O", SaltModel::Owczarzy)] {
            let spec = Spec { salt, ..base };
            let set = format!("{name}-{code}");
            evaluate(&rows, &set, spec, false);
            if base.target == Target::Rna {
                evaluate(
                    &rows,
                    &format!("{set}-proxy"),
                    Spec {
                        hybrid_mismatches: HybridMismatches::DnaStandIn,
                        ..spec
                    },
                    false,
                );
            }
            evaluate(
                &rows,
                &format!("{set}-M1"),
                Spec {
                    formamide: FormamideModel::YilmazM1,
                    ..spec
                },
                false,
            );
            evaluate(&rows, &format!("{set}-half"), spec, true);
        }
    }
}
