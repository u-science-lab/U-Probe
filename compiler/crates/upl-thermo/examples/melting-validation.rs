//! Offline measured-data benchmark. See spec/thermo.md section 14.
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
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

impl Row {
    fn blank<'a>(&self, rows: &'a [Row]) -> &'a Row {
        rows.iter()
            .find(|b| {
                b.panel == self.panel && b.top == self.top && b.conditions.formamide_pct == 0.
            })
            .unwrap()
    }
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

fn rows() -> (Vec<Row>, bool) {
    let mut rows = Vec::new();
    let mut cached = false;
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
        ("gkm210.tsv", "FA-S", 8),
    ] {
        if let Some(dir) = &cache {
            let path = dir.join(file);
            match std::fs::read_to_string(&path) {
                Ok(data) => {
                    append_panel(&mut rows, &data, count);
                    cached = true;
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
    (rows, cached)
}

fn points_file(path: &Path, cached: bool) -> io::Result<File> {
    let path = std::env::current_dir()?.join(path);
    let parent = path
        .parent()
        .ok_or_else(|| io::Error::other("expected a file path"))?
        .canonicalize()?;
    if cached {
        let repo = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../..")
            .canonicalize()?;
        if parent.starts_with(repo) || parent.ancestors().any(|p| p.join(".git").exists()) {
            return Err(io::Error::other(
                "cached measurements require a --points path outside Git repositories",
            ));
        }
    }
    // Never follow an existing file symlink or overwrite a hard link.
    File::create_new(path)
}

fn point(
    out: &mut dyn Write,
    r: &Row,
    c: Conditions,
    model: &str,
    metric: &str,
    measured: f64,
    predicted: f64,
) -> io::Result<()> {
    writeln!(
        out,
        "{}\t{}/{}\t{}\t{}\t{}\t{}\t{model}\t{metric}\t{measured}\t{predicted}\t{}",
        r.panel,
        r.top,
        r.bottom,
        c.strand_m,
        c.monovalent_m,
        c.magnesium_m,
        c.formamide_pct,
        predicted - measured
    )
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

fn evaluate(
    rows: &[Row],
    set: &str,
    spec: Spec,
    half_ct: bool,
    out: &mut dyn Write,
) -> io::Result<()> {
    let model = Model::new(spec);
    let mut groups = BTreeMap::new();
    for r in rows {
        let dna = matches!(r.panel.as_str(), "UV" | "DSC" | "MIX" | "FA-D" | "FA-S");
        let fa = r.panel.starts_with("FA");
        if dna != (spec.target == Target::Dna)
            || (!fa && (spec.formamide != FormamideModel::YilmazM3 || half_ct))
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
        let predicted = tm(&e, c.strand_m);
        let err = predicted - r.measured;
        assert!(err.is_finite() && e.dg.is_finite());
        point(out, r, c, set, "Tm", r.measured, predicted)?;
        if let Some(g) = r.dg {
            point(out, r, c, set, "dG37", g, e.dg)?;
        }
        let shift = if c.formamide_pct > 0. {
            let blank = r.blank(rows);
            let zero = model
                .at(Conditions {
                    formamide_pct: 0.,
                    ..c
                })
                .unwrap()
                .evaluate(&a)
                .unwrap();
            let baseline = tm(&zero, c.strand_m);
            point(
                out,
                r,
                c,
                set,
                "shift",
                r.measured - blank.measured,
                predicted - baseline,
            )?;
            Some(err - (baseline - blank.measured))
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
    Ok(())
}

// One independent sequence family per source. Keep both RNA orientations
// together with the DNA from the patent, including all concentrations.
struct Melt<'a> {
    row: &'a Row,
    source: &'static str,
    baseline_error: f64,
    per_m: f64,
    shift: f64,
    pct: f64,
    dg_shift: Option<f64>,
}

fn fit(data: &[Melt], exclude: &str) -> f64 {
    let mut xy = 0.;
    let mut xx = 0.;
    for d in data.iter().filter(|d| d.source != exclude) {
        xy += d.per_m * d.shift;
        xx += d.per_m.powi(2);
    }
    xy / xx
}

fn calibrate(rows: &[Row], out: &mut dyn Write) -> io::Result<()> {
    let mut data = Vec::new();
    for r in rows
        .iter()
        .filter(|r| (10.0..=50.0).contains(&r.conditions.formamide_pct))
    {
        let blank = r.blank(rows);
        let base = if r.panel == "FA-H" {
            Spec::rna()
        } else {
            Spec::dna()
        };
        let model = Model::new(Spec {
            salt: SaltModel::SantaLucia1998,
            ..base
        });
        let c = r.conditions;
        let a = Alignment::parse(&r.top, &r.bottom).unwrap();
        let mut e = model.at(blank.conditions).unwrap().evaluate(&a).unwrap();
        let zero = tm(&e, c.strand_m);
        // Tm is affine in m. Evaluate at m = 1 for the exact slope.
        e.dg_formamide = c.formamide_pct;
        data.push(Melt {
            row: r,
            source: if r.panel == "FA-S" { "S5" } else { "patent" },
            baseline_error: zero - blank.measured,
            per_m: tm(&e, c.strand_m) - zero,
            shift: r.measured - blank.measured,
            pct: c.formamide_pct,
            dg_shift: r.dg.zip(blank.dg).map(|(g, g0)| g - g0),
        });
    }
    if !["S5", "patent"]
        .iter()
        .all(|s| data.iter().any(|d| d.source == *s))
    {
        eprintln!("Skipping formamide calibration (both sources required).");
        return Ok(());
    }
    eprintln!(
        "Formamide m: all {:.6}, holding out patent {:.6}, holding out S5 {:.6}",
        fit(&data, ""),
        fit(&data, "patent"),
        fit(&data, "S5")
    );
    let params = upl_thermo::params::db();
    for (name, key) in [("M3", Some("m")), ("M1", Some("m_M1")), ("refit", None)] {
        let mut groups = BTreeMap::new();
        for d in &data {
            let m = match key {
                Some(k) => params
                    .value("formamide_yilmaz2012", k)
                    .unwrap()
                    .number()
                    .unwrap(),
                None => fit(&data, d.source),
            };
            let error = d.per_m * m - d.shift;
            let r = d.row;
            let model = format!("FA-CV-{name}");
            point(
                out,
                r,
                r.conditions,
                &model,
                "Tm",
                r.measured,
                r.measured + d.baseline_error + error,
            )?;
            point(out, r, r.conditions, &model, "shift", d.shift, d.per_m * m)?;
            if let Some(g) = d.dg_shift {
                point(out, r, r.conditions, &model, "dG37-shift", g, m * d.pct)?;
            }
            for group in [d.source, "all"] {
                let stats = groups.entry(group).or_insert_with(Errors::default);
                stats.tm.push(d.baseline_error + error);
                stats.shift.push(error);
                stats.dg.extend(d.dg_shift.map(|g| m * d.pct - g));
            }
        }
        for (group, s) in groups {
            show(name, "FA-CV", group, "Tm", &s.tm);
            show(name, "FA-CV", group, "shift", &s.shift);
            show(name, "FA-CV", group, "dG37-shift", &s.dg);
        }
    }
    Ok(())
}

fn main() -> io::Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let usage = "Usage: melting-validation [--points NEW_FILE.tsv]";
    let path = match args.as_slice() {
        [] => None,
        [flag, path] if flag == "--points" => Some(Path::new(path)),
        [flag] if flag == "--help" || flag == "-h" => {
            println!("{usage}");
            return Ok(());
        }
        _ => return Err(io::Error::other(usage)),
    };
    let (rows, cached) = rows();
    let mut out: Box<dyn Write> = match path {
        Some(path) => Box::new(BufWriter::new(points_file(path, cached)?)),
        None => Box::new(io::sink()),
    };
    writeln!(out, "dataset\tsequence_id\tstrand_m\tmonovalent_m\tmagnesium_m\tformamide_pct\tmodel\tmetric\tmeasured\tpredicted\terror")?;
    println!("model\tpanel\tgroup\tmetric\tn\tMAE\tRMSE\tbias\tmax_abs");
    calibrate(&rows, &mut out)?;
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
            evaluate(&rows, "D04-default", base, false, &mut out)?;
        }
        for (code, salt) in [("L", SaltModel::SantaLucia1998), ("O", SaltModel::Owczarzy)] {
            let spec = Spec { salt, ..base };
            let set = format!("{name}-{code}");
            evaluate(&rows, &set, spec, false, &mut out)?;
            if base.target == Target::Rna {
                evaluate(
                    &rows,
                    &format!("{set}-proxy"),
                    Spec {
                        hybrid_mismatches: HybridMismatches::DnaStandIn,
                        ..spec
                    },
                    false,
                    &mut out,
                )?;
            }
            for (suffix, formamide) in [
                ("M1", FormamideModel::YilmazM1),
                ("solution", FormamideModel::SolutionTm),
            ] {
                evaluate(
                    &rows,
                    &format!("{set}-{suffix}"),
                    Spec { formamide, ..spec },
                    false,
                    &mut out,
                )?;
            }
            evaluate(&rows, &format!("{set}-half"), spec, true, &mut out)?;
        }
    }
    out.flush()
}
