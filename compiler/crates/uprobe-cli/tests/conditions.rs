//! `uprobe-upl conditions` (`compiler/spec/conditions.md`) end to end on the test reference
//! `offt`: a design table and a FASTA of whole oligos (placed by the audit) give the same
//! binding regions; the declared conditions are measured as the design measured them; the
//! output is deterministic; invalid grids and wash conditions are refused with their codes.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-cond-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let offt = here().join("../upl-exec/tests/refs/offt");
    std::fs::write(
        dir.join("genomes.yaml"),
        format!(
            "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n",
            offt.join("offt.fa").display(),
            offt.join("offt.gtf").display(),
            dir.join("idx").display()
        ),
    )
    .unwrap();
    std::fs::write(dir.join("p.upl"), PROTOCOL).unwrap();
    dir
}

struct Ran {
    code: i32,
    stdout: String,
    stderr: String,
}

fn run_in(dir: &Path, args: &[&str]) -> Ran {
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(dir)
        .env("UPL_GENOMES", dir.join("genomes.yaml"))
        .args(args)
        .output()
        .unwrap();
    Ran {
        code: out.status.code().unwrap_or(-1),
        stdout: String::from_utf8_lossy(&out.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&out.stderr).into_owned(),
    }
}

/// Probes on UNIQ1 (no paralog): a binding region with a 5' flank, so the binding region is
/// not the whole oligo.
const PROTOCOL: &str = r#"protocol uniq "probes on UNIQ1"
reference offt
targets {
  gene UNIQ1
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
experiment { target rna hybridize probe at hyb }
site = windows(mrna(transcripts: all), length: 22 nt, step: 25 nt)
part binding = rc(site)
oligo probe = "TTTT" + binding
measure on = bound_fraction(binding)
measure ol = offtarget_load(binding)
select {
  take_evenly(8)
}
emit probe
"#;

fn design(dir: &Path) -> Vec<Vec<String>> {
    let ran = run_in(dir, &["run", "p.upl", "-o", "out", "--build-missing"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let text = std::fs::read_to_string(dir.join("out/uniq_probes.tsv")).unwrap();
    text.lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn column(rows: &[Vec<String>], name: &str) -> Vec<String> {
    let at = rows[0].iter().position(|h| h == name).unwrap();
    rows[1..].iter().map(|r| r[at].clone()).collect()
}

fn json(path: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

// UNIQ1 shares two sites with ISO2 (25 % of the signal at 37 C).
const GRID: &[&str] = &[
    "--temperature",
    "30:60:5",
    "--formamide",
    "0:40:10",
    "--max-off-ratio",
    "40",
    "-t",
    "2",
];

#[test]
fn a_design_table_and_placed_oligos_give_the_design_values() {
    let dir = scratch("design");
    let rows = design(&dir);
    assert_eq!(rows.len(), 9);
    let mut args = vec![
        "conditions",
        "out/uniq_probes.tsv",
        "-p",
        "p.upl",
        "-o",
        "c1",
    ];
    args.extend(GRID);
    let ran = run_in(&dir, &args);
    assert_eq!(ran.code, 0, "{}\n{}", ran.stdout, ran.stderr);
    assert!(ran.stdout.contains("recommended: "), "{}", ran.stdout);
    let report = json(&dir.join("c1/conditions.json"));
    assert_eq!(report["conditions_version"], 2);
    assert_eq!(report["criteria"]["calibrated"], false);
    assert_eq!(report["target_type"], "rna");
    assert_eq!(report["points"].as_array().unwrap().len(), 7 * 5);
    let declared = &report["declared"];
    assert_eq!(declared["from"], "measurement");
    // The declared conditions are those of the design: its values, probe for probe.
    let on = column(&rows, "on");
    let ol = column(&rows, "ol");
    let binding = column(&rows, "binding");
    let probes = declared["probes"].as_array().unwrap();
    for (k, p) in probes.iter().enumerate() {
        let close = |a: f64, b: &str| (a - b.parse::<f64>().unwrap()).abs() < 1e-6;
        assert!(close(p["on"].as_f64().unwrap(), &on[k]), "{p} {}", on[k]);
        assert!(
            close(p["off_load"].as_f64().unwrap(), &ol[k]),
            "{p} {}",
            ol[k]
        );
    }
    let table = std::fs::read_to_string(dir.join("c1/conditions_probes.tsv")).unwrap();
    let declared_bindings: Vec<&str> = table
        .lines()
        .filter(|l| l.starts_with("declared\t"))
        .map(|l| l.split('\t').nth(3).unwrap())
        .collect();
    assert_eq!(declared_bindings, binding);
    assert!(std::fs::read_to_string(dir.join("c1/conditions.html"))
        .unwrap()
        .contains("<svg"));

    // The whole oligos as FASTA, no binding column: the audit places them.
    let oligos = column(&rows, "probe");
    let fasta: String = oligos
        .iter()
        .enumerate()
        .map(|(k, s)| format!(">p{k} target=UNIQ1\n{s}\n"))
        .collect();
    std::fs::write(dir.join("oligos.fa"), fasta).unwrap();
    let mut args = vec!["conditions", "oligos.fa", "-p", "p.upl", "-o", "c2"];
    args.extend(GRID);
    let ran = run_in(&dir, &args);
    assert_eq!(ran.code, 0, "{}\n{}", ran.stdout, ran.stderr);
    let placed = std::fs::read_to_string(dir.join("c2/conditions_probes.tsv")).unwrap();
    let placed_bindings: Vec<&str> = placed
        .lines()
        .filter(|l| l.starts_with("declared\t"))
        .map(|l| l.split('\t').nth(3).unwrap())
        .collect();
    assert_eq!(placed_bindings, binding);
    // The same sweep from the same input: the same files.
    let mut args = vec![
        "conditions",
        "out/uniq_probes.tsv",
        "-p",
        "p.upl",
        "-o",
        "c3",
    ];
    args.extend(&GRID[..GRID.len() - 2]);
    args.extend(["-t", "1"]);
    assert_eq!(run_in(&dir, &args).code, 0);
    for f in [
        "conditions.json",
        "conditions.tsv",
        "conditions.html",
        "conditions.txt",
    ] {
        let a = std::fs::read_to_string(dir.join("c1").join(f)).unwrap();
        let b = std::fs::read_to_string(dir.join("c3").join(f)).unwrap();
        assert_eq!(a, b, "{f}");
    }
}

#[test]
fn without_a_reference_the_off_target_criterion_is_not_applied() {
    let dir = scratch("noref");
    std::fs::write(
        dir.join("probes.fa"),
        ">a\nGCTAGCTAGGATCCAATGCAGT\n>b\nTTGACCGATCGGATACGTTAGC\n",
    )
    .unwrap();
    let mut args = vec!["conditions", "probes.fa", "--format", "json"];
    args.extend(GRID);
    let ran = run_in(&dir, &args);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let report: Value = serde_json::from_str(&ran.stdout).unwrap();
    let codes: Vec<&str> = report["notes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|n| n["code"].as_str().unwrap())
        .collect();
    assert!(
        codes.contains(&"W0842") && codes.contains(&"W0844"),
        "{codes:?}"
    );
    assert_eq!(report["criteria"]["off_target_applied"], false);
    assert!(report["recommended"].is_object());
}

#[test]
fn tsv_reports_a_dimer_only_failure() {
    let dir = scratch("dimer_only");
    std::fs::write(dir.join("probes.fa"), ">a\nGCGCTAGCGCGCGCGCTAGCGC\n").unwrap();
    let ran = run_in(
        &dir,
        &[
            "conditions",
            "probes.fa",
            "--format",
            "tsv",
            "--temperature",
            "30",
            "--formamide",
            "0",
            "--max-dimer",
            "1",
        ],
    );
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    let mut lines = ran.stdout.lines();
    let fails = lines
        .next()
        .unwrap()
        .split('\t')
        .position(|s| s == "fails")
        .unwrap();
    assert_eq!(lines.next().unwrap().split('\t').nth(fails), Some("dimer"));
}

#[test]
fn invalid_grids_and_conditions_are_refused() {
    let dir = scratch("invalid");
    std::fs::write(dir.join("probes.fa"), ">a\nGCTAGCTAGGATCCAATGCAGT\n").unwrap();
    for (args, code) in [
        (vec!["--temperature", "60:30:2"], "E0840"),
        (vec!["--temperature", "30:60"], "E0840"),
        (vec!["--formamide", "0:150:10"], "E0841"),
        (vec!["--sodium", "0"], "E0841"),
        (
            vec!["--temperature", "0:100:0.01", "--formamide", "0:100:1"],
            "E0842",
        ),
        (vec!["--on-fraction", "120"], "E0843"),
        (vec!["--wash", "temperature: 42 C"], "E0844"),
        (vec!["--sweep", "wash"], "E0846"),
    ] {
        let mut all = vec!["conditions", "probes.fa"];
        all.extend(args.iter().copied());
        let ran = run_in(&dir, &all);
        assert_eq!(ran.code, 2, "{args:?}: {}", ran.stderr);
        assert!(
            ran.stderr.contains(&format!("error[{code}]")),
            "{args:?}: {}",
            ran.stderr
        );
    }
}

/// A sample weights the off-targets (the target's abundance reported); `--sweep wash` varies
/// the wash with the hybridisation fixed; dimers pair the binding regions unless `--dimers
/// whole`; a sample that is not there, or a wash sweep with several probe concentrations, is
/// refused.
#[test]
fn sample_wash_sweep_and_dimers() {
    let dir = scratch("modes");
    design(&dir);
    let table = here().join("../upl-exec/tests/refs/offt/expr_genes.tsv");
    let table = table.to_str().unwrap();
    let base = [
        "conditions",
        "out/uniq_probes.tsv",
        "-p",
        "p.upl",
        "--format",
        "json",
    ];
    let report = |extra: &[&str]| -> Value {
        let mut args: Vec<&str> = base.to_vec();
        args.extend(GRID);
        args.extend(extra);
        let ran = run_in(&dir, &args);
        assert!(ran.code <= 1, "{extra:?}: {}", ran.stderr);
        serde_json::from_str(&ran.stdout).unwrap()
    };
    let plain = report(&[]);
    assert_eq!(plain["conditions_version"], 2);
    assert!(plain["sample"].is_null());
    assert_eq!(plain["criteria"]["dimers"], "binding");
    assert_eq!(plain["stage"], "hybridisation");
    let weighted = report(&["--sample", table]);
    assert!(
        weighted["sample"].as_str().unwrap().contains("genes"),
        "{}",
        weighted["sample"]
    );
    assert_eq!(weighted["abundance"][0]["target"], "UNIQ1");
    assert_eq!(weighted["abundance"][0]["value"], 60.0);
    // ISO2 (50.2 TPM) against UNIQ1 (60): when ISO2 is the worst gene of both, the weighted
    // ratio is the plain one x 50.2 / 60.
    let target = |r: &Value| r["declared"]["measured"]["targets"][0].clone();
    let (a, b) = (target(&plain), target(&weighted));
    assert_eq!(a["off_worst_gene"], "ISO2", "{a}");
    if b["off_worst_gene"] == "ISO2" {
        let (x, y) = (
            a["off_ratio"].as_f64().unwrap(),
            b["off_ratio"].as_f64().unwrap(),
        );
        assert!((y - x * 50.2 / 60.0).abs() < 1e-6 * (1.0 + x), "{x} {y}");
    }
    // The protocol's sample: named by --sample, or its only one taken; --no-sample drops it.
    let with_sample = PROTOCOL.replace(
        "experiment {",
        &format!(
            "sample genes(file: \"{table}\", ids: [\"gene_id\"], value: \"TPM\", min_value: 0)\nexperiment {{"
        ),
    );
    std::fs::write(dir.join("p2.upl"), with_sample).unwrap();
    for extra in [&["--sample", "genes"][..], &[]] {
        let mut args = vec![
            "conditions",
            "out/uniq_probes.tsv",
            "-p",
            "p2.upl",
            "--format",
            "json",
        ];
        args.extend(GRID);
        args.extend(extra);
        let ran = run_in(&dir, &args);
        assert!(ran.code <= 1, "{}", ran.stderr);
        let r: Value = serde_json::from_str(&ran.stdout).unwrap();
        assert!(
            r["sample"].as_str().unwrap().contains("sample `genes`"),
            "{}",
            r["sample"]
        );
        assert_eq!(r["abundance"][0]["value"], 60.0);
    }
    let mut args = vec!["conditions", "out/uniq_probes.tsv", "-p", "p2.upl"];
    args.extend(["--format", "json", "--no-sample"]);
    args.extend(GRID);
    let r: Value = serde_json::from_str(&run_in(&dir, &args).stdout).unwrap();
    assert!(r["sample"].is_null());
    let whole = report(&["--dimers", "whole"]);
    let dimer = |r: &Value| r["declared"]["measured"]["dimer_max"].as_f64().unwrap();
    assert_eq!(whole["criteria"]["dimers"], "whole");
    assert!(dimer(&whole) >= dimer(&plain) - 1e-12);
    let wash = report(&[
        "--sweep",
        "wash",
        "--wash",
        "temperature: 47 C, sodium: 75 mM, formamide: 20 %",
        "--sodium",
        "75",
    ]);
    assert_eq!(wash["stage"], "wash");
    assert_eq!(wash["declared"]["from"], "--wash");
    assert_eq!(wash["fixed"]["temperature_c"], 37.0);
    assert_eq!(wash["grid"]["sodium_mm"][0], 75.0);
    for (extra, code) in [
        (vec!["--sample", "absent.tsv"], "E0845"),
        (vec!["--sweep", "wash", "--probe-conc", "1,2"], "E0846"),
    ] {
        let mut args: Vec<&str> = base.to_vec();
        args.extend(extra.iter().copied());
        let ran = run_in(&dir, &args);
        assert_eq!(ran.code, 2, "{extra:?}: {}", ran.stderr);
        assert!(
            ran.stderr.contains(&format!("error[{code}]")),
            "{}",
            ran.stderr
        );
    }
}
