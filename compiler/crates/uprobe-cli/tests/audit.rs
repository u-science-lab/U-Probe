//! `uprobe-upl audit` (`compiler/spec/audit.md`): a design audited against its own protocol
//! passes with the same table; probes with known faults get the findings that name them. All
//! runs use the in-process back end on the test reference `offt`, so no external program is
//! needed.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-audit-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("genomes.yaml"), registry(&dir)).unwrap();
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
        .args(args)
        .output()
        .unwrap();
    Ran {
        code: out.status.code().unwrap_or(-1),
        stdout: String::from_utf8_lossy(&out.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&out.stderr).into_owned(),
    }
}

/// A registry of the test reference `offt` with its indexes in the scratch directory.
fn registry(dir: &Path) -> String {
    let offt = here().join("../upl-exec/tests/refs/offt");
    format!(
        "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n",
        offt.join("offt.fa").display(),
        offt.join("offt.gtf").display(),
        dir.join("idx").display()
    )
}

/// smFISH-like probes on PARA1, which has paralogs and processed copies in `offt`.
const PROTOCOL: &str = r#"protocol para "smFISH on PARA1"
reference offt
targets {
  gene PARA1
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
site = windows(mrna(transcripts: all), length: 20 nt)
part probe_binding = rc(site)
oligo probe = "TTCC" + probe_binding
measure target_gc = gc(site)
measure probe_tm = tm(probe_binding, at: hyb)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)
require genes <= 5
require target_gc in 0.40 .. 0.60
require probe_tm >= 37 C
select {
  spacing(3 nt)
  take_evenly(12)
}
emit probe
"#;

/// The same protocol, stricter on GC, with a cross-hybridisation step.
fn strict() -> String {
    PROTOCOL.replace("0.40 .. 0.60", "0.42 .. 0.60").replace(
        "  take_evenly(12)",
        "  cross_hybridization(oligos: [probe], search: exhaustive)\n  take_evenly(12)",
    )
}

/// Probes with known faults; the comment of each is what the audit must find.
const BAD: &str = "\
>good target=PARA1
TTCCCAGTTAGAAGGCGTTTCCAT
>overlap target=PARA1
TTCCCGCGTATCCTCAGTTAGAAG
>sense target=PARA1
TTCCACGCGACTATCTATAAATCC
>mismatch target=PARA1
TTCCGTCCTTGTTGTATATGAGCC
>flank target=PARA1
TTGGGCCACTGCAAATATCCTATT
>nowhere target=PARA1
ACGTTGCAGTCAGTCAGGTACGTA
>wrongtarget target=REP1
TTCCTCCCATTTCCCACGAACGTG
>unknown target=NOPE
TTCCAGAGTCAACCCCGGTGCTAG
>lowgc target=PARA1
TTCCGGATTTATAGATAGTCGCGT
";

fn json(dir: &Path, file: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join(file)).unwrap()).unwrap()
}

/// The codes of the findings of each probe.
fn codes(report: &Value, probe: &str) -> BTreeSet<String> {
    report["findings"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|f| f["probes"].as_array().unwrap().iter().any(|p| p == probe))
        .map(|f| f["code"].as_str().unwrap().to_string())
        .collect()
}

fn set(codes: &[&str]) -> BTreeSet<String> {
    codes.iter().map(|c| c.to_string()).collect()
}

/// A design audited against its own protocol: no finding, exit 0, and the audit's table of
/// the probes is the design's table, value for value.
#[test]
fn a_design_passes_its_own_audit_with_the_same_values() {
    let dir = scratch("same");
    std::fs::write(dir.join("p.upl"), PROTOCOL).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--build-missing"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let designed = std::fs::read_to_string(dir.join("out/para_probes.tsv")).unwrap();
    assert_eq!(designed.lines().count(), 13, "{designed}");

    let ran = run_in(
        &dir,
        &["audit", "out/para_probes.tsv", "-p", "p.upl", "-o", "aud"],
    );
    assert_eq!(ran.code, 0, "{}\n{}", ran.stdout, ran.stderr);
    let report = json(&dir, "aud/audit.json");
    assert_eq!(report["summary"]["probes"], 12);
    assert_eq!(report["summary"]["errors"], 0);
    assert_eq!(report["summary"]["warnings"], 0);
    assert_eq!(report["findings"].as_array().unwrap().len(), 0);
    let audited = std::fs::read_to_string(dir.join("aud/para_audit_probes.tsv")).unwrap();
    assert_eq!(audited, designed);
    for p in report["probes"].as_array().unwrap() {
        assert_eq!(p["placement"]["status"], "placed", "{p}");
        assert_eq!(p["placement"]["matched_as"], "probe", "{p}");
    }
}

/// A design from a YAML protocol, audited against the YAML file.
#[test]
fn a_yaml_design_passes_its_own_audit() {
    let dir = scratch("yaml");
    let yaml = here().join("../upl-exec/tests/align_corpus/iso_hcr_parts.yaml");
    let yaml = yaml.to_str().unwrap();
    let ran = run_in(
        &dir,
        &[
            "run",
            yaml,
            "-o",
            "out",
            "--profile",
            "upl",
            "--build-missing",
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let designed = std::fs::read_to_string(dir.join("out/iso_hcr_parts_probes.tsv")).unwrap();
    let ran = run_in(
        &dir,
        &[
            "audit",
            "out/iso_hcr_parts_probes.tsv",
            "-p",
            yaml,
            "-o",
            "aud",
        ],
    );
    assert_eq!(ran.code, 0, "{}\n{}", ran.stdout, ran.stderr);
    let audited = std::fs::read_to_string(dir.join("aud/iso_hcr_parts_audit_probes.tsv")).unwrap();
    assert_eq!(audited, designed);
}

/// The thermodynamic YAML protocol (`wash`, `target_type`, `duplex_dg` ... `dimer_limit`):
/// its design passes its own audit with the same values, and a probe that pairs with itself
/// is reported by `dimer_limit`.
#[test]
fn a_thermodynamic_design_passes_its_own_audit_and_dimers_are_found() {
    let dir = scratch("thermo");
    let yaml = here().join("tests/yaml_cases/thermo.yaml");
    let yaml = yaml.to_str().unwrap();
    let genomes = here().join("../upl-exec/tests/refs/genomes.yaml");
    let genomes = genomes.to_str().unwrap();
    let ran = run_in(
        &dir,
        &["run", yaml, "-g", genomes, "-o", "out", "--profile", "upl"],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let designed = std::fs::read_to_string(dir.join("out/toy_thermo_probes.tsv")).unwrap();
    let header = designed.lines().next().unwrap();
    for column in ["dg", "hairpin", "bound", "dimer"] {
        assert!(header.split('\t').any(|c| c == column), "{header}");
    }
    let summary = json(&dir, "out/summary.json");
    let report = &summary["optimizer"]["dimer_limit"];
    assert!(report["pairs_evaluated"].as_u64().unwrap() > 0, "{report}");
    let lock = json(&dir, "out/toy_thermo.lock.json");
    let thermo = lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo")
        .unwrap();
    assert_eq!(
        thermo["steps"],
        serde_json::json!(["dimer_limit"]),
        "{thermo}"
    );
    assert_eq!(
        thermo["flags_used"]["bound"]["targets"],
        serde_json::json!(["rna"])
    );
    // `--locked` holds the run to the recorded model.
    let ran = run_in(
        &dir,
        &[
            "run",
            yaml,
            "-g",
            genomes,
            "-o",
            "out",
            "--profile",
            "upl",
            "--locked",
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);

    let ran = run_in(
        &dir,
        &[
            "audit",
            "out/toy_thermo_probes.tsv",
            "-p",
            yaml,
            "-g",
            genomes,
            "-o",
            "aud",
        ],
    );
    assert_eq!(ran.code, 0, "{}\n{}", ran.stdout, ran.stderr);
    let audited = std::fs::read_to_string(dir.join("aud/toy_thermo_audit_probes.tsv")).unwrap();
    assert_eq!(audited, designed);

    // A designed probe, and its binding region followed by its own reverse complement.
    let probe = designed
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .zip(header.split('\t'))
        .find(|(_, h)| *h == "probe")
        .unwrap()
        .0
        .to_string();
    let bind = &probe[..20];
    let rc: String = bind
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect();
    let fasta = format!(">pal target=ToyGeneA\n{bind}{rc}\n>p1 target=ToyGeneA\n{probe}\n");
    std::fs::write(dir.join("bad.fa"), fasta).unwrap();
    let ran = run_in(
        &dir,
        &["audit", "bad.fa", "-p", yaml, "-g", genomes, "-o", "bad"],
    );
    assert_ne!(ran.code, 0, "{}", ran.stdout);
    let report = json(&dir, "bad/audit.json");
    assert!(codes(&report, "pal").contains("E0823"), "{report:#}");
    assert!(report["findings"]
        .as_array()
        .unwrap()
        .iter()
        .any(|f| f["check"] == "dimer_limit" && f["bound"] == "max_bound: 1 %"));
}

/// Each fault of `BAD` is reported against the protocol: the probe in the wrong orientation,
/// one that pairs nowhere, one stated for another gene or for a gene not in the reference, a
/// mismatch in the binding region, a changed flank, failing requirements with their margins,
/// overlapping probes and a cross-hybridising pair.
#[test]
fn faulty_probes_get_the_findings_that_name_their_faults() {
    let dir = scratch("faults");
    std::fs::write(dir.join("strict.upl"), strict()).unwrap();
    std::fs::write(dir.join("bad.fa"), BAD).unwrap();
    let ran = run_in(
        &dir,
        &[
            "audit",
            "bad.fa",
            "-p",
            "strict.upl",
            "-o",
            "aud",
            "--build-missing",
        ],
    );
    assert_eq!(ran.code, 1, "{}\n{}", ran.stdout, ran.stderr);
    let report = json(&dir, "aud/audit.json");
    assert_eq!(report["summary"]["passed"], false);

    assert_eq!(codes(&report, "good"), set(&["E0823"]));
    assert_eq!(codes(&report, "overlap"), set(&["E0823"]));
    assert_eq!(codes(&report, "sense"), set(&["E0821", "E0822", "E0823"]));
    assert_eq!(codes(&report, "mismatch"), set(&["W0820"]));
    assert_eq!(codes(&report, "flank"), set(&["W0821", "E0822"]));
    assert_eq!(codes(&report, "nowhere"), set(&["E0820"]));
    assert_eq!(codes(&report, "wrongtarget"), set(&["E0824"]));
    assert_eq!(codes(&report, "unknown"), set(&["E0825"]));
    assert_eq!(codes(&report, "lowgc"), set(&["E0822", "E0823"]));

    let findings = report["findings"].as_array().unwrap();
    // A failing requirement: value, bound, margin and where the protocol states it.
    let gc = findings
        .iter()
        .find(|f| f["code"] == "E0822" && f["probes"][0] == "lowgc")
        .unwrap();
    assert_eq!(gc["rule"], "target_gc in 0.42 .. 0.60");
    assert_eq!(gc["value"], 0.4);
    assert_eq!(gc["bound"], "in 0.42 .. 0.60");
    // The margin is how far the value is outside the bound.
    assert!((gc["margin"].as_f64().unwrap() - 0.02).abs() < 1e-9, "{gc}");
    assert!(
        gc["source"].as_str().unwrap().ends_with("strict.upl:14:1"),
        "{gc}"
    );
    // The cross-hybridising pair is one finding naming both probes, at the step.
    let pair = findings
        .iter()
        .find(|f| f["code"] == "E0823" && f["check"] == "cross_hybridization")
        .unwrap();
    assert_eq!(pair["probes"], serde_json::json!(["sense", "lowgc"]));
    assert!(
        pair["source"]
            .as_str()
            .unwrap()
            .ends_with("strict.upl:18:3"),
        "{pair}"
    );
    // Where each probe was found.
    let probe = |name: &str| {
        report["probes"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == name)
            .unwrap()
            .clone()
    };
    assert_eq!(probe("sense")["placement"]["status"], "orientation");
    assert_eq!(probe("nowhere")["placement"]["status"], "not_found");
    assert_eq!(
        probe("mismatch")["placement"]["mismatches"],
        serde_json::json!([13])
    );
    assert_eq!(probe("good")["placement"]["start"], 1);
    assert_eq!(probe("overlap")["placement"]["start"], 11);
    // The text report: by probe, by issue, with the protocol excerpt.
    let text = std::fs::read_to_string(dir.join("aud/audit.txt")).unwrap();
    assert!(text.contains("by probe"), "{text}");
    assert!(text.contains("by issue"), "{text}");
    assert!(text.contains("require target_gc in 0.42 .. 0.60"), "{text}");
    // The TSV: one row per finding and probe.
    let tsv = std::fs::read_to_string(dir.join("aud/audit.tsv")).unwrap();
    assert!(tsv.starts_with("probe\t"), "{tsv}");
    assert!(tsv
        .lines()
        .any(|l| l.starts_with("nowhere\t") && l.contains("E0820")));
}

/// Without a protocol, the default checks: the probes are placed by where they pair, and a
/// probe whose site also occurs in paralogs and processed copies fails the off-target check
/// with the genes named.
#[test]
fn the_default_checks_name_the_off_target_genes() {
    let dir = scratch("default");
    std::fs::write(dir.join("bad.fa"), BAD).unwrap();
    let ran = run_in(
        &dir,
        &[
            "audit",
            "bad.fa",
            "-r",
            "offt",
            "--format",
            "json",
            "--build-missing",
        ],
    );
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    let report: Value = serde_json::from_str(&ran.stdout).unwrap();
    assert_eq!(report["checks"], "default");
    let off = report["findings"]
        .as_array()
        .unwrap()
        .iter()
        .find(|f| f["code"] == "E0822" && f["probes"][0] == "good")
        .unwrap();
    assert_eq!(off["rule"], "mapped_genes_end_to_end <= 1");
    let suggestion = off["suggestion"].as_str().unwrap();
    assert!(
        suggestion.contains("PCCOPY (perfect match)"),
        "{suggestion}"
    );
    assert!(suggestion.contains("PSEUDO1"), "{suggestion}");
    assert!(codes(&report, "sense").contains("E0821"));
    assert!(codes(&report, "nowhere").contains("E0820"));
    // The default checks match no construction: no structure finding.
    assert!(!codes(&report, "flank").contains("W0821"));
}

/// Without a reference only the sequence checks run; a warning does not fail the audit unless
/// `--strict` is given.
#[test]
fn without_a_reference_only_the_sequence_checks_run() {
    let dir = scratch("noref");
    std::fs::write(
        dir.join("probes.csv"),
        "name,sequence\nsense,TTCCACGCGACTATCTATAAATCC\nlowgc,TTCCGGATTTATAGATAGTCGCGT\n\
         plain,TTCCCAGTTAGAAGGCGTTTCCAT\n",
    )
    .unwrap();
    let ran = run_in(&dir, &["audit", "probes.csv", "--format", "json"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let report: Value = serde_json::from_str(&ran.stdout).unwrap();
    assert_eq!(codes(&report, "sense"), set(&["W0823"]));
    assert_eq!(codes(&report, "plain"), set(&[]));
    let ran = run_in(&dir, &["audit", "probes.csv", "--strict"]);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
}

/// An input with no sequence column is a usage error (exit 2) that lists the columns.
#[test]
fn an_input_without_sequences_is_refused() {
    let dir = scratch("nocol");
    std::fs::write(dir.join("probes.tsv"), "name\tbases\np1\tACGT\n").unwrap();
    let ran = run_in(&dir, &["audit", "probes.tsv"]);
    assert_eq!(ran.code, 2, "{}", ran.stderr);
    assert!(ran.stderr.contains("--seq-column"), "{}", ran.stderr);
    let ran = run_in(
        &dir,
        &[
            "audit",
            "probes.tsv",
            "--seq-column",
            "bases",
            "--format",
            "json",
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
}

/// Thermodynamic off-target measurements and `offtarget_pool` on PARA1 (`thermo.md` 12).
fn offtarget_protocol(select: &str) -> String {
    format!(
        r#"protocol para_offt "thermodynamic off-target on PARA1"
reference offt
targets {{
  gene PARA1
}}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM, formamide: 20 %)
sample genes(file: "{expr}", ids: ["gene_id"], value: "TPM", min_value: 0)
experiment {{ target rna hybridize probes at hyb }}
site = windows(mrna(transcripts: all), length: 30 nt, step: 11 nt)
oligo probe = rc(site)
measure od = offtarget_dg(probe)
measure ol = offtarget_load(probe)
measure sp = specificity(probe, expression: genes)
require od >= -40 kcal/mol
select {{
{select}
}}
emit probe
"#,
        expr = here()
            .join("../upl-exec/tests/refs/offt/expr_genes.tsv")
            .display()
    )
}

/// A design with the off-target measurements passes its own audit, `--locked` holds it to
/// the recall's lock entry, and the probes `offtarget_pool` would drop are findings of the
/// step that name the off-target transcript.
#[test]
fn offtarget_measures_and_pool_are_audited() {
    let dir = scratch("offt");
    let pooled = offtarget_protocol("  offtarget_pool(ol, max_probes: 1.0)");
    std::fs::write(dir.join("p.upl"), &pooled).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--build-missing"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let designed = std::fs::read_to_string(dir.join("out/para_offt_probes.tsv")).unwrap();
    let lock = json(&dir, "out/para_offt.lock.json");
    assert!(
        lock["backends"]
            .as_array()
            .unwrap()
            .iter()
            .any(|b| b["backend"] == "thermo/recall" && b["seed_floor"] == 12),
        "{lock}"
    );
    let summary = json(&dir, "out/summary.json");
    assert!(
        summary["optimizer"]["offtarget_pool"]["removed_units"]
            .as_u64()
            .unwrap()
            > 0
    );
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);

    let ran = run_in(
        &dir,
        &[
            "audit",
            "out/para_offt_probes.tsv",
            "-p",
            "p.upl",
            "-o",
            "aud",
        ],
    );
    assert_eq!(ran.code, 0, "{}\n{}", ran.stdout, ran.stderr);
    let audited = std::fs::read_to_string(dir.join("aud/para_offt_audit_probes.tsv")).unwrap();
    assert_eq!(audited, designed);

    // Every candidate (designed without the pool), audited against the pooled protocol.
    std::fs::write(
        dir.join("all.upl"),
        offtarget_protocol("  order(od ascending)"),
    )
    .unwrap();
    let ran = run_in(&dir, &["run", "all.upl", "-o", "all"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let ran = run_in(
        &dir,
        &[
            "audit",
            "all/para_offt_probes.tsv",
            "-p",
            "p.upl",
            "-o",
            "aud2",
        ],
    );
    let report = json(&dir, "aud2/audit.json");
    let pool: Vec<&Value> = report["findings"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|f| f["check"] == "offtarget_pool")
        .collect();
    assert!(!pool.is_empty(), "{}\n{report:#}", ran.stdout);
    assert!(
        pool.iter().all(|f| f["bound"] == "max_probes: 1"),
        "{pool:?}"
    );
    assert!(
        pool.iter()
            .all(|f| f["message"].as_str().unwrap().contains("-201")),
        "{pool:?}"
    );
}
