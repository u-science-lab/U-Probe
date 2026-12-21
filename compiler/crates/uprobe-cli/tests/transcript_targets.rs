//! `transcript NAME = "ID" of GENE` (`compiler/spec/upl.md` 5.1): two isoforms of one gene as
//! two targets, checked, planned and run on the synthetic reference `offt`
//! (`upl-exec/tests/refs/offt`: ISO1 has the transcripts ISO1-201, three exons, and ISO1-202,
//! which skips the second; PARA1 has paralogs and processed copies). All searches run in
//! process, so no external program is needed.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn offt() -> PathBuf {
    here().join("../upl-exec/tests/refs/offt")
}

/// A fresh directory with a copy of the reference `offt` (so a test may change the
/// annotation) and a registry that names it.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "uprobe-upl-transcript-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("ref")).unwrap();
    for file in ["offt.fa", "offt.gtf", "expr_genes.tsv"] {
        std::fs::copy(offt().join(file), dir.join("ref").join(file)).unwrap();
    }
    std::fs::write(
        dir.join("genomes.yaml"),
        "offt:\n  fasta: ref/offt.fa\n  gtf: ref/offt.gtf\n  index_dir: idx\n",
    )
    .unwrap();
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

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn json(path: &Path) -> Value {
    serde_json::from_str(&read(path)).unwrap()
}

/// The table as rows of cells, the header first.
fn table(path: &Path) -> Vec<Vec<String>> {
    read(path)
        .lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn column(rows: &[Vec<String>], name: &str) -> Vec<String> {
    let at = rows[0]
        .iter()
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column `{name}` in {:?}", rows[0]));
    rows[1..].iter().map(|r| r[at].clone()).collect()
}

/// Removes the wall-clock times of a report.
fn without_times(value: &mut Value) {
    match value {
        Value::Object(map) => {
            map.remove("seconds");
            map.values_mut().for_each(without_times);
        }
        Value::Array(items) => items.iter_mut().for_each(without_times),
        _ => {}
    }
}

/// Runs `p.upl` of `dir` into `out/`, building the indexes it needs.
fn design(dir: &Path, protocol: &str) -> Ran {
    std::fs::write(dir.join("p.upl"), protocol).unwrap();
    run_in(dir, &["run", "p.upl", "-o", "out", "--build-missing"])
}

/// Two isoforms of ISO1, each with its own label and its own probe count.
const ISOFORMS: &str = r#"protocol iso "two isoforms of ISO1 as two targets"
reference offt
targets {
  transcript ISO1_long = "ISO1-201" of ISO1 with label long
  transcript ISO1_short = "ISO1-202" of ISO1 with label short
}
table label(tag: seq, count: int) {
  long = ["ACGTACGTAC", 6]
  short = ["TTGGCCAATT", 4]
}
site = windows(mrna(), length: 24 nt)
oligo probe = label.tag + rc(site)
measure g = gc(site)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 1, strand: sense)
require genes <= 1
require g in 0.3 .. 0.7
select {
  spacing(2 nt)
  take_evenly(label.count)
  isoform_coverage()
}
emit probe
"#;

#[test]
fn two_isoforms_of_one_gene_are_checked_planned_and_run_as_two_targets() {
    let dir = scratch("e2e");
    std::fs::write(dir.join("p.upl"), ISOFORMS).unwrap();

    // check, explain, plan: no reference is read.
    let checked = run_in(&dir, &["check", "p.upl"]);
    assert_eq!(checked.code, 0, "{}", checked.stderr);
    assert!(checked.stdout.contains("p.upl: ok"), "{}", checked.stdout);
    let explained = run_in(&dir, &["explain", "p.upl", "--json"]);
    assert_eq!(explained.code, 0, "{}", explained.stderr);
    let explained: Value = serde_json::from_str(&explained.stdout).unwrap();
    let target = &explained["targets"][1];
    assert_eq!(target["kind"], "transcript");
    assert_eq!(target["name"], "ISO1_short");
    assert_eq!(target["transcript"], "ISO1-202");
    assert_eq!(target["gene"], "ISO1");
    assert!(explained["after_binding"]
        .as_array()
        .unwrap()
        .iter()
        .any(|f| f["fact"] == "transcript_in_annotation" && f["subject"] == "ISO1_short"));
    let planned = run_in(&dir, &["plan", "p.upl", "--json"]);
    assert_eq!(planned.code, 0, "{}", planned.stderr);
    let plan: Value = serde_json::from_str(&planned.stdout).unwrap();
    let targets = plan["targets"].as_array().unwrap();
    assert_eq!(targets.len(), 2);
    assert_eq!(targets[0]["kind"], "transcript");
    assert_eq!(targets[0]["name"], "ISO1_long");
    assert_eq!(targets[0]["transcript"], "ISO1-201");
    assert_eq!(targets[0]["gene"], "ISO1");

    // run
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--build-missing"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/iso_probes.tsv"));
    let targets = column(&rows, "target");
    let count = |name: &str| targets.iter().filter(|t| *t == name).count();
    // Each target under its own name, with the count of its own table row.
    assert_eq!(
        (count("ISO1_long"), count("ISO1_short")),
        (6, 4),
        "{targets:?}"
    );
    let transcripts = column(&rows, "transcripts");
    let probes = column(&rows, "probe");
    let genes = column(&rows, "genes");
    let off = column(&rows, "genes.off_targets");
    for (i, t) in targets.iter().enumerate() {
        // Tiled over its own transcript, built with its own row.
        let (id, tag) = match t.as_str() {
            "ISO1_long" => ("ISO1-201", "ACGTACGTAC"),
            _ => ("ISO1-202", "TTGGCCAATT"),
        };
        assert_eq!(transcripts[i], id);
        assert!(probes[i].starts_with(tag), "{}", probes[i]);
        // The other isoform is the same gene: one gene, no off-target.
        assert_eq!((genes[i].as_str(), off[i].as_str()), ("1", ""));
    }

    // The windows of each target are those of its own spliced sequence: 900 and 700 nt.
    let summary = json(&dir.join("out/summary.json"));
    for (name, id, windows, exons) in [
        (
            "ISO1_long",
            "ISO1-201",
            877,
            "chrA:38001-38300(+);chrA:38501-38700(+);chrA:38901-39300(+)",
        ),
        (
            "ISO1_short",
            "ISO1-202",
            677,
            "chrA:38001-38300(+);chrA:38901-39300(+)",
        ),
    ] {
        let t = &summary["targets"][name];
        assert_eq!(t["candidate_windows"], windows, "{name}");
        assert_eq!(t["transcripts"]["selection"], "target");
        assert_eq!(t["transcripts"]["chosen_by"], "target");
        assert_eq!(t["transcripts"]["ids"], serde_json::json!([id]));
        assert_eq!(t["transcripts"]["gene"], "ISO1");
        assert_eq!(t["transcripts"]["exons"], exons);
    }
    assert_eq!(
        summary["inputs"]["requested_targets"],
        serde_json::json!(["ISO1_long", "ISO1_short"])
    );
    // `isoform_coverage` is evaluated per target over the transcripts of the gene.
    for name in ["ISO1_long", "ISO1_short"] {
        let report = &summary["optimizer"]["isoform_coverage"][name];
        assert_eq!(report["status"], "ok", "{report}");
        assert_eq!(report["total_isoforms"], 2);
        let counts = report["isoform_probe_counts"].as_object().unwrap();
        assert_eq!(
            counts.keys().collect::<Vec<_>>(),
            vec!["ISO1-201", "ISO1-202"]
        );
    }
    // Every unit of a target lies on that target's transcript.
    let counts = &summary["optimizer"]["isoform_coverage"];
    assert_eq!(counts["ISO1_long"]["isoform_probe_counts"]["ISO1-201"], 6);
    assert_eq!(counts["ISO1_short"]["isoform_probe_counts"]["ISO1-202"], 4);
}

/// Windows over the junction only ISO1-202 has (exon 1 | exon 3) exist for that target and
/// for no other, and say so in `segment`; `isoform_coverage` counts them on ISO1-202 only.
#[test]
fn the_junction_of_one_isoform_is_tiled_only_for_its_target() {
    let dir = scratch("junction");
    // The junction of ISO1-202 lies after base 300 of its spliced sequence.
    let protocol = ISOFORMS
        .replace("require g in 0.3 .. 0.7", "measure first = start(site)\nmeasure last = end(site)\nrequire first <= 300 nt and last > 300 nt")
        .replace("  spacing(2 nt)\n  take_evenly(label.count)\n", "  spacing(overlap: 23 nt)\n");
    let ran = design(&dir, &protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/iso_probes.tsv"));
    let targets = column(&rows, "target");
    let segments = column(&rows, "segment");
    let mut short = 0;
    for (t, segment) in targets.iter().zip(&segments) {
        if t == "ISO1_short" {
            short += 1;
            assert_eq!(segment, "chrA:38001-38300(+);chrA:38901-39300(+)");
        } else {
            assert_eq!(segment, "chrA:38001-38300(+);chrA:38501-38700(+)");
        }
    }
    assert_eq!(short, 23, "{targets:?}");
    let summary = json(&dir.join("out/summary.json"));
    let counts = &summary["optimizer"]["isoform_coverage"]["ISO1_short"]["isoform_probe_counts"];
    assert_eq!(counts["ISO1-202"], 23);
    assert_eq!(counts["ISO1-201"], 0);
}

/// Every gene-level measurement and every selection step that works per target or per
/// gene, on a transcript target of PARA1 (paralogs, processed copies, an expression table)
/// and on the gene target with that one transcript chosen: the same table, value for
/// value. So the own gene of a transcript target is its stated gene.
fn para(targets: &str, source: &str, dir: &Path) -> String {
    format!(
        r#"protocol para "PARA1"
reference offt
targets {{
  {targets}
}}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM, formamide: 20 %)
sample cells(file: "{expr}", ids: ["gene_id"], value: "TPM", min_value: 1, min_fraction_of_target: 0.01)
experiment {{ target rna hybridize probes at hyb }}
site = windows({source}, length: 30 nt, step: 7 nt)
oligo probe = rc(site)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense, exempt: copies(), expression: cells)
measure local = mapped_genes(site, method: local, strand: sense)
measure od = offtarget_dg(probe)
measure od_all = offtarget_dg(probe, exclude: none)
measure ol = offtarget_load(probe, expression: cells)
measure sp = specificity(probe, expression: cells)
require genes <= 6
select {{
  spacing(3 nt)
  pool_limit(genes, max_per_gene: 3)
  offtarget_pool(ol, max_probes: 3.0)
  cross_hybridization(oligos: [probe], search: exhaustive)
  dimer_limit(oligos: [probe])
  take_best(12, by: [sp descending, od descending])
  order(genes ascending)
  isoform_coverage()
}}
emit probe
"#,
        expr = dir.join("ref/expr_genes.tsv").display()
    )
}

#[test]
fn a_transcript_target_measures_and_selects_as_the_gene_with_that_transcript() {
    let as_gene = scratch("as-gene");
    let ran = design(
        &as_gene,
        &para("gene PARA1", "mrna(transcripts: [\"PARA1-201\"])", &as_gene),
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let as_transcript = scratch("as-transcript");
    let ran = design(
        &as_transcript,
        &para(
            "transcript para_tx = \"PARA1-201\" of PARA1",
            "mrna()",
            &as_transcript,
        ),
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);

    let expected = read(&as_gene.join("out/para_probes.tsv"));
    let found = read(&as_transcript.join("out/para_probes.tsv"));
    assert_eq!(found.replace("para_tx", "PARA1"), expected);
    // The comparison says something: PARA1 has off-target genes, and its own sites count
    // only with `exclude: none`.
    let rows = table(&as_transcript.join("out/para_probes.tsv"));
    assert!(rows.len() > 2, "{rows:?}");
    assert!(column(&rows, "genes.off_targets")
        .iter()
        .any(|o| !o.is_empty()));
    assert!(!column(&rows, "genes.off_targets")
        .iter()
        .any(|o| o.contains("PARA1:")));
    assert!(column(&rows, "od_all")
        .iter()
        .all(|v| v.parse::<f64>().unwrap() < 0.0));

    // The reports of the steps agree too (they are keyed by the target's name).
    let reports = |dir: &Path| {
        let summary = json(&dir.join("out/summary.json"));
        let mut kept = serde_json::json!([
            summary["optimizer"],
            summary["off_targets"]["attributes"]["genes"],
            summary["counts"]
        ]);
        without_times(&mut kept);
        serde_json::to_string(&kept).unwrap()
    };
    assert_eq!(
        reports(&as_transcript).replace("para_tx", "PARA1"),
        reports(&as_gene)
    );
    let coverage = &json(&as_transcript.join("out/summary.json"))["optimizer"]["isoform_coverage"];
    assert_eq!(coverage["para_tx"]["status"], "ok", "{coverage}");

    // `audit`: the design passes its own audit, the probes placed on the transcript.
    let audited = run_in(
        &as_transcript,
        &["audit", "out/para_probes.tsv", "-p", "p.upl", "-o", "aud"],
    );
    assert_eq!(audited.code, 0, "{}\n{}", audited.stdout, audited.stderr);
    let report = json(&as_transcript.join("aud/audit.json"));
    assert_eq!(report["summary"]["errors"], 0, "{report}");
    assert_eq!(
        read(&as_transcript.join("aud/para_audit_probes.tsv")),
        found
    );

    // `conditions`: the target's own sites and abundance are those of the stated gene.
    let sweep = |dir: &Path| {
        let ran = run_in(
            dir,
            &[
                "conditions",
                "out/para_probes.tsv",
                "-p",
                "p.upl",
                "-o",
                "cond",
                "--temperature",
                "37:47:5",
                "--formamide",
                "10:30:10",
                "-t",
                "2",
            ],
        );
        assert!(
            ran.code == 0 || ran.code == 1,
            "{}\n{}",
            ran.stdout,
            ran.stderr
        );
        json(&dir.join("cond/conditions.json"))
    };
    let (of_gene, of_transcript) = (sweep(&as_gene), sweep(&as_transcript));
    assert!(!of_gene["points"].as_array().unwrap().is_empty());
    assert_eq!(
        serde_json::to_string(&of_transcript["points"])
            .unwrap()
            .replace("para_tx", "PARA1"),
        serde_json::to_string(&of_gene["points"]).unwrap()
    );
}

/// For two isoforms of one gene: the other isoform is not an off-target of any gene-level
/// measurement, and the steps that work on the whole set treat the two targets as any two.
#[test]
fn the_other_isoform_is_the_own_gene_of_every_gene_level_measurement() {
    let dir = scratch("own-gene");
    let protocol = para(
        "transcript ISO1_long = \"ISO1-201\" of ISO1\n  transcript ISO1_short = \"ISO1-202\" of ISO1",
        "mrna()",
        &dir,
    )
    .replace("require genes <= 6", "require genes <= 1");
    let ran = design(&dir, &protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/para_probes.tsv"));
    let targets = column(&rows, "target");
    assert!(targets.iter().any(|t| t == "ISO1_long"));
    assert!(targets.iter().any(|t| t == "ISO1_short"));
    for name in ["genes.off_targets", "local.off_targets"] {
        assert!(column(&rows, name).iter().all(String::is_empty), "{name}");
    }
    let number = |name: &str| -> Vec<f64> {
        column(&rows, name)
            .iter()
            .map(|v| v.parse().unwrap())
            .collect()
    };
    assert!(number("genes").iter().all(|v| *v == 1.0));
    // No site outside ISO1 binds: nothing off-target, although every probe of a shared
    // exon binds the other isoform too; `exclude: none` shows those sites.
    assert!(number("od").iter().all(|v| *v == 0.0));
    assert!(number("od_all").iter().all(|v| *v < 0.0));
    assert!(number("sp").iter().all(|v| *v == 1.0));
    let summary = json(&dir.join("out/summary.json"));
    for name in ["ISO1_long", "ISO1_short"] {
        assert_eq!(
            summary["optimizer"]["isoform_coverage"][name]["status"], "ok",
            "{summary}"
        );
    }
}

/// `--locked` holds a transcript target to the transcript that was targeted: a change of
/// its exons in the annotation is reported for the target, a change elsewhere is not.
#[test]
fn a_locked_run_detects_a_changed_annotation_of_the_targeted_transcript() {
    let dir = scratch("lock");
    let ran = design(&dir, ISOFORMS);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let lock = json(&dir.join("out/iso.lock.json"));
    let entry = &lock["reference"]["transcripts"]["ISO1_short"];
    assert_eq!(entry["selection"], "target");
    assert_eq!(entry["ids"], serde_json::json!(["ISO1-202"]));
    assert_eq!(entry["gene"], "ISO1");
    assert_eq!(entry["exons"], "chrA:38001-38300(+);chrA:38901-39300(+)");
    assert_eq!(entry["length"], 700);
    assert_eq!(entry["sha256"].as_str().unwrap().len(), 64);
    let table_before = read(&dir.join("out/iso_probes.tsv"));
    let again = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(again.code, 0, "{}", again.stderr);

    let gtf = dir.join("ref/offt.gtf");
    let original = read(&gtf);
    let locked = |text: &str| {
        std::fs::write(&gtf, text).unwrap();
        let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
        std::fs::write(&gtf, &original).unwrap();
        ran
    };

    // Another gene changes: the annotation differs, the targeted transcripts do not.
    let elsewhere = original.replace("gene_name \"UNIQ2\"", "gene_name \"UNIQ9\"");
    assert_ne!(elsewhere, original);
    let ran = locked(&elsewhere);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr.contains("lock: reference.gtf.sha256"),
        "{}",
        ran.stderr
    );
    assert!(
        !ran.stderr.contains("reference.transcripts"),
        "{}",
        ran.stderr
    );

    // The second exon of ISO1-202 starts 12 nt later: the transcript is another one.
    let moved: String = original
        .lines()
        .map(|line| {
            if line.contains("transcript_id \"ISO1-202\"") && line.contains("\t38901\t") {
                line.replace("\t38901\t", "\t38913\t")
            } else {
                line.to_string()
            }
        })
        .map(|l| l + "\n")
        .collect();
    assert_ne!(moved, original);
    let ran = locked(&moved);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    for what in [
        "lock: reference.gtf.sha256",
        "lock: reference.transcripts.ISO1_short.exons",
        "lock: reference.transcripts.ISO1_short.length: locked 700, current 688",
        "lock: reference.transcripts.ISO1_short.sha256",
        "nothing was run",
    ] {
        assert!(ran.stderr.contains(what), "{what}:\n{}", ran.stderr);
    }
    assert!(
        !ran.stderr.contains("reference.transcripts.ISO1_long"),
        "{}",
        ran.stderr
    );
    // Nothing was written.
    assert_eq!(read(&dir.join("out/iso_probes.tsv")), table_before);

    // The id resolves to another version: also a difference of the target.
    let versioned = original.replace("ISO1-202", "ISO1x.2");
    std::fs::write(
        dir.join("p.upl"),
        ISOFORMS.replace("\"ISO1-202\"", "\"ISO1x\""),
    )
    .unwrap();
    std::fs::write(&gtf, &versioned).unwrap();
    let _ = std::fs::remove_dir_all(dir.join("idx"));
    let ran = run_in(&dir, &["run", "p.upl", "-o", "v", "--build-missing"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let lock = json(&dir.join("v/iso.lock.json"));
    assert_eq!(
        lock["reference"]["transcripts"]["ISO1_short"]["ids"],
        serde_json::json!(["ISO1x.2"])
    );
    std::fs::write(&gtf, versioned.replace("ISO1x.2", "ISO1x.3")).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "v", "--locked"]);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("lock: reference.transcripts.ISO1_short.ids"),
        "{}",
        ran.stderr
    );
}

/// What binding reports for a transcript target the annotation does not confirm.
#[test]
fn binding_checks_the_id_and_the_stated_gene() {
    let dir = scratch("bind");
    let stopped = |protocol: &str, code: &str, parts: &[&str]| {
        let ran = design(&dir, protocol);
        assert_eq!(ran.code, 1, "{}", ran.stderr);
        assert!(
            ran.stderr.contains(&format!("error[{code}]")),
            "{}",
            ran.stderr
        );
        for part in parts {
            assert!(ran.stderr.contains(part), "{part}:\n{}", ran.stderr);
        }
        let summary = json(&dir.join("out/summary.json"));
        assert_eq!(summary["status"], "error");
        assert_eq!(summary["stopped_at"], "validate_targets");
    };
    // An id the annotation does not have: the transcripts of the stated gene are listed.
    stopped(
        &ISOFORMS.replace("\"ISO1-202\"", "\"ISO1-209\""),
        "E0607",
        &[
            "transcript `ISO1-209` (target `ISO1_short`) is not in the annotation",
            "gene `ISO1` has: ISO1-201, ISO1-202",
            "transcript ISO1_short = \"ISO1-209\" of ISO1",
        ],
    );
    // A transcript of another gene than the one stated.
    stopped(
        &ISOFORMS.replace("\"ISO1-202\"", "\"ISO2-202\""),
        "E0608",
        &[
            "transcript `ISO2-202` (target `ISO1_short`) belongs to gene `ISO2`",
            "not to `ISO1`",
        ],
    );
    stopped(
        &ISOFORMS.replace("\"ISO1-202\" of ISO1", "\"ISO1-202\" of ISO9"),
        "E0608",
        &["belongs to gene `ISO1`", "not to `ISO9`"],
    );

    // An id without version that two versions fit.
    let gtf = dir.join("ref/offt.gtf");
    let original = read(&gtf);
    std::fs::write(
        &gtf,
        original
            .replace("ISO1-201", "ISO1x.1")
            .replace("ISO1-202", "ISO1x.2"),
    )
    .unwrap();
    let _ = std::fs::remove_dir_all(dir.join("idx"));
    let one = ISOFORMS
        .replace("transcript ISO1_long = \"ISO1-201\" of ISO1", "gene ISO2")
        .replace("\"ISO1-202\"", "\"ISO1x\"");
    stopped(
        &one,
        "E0607",
        &[
            "transcript `ISO1x` (target `ISO1_short`) matches ISO1x.1, ISO1x.2",
            "give the version",
        ],
    );
    // With its version it is found; both versions are two targets.
    let ran = design(
        &dir,
        &ISOFORMS
            .replace("\"ISO1-201\"", "\"ISO1x.1\"")
            .replace("\"ISO1-202\"", "\"ISO1x.2\""),
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    std::fs::write(&gtf, &original).unwrap();
    let _ = std::fs::remove_dir_all(dir.join("idx"));

    // `--continue-invalid` skips the target and designs the other.
    std::fs::write(
        dir.join("p.upl"),
        ISOFORMS.replace("\"ISO1-202\"", "\"ISO1-209\""),
    )
    .unwrap();
    let ran = run_in(
        &dir,
        &[
            "run",
            "p.upl",
            "-o",
            "skip",
            "--build-missing",
            "--continue-invalid",
        ],
    );
    assert!(ran.stderr.contains("warning[W0601]"), "{}", ran.stderr);
    let summary = json(&dir.join("skip/summary.json"));
    assert_eq!(
        summary["inputs"]["invalid_targets"],
        serde_json::json!(["ISO1_short"])
    );
    let rows = table(&dir.join("skip/iso_probes.tsv"));
    assert!(column(&rows, "target").iter().all(|t| t == "ISO1_long"));
}

/// `transcripts:` chooses for gene targets; `cds` and `utr` tile the transcript's own
/// features.
#[test]
fn sources_and_the_transcripts_argument() {
    let dir = scratch("sources");
    // A gene target beside the transcript targets: `mane` applies to it alone (ISO2 has no
    // MANE transcript: the canonical one, `W0602`).
    let mixed = ISOFORMS
        .replace("mrna()", "mrna(transcripts: mane)")
        .replace(
            "with label short\n",
            "with label short\n  gene ISO2 with label long\n",
        );
    let ran = design(&dir, &mixed);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(ran.stderr.contains("W0602"), "{}", ran.stderr);
    let summary = json(&dir.join("out/summary.json"));
    assert_eq!(summary["inputs"]["transcripts"], "mane");
    assert_eq!(
        summary["targets"]["ISO2"]["transcripts"]["ids"],
        serde_json::json!(["ISO2-201"])
    );
    assert_eq!(
        summary["targets"]["ISO1_short"]["transcripts"]["ids"],
        serde_json::json!(["ISO1-202"])
    );
    assert_eq!(summary["targets"]["ISO1_short"]["candidate_windows"], 677);
    // A listed id must belong to a gene target, not to the gene of a transcript target.
    let listed = mixed.replace(
        "transcripts: mane",
        "transcripts: [\"ISO2-202\", \"ISO1-201\"]",
    );
    let ran = design(&dir, &listed);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr.contains(
            "error[E0605]: transcript `ISO1-201` belongs to `ISO1`, which is not a target"
        ),
        "{}",
        ran.stderr
    );

    // `cds`: the CDS of the transcript joined (270 + 370 nt for ISO1-202).
    let ran = design(&dir, &ISOFORMS.replace("mrna()", "cds()"));
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let summary = json(&dir.join("out/summary.json"));
    assert_eq!(
        summary["targets"]["ISO1_long"]["candidate_windows"],
        840 - 23
    );
    assert_eq!(
        summary["targets"]["ISO1_short"]["candidate_windows"],
        640 - 23
    );
    // `utr`: each UTR line of the transcript, never joined (2 x 30 nt).
    let ran = design(
        &dir,
        &ISOFORMS
            .replace("mrna()", "utr()")
            .replace("  isoform_coverage()\n", ""),
    );
    assert!(ran.code == 0 || ran.code == 3, "{}", ran.stderr);
    let summary = json(&dir.join("out/summary.json"));
    assert_eq!(summary["targets"]["ISO1_short"]["candidate_windows"], 14);
    assert_eq!(
        json(&dir.join("out/iso.lock.json"))["reference"]["transcripts"]["ISO1_short"]["length"],
        60
    );
}

/// What `check` rejects for transcript targets, so that nothing accepted there fails or
/// reports `insufficient_data` at run.
#[test]
fn check_rejects_what_a_run_could_not_evaluate() {
    let dir = scratch("check");
    let check = |protocol: &str| {
        std::fs::write(dir.join("p.upl"), protocol).unwrap();
        run_in(&dir, &["check", "p.upl"])
    };
    let rejected = |protocol: &str, code: &str| {
        let ran = check(protocol);
        assert_eq!(ran.code, 1, "{}", ran.stderr);
        assert!(
            ran.stderr.contains(&format!("error[{code}]")),
            "{code}:\n{}",
            ran.stderr
        );
        // And `plan` and `run` refuse it as well.
        assert_ne!(run_in(&dir, &["plan", "p.upl"]).code, 0);
        assert_ne!(run_in(&dir, &["run", "p.upl", "-o", "out"]).code, 0);
        ran
    };
    // `isoform_coverage` cannot read a sliced binding region, an `rc` of a concatenation,
    // or an oligo that binds nothing.
    for oligo in [
        "label.tag + rc(site)[1 .. 20]",
        "label.tag + rc(site[1 .. 12] + site[13 .. 24])",
        "label.tag + site",
    ] {
        let ran = rejected(&ISOFORMS.replace("label.tag + rc(site)", oligo), "E0538");
        assert!(ran.stderr.contains("isoform_coverage()"), "{}", ran.stderr);
    }
    // The same oligo without the step is accepted and runs.
    let sliced = ISOFORMS
        .replace("label.tag + rc(site)", "label.tag + rc(site)[1 .. 20]")
        .replace("  isoform_coverage()\n", "");
    assert_eq!(check(&sliced).code, 0);
    assert_eq!(design(&dir, &sliced).code, 0);
    // For gene targets the 0.7.0 result is kept: a warning at `check`, `insufficient_data`
    // at run.
    let genes = ISOFORMS
        .replace("transcript ISO1_long = \"ISO1-201\" of ISO1", "gene ISO1")
        .replace("transcript ISO1_short = \"ISO1-202\" of ISO1", "gene ISO2")
        .replace("label.tag + rc(site)", "label.tag + rc(site)[1 .. 20]");
    let ran = check(&genes);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(ran.stderr.contains("warning[W0021]"), "{}", ran.stderr);
    let ran = design(&dir, &genes);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert_eq!(
        json(&dir.join("out/summary.json"))["optimizer"]["isoform_coverage"]["ISO1"]["status"],
        "insufficient_data"
    );

    // A choice of transcripts without a gene target; the default written out is accepted.
    rejected(
        &ISOFORMS.replace("mrna()", "mrna(transcripts: mane)"),
        "E0537",
    );
    rejected(
        &ISOFORMS.replace("mrna()", "mrna(transcripts: [\"ISO1-201\"])"),
        "E0537",
    );
    assert_eq!(
        check(&ISOFORMS.replace("mrna()", "mrna(transcripts: all)")).code,
        0
    );
    // The same transcript twice; a source that has no transcripts; `avoid_clusters`.
    rejected(&ISOFORMS.replace("\"ISO1-202\"", "\"ISO1-201\""), "E0115");
    rejected(&ISOFORMS.replace("mrna()", "genome()"), "E0500");
    rejected(&ISOFORMS.replace("mrna()", "literal()"), "E0500");
    let clusters = ISOFORMS
        .replace(
            "measure g = gc(site)",
            "measure g = gc(site)\nmeasure sites = mapped_sites(site)",
        )
        .replace(
            "  isoform_coverage()",
            "  avoid_clusters(sites, on_target: {ISO1_long: [\"chrA:38001-39300\"]})\n  isoform_coverage()",
        );
    rejected(&clusters, "E0508");
    // No reference declared.
    rejected(&ISOFORMS.replace("reference offt\n", ""), "E0517");
}

/// A transcript id written with a version is held to the version the annotation has
/// (`upl.md` 5.1, D93): another version is `E0609`, which names the one found; an id written
/// without version takes the transcript the annotation has, and the lock records its version.
#[test]
fn a_written_version_must_be_the_version_of_the_annotation() {
    let dir = scratch("version");
    let gtf = dir.join("ref/offt.gtf");
    let original = read(&gtf);
    // As Ensembl writes it: the version in an attribute of its own.
    let ensembl = original
        .replace(
            "transcript_id \"ISO1-201\";",
            "transcript_id \"ISO1-201\"; transcript_version \"4\";",
        )
        .replace(
            "transcript_id \"ISO1-202\";",
            "transcript_id \"ISO1-202\"; transcript_version \"2\";",
        );
    assert_ne!(ensembl, original);
    std::fs::write(&gtf, &ensembl).unwrap();
    let stopped = |protocol: &str, parts: &[&str]| {
        let ran = design(&dir, protocol);
        assert_eq!(ran.code, 1, "{}", ran.stderr);
        assert!(ran.stderr.contains("error[E0609]"), "{}", ran.stderr);
        for part in parts {
            assert!(ran.stderr.contains(part), "{part}:\n{}", ran.stderr);
        }
        let summary = json(&dir.join("out/summary.json"));
        assert_eq!(summary["status"], "error");
        assert_eq!(summary["stopped_at"], "validate_targets");
    };
    stopped(
        &ISOFORMS.replace("\"ISO1-201\"", "\"ISO1-201.3\""),
        &[
            "transcript `ISO1-201.3` (target `ISO1_long`) is written with version 3, which the \
             annotation does not have: it has `ISO1-201` in version 4 (`transcript_version`)",
            "write \"ISO1-201.4\"",
            "or \"ISO1-201\" to take the version the annotation has",
        ],
    );
    // The version it has, and no version: both run, and the lock holds the version.
    for written in ["ISO1-201.4", "ISO1-201"] {
        let ran = design(
            &dir,
            &ISOFORMS.replace("\"ISO1-201\"", &format!("\"{written}\"")),
        );
        assert_eq!(ran.code, 0, "{written}: {}", ran.stderr);
        let lock = json(&dir.join("out/iso.lock.json"));
        let entry = &lock["reference"]["transcripts"]["ISO1_long"];
        assert_eq!(entry["ids"], serde_json::json!(["ISO1-201"]), "{written}");
        assert_eq!(entry["version"], "4", "{written}");
        assert_eq!(
            lock["reference"]["transcripts"]["ISO1_short"]["version"],
            "2"
        );
    }
    // The lock holds a run to the version: the annotation moves on, the locked run stops.
    std::fs::write(
        &gtf,
        ensembl.replace("transcript_version \"4\"", "transcript_version \"5\""),
    )
    .unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(ran.stderr.contains("E0761"), "{}", ran.stderr);
    assert!(
        ran.stderr.contains("reference.transcripts"),
        "{}",
        ran.stderr
    );
    std::fs::write(&gtf, &ensembl).unwrap();
    // The same rule for `transcripts: [ids]` of a gene target and for a `transcript(...)`
    // subject.
    let listed = ISOFORMS
        .replace("transcript ISO1_long = \"ISO1-201\" of ISO1", "gene ISO1")
        .replace("transcript ISO1_short = \"ISO1-202\" of ISO1", "gene ISO2")
        .replace("  isoform_coverage()\n", "");
    stopped(
        &listed.replace(
            "mrna()",
            "mrna(transcripts: [\"ISO1-202.1\", \"ISO2-201\"])",
        ),
        &["transcript `ISO1-202.1` of `transcripts:` is written with version 1"],
    );
    let ran = design(
        &dir,
        &listed.replace(
            "mrna()",
            "mrna(transcripts: [\"ISO1-202.2\", \"ISO2-201\"])",
        ),
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let subject = ISOFORMS.replace(
        "measure g = gc(site)",
        "measure g = gc(site)\nmeasure d = junction_distance(site, absent_from: transcript(\"ISO1-202.9\", of: ISO1))",
    );
    let ran = design(&dir, &subject);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr.contains("error[E0609]")
            && ran
                .stderr
                .contains("transcript `ISO1-202.9` is written with version 9"),
        "{}",
        ran.stderr
    );

    // As GENCODE writes it: the version in the id. Another version is not taken for it.
    std::fs::write(&gtf, original.replace("ISO1-201", "ISO1x.4")).unwrap();
    let _ = std::fs::remove_dir_all(dir.join("idx"));
    stopped(
        &ISOFORMS.replace("\"ISO1-201\"", "\"ISO1x.3\""),
        &[
            "is written with version 3, which the annotation does not have: it has `ISO1x.4`",
            "write \"ISO1x.4\"",
        ],
    );
    for written in ["ISO1x.4", "ISO1x"] {
        let ran = design(
            &dir,
            &ISOFORMS.replace("\"ISO1-201\"", &format!("\"{written}\"")),
        );
        assert_eq!(ran.code, 0, "{written}: {}", ran.stderr);
        let lock = json(&dir.join("out/iso.lock.json"));
        let entry = &lock["reference"]["transcripts"]["ISO1_long"];
        assert_eq!(entry["ids"], serde_json::json!(["ISO1x.4"]), "{written}");
        // The id says it: no separate key.
        assert!(entry["version"].is_null(), "{entry}");
    }
    // An annotation that gives no version cannot confirm one.
    std::fs::write(&gtf, &original).unwrap();
    let _ = std::fs::remove_dir_all(dir.join("idx"));
    stopped(
        &ISOFORMS.replace("\"ISO1-201\"", "\"ISO1-201.3\""),
        &[
            "it has `ISO1-201` without a version",
            "write \"ISO1-201\" to take the transcript the annotation has",
        ],
    );
    // `--continue-invalid` skips such a target like any other the annotation does not
    // confirm.
    let ran = run_in(
        &dir,
        &[
            "run",
            "p.upl",
            "-o",
            "skip",
            "--build-missing",
            "--continue-invalid",
        ],
    );
    assert!(ran.stderr.contains("warning[W0601]"), "{}", ran.stderr);
    let rows = table(&dir.join("skip/iso_probes.tsv"));
    assert!(column(&rows, "target").iter().all(|t| t == "ISO1_short"));
}

/// The line `bound reference` counts what the off-target searches read: every gene id and
/// its transcripts, the genes without a name too (they are counted as off-targets).
#[test]
fn the_bound_reference_line_counts_the_genes_without_a_name() {
    let dir = scratch("unnamed");
    let gtf = dir.join("ref/offt.gtf");
    let original = read(&gtf);
    let line = |text: &str| {
        std::fs::write(&gtf, text).unwrap();
        let ran = design(&dir, ISOFORMS);
        assert_eq!(ran.code, 0, "{}", ran.stderr);
        let line = ran
            .stderr
            .lines()
            .find(|l| l.starts_with("bound reference `offt`: "))
            .unwrap_or_else(|| panic!("{}", ran.stderr))
            .to_string();
        let before = |word: &str| -> usize {
            let head = &line[..line.find(word).unwrap_or_else(|| panic!("{line}"))];
            let digits = head.rsplit(' ').next().unwrap();
            digits.parse().unwrap_or_else(|_| panic!("{line}"))
        };
        let (genes, transcripts) = (before(" gene(s)"), before(" transcript(s)"));
        (line, genes, transcripts)
    };
    let (before, genes, transcripts) = line(&original);
    assert!(!before.contains("without a name"), "{before}");
    // The numbers of the GTF itself.
    let distinct = |key: &str| {
        let mut ids: Vec<&str> = original
            .lines()
            .filter_map(|l| l.split_once(&format!("{key} \""))?.1.split('"').next())
            .collect();
        ids.sort_unstable();
        ids.dedup();
        ids.len()
    };
    assert_eq!(genes, distinct("gene_id"), "{before}");
    assert_eq!(transcripts, distinct("transcript_id"), "{before}");
    // Two genes without a name, three transcripts: in the transcriptome, so in the line.
    let unnamed = |gene: &str, transcript: &str, start: u32| {
        format!(
            "chrA\tsynthetic\texon\t{start}\t{}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \
             \"{transcript}\";\n",
            start + 99
        )
    };
    let more = format!(
        "{original}{}{}{}{}",
        unnamed("NONAME1", "NONAME1-201", 101),
        unnamed("NONAME1", "NONAME1-201", 301),
        unnamed("NONAME1", "NONAME1-202", 101),
        unnamed("NONAME2", "NONAME2-201", 501),
    );
    let _ = std::fs::remove_dir_all(dir.join("idx"));
    let (after, genes_after, transcripts_after) = line(&more);
    assert_eq!(genes_after, genes + 2, "{after}");
    assert_eq!(transcripts_after, transcripts + 3, "{after}");
    assert!(
        after.contains(&format!("{} gene(s) (2 without a name), ", genes + 2)),
        "{after}"
    );
}

/// `summary.json` names the program that answered a `mapped_genes` search (`summary.md`
/// 4b): the in-process index is `upl-index`, as in the lock file, not the `bowtie` that
/// `aligner` (the kind of search, as 0.7.0 names it) says.
#[test]
fn the_summary_names_the_program_that_answered_the_search() {
    let dir = scratch("program");
    std::fs::write(dir.join("p.upl"), ISOFORMS).unwrap();
    let ran = run_in(
        &dir,
        &[
            "run",
            "p.upl",
            "-o",
            "out",
            "--build-missing",
            "--backend",
            "native",
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let summary = json(&dir.join("out/summary.json"));
    let stats = &summary["off_targets"]["attributes"]["genes"];
    assert_eq!(stats["aligner"], "bowtie", "{stats}");
    assert_eq!(stats["program"], "upl-index", "{stats}");
    let lock = json(&dir.join("out/iso.lock.json"));
    let programs: Vec<&str> = lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|b| {
            b["measures"]
                .as_array()
                .is_some_and(|m| m.iter().any(|n| n == "genes"))
        })
        .filter_map(|b| b["program"].as_str())
        .collect();
    assert_eq!(programs, ["upl-index"], "{lock}");
}

/// `isoform_coverage` reads `rc(site.a + site.b)` in a protocol with a transcript target:
/// it binds what `rc(site.b) + rc(site.a)` binds, and the two protocols give one report.
#[test]
fn isoform_coverage_reads_rc_of_concatenated_parts() {
    let dir = scratch("rc-concat");
    let parts = ISOFORMS.replace(
        "length: 24 nt)",
        "length: 24 nt, parts: [a 12 nt, b 12 nt])",
    );
    assert_ne!(parts, ISOFORMS);
    let report = |oligo: &str| {
        let protocol = parts.replace("label.tag + rc(site)", oligo);
        assert_ne!(protocol, parts);
        std::fs::write(dir.join("p.upl"), &protocol).unwrap();
        let checked = run_in(&dir, &["check", "p.upl"]);
        assert_eq!(checked.code, 0, "{oligo}: {}", checked.stderr);
        assert!(checked.stderr.is_empty(), "{oligo}: {}", checked.stderr);
        let ran = design(&dir, &protocol);
        assert_eq!(ran.code, 0, "{oligo}: {}", ran.stderr);
        let summary = json(&dir.join("out/summary.json"));
        let coverage = summary["optimizer"]["isoform_coverage"].clone();
        for name in ["ISO1_long", "ISO1_short"] {
            assert_eq!(coverage[name]["status"], "ok", "{oligo}: {coverage}");
        }
        (coverage, read(&dir.join("out/iso_probes.tsv")))
    };
    let joined = report("label.tag + rc(site.a + site.b)");
    let separate = report("label.tag + rc(site.b) + rc(site.a)");
    assert_eq!(joined, separate);
    assert_eq!(joined.0["ISO1_long"]["isoform_probe_counts"]["ISO1-201"], 6);
}
