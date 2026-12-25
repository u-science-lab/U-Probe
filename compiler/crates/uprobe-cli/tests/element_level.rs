//! The element level, `cross_dg` and `distinct` on the command line (`compiler/spec/upl.md`
//! 21.9): the example checks, is canonical and runs; its two tables are locked and verified;
//! `explain` and `plan --json` show the new forms; and the plans of the protocols that were
//! there before are the plans they were.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn examples() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples")
}

fn scratch(test: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("uprobe-upl-element-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn json(p: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

#[test]
fn the_example_checks_is_canonical_and_runs() {
    let demo = path(&examples().join("stem_pairs.upl"));
    let out = run(&["check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(text(&out.stdout).contains("stem_pairs.upl: ok\n"));
    assert_eq!(text(&out.stderr), "");
    let out = run(&["fmt", "--check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));

    let dir = scratch("example");
    let out = run(&["run", &demo, "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(
        text(&out.stderr).contains("ok: 6 probes designed for all 2 target(s)."),
        "{}",
        text(&out.stderr)
    );
    // One row per stem of the table, with the instance its worst duplex is against.
    let table = std::fs::read_to_string(dir.join("stem_pairs_design_oligos.tsv")).unwrap();
    let lines: Vec<Vec<&str>> = table.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(
        lines[0],
        [
            "oligo",
            "level",
            "table",
            "row",
            "targets",
            "sequence",
            "length",
            "stem_cross",
            "stem_cross.partner",
            "stem_same",
            "stem_same.partner",
            "stem_self",
            "stem_alone"
        ]
    );
    assert_eq!(lines.len(), 13);
    let rows: Vec<&str> = lines[1..].iter().map(|l| l[3]).collect();
    assert_eq!(
        rows,
        ["R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "R9", "R10", "R11", "R12"]
    );
    for line in &lines[1..] {
        assert_eq!(line[..3], ["stem", "element", "stems"]);
        assert!(rows.contains(&line[8]) && line[8] != line[3], "{line:?}");
        assert!(line[7].parse::<f64>().unwrap() >= -4.0, "{line:?}");
    }
    // Six pairs, six stems, in the order of the table through both targets.
    let probes = std::fs::read_to_string(dir.join("stem_pairs_probes.tsv")).unwrap();
    let probe_lines: Vec<Vec<&str>> = probes.lines().map(|l| l.split('\t').collect()).collect();
    let at = probe_lines[0]
        .iter()
        .position(|h| *h == "pair_stem")
        .unwrap();
    let drawn: Vec<&str> = probe_lines[1..].iter().map(|l| l[at]).collect();
    let stems: Vec<&str> = lines[1..7].iter().map(|l| l[5]).collect();
    assert_eq!(drawn, stems);

    // Both tables are in the lock; a second run reproduces them.
    let locked = json(&dir.join("stem_pairs.lock.json"));
    assert_eq!(locked["design_oligos"]["rows"], 12);
    assert_eq!(locked["source"]["generated_tables"][0]["name"], "stems");
    // The generated table is written beside them, as that of `as readout` is.
    let generated = std::fs::read_to_string(dir.join("stems.tsv")).unwrap();
    assert_eq!(generated.lines().count(), 13);
    assert!(generated.contains(&format!("R1\t{}\n", stems[0])));
    let out = run(&["lock", "verify", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let out = run(&["run", &demo, "-o", &path(&dir), "--locked"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    // A stem changed in the second table is found.
    std::fs::write(
        dir.join("stem_pairs_design_oligos.tsv"),
        table.replacen(stems[0], "AAAAAAAAAA", 1),
    )
    .unwrap();
    let out = run(&["lock", "verify", &path(&dir)]);
    assert_eq!(out.status.code(), Some(1));
    assert!(
        text(&out.stderr).contains("design_oligos.sha256"),
        "{}",
        text(&out.stderr)
    );
}

#[test]
fn explain_and_plan_show_the_level_the_cross_measurement_and_distinct() {
    let demo = path(&examples().join("stem_pairs.upl"));
    let out = run(&["explain", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let explained = text(&out.stdout);
    assert!(
        explained.contains("design-level: built once per element of stems.seq"),
        "{explained}"
    );
    assert!(
        explained.contains("part pair_stem = distinct(stems.seq, index)"),
        "{explained}"
    );
    let out = run(&["plan", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan = text(&out.stdout);
    assert!(
        plan.contains("  per element of stems.seq (12 instance(s): R1, R2, R3"),
        "{plan}"
    );
    assert!(plan.contains("every instance against the others"), "{plan}");
    assert!(
        plan.contains("distinct(stems.seq, index of the design)"),
        "{plan}"
    );
    let out = run(&["plan", &demo, "--json"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan: Value = serde_json::from_str(&text(&out.stdout)).unwrap();
    let group = &plan["design"][0];
    assert_eq!(group["level"], "element");
    assert_eq!(group["table"], "stems");
    assert_eq!(group["column"], "seq");
    assert_eq!(group["instances"].as_array().unwrap().len(), 12);
    // With and without the optimiser the run writes the same two tables.
    let (a, b) = (scratch("opt"), scratch("no-opt"));
    assert!(run(&["run", &demo, "-o", &path(&a)]).status.success());
    assert!(run(&["run", &demo, "-o", &path(&b), "--no-opt"])
        .status
        .success());
    for file in ["stem_pairs_probes.tsv", "stem_pairs_design_oligos.tsv"] {
        assert_eq!(
            std::fs::read_to_string(a.join(file)).unwrap(),
            std::fs::read_to_string(b.join(file)).unwrap(),
            "{file}"
        );
    }
}

/// A stem that fails its design-level requirement stops the run before any probe is written.
#[test]
fn a_stricter_limit_stops_the_run_with_the_instance_named() {
    let dir = scratch("strict");
    let source = std::fs::read_to_string(examples().join("stem_pairs.upl"))
        .unwrap()
        .replace(
            "require stem_cross >= -4 kcal/mol",
            "require stem_cross >= -3 kcal/mol",
        );
    let file = dir.join("strict.upl");
    std::fs::write(&file, source).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir.join("out"))]);
    assert_eq!(out.status.code(), Some(1));
    let err = text(&out.stderr);
    assert!(err.contains("error[E0568]"), "{err}");
    assert!(
        err.contains("1 of 12 instance(s) built `per element of stems.seq` (R10: stem_cross = "),
        "{err}"
    );
    assert!(!dir.join("out/stem_pairs_probes.tsv").exists());
}

/// The plan hash (`plan --json`, `plan.sha256` of a lock) of protocols written before the
/// element level existed, as the compiler gave them before it: nothing of this feature is in
/// a plan that does not use it.
#[test]
fn the_plan_hashes_of_earlier_protocols_did_not_move() {
    for (file, sha256) in [
        (
            "design_oligos.upl",
            "a876aa8968f63cc25660aaed6640202b53ecab70d96c3a17a0f0a70d2d9b0884",
        ),
        (
            "template_demo.upl",
            "52b45d1a5f007b074ff1a4c5cc6cd2a2634f4fce3bf5d128e55de81235d5f092",
        ),
        (
            "soft_score.upl",
            "e2d15c6b90587f7546ab6aab43307f2f8fee7d593083707273da2b56ef6f247f",
        ),
        (
            "modified_probes.upl",
            "16549109ad6b0d01a51140fc5eb6f73c9a012ecdfa1a729e46c4a38aa7be66ca",
        ),
        (
            "import_demo.upl",
            "2174a25e351ab7a8fa434c3b848e2252de7863c5f39c8c98659f724747ecbcf2",
        ),
        (
            "accepted_hits.upl",
            "3888b5cd9d91a0e9e6d59283219a0a7f6e6a7a130d90e9279923622ebe4d5d57",
        ),
        (
            "encoding/orthogonal.upl",
            "29a95e932314217d79d286ab5500998feffe480c2f87b5df27670d76e91839ec",
        ),
        (
            "relax/relax_panel.upl",
            "794e2f91517fdc6dd32ee60d209742f3ce18fd99336be3a1a46f96cd53ae7bda",
        ),
        (
            "smfish_stellaris.upl",
            "1eae65f7a763decac839627dedb0cf59a4478a1582c5a01033b3af6903f0d195",
        ),
        (
            "merfish.upl",
            "e4b452ad532cae7e707de4f7327237782f0708aeed62cc78b910c1d70da9fcde",
        ),
        (
            "hcr_v3.upl",
            "a0143c0a99c2b50f05d2d8c0048e90c21b3a08dc720b5de4bd7d7c21dc01615d",
        ),
    ] {
        let out = run(&["plan", &path(&examples().join(file)), "--json"]);
        assert!(out.status.success(), "{file}: {}", text(&out.stderr));
        let plan: Value = serde_json::from_str(&text(&out.stdout)).unwrap();
        assert_eq!(plan["sha256"], sha256, "{file}");
    }
}
