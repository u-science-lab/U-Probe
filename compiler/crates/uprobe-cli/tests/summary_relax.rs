//! Where run-time diagnostics point (`compiler/spec/diagnostics.md`: "Execution", "Binding
//! to a reference", "Diagnostics on a YAML protocol"), and the `relax` fields of
//! `summary.json` (`compiler/spec/summary.md`), through the command line.

use std::path::{Path, PathBuf};
use std::process::Command;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-spans-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

struct Ran {
    code: i32,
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
        stderr: String::from_utf8_lossy(&out.stderr).into_owned(),
    }
}

/// The diagnostic with `code`: its lines up to the empty line that ends it.
fn block<'a>(stderr: &'a str, code: &str) -> &'a str {
    let start = stderr
        .find(&format!("[{code}]"))
        .unwrap_or_else(|| panic!("no {code} in:\n{stderr}"));
    let start = stderr[..start].rfind('\n').map_or(0, |i| i + 1);
    let end = stderr[start..]
        .find("\n\n")
        .map_or(stderr.len(), |i| start + i);
    &stderr[start..end]
}

/// The 1-based line of the first line of `text` that starts with `prefix`.
fn line_of(text: &str, prefix: &str) -> usize {
    text.lines()
        .position(|l| l.starts_with(prefix))
        .unwrap_or_else(|| panic!("no line `{prefix}` in:\n{text}"))
        + 1
}

/// A registry of the test reference `offt` whose indexes would be in `index_dir`.
fn registry(dir: &Path, index_dir: &str, extra: &str) -> String {
    let offt = here().join("../upl-exec/tests/refs/offt");
    format!(
        "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n  jellyfish: true\n{extra}",
        offt.join("offt.fa").display(),
        offt.join("offt.gtf").display(),
        dir.join(index_dir).display()
    )
}

fn kmer_yaml() -> PathBuf {
    here().join("../upl-exec/tests/align_corpus/kmer_k18.yaml")
}

/// `E0751` is at the measurement that needs the index (UPL) and at the key of the attribute
/// (YAML), not at line 1.
#[test]
fn a_missing_index_points_at_the_measurement_or_the_attribute() {
    let dir = scratch("e0751");
    std::fs::write(dir.join("genomes.yaml"), registry(&dir, "idx", "")).unwrap();
    let yaml = std::fs::read_to_string(kmer_yaml()).unwrap();
    std::fs::write(dir.join("protocol.yaml"), &yaml).unwrap();
    let migrated = run_in(&dir, &["migrate", "protocol.yaml", "-o", "protocol.upl"]);
    assert_eq!(migrated.code, 0, "{}", migrated.stderr);
    let upl = std::fs::read_to_string(dir.join("protocol.upl")).unwrap();

    let ran = run_in(
        &dir,
        &[
            "run",
            "protocol.upl",
            "-g",
            "genomes.yaml",
            "-o",
            "out",
            "--backend",
            "external",
        ],
    );
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    let error = block(&ran.stderr, "E0751");
    let line = line_of(&upl, "measure kmers");
    assert!(
        error.contains(&format!("--> protocol.upl:{line}:1\n")),
        "{error}"
    );
    assert!(error.contains("| measure kmers = kmer_count("), "{error}");

    // YAML, with the profile that does not build indexes during a run.
    let ran = run_in(
        &dir,
        &[
            "run",
            "-p",
            "protocol.yaml",
            "--profile",
            "upl",
            "-g",
            "genomes.yaml",
            "-o",
            "out-yaml",
            "--backend",
            "external",
        ],
    );
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    let error = block(&ran.stderr, "E0751");
    let line = line_of(&yaml, "  kmers:");
    assert!(error.contains("attributes.kmers: "), "{error}");
    assert!(
        error.contains(&format!("--> protocol.yaml:{line}:3\n")),
        "{error}"
    );
}

/// Diagnostics of binding the reference are at the `reference` declaration (`W0600`: a
/// registry key that is not read; `E0601`: a name the registry does not have).
#[test]
fn reference_diagnostics_point_at_the_reference_declaration() {
    let dir = scratch("reference");
    std::fs::write(
        dir.join("genomes.yaml"),
        registry(&dir, "idx", "  colour: blue\n"),
    )
    .unwrap();
    std::fs::write(
        dir.join("other.yaml"),
        "elsewhere:\n  fasta: x.fa\n  gtf: x.gtf\n",
    )
    .unwrap();
    std::fs::copy(kmer_yaml(), dir.join("protocol.yaml")).unwrap();
    let migrated = run_in(&dir, &["migrate", "protocol.yaml", "-o", "protocol.upl"]);
    assert_eq!(migrated.code, 0, "{}", migrated.stderr);
    // Without the alignment measurement: the run needs no index.
    let upl: String = std::fs::read_to_string(dir.join("protocol.upl"))
        .unwrap()
        .lines()
        .filter(|l| !l.contains("kmers"))
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(dir.join("protocol.upl"), &upl).unwrap();
    let line = line_of(&upl, "reference offt");
    let at = format!("--> protocol.upl:{line}:1\n");

    let ran = run_in(
        &dir,
        &["run", "protocol.upl", "-g", "genomes.yaml", "-o", "out"],
    );
    let note = block(&ran.stderr, "W0600");
    assert!(note.contains(&at), "{note}");
    assert!(note.contains("| reference offt"), "{note}");

    let ran = run_in(
        &dir,
        &["run", "protocol.upl", "-g", "other.yaml", "-o", "out"],
    );
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    let error = block(&ran.stderr, "E0601");
    assert!(error.contains(&at), "{error}");

    // YAML: the `genome` key, as before.
    let ran = run_in(
        &dir,
        &[
            "run",
            "-p",
            "protocol.yaml",
            "-g",
            "other.yaml",
            "-o",
            "out",
        ],
    );
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    let error = block(&ran.stderr, "E0601");
    assert!(error.contains("genome: "), "{error}");
    assert!(error.contains("| genome:"), "{error}");
}

const RELAX: &str = "protocol relax_cli
targets {
  sequence easy = \"ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCAT\"
  sequence hard = \"ATATATTTAAATATTTATAAGCGCATTATATAAATTTATATATAAATTAGCGCTTATATAAATTATTTAAATATATTTAAAGGCCTTTAAATATATATAT\"
}
site = windows(literal(), length: 20 nt)
oligo probe = rc(site)
measure gc = gc(site)
require gc in 0.4 .. 0.6
select {
  spacing(2 nt)
  take_evenly(4)
}
relax when count < 4 {
  level {
    require gc in 0.39 .. 0.6
  }
  level {
    require gc in 0.39 .. 0.61
  }
}
emit probe
";

/// A failure that belongs to no declaration (the table cannot be written) is shown without
/// a line: the file only.
#[test]
fn a_failure_without_a_declaration_has_no_line() {
    let dir = scratch("no-location");
    std::fs::write(dir.join("protocol.upl"), RELAX).unwrap();
    std::fs::write(dir.join("taken"), "a file, not a directory\n").unwrap();
    let ran = run_in(&dir, &["run", "protocol.upl", "-o", "taken/out"]);
    assert_ne!(ran.code, 0, "{}", ran.stderr);
    assert!(ran.stderr.contains("[E0747]"), "{}", ran.stderr);
    assert!(!ran.stderr.contains("protocol.upl:1:1"), "{}", ran.stderr);
}

/// `summary.json` of a target whose levels were evaluated and admitted nothing: reached 2,
/// used 0, and every row of the table has `relaxed` 0.
#[test]
fn the_summary_tells_the_level_reached_from_the_level_used() {
    let dir = scratch("relax");
    std::fs::write(dir.join("protocol.upl"), RELAX).unwrap();
    let ran = run_in(&dir, &["run", "protocol.upl", "-o", "out"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let summary: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("out/summary.json")).unwrap())
            .unwrap();
    let hard = &summary["targets"]["hard"];
    assert_eq!(hard["relax_level_reached"], 2, "{hard}");
    assert_eq!(hard["relax_level_used"], 0, "{hard}");
    assert!(hard.get("relaxed").is_none(), "{hard}");
    let easy = &summary["targets"]["easy"];
    assert_eq!(easy["relax_level_reached"], 0, "{easy}");
    assert_eq!(easy["relax_level_used"], 0, "{easy}");
    let entry = &summary["relax"]["targets"]["hard"];
    assert_eq!(entry["level_reached"], 2, "{entry}");
    assert_eq!(entry["level_used"], 0, "{entry}");
    assert_eq!(summary["upl_summary_version"], 3);
    let table = std::fs::read_to_string(dir.join("out/relax_cli_probes.tsv")).unwrap();
    let mut lines = table.lines();
    let column = lines
        .next()
        .unwrap()
        .split('\t')
        .position(|h| h == "relaxed")
        .expect("the column `relaxed`");
    for line in lines {
        assert_eq!(line.split('\t').nth(column), Some("0"), "{line}");
    }
}
