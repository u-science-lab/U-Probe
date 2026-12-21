//! `lock diff` between runs with equivalent back ends (`compiler/spec/lock.md` 3,
//! `native-index.md`): a note (`W0762`) when the tables agree, an error when they do not;
//! `run --locked` refuses the change either way.

use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::process::Command;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn scratch(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("uprobe-upl-lockdiff-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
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

fn json_file(path: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn write_json(path: &Path, value: &Value) {
    std::fs::write(path, format!("{value:#}\n")).unwrap();
}

const LITERAL: &str = "protocol pinned
reference none
targets {
  sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGGTTCACGGATTCAGGCATCAAGCTT\"
}
site = windows(literal(), length: 30 nt)
oligo probe = rc(site)
measure g = gc(probe)
require g >= 0.4
emit probe
";

/// Two locks of the same run that differ in the back ends only: Bowtie 1 and Jellyfish on
/// one side, the in-process index and scan on the other.
fn external_and_native(dir: &Path) -> (Value, Value) {
    std::fs::write(dir.join("p.upl"), LITERAL).unwrap();
    let first = run_in(dir, &["run", "p.upl", "-o", "out"]);
    assert_eq!(first.code, 0, "{}", first.stderr);
    let lock = json_file(&dir.join("out/pinned.lock.json"));
    let built_from = json!({"fasta": {"size": 10, "sha256": "ab"}});
    let (mut external, mut native) = (lock.clone(), lock);
    external["backends"] = json!([
        {"backend": "transcriptome/end_to_end", "measures": ["off"], "program": "bowtie",
         "version": "1.3.1", "index_verified": true,
         "index": {"path": "idx/bowtie/t", "files": [{"name": "t.1.ebwt", "size": 4}],
                   "sha256": "11", "built_from": built_from}},
        {"backend": "kmer/15", "measures": ["k"], "program": "jellyfish",
         "version": "2.3.0", "index_verified": true,
         "index": {"path": "idx/jf/t.jf", "files": [{"name": "t.jf", "size": 9}],
                   "sha256": "22", "built_from": built_from}},
    ]);
    native["backends"] = json!([
        {"backend": "transcriptome/end_to_end", "measures": ["off"], "program": "upl-index",
         "version": "0.1.0 (index format 1)", "index_verified": true,
         "index": {"index": "native", "format_version": 1, "path": "idx/upl/t.uplfm",
                   "files": [{"name": "t.uplfm", "size": 7}], "sha256": "33",
                   "parameters": {"sa_rate": 8}, "source": {"size": 10, "sha256": "ab"},
                   "built_from": built_from}},
        {"backend": "kmer/15", "measures": ["k"], "program": "upl-index",
         "version": "0.1.0 (index format 1)", "index_verified": true,
         "index": {"index": "native-kmer:15", "scope": "genome", "command": "scan",
                   "path": null, "built_from": built_from}},
    ]);
    (external, native)
}

#[test]
fn an_equivalent_back_end_with_the_same_table_is_a_note_of_its_own_class() {
    let dir = scratch("same");
    let (external, native) = external_and_native(&dir);
    write_json(&dir.join("external.json"), &external);
    write_json(&dir.join("native.json"), &native);

    let ran = run_in(&dir, &["lock", "diff", "external.json", "native.json"]);
    assert_eq!(ran.code, 0, "{}", ran.stdout);
    assert!(
        ran.stdout.contains(
            "note[W0762]: lock: backends[transcriptome/end_to_end: off].program: \
             locked \"bowtie\", current \"upl-index\" (equivalent back end, equal output \
             checksums: same result expected)"
        ),
        "{}",
        ran.stdout
    );
    assert!(
        ran.stdout
            .contains("note[W0762]: lock: backends[kmer/15: k].program: locked \"jellyfish\""),
        "{}",
        ran.stdout
    );
    assert!(!ran.stdout.contains("error["), "{}", ran.stdout);
    let last = ran.stdout.lines().last().unwrap();
    assert!(
        last.starts_with("equivalent: 0 error-class difference(s), ")
            && last.ends_with("same result expected)"),
        "{last}"
    );

    let out = run_in(
        &dir,
        &["lock", "diff", "external.json", "native.json", "--json"],
    );
    assert_eq!(out.code, 0);
    let report: Value = serde_json::from_str(&out.stdout).unwrap();
    assert_eq!(report["verified"], true);
    assert_eq!(report["errors"], 0);
    let differences = report["differences"].as_array().unwrap();
    assert!(!differences.is_empty());
    // Where the index lies is the note it always was (`W0760`); the rest is `W0762`.
    let mut expected = 0;
    for d in differences {
        assert_eq!(d["class"], "note", "{d}");
        if d["what"].as_str().unwrap().ends_with(".path") {
            assert_eq!(d["code"], "W0760", "{d}");
            assert_eq!(d["same_result_expected"], false, "{d}");
        } else {
            assert_eq!(d["code"], "W0762", "{d}");
            assert_eq!(d["same_result_expected"], true, "{d}");
            expected += 1;
        }
    }
    assert!(expected > 0);
    assert_eq!(report["same_result_expected"], expected);

    // The other direction is the same.
    let back = run_in(&dir, &["lock", "diff", "native.json", "external.json"]);
    assert_eq!(back.code, 0, "{}", back.stdout);
}

#[test]
fn a_back_end_change_with_another_table_or_another_program_is_a_real_difference() {
    let dir = scratch("real");
    let (external, native) = external_and_native(&dir);
    write_json(&dir.join("external.json"), &external);

    // The tables differ: the back ends did not give the same result.
    let mut other = native.clone();
    other["output"]["sha256"] = "ff".into();
    write_json(&dir.join("other.json"), &other);
    let ran = run_in(&dir, &["lock", "diff", "external.json", "other.json"]);
    assert_eq!(ran.code, 1, "{}", ran.stdout);
    assert!(
        ran.stdout
            .contains("error[E0761]: lock: backends[transcriptome/end_to_end: off].program")
            && ran.stdout.contains("error[E0762]: lock: output.sha256")
            && !ran.stdout.contains("W0762"),
        "{}",
        ran.stdout
    );
    let out = run_in(
        &dir,
        &["lock", "diff", "external.json", "other.json", "--json"],
    );
    let report: Value = serde_json::from_str(&out.stdout).unwrap();
    assert_eq!(report["verified"], false);
    assert_eq!(report["same_result_expected"], 0);
    assert!(report["differences"]
        .as_array()
        .unwrap()
        .iter()
        .all(|d| d["same_result_expected"] == false));

    // Same table, but not a pair of equivalent implementations, or another index of the
    // same program, or other search parameters: errors as before.
    let mut blast = native.clone();
    blast["backends"][0]["program"] = "blastn".into();
    write_json(&dir.join("blast.json"), &blast);
    let ran = run_in(&dir, &["lock", "diff", "external.json", "blast.json"]);
    assert_eq!(ran.code, 1, "{}", ran.stdout);
    assert!(
        ran.stdout
            .contains("error[E0761]: lock: backends[transcriptome/end_to_end: off].program")
            && ran
                .stdout
                .contains("note[W0762]: lock: backends[kmer/15: k].program"),
        "{}",
        ran.stdout
    );
    let mut index = external.clone();
    index["backends"][0]["index"]["sha256"] = "99".into();
    write_json(&dir.join("index.json"), &index);
    let ran = run_in(&dir, &["lock", "diff", "external.json", "index.json"]);
    assert_eq!(ran.code, 1, "{}", ran.stdout);
    assert!(ran.stdout.contains("error[E0761]"), "{}", ran.stdout);
    let mut unverified = native.clone();
    unverified["backends"][0]["index_verified"] = false.into();
    write_json(&dir.join("unverified.json"), &unverified);
    let ran = run_in(&dir, &["lock", "diff", "external.json", "unverified.json"]);
    assert_eq!(ran.code, 1, "{}", ran.stdout);
    assert!(
        ran.stdout
            .contains("error[E0761]: lock: backends[transcriptome/end_to_end: off].index_verified"),
        "{}",
        ran.stdout
    );

    // Without an `output` record on one side nothing says the tables agree.
    let mut v1 = native;
    v1["lock_version"] = 1.into();
    v1.as_object_mut().unwrap().remove("output");
    write_json(&dir.join("v1.json"), &v1);
    let ran = run_in(&dir, &["lock", "diff", "external.json", "v1.json"]);
    assert_eq!(ran.code, 1, "{}", ran.stdout);
    assert!(!ran.stdout.contains("W0762"), "{}", ran.stdout);
}

fn has_program(name: &str) -> bool {
    let dirs = std::env::var_os("UPL_TOOLS_DIR")
        .into_iter()
        .chain(std::env::var_os("PATH"));
    dirs.flat_map(|d| std::env::split_paths(&d).collect::<Vec<_>>())
        .any(|d| d.join(name).is_file())
}

/// Bowtie 1 against the in-process index on a real run: `lock diff` passes with notes,
/// `run --locked` still refuses the other back end.
#[test]
fn a_bowtie_run_and_a_native_run_are_equivalent_for_lock_diff_and_not_for_locked() {
    if !["bowtie", "bowtie-build"].iter().all(|p| has_program(p)) {
        eprintln!("SKIPPED: lock diff of a bowtie and a native run: bowtie not found");
        return;
    }
    let dir = scratch("real-run");
    let refs = here().join("../upl-exec/tests/refs/offt");
    for file in ["offt.fa", "offt.gtf"] {
        std::fs::copy(refs.join(file), dir.join(file)).unwrap();
    }
    std::fs::write(
        dir.join("genomes.yaml"),
        "offt:\n  fasta: offt.fa\n  gtf: offt.gtf\n  index_dir: idx\n  align_index: [bowtie]\n",
    )
    .unwrap();
    std::fs::copy(
        here().join("../upl-exec/tests/align_corpus/bt1_v2_both.yaml"),
        dir.join("p.yaml"),
    )
    .unwrap();
    let run = |out: &str, more: &[&str]| {
        let mut args = vec!["run", "-p", "p.yaml", "-g", "genomes.yaml", "-o", out];
        if !more.contains(&"--backend") {
            args.extend(["--backend", "external"]);
        }
        args.extend(more);
        run_in(&dir, &args)
    };
    let external = run("external", &[]);
    assert_eq!(external.code, 0, "{}", external.stderr);
    let native = run("native", &["--backend", "native"]);
    assert_eq!(native.code, 0, "{}", native.stderr);
    // `summary.json` names the program that answered, as the lock does; `aligner` is the
    // kind of search as 0.7.0 names it and does not depend on the back end.
    for (out, program) in [("external", "bowtie"), ("native", "upl-index")] {
        let summary: Value = serde_json::from_str(
            &std::fs::read_to_string(dir.join(out).join("summary.json")).unwrap(),
        )
        .unwrap();
        let attributes = summary["off_targets"]["attributes"].as_object().unwrap();
        assert!(!attributes.is_empty(), "{summary}");
        for (name, stats) in attributes {
            assert_eq!(stats["aligner"], "bowtie", "{out} {name}");
            assert_eq!(stats["program"], program, "{out} {name}");
        }
    }
    let diff = run_in(
        &dir,
        &[
            "lock",
            "diff",
            "external/bt1_v2_both.lock.json",
            "native/bt1_v2_both.lock.json",
        ],
    );
    assert_eq!(diff.code, 0, "{}", diff.stdout);
    assert!(
        diff.stdout.contains("note[W0762]: lock: backends[")
            && diff
                .stdout
                .contains(".program: locked \"bowtie\", current \"upl-index\"")
            && !diff.stdout.contains("error["),
        "{}",
        diff.stdout
    );
    // The lock holds a run to the back end recorded.
    let locked = run("external", &["--locked", "--backend", "native"]);
    assert_eq!(locked.code, 1, "{}", locked.stderr);
    assert!(
        locked.stderr.contains("error[E0761]: lock: backends[")
            && locked.stderr.contains("nothing was run")
            && !locked.stderr.contains("W0762"),
        "{}",
        locked.stderr
    );
}
