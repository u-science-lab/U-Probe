//! Lock verification (`compiler/spec/lock.md`): `run --locked`, `lock diff`, `lock verify`.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::Command;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-lock-{}-{name}", std::process::id()));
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

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn json(path: &Path) -> Value {
    serde_json::from_str(&read(path)).unwrap()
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

/// A first run of the literal protocol in a directory of its own: `p.upl`, outputs in `out/`.
fn literal_run(name: &str) -> PathBuf {
    let dir = scratch(name);
    std::fs::write(dir.join("p.upl"), LITERAL).unwrap();
    let first = run_in(&dir, &["run", "p.upl", "-o", "out"]);
    assert_eq!(first.code, 0, "{}", first.stderr);
    dir
}

#[test]
fn the_lock_records_the_source_the_table_and_the_platform() {
    let dir = literal_run("record");
    let lock = json(&dir.join("out/pinned.lock.json"));
    assert_eq!(lock["lock_version"], 2);
    assert_eq!(lock["source"]["file"], "p.upl");
    assert_eq!(lock["source"]["sha256"].as_str().unwrap().len(), 64);
    assert_eq!(lock["source"]["imports"], Value::Array(Vec::new()));
    assert_eq!(lock["output"]["table"], "pinned_probes.tsv");
    assert_eq!(lock["output"]["profile"], "upl");
    let table = read(&dir.join("out/pinned_probes.tsv"));
    assert_eq!(
        lock["output"]["rows"].as_u64().unwrap() as usize,
        table.lines().count() - 1
    );
    assert_eq!(lock["platform"]["os"], std::env::consts::OS);
    assert_eq!(lock["platform"]["arch"], std::env::consts::ARCH);
    // Nothing of the machine or the moment: a second run writes the same bytes.
    let text = read(&dir.join("out/pinned.lock.json"));
    assert!(!text.contains(dir.to_str().unwrap()), "{text}");
    assert_eq!(run_in(&dir, &["run", "p.upl", "-o", "out"]).code, 0);
    assert_eq!(read(&dir.join("out/pinned.lock.json")), text);
}

/// `plan --json` gives the hash a run records (`lock.md` 2, `plan.md` 7): `sha256` equals
/// `plan.sha256` of the lock for the same protocol and passes, with and without `--no-opt`,
/// and for a protocol with `relax`, whose levels are hashed too.
#[test]
fn plan_json_gives_the_plan_hash_of_the_lock() {
    let relaxed = LITERAL.replace("emit probe", "select {\n  take_evenly(3)\n}\nemit probe")
        + "relax when count < 3 {\n  level { require g >= 0.2 }\n}\n";
    for (name, source) in [("hash", LITERAL.to_string()), ("hash-relax", relaxed)] {
        let dir = scratch(name);
        std::fs::write(dir.join("p.upl"), &source).unwrap();
        let mut seen = Vec::new();
        for extra in [&[][..], &["--no-opt"][..]] {
            let mut run_args = vec!["run", "p.upl", "-o", "out"];
            run_args.extend(extra);
            let ran = run_in(&dir, &run_args);
            assert_eq!(ran.code, 0, "{name}: {}", ran.stderr);
            let lock = json(&dir.join("out/pinned.lock.json"));
            let mut plan_args = vec!["plan", "p.upl", "--json"];
            plan_args.extend(extra);
            let planned = run_in(&dir, &plan_args);
            assert_eq!(planned.code, 0, "{name}: {}", planned.stderr);
            let plan: Value = serde_json::from_str(&planned.stdout).unwrap();
            let hash = plan["sha256"].as_str().unwrap();
            assert_eq!(hash.len(), 64);
            assert_eq!(plan["sha256"], lock["plan"]["sha256"], "{name} {extra:?}");
            assert_eq!(plan["passes"], lock["plan"]["passes"], "{name} {extra:?}");
            seen.push(hash.to_string());
        }
        // Another plan, another hash.
        assert_ne!(seen[0], seen[1], "{name}");
    }
}

#[test]
fn a_locked_rerun_of_an_unchanged_protocol_passes_with_identical_output() {
    let dir = literal_run("unchanged");
    let files = ["pinned_probes.tsv", "summary.json", "pinned.lock.json"];
    let before: Vec<String> = files
        .iter()
        .map(|f| read(&dir.join("out").join(f)))
        .collect();
    let again = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(again.code, 0, "{}", again.stderr);
    assert!(again
        .stderr
        .contains("locked: inputs and probe table match"));
    let after: Vec<String> = files
        .iter()
        .map(|f| read(&dir.join("out").join(f)))
        .collect();
    assert_eq!(before, after);

    // `--lock FILE` names the lock; the outputs may then go elsewhere.
    let elsewhere = run_in(
        &dir,
        &[
            "run",
            "p.upl",
            "-o",
            "out2",
            "--locked",
            "--lock",
            "out/pinned.lock.json",
        ],
    );
    assert_eq!(elsewhere.code, 0, "{}", elsewhere.stderr);
    assert_eq!(read(&dir.join("out2/pinned_probes.tsv")), before[0]);
    assert_eq!(read(&dir.join("out2/pinned.lock.json")), before[2]);

    // `--json`: standard output is summary.json, as without --locked.
    let quiet = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked", "--json"]);
    assert_eq!(quiet.code, 0);
    assert_eq!(quiet.stdout, before[1]);
}

#[test]
fn a_missing_lock_file_is_an_error_and_lock_needs_locked() {
    let dir = scratch("missing");
    std::fs::write(dir.join("p.upl"), LITERAL).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(ran.code, 1);
    assert!(ran.stderr.contains("error[E0760]"), "{}", ran.stderr);
    assert!(ran.stderr.contains("pinned.lock.json"), "{}", ran.stderr);
    assert!(!dir.join("out").exists(), "nothing is written");

    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked", "--json"]);
    assert_eq!(ran.code, 1);
    let report: Value = serde_json::from_str(&ran.stdout).unwrap();
    assert_eq!(report["verified"], false);
    assert_eq!(report["error"]["code"], "E0760");

    std::fs::write(dir.join("not.json"), "protocol?").unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "--locked", "--lock", "not.json"]);
    assert_eq!(ran.code, 1);
    assert!(ran.stderr.contains("error[E0760]"), "{}", ran.stderr);

    // A usage error stays 2.
    let ran = run_in(&dir, &["run", "p.upl", "--lock", "not.json"]);
    assert_eq!(ran.code, 2);
}

#[test]
fn an_edited_protocol_is_refused_before_anything_runs() {
    let dir = literal_run("edited");
    let table = read(&dir.join("out/pinned_probes.tsv"));
    let lock = read(&dir.join("out/pinned.lock.json"));

    // A comment: the plan is the same, the file is not.
    std::fs::write(dir.join("p.upl"), format!("{LITERAL}// a remark\n")).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("error[E0761]: lock: source.sha256: locked \""),
        "{}",
        ran.stderr
    );
    assert!(!ran.stderr.contains("plan.sha256"), "{}", ran.stderr);
    assert!(ran.stderr.contains("nothing was run"), "{}", ran.stderr);
    assert!(
        !ran.stderr.contains("extract"),
        "no schedule step ran: {}",
        ran.stderr
    );

    // Another window length: the plan differs as well; one line per difference.
    std::fs::write(dir.join("p.upl"), LITERAL.replace("30 nt", "28 nt")).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked", "--json"]);
    assert_eq!(ran.code, 1);
    assert!(ran.stderr.contains("lock: source.sha256"), "{}", ran.stderr);
    assert!(ran.stderr.contains("lock: plan.sha256"), "{}", ran.stderr);
    let report: Value = serde_json::from_str(&ran.stdout).unwrap();
    assert_eq!(report["verified"], false);
    assert_eq!(report["stage"], "inputs");
    assert_eq!(report["errors"], 2);
    let what: Vec<&str> = report["differences"]
        .as_array()
        .unwrap()
        .iter()
        .map(|d| d["what"].as_str().unwrap())
        .collect();
    assert_eq!(what, ["plan.sha256", "source.sha256"]);
    assert_eq!(report["differences"][0]["class"], "error");
    assert_eq!(
        report["differences"][1]["locked"],
        json(&dir.join("out/pinned.lock.json"))["source"]["sha256"]
    );

    // The outputs of the locked run are as they were.
    assert_eq!(read(&dir.join("out/pinned_probes.tsv")), table);
    assert_eq!(read(&dir.join("out/pinned.lock.json")), lock);

    // Other passes are another plan.
    std::fs::write(dir.join("p.upl"), LITERAL).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked", "--no-opt"]);
    assert_eq!(ran.code, 1);
    assert!(ran.stderr.contains("lock: plan.passes"), "{}", ran.stderr);
}

#[test]
fn tampered_values_are_named_and_notes_do_not_stop() {
    let dir = literal_run("tampered");
    let path = dir.join("out/pinned.lock.json");
    let original = json(&path);
    let table = read(&dir.join("out/pinned_probes.tsv"));
    let locked = ["run", "p.upl", "-o", "out", "--locked"];

    let mut lock = original.clone();
    lock["compiler"] = "uprobe-upl 0.0.1".into();
    write_json(&path, &lock);
    let ran = run_in(&dir, &locked);
    assert_eq!(ran.code, 1);
    assert!(
        ran.stderr.contains(
            "error[E0761]: lock: compiler: locked \"uprobe-upl 0.0.1\", current \"uprobe-upl "
        ),
        "{}",
        ran.stderr
    );

    // A plugin the protocol does not bind.
    let mut lock = original.clone();
    lock["plugins"] = serde_json::json!([{"name": "demo", "version": "1", "sha256": "00"}]);
    write_json(&path, &lock);
    let ran = run_in(&dir, &locked);
    assert_eq!(ran.code, 1);
    assert!(
        ran.stderr.contains("lock: plugins[demo]: locked {")
            && ran.stderr.contains("current not recorded"),
        "{}",
        ran.stderr
    );

    // The recorded table hash: found after the run; no file is written.
    let mut lock = original.clone();
    lock["output"]["sha256"] = "0".repeat(64).into();
    write_json(&path, &lock);
    let tampered = read(&path);
    std::fs::write(dir.join("out/pinned_probes.tsv"), "kept\n").unwrap();
    let ran = run_in(&dir, &locked);
    assert_eq!(ran.code, 1);
    assert!(
        ran.stderr
            .contains("error[E0762]: lock: output.sha256: locked \"0000"),
        "{}",
        ran.stderr
    );
    assert!(ran.stderr.contains("no file was written"), "{}", ran.stderr);
    assert_eq!(read(&dir.join("out/pinned_probes.tsv")), "kept\n");
    assert_eq!(read(&path), tampered);

    // Another platform and a renamed protocol file are notes.
    let mut lock = original.clone();
    lock["platform"]["arch"] = "pdp11".into();
    lock["source"]["file"] = "old-name.upl".into();
    write_json(&path, &lock);
    let ran = run_in(&dir, &locked);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("note[W0760]: lock: platform.arch: locked \"pdp11\""),
        "{}",
        ran.stderr
    );
    assert!(
        ran.stderr.contains("note[W0760]: lock: source.file"),
        "{}",
        ran.stderr
    );
    // The run wrote the lock of this machine again.
    assert_eq!(json(&path), original);
    assert_eq!(read(&dir.join("out/pinned_probes.tsv")), table);

    // A lock of version 1 has no source, output or platform: notes.
    let mut lock = original.clone();
    lock["lock_version"] = 1.into();
    for key in ["source", "output", "platform"] {
        lock.as_object_mut().unwrap().remove(key);
    }
    write_json(&dir.join("v1.lock.json"), &lock);
    let ran = run_in(
        &dir,
        &[
            "run",
            "p.upl",
            "-o",
            "out",
            "--locked",
            "--lock",
            "v1.lock.json",
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(ran
        .stderr
        .contains("note[W0760]: lock: lock_version: locked 1, current 2"));
    assert!(
        ran.stderr
            .contains("note[W0761]: lock: source: locked not recorded"),
        "{}",
        ran.stderr
    );
    assert!(ran
        .stderr
        .contains("note[W0761]: lock: output: locked not recorded"));
    // ... and the plan of a version 1 lock is still compared.
    std::fs::write(dir.join("p.upl"), LITERAL.replace("30 nt", "28 nt")).unwrap();
    let ran = run_in(
        &dir,
        &[
            "run",
            "p.upl",
            "-o",
            "out",
            "--locked",
            "--lock",
            "v1.lock.json",
        ],
    );
    assert_eq!(ran.code, 1);
    assert!(ran.stderr.contains("lock: plan.sha256"), "{}", ran.stderr);
}

/// A YAML protocol on a copy of the tiny reference `synth` of the differential tests.
#[test]
fn a_changed_reference_fasta_is_refused() {
    let dir = scratch("reference");
    let refs = here().join("../upl-exec/tests/refs/synth");
    for file in ["synth.fa", "synth.gtf"] {
        std::fs::copy(refs.join(file), dir.join(file)).unwrap();
    }
    std::fs::write(
        dir.join("genomes.yaml"),
        "synth:\n  fasta: synth.fa\n  gtf: synth.gtf\n  align_index: []\n",
    )
    .unwrap();
    std::fs::copy(
        here().join("../upl-exec/tests/ref_corpus/cds_all.yaml"),
        dir.join("cds_all.yaml"),
    )
    .unwrap();
    let args = [
        "run",
        "-p",
        "cds_all.yaml",
        "-g",
        "genomes.yaml",
        "-o",
        "out",
    ];
    let first = run_in(&dir, &args);
    assert_eq!(first.code, 0, "{}", first.stderr);
    let lock_path = dir.join("out/cds_all.lock.json");
    let lock = json(&lock_path);
    assert_eq!(lock["source"]["file"], "cds_all.yaml");
    assert_eq!(lock["output"]["profile"], "uprobe");
    let table = read(&dir.join("out/cds_all_probes.tsv"));
    let summary = read(&dir.join("out/summary.json"));

    let mut locked = args.to_vec();
    locked.push("--locked");
    let again = run_in(&dir, &locked);
    assert_eq!(again.code, 0, "{}", again.stderr);
    assert_eq!(read(&dir.join("out/cds_all_probes.tsv")), table);
    assert_eq!(read(&dir.join("out/summary.json")), summary);
    assert_eq!(json(&lock_path), lock);

    // The same registry under another name: where the files lie is a note.
    std::fs::copy(dir.join("genomes.yaml"), dir.join("other.yaml")).unwrap();
    let moved = run_in(
        &dir,
        &[
            "run",
            "-p",
            "cds_all.yaml",
            "-g",
            "other.yaml",
            "-o",
            "out",
            "--locked",
        ],
    );
    assert_eq!(moved.code, 0, "{}", moved.stderr);
    assert!(
        moved
            .stderr
            .contains("note[W0760]: lock: reference.registry"),
        "{}",
        moved.stderr
    );
    write_json(&lock_path, &lock);

    // One more sequence in the FASTA: another size and checksum.
    let mut fasta = read(&dir.join("synth.fa"));
    fasta.push_str(">extra\nACGTACGTACGTACGTACGT\n");
    std::fs::write(dir.join("synth.fa"), fasta).unwrap();
    let ran = run_in(&dir, &locked);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("error[E0761]: lock: reference.fasta.sha256"),
        "{}",
        ran.stderr
    );
    assert!(
        ran.stderr
            .contains("error[E0761]: lock: reference.fasta.size"),
        "{}",
        ran.stderr
    );
    assert!(!ran.stderr.contains("reference.gtf"), "{}", ran.stderr);
    assert!(ran.stderr.contains("nothing was run"), "{}", ran.stderr);
    assert_eq!(read(&dir.join("out/cds_all_probes.tsv")), table);

    // The profile decides the table: known before the run.
    let ran = run_in(
        &dir,
        &[
            "run",
            "-p",
            "cds_all.yaml",
            "-g",
            "genomes.yaml",
            "-o",
            "out",
            "--locked",
            "--profile",
            "upl",
        ],
    );
    assert_eq!(ran.code, 1);
    assert!(
        ran.stderr.contains("lock: output.profile"),
        "{}",
        ran.stderr
    );
}

/// Whether a program of the alignment back ends is in `UPL_TOOLS_DIR` or on `PATH`.
fn has_program(name: &str) -> bool {
    let mut dirs: Vec<PathBuf> = std::env::var_os("UPL_TOOLS_DIR")
        .map(PathBuf::from)
        .into_iter()
        .collect();
    if let Some(path) = std::env::var_os("PATH") {
        dirs.extend(std::env::split_paths(&path));
    }
    dirs.iter().any(|d| d.join(name).is_file())
}

/// A lock written with the external back end holds a run to it: `--backend native` answers
/// the same search in process, which is another program and another index (`lock.md` 3),
/// although the table would be the same. A lock written with the native back end is met by a
/// native run and refused by an external one.
#[test]
fn a_changed_back_end_is_refused() {
    if !["bowtie", "bowtie-build"].iter().all(|p| has_program(p)) {
        eprintln!("SKIPPED: a_changed_back_end_is_refused: bowtie not found");
        return;
    }
    let dir = scratch("backend");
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
    let program = |lock: &Value| {
        lock["backends"]
            .as_array()
            .unwrap()
            .iter()
            .find(|b| b["backend"] == "transcriptome/end_to_end")
            .map(|b| b["program"].clone())
            .unwrap()
    };

    let first = run("out", &[]);
    assert_eq!(first.code, 0, "{}", first.stderr);
    let lock_path = dir.join("out/bt1_v2_both.lock.json");
    let lock = json(&lock_path);
    assert_eq!(lock["lock_version"], 2);
    assert_eq!(program(&lock), "bowtie");
    let table = read(&dir.join("out/bt1_v2_both_probes.tsv"));

    let same = run("out", &["--locked"]);
    assert_eq!(same.code, 0, "{}", same.stderr);

    let native = run("out", &["--locked", "--backend", "native"]);
    assert_eq!(native.code, 1, "{}", native.stderr);
    assert!(
        native
            .stderr
            .contains("error[E0761]: lock: backends[transcriptome/end_to_end:"),
        "{}",
        native.stderr
    );
    assert!(
        native
            .stderr
            .contains(".program: locked \"bowtie\", current \"upl-index\""),
        "{}",
        native.stderr
    );
    assert!(
        native.stderr.contains("nothing was run"),
        "{}",
        native.stderr
    );
    assert_eq!(json(&lock_path), lock);
    assert_eq!(read(&dir.join("out/bt1_v2_both_probes.tsv")), table);

    // The native back end: the same table, its own lock, verified by a native run only.
    let first = run("native", &["--backend", "native"]);
    assert_eq!(first.code, 0, "{}", first.stderr);
    let native_lock = json(&dir.join("native/bt1_v2_both.lock.json"));
    assert_eq!(program(&native_lock), "upl-index");
    assert_eq!(native_lock["output"]["sha256"], lock["output"]["sha256"]);
    assert_eq!(read(&dir.join("native/bt1_v2_both_probes.tsv")), table);
    let again = run("native", &["--locked", "--backend", "native"]);
    assert_eq!(again.code, 0, "{}", again.stderr);
    let external = run("native", &["--locked"]);
    assert_eq!(external.code, 1, "{}", external.stderr);
    assert!(
        external
            .stderr
            .contains(".program: locked \"upl-index\", current \"bowtie\""),
        "{}",
        external.stderr
    );

    // The index format is part of the record: another format version is another index.
    let mut other = native_lock.clone();
    let entry = other["backends"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|b| b["backend"] == "transcriptome/end_to_end")
        .unwrap();
    let format = entry["index"]["format_version"].as_u64().expect("recorded");
    entry["index"]["format_version"] = serde_json::json!(format + 1);
    write_json(&dir.join("other.lock.json"), &other);
    let ran = run(
        "native",
        &[
            "--locked",
            "--lock",
            "other.lock.json",
            "--backend",
            "native",
        ],
    );
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr.contains(".index.format_version: locked"),
        "{}",
        ran.stderr
    );
}

#[test]
fn lock_diff_classifies_the_differences() {
    let dir = literal_run("diff");
    let a = dir.join("out/pinned.lock.json");
    let same = run_in(
        &dir,
        &["lock", "diff", a.to_str().unwrap(), a.to_str().unwrap()],
    );
    assert_eq!(same.code, 0);
    assert_eq!(
        same.stdout,
        "equivalent: 0 error-class difference(s), 0 note(s)\n"
    );

    // Notes only: still equivalent.
    let mut lock = json(&a);
    lock["platform"]["os"] = "plan9".into();
    write_json(&dir.join("b.json"), &lock);
    let noted = run_in(&dir, &["lock", "diff", "out/pinned.lock.json", "b.json"]);
    assert_eq!(noted.code, 0);
    assert!(
        noted
            .stdout
            .contains("note[W0760]: lock: platform.os: locked ")
            && noted.stdout.contains("current \"plan9\"")
            && noted
                .stdout
                .contains("equivalent: 0 error-class difference(s), 1 note(s)"),
        "{}",
        noted.stdout
    );

    lock["plan"]["sha256"] = "ff".into();
    lock["output"]["rows"] = 1.into();
    write_json(&dir.join("b.json"), &lock);
    let differs = run_in(&dir, &["lock", "diff", "out/pinned.lock.json", "b.json"]);
    assert_eq!(differs.code, 1);
    assert!(
        differs.stdout.contains("error[E0761]: lock: plan.sha256")
            && differs.stdout.contains("error[E0762]: lock: output.rows")
            && differs
                .stdout
                .contains("different: 2 error-class difference(s), 1 note(s)"),
        "{}",
        differs.stdout
    );
    let out = run_in(
        &dir,
        &["lock", "diff", "out/pinned.lock.json", "b.json", "--json"],
    );
    assert_eq!(out.code, 1);
    let report: Value = serde_json::from_str(&out.stdout).unwrap();
    assert_eq!(report["verified"], false);
    assert_eq!(
        (&report["errors"], &report["notes"]),
        (&2.into(), &1.into())
    );
    assert_eq!(report["differences"].as_array().unwrap().len(), 3);
    assert_eq!(report["b"], "b.json");

    // A lock of version 1 is accepted; what it lacks is a note.
    let mut v1 = json(&a);
    v1["lock_version"] = 1.into();
    for key in ["source", "output", "platform"] {
        v1.as_object_mut().unwrap().remove(key);
    }
    write_json(&dir.join("v1.json"), &v1);
    let old = run_in(&dir, &["lock", "diff", "v1.json", "out/pinned.lock.json"]);
    assert_eq!(old.code, 0, "{}", old.stdout);
    assert!(
        old.stdout
            .contains("0 error-class difference(s), 4 note(s)"),
        "{}",
        old.stdout
    );

    std::fs::write(dir.join("broken.json"), "{").unwrap();
    for other in ["broken.json", "absent.json", "p.upl"] {
        let bad = run_in(&dir, &["lock", "diff", "out/pinned.lock.json", other]);
        assert_eq!(bad.code, 2, "{other}");
    }
}

#[test]
fn lock_verify_hashes_the_table_again() {
    let dir = literal_run("verify");
    let ok = run_in(&dir, &["lock", "verify", "out"]);
    assert_eq!(ok.code, 0, "{}", ok.stderr);
    assert!(ok.stdout.starts_with("verified: "), "{}", ok.stdout);
    let ok = run_in(
        &dir,
        &[
            "lock",
            "verify",
            "out",
            "--lock",
            "out/pinned.lock.json",
            "--json",
        ],
    );
    assert_eq!(ok.code, 0);
    let report: Value = serde_json::from_str(&ok.stdout).unwrap();
    assert_eq!(report["verified"], true);

    // One base of one probe edited.
    let table = dir.join("out/pinned_probes.tsv");
    let text = read(&table);
    let edited = text.replacen("\nt\tA", "\nt\tC", 1);
    let edited = if edited == text {
        text.replacen("\tA", "\tC", 1)
    } else {
        edited
    };
    assert_ne!(edited, text);
    std::fs::write(&table, &edited).unwrap();
    let bad = run_in(&dir, &["lock", "verify", "out"]);
    assert_eq!(bad.code, 1);
    assert!(
        bad.stderr.contains("error[E0762]: lock: output.sha256"),
        "{}",
        bad.stderr
    );
    assert!(!bad.stderr.contains("output.rows"), "{}", bad.stderr);

    // A row removed: the count differs as well.
    let shorter: Vec<&str> = text.lines().collect();
    std::fs::write(&table, shorter[..shorter.len() - 1].join("\n") + "\n").unwrap();
    let bad = run_in(&dir, &["lock", "verify", "out", "--json"]);
    assert_eq!(bad.code, 1);
    let report: Value = serde_json::from_str(&bad.stdout).unwrap();
    assert_eq!(report["errors"], 2);

    // The table gone, a lock without an output record, no lock at all.
    std::fs::remove_file(&table).unwrap();
    let gone = run_in(&dir, &["lock", "verify", "out"]);
    assert_eq!(gone.code, 1);
    assert!(gone.stderr.contains("error[E0763]"), "{}", gone.stderr);
    let mut v1 = json(&dir.join("out/pinned.lock.json"));
    v1["lock_version"] = 1.into();
    v1.as_object_mut().unwrap().remove("output");
    write_json(&dir.join("v1.lock.json"), &v1);
    let old = run_in(&dir, &["lock", "verify", "out", "--lock", "v1.lock.json"]);
    assert_eq!(old.code, 1);
    assert!(old.stderr.contains("error[E0763]"), "{}", old.stderr);
    std::fs::create_dir_all(dir.join("empty")).unwrap();
    assert_eq!(run_in(&dir, &["lock", "verify", "empty"]).code, 2);
    // Two lock files in one directory: `--lock` has to say which.
    std::fs::copy(dir.join("v1.lock.json"), dir.join("out/v1.lock.json")).unwrap();
    assert_eq!(run_in(&dir, &["lock", "verify", "out"]).code, 2);
}
