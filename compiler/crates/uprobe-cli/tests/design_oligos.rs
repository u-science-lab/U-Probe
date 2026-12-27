//! Design-level oligos on the command line (`compiler/spec/upl.md` 21): the example checks,
//! is canonical and runs; the second table is written, locked and verified; `audit` says
//! that it does not cover them; a protocol without them gets no new file and no new lock key.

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
    let dir = std::env::temp_dir().join(format!("uprobe-upl-design-{}-{test}", std::process::id()));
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

fn lock(dir: &Path, name: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join(name)).unwrap()).unwrap()
}

const PROTOCOL: &str = "protocol reagents
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\"
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM)
site = windows(literal(), length: 25 nt)
oligo bridge per design = \"ACGTACGTACGTTTGGATTGGATT\"
oligo probe = rc(site) + \"TT\" + rc(bridge)
measure bridge_gc = gc(bridge)
require bridge_gc in 0.3 .. 0.7
select { spacing(2 nt) }
emit probe
";

#[test]
fn the_example_checks_is_canonical_and_runs() {
    let demo = path(&examples().join("design_oligos.upl"));
    let out = run(&["check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(text(&out.stdout).contains("design_oligos.upl: ok\n"));
    let out = run(&["fmt", "--check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan = run(&["plan", &demo]);
    assert!(text(&plan.stdout).contains("  per row of readout (3 instance(s): R1, R2, R3)"));

    let dir = scratch("example");
    let out = run(&["run", &demo, "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let table = std::fs::read_to_string(dir.join("reagents_demo_design_oligos.tsv")).unwrap();
    let lines: Vec<&str> = table.lines().collect();
    assert_eq!(
        lines[0],
        "oligo\tlevel\ttable\trow\ttargets\tsequence\tlength\tmodifications\tbridge_gc\treadout_tm\treadout_hairpin"
    );
    assert_eq!(lines.len(), 7);
    assert!(lines[1].starts_with(
        "bridge\tdesign\t\t\t\tGAGGAGGGCAGCAAACGGTTGAAGAGTCTTCCTTTACGTTGAAGAGTCTTCCTTTACG\t58\t\t"
    ));
    assert!(
        lines[2].starts_with("displacer\ttarget\t\t\treporter_a\tGGGATGTATTGAAGGAGGATTTTTTT\t26")
    );
    assert!(lines[6].starts_with(
        "readout_probe\trow\treadout\tR3\t\tACTCCACTACTACTCACTCT\t20\t[{\"probe\": \"readout_probe\", \"type\": \"fluorophore\", \"position\": \"3prime\", \"name\": \"Cy5\"}]"
    ));
    // The probe table has the probes and nothing of the design-level oligos.
    let probes = std::fs::read_to_string(dir.join("reagents_demo_probes.tsv")).unwrap();
    assert_eq!(
        probes.lines().next().unwrap(),
        "target\tsite\tstart\tend\tindex\tprobe\tspacer\ttarget_gc\tprobe_tm\tprobe_bridge"
    );
    let summary = lock(&dir, "summary.json");
    assert_eq!(
        summary["output_files"]["design_oligos"],
        "reagents_demo_design_oligos.tsv"
    );
    assert_eq!(summary["design_oligos"]["rows"], 6);

    // The lock holds the hash of the second table; `lock verify` and `--locked` check it.
    let locked = lock(&dir, "reagents_demo.lock.json");
    assert_eq!(
        locked["design_oligos"]["table"],
        "reagents_demo_design_oligos.tsv"
    );
    assert_eq!(locked["design_oligos"]["rows"], 6);
    let out = run(&["lock", "verify", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let out = run(&["run", &demo, "-o", &path(&dir), "--locked"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    std::fs::write(
        dir.join("reagents_demo_design_oligos.tsv"),
        table.replace("ACTCCACTACTACTCACTCT", "ACTCCACTACTACTCACTCA"),
    )
    .unwrap();
    let out = run(&["lock", "verify", &path(&dir)]);
    assert_eq!(out.status.code(), Some(1));
    assert!(
        text(&out.stderr).contains("design_oligos.sha256"),
        "{}",
        text(&out.stderr)
    );
    // The closing line names the table that differs, not the probe table.
    let err = text(&out.stderr);
    let last = err.lines().last().unwrap();
    assert!(
        last.starts_with("error: ")
            && last.contains("reagents_demo_design_oligos.tsv does not match "),
        "{last}"
    );
    assert!(!last.contains("reagents_demo_probes.tsv"), "{last}");
    // Both tables changed: both are named.
    std::fs::write(
        dir.join("reagents_demo_probes.tsv"),
        probes.replacen("\t1\t", "\t2\t", 1),
    )
    .unwrap();
    let out = run(&["lock", "verify", &path(&dir)]);
    assert_eq!(out.status.code(), Some(1));
    let err = text(&out.stderr);
    let last = err.lines().last().unwrap();
    assert!(
        last.contains("reagents_demo_probes.tsv and ")
            && last.contains("reagents_demo_design_oligos.tsv do not match "),
        "{last}"
    );
}

#[test]
fn a_changed_design_level_oligo_is_a_lock_difference() {
    let dir = scratch("lock");
    let (a, b) = (dir.join("a"), dir.join("b"));
    std::fs::write(dir.join("p.upl"), PROTOCOL).unwrap();
    let out = run(&["run", &path(&dir.join("p.upl")), "-o", &path(&a)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    // The same bridge with another last base: declared per design, read by no measurement
    // of a candidate except through the probe.
    std::fs::write(
        dir.join("p.upl"),
        PROTOCOL.replace("ACGTACGTACGTTTGGATTGGATT", "ACGTACGTACGTTTGGATTGGATA"),
    )
    .unwrap();
    let out = run(&["run", &path(&dir.join("p.upl")), "-o", &path(&b)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let out = run(&[
        "lock",
        "diff",
        &path(&a.join("reagents.lock.json")),
        &path(&b.join("reagents.lock.json")),
    ]);
    assert_eq!(out.status.code(), Some(1));
    let report = text(&out.stderr) + &text(&out.stdout);
    assert!(report.contains("design_oligos.sha256"), "{report}");
    // A locked run against the first lock refuses the changed protocol before running.
    let out = run(&[
        "run",
        &path(&dir.join("p.upl")),
        "-o",
        &path(&b),
        "--locked",
        "--lock",
        &path(&a.join("reagents.lock.json")),
    ]);
    assert_eq!(out.status.code(), Some(1));
}

#[test]
fn a_failed_requirement_and_static_errors_are_reported() {
    let dir = scratch("errors");
    let file = dir.join("p.upl");
    std::fs::write(&file, PROTOCOL.replace("0.3 .. 0.7", "0.6 .. 0.7")).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir.join("out"))]);
    assert!(!out.status.success());
    let stderr = text(&out.stderr);
    assert!(
        stderr.contains("error[E0568]: design-level requirement `bridge_gc in 0.6 .. 0.7`"),
        "{stderr}"
    );
    assert!(!dir.join("out").join("reagents_design_oligos.tsv").exists());
    assert!(!dir.join("out").join("reagents_probes.tsv").exists());
    // What a failed run leaves is its record, `summary.json` with status `error`, and
    // nothing that reads as a result: no lock file, and the one line that names a written
    // file says that the run failed.
    assert!(!dir.join("out").join("reagents.lock.json").exists());
    let summary = lock(&dir.join("out"), "summary.json");
    assert_eq!(summary["status"], "error");
    assert_eq!(summary["stopped_at"], "design-level oligos");
    assert_eq!(summary["output_files"]["lock"], Value::Null);
    let wrote: Vec<&str> = stderr.lines().filter(|l| l.starts_with("wrote ")).collect();
    assert_eq!(wrote.len(), 1, "{stderr}");
    assert!(
        wrote[0].contains("summary.json (status `error`: the record of the failed run"),
        "{stderr}"
    );
    // The outputs of an earlier run that worked do not stay next to that record.
    std::fs::write(&file, PROTOCOL).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir.join("out"))]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(dir.join("out").join("reagents.lock.json").exists());
    assert!(dir.join("out").join("reagents_probes.tsv").exists());
    assert!(!text(&out.stderr).contains("status `error`"));
    std::fs::write(&file, PROTOCOL.replace("0.3 .. 0.7", "0.6 .. 0.7")).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir.join("out"))]);
    assert_eq!(out.status.code(), Some(1));
    for gone in [
        "reagents.lock.json",
        "reagents_probes.tsv",
        "reagents_design_oligos.tsv",
    ] {
        assert!(!dir.join("out").join(gone).exists(), "{gone}");
    }
    assert_eq!(lock(&dir.join("out"), "summary.json")["status"], "error");
    for (edit, code) in [
        ("\"ACGTACGTACGTTTGGATTGGATT\"", "rc(site)", "E0562"),
        (
            "\"ACGTACGTACGTTTGGATTGGATT\"",
            "repeat(\"ACGT\", 6) + (if index == 1 then \"A\" else \"C\")",
            "E0563",
        ),
    ]
    .map(|(from, to, code)| (PROTOCOL.replace(from, to), code))
    {
        std::fs::write(&file, edit).unwrap();
        let out = run(&["check", &path(&file)]);
        assert_eq!(out.status.code(), Some(1));
        assert!(
            text(&out.stderr).contains(&format!("error[{code}]")),
            "{}",
            text(&out.stderr)
        );
    }
}

#[test]
fn audit_says_that_it_does_not_cover_them() {
    let dir = scratch("audit");
    let file = dir.join("p.upl");
    std::fs::write(&file, PROTOCOL).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let out = run(&[
        "audit",
        &path(&dir.join("reagents_probes.tsv")),
        "-p",
        &path(&file),
    ]);
    let stderr = text(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(
        stderr.contains("warning[W0032]: `audit` does not build or check the design-level oligos of the protocol (bridge)"),
        "{stderr}"
    );
}

#[test]
fn a_protocol_without_them_writes_no_new_file_and_no_new_lock_key() {
    let dir = scratch("plain");
    let demo = path(&examples().join("template_demo.upl"));
    let out = run(&["run", &demo, "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let mut files: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    files.sort();
    assert_eq!(
        files,
        [
            "summary.json",
            "template_demo.lock.json",
            "template_demo_probes.tsv"
        ]
    );
    assert!(lock(&dir, "template_demo.lock.json")
        .get("design_oligos")
        .is_none());
    assert!(lock(&dir, "summary.json").get("design_oligos").is_none());
    let out = run(&[
        "audit",
        &path(&dir.join("template_demo_probes.tsv")),
        "-p",
        &demo,
    ]);
    assert!(!text(&out.stderr).contains("W0032"));
}

#[test]
fn bound_fraction_of_a_design_level_oligo_is_that_of_the_same_part() {
    // `bound_fraction` reads a sequence and conditions, as `tm` and `duplex_dg` do: the
    // value of a design-level oligo is the one a constant part of the same sequence gets.
    let dir = scratch("bound");
    let file = dir.join("held.upl");
    std::fs::write(
        &file,
        "protocol held
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\"
}
conditions amp_step(temperature: 22 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
site = windows(literal(), length: 25 nt)
oligo readout per design = \"GCTGATCTACCACTTAGTTA\"
part readout_as_part = \"GCTGATCTACCACTTAGTTA\"
oligo probe = rc(site)
measure held = bound_fraction(readout, at: amp_step, target: dna)
measure held_part = bound_fraction(readout_as_part, at: amp_step, target: dna)
measure duplex = duplex_dg(readout, at: amp_step, target: dna)
require held >= 0.9
emit probe
",
    )
    .unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let cell = |file: &str, column: &str| {
        let table = std::fs::read_to_string(dir.join(file)).unwrap();
        let mut lines = table.lines();
        let at = lines
            .next()
            .unwrap()
            .split('\t')
            .position(|c| c == column)
            .unwrap_or_else(|| panic!("no column {column} in {file}"));
        lines
            .next()
            .unwrap()
            .split('\t')
            .nth(at)
            .unwrap()
            .to_string()
    };
    let held = cell("held_design_oligos.tsv", "held");
    assert_eq!(held, cell("held_probes.tsv", "held_part"));
    let value: f64 = held.parse().unwrap();
    assert!(value > 0.9 && value <= 1.0, "{held}");
    assert!(
        cell("held_design_oligos.tsv", "duplex")
            .parse::<f64>()
            .unwrap()
            < 0.0
    );
}
