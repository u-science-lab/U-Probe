//! `accept reference_hits "reason"` end to end (`compiler/spec/upl.md` 21.8): the reference
//! check still searches an accepted sequence and reports its hits in a `note:` line and in
//! `summary.json` instead of `W0610`; a clause that accepts nothing is `W0611`; the lock
//! records the clauses; the plan and the tables are those of the protocol without them.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::{json, Value};

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// `encoding_reference.rs`: `R2` is 20 nt of UNIQ2 in the reference `offt`; `R1` and `R2`
/// are the readouts of used slots.
const PROTOCOL: &str = r#"protocol enc "a codebook with a readout planted in the reference"
reference offt
targets {
  gene UNIQ1
}
table myreadouts(probe: readout) {
  "R1" = ["ATACACGTCAGCACGAAACT"]
  "R2" = ["CATTTTGGTACATGGTCTGG"]
  "R3" = ["TGTTGGCCCAGTGTGAATCG"]
  "R4" = ["GATGCATACGCCTTTACTTG"]
} from "test"
codebook code(binary(bits: 4, weight: 2, distance: 2), readouts: myreadouts) from "test"
site = windows(mrna(transcripts: all), length: 30 nt, step: 10 nt)
oligo probe = rc(code.readout(index)) + rc(site)
measure g = gc(site)
select {
  take_evenly(5)
}
emit probe
"#;

const PLANTED: &str = "CATTTTGGTACATGGTCTGG";
const CLEAN: &str = "ATACACGTCAGCACGAAACT";

struct Dir(PathBuf);

impl Dir {
    /// A directory with a registry naming the reference `offt` (its FASTA as given).
    fn new(name: &str, fasta: Option<&str>) -> Dir {
        let dir =
            std::env::temp_dir().join(format!("uprobe-upl-accept-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let offt = here().join("../upl-exec/tests/refs/offt");
        let fasta_path = match fasta {
            Some(text) => {
                std::fs::write(dir.join("test.fa"), text).unwrap();
                dir.join("test.fa")
            }
            None => offt.join("offt.fa"),
        };
        std::fs::write(
            dir.join("genomes.yaml"),
            format!(
                "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n",
                fasta_path.display(),
                offt.join("offt.gtf").display(),
                dir.join("idx").display()
            ),
        )
        .unwrap();
        Dir(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    fn write(&self, name: &str, text: &str) {
        std::fs::write(self.path(name), text).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
            .current_dir(&self.0)
            .env("UPL_GENOMES", self.path("genomes.yaml"))
            .args(args)
            .output()
            .unwrap()
    }

    fn json(&self, name: &str) -> Value {
        serde_json::from_str(&std::fs::read_to_string(self.path(name)).unwrap()).unwrap()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn stderr(out: &Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

fn lines<'a>(text: &'a str, prefix: &str) -> Vec<&'a str> {
    text.lines().filter(|l| l.starts_with(prefix)).collect()
}

fn warnings<'a>(summary: &'a Value, code: &str) -> Vec<&'a Value> {
    summary["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|w| w["code"] == code)
        .collect()
}

fn same_file(a: &Path, b: &Path) {
    assert_eq!(
        std::fs::read(a).unwrap(),
        std::fs::read(b).unwrap(),
        "{} and {}",
        a.display(),
        b.display()
    );
}

#[test]
fn a_table_accepts_the_hits_of_its_readouts() {
    let dir = Dir::new("table", None);
    dir.write("plain.upl", PROTOCOL);
    let accepted = PROTOCOL.replace(
        "} from \"test\"",
        "} accept reference_hits \"R2 is planted in UNIQ2 on purpose\" from \"test\"",
    );
    assert_ne!(accepted, PROTOCOL);
    dir.write("accepted.upl", &accepted);

    // Without the clause: `W0610`, and nothing about acceptances anywhere.
    let out = dir.run(&["run", "plain.upl", "-o", "plain", "--no-report"]);
    let log = stderr(&out);
    assert_eq!(out.status.code(), Some(0), "{log}");
    assert_eq!(lines(&log, "warning[W0610]").len(), 1, "{log}");
    assert!(!log.contains("reference hits accepted"), "{log}");
    let summary = dir.json("plain/summary.json");
    assert!(summary.get("accepted_reference_hits").is_none());
    let plain_lock = dir.json("plain/enc.lock.json");
    assert!(plain_lock["source"]
        .get("accepted_reference_hits")
        .is_none());
    assert!(!std::fs::read_to_string(dir.path("plain/enc.lock.json"))
        .unwrap()
        .contains("accepted_reference_hits"));

    // With it: the search runs, one line with the reason and the count, no warning.
    let out = dir.run(&["run", "accepted.upl", "-o", "accepted", "--no-report"]);
    let log = stderr(&out);
    assert_eq!(out.status.code(), Some(0), "{log}");
    assert!(!log.contains("W0610") && !log.contains("W0611"), "{log}");
    assert_eq!(
        lines(&log, "note: reference hits accepted"),
        ["note: reference hits accepted: readout `R2` shares 14 nt or more with 1 transcript(s) of reference `offt` (longest run 20 nt: transcript UNIQ2-201, gene UNIQ2, reverse complement); accepted by `accept reference_hits` on table `myreadouts`: \"R2 is planted in UNIQ2 on purpose\""],
        "{log}"
    );
    let summary = dir.json("accepted/summary.json");
    assert_eq!(
        summary["accepted_reference_hits"],
        json!([{
            "name": "R2",
            "declaration": "table",
            "declared": "myreadouts",
            "reason": "R2 is planted in UNIQ2 on purpose",
            "hits": 1,
            "shared": 20,
            "max_shared": 14,
        }])
    );
    assert!(warnings(&summary, "W0610").is_empty());
    assert!(warnings(&summary, "W0611").is_empty());

    // The lock records the clause; the plan and every table are those of the plain run.
    let lock = dir.json("accepted/enc.lock.json");
    assert_eq!(
        lock["source"]["accepted_reference_hits"],
        json!([{
            "declaration": "table",
            "name": "myreadouts",
            "reason": "R2 is planted in UNIQ2 on purpose",
        }])
    );
    assert_eq!(lock["plan"], plain_lock["plan"]);
    assert_eq!(lock["output"], plain_lock["output"]);
    for file in [
        "enc_probes.tsv",
        "enc.codebook.merlin.csv",
        "enc.codebook.starfish.json",
        "enc.rounds.tsv",
        "enc.codebook.tsv",
    ] {
        same_file(
            &dir.path(&format!("plain/{file}")),
            &dir.path(&format!("accepted/{file}")),
        );
    }
    let plan = |file: &str| -> Value {
        let out = dir.run(&["plan", file, "--json"]);
        let mut plan: Value = serde_json::from_slice(&out.stdout).unwrap();
        plan.as_object_mut().unwrap().remove("file");
        plan
    };
    assert_eq!(plan("plain.upl"), plan("accepted.upl"));

    // A locked run holds the protocol to its acceptances.
    let out = dir.run(&[
        "run",
        "accepted.upl",
        "-o",
        "accepted",
        "--no-report",
        "--locked",
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    dir.write(
        "accepted.upl",
        &accepted.replace("on purpose", "for another reason"),
    );
    let out = dir.run(&[
        "run",
        "accepted.upl",
        "-o",
        "accepted",
        "--no-report",
        "--locked",
    ]);
    let log = stderr(&out);
    assert_eq!(out.status.code(), Some(1), "{log}");
    assert!(
        log.contains("error[E0761]: lock: source.accepted_reference_hits"),
        "{log}"
    );
}

/// An oligo is accepted for itself: the same sequence in a table without the clause is still
/// `W0610`. Clauses that accept nothing are `W0611`: an oligo without a hit, and a table
/// the check reads nothing from.
#[test]
fn an_oligo_accepts_for_itself_and_unnecessary_clauses_are_reported() {
    let dir = Dir::new("oligo", None);
    let protocol = PROTOCOL
        .replace(
            "codebook code(",
            "table spare(s: seq) {\n  S1 = [\"GATGCATACGCCTTTACTTG\"]\n  S2 = [\"CATTTTGGTACATGGTCTGG\"]\n} accept reference_hits \"never read\"\ncodebook code(",
        )
        .replace(
            "oligo probe =",
            &format!(
                "oligo anchor per design = \"{PLANTED}\" accept reference_hits \"binds UNIQ2 by design\"\n\
                 oligo clean per design = \"{CLEAN}AC\" accept reference_hits \"stale\"\n\
                 oligo other per design = \"AC{PLANTED}\"\n\
                 oligo set per row of spare = spare.s + \"AC\" accept reference_hits \"one of the set binds\"\n\
                 oligo probe ="
            ),
        );
    dir.write("p.upl", &protocol);
    let out = dir.run(&["run", "p.upl", "-o", "out", "--no-report"]);
    let log = stderr(&out);
    assert_eq!(out.status.code(), Some(0), "{log}");

    // The readout of the table without a clause, and the oligo without one.
    let reported: Vec<&str> = lines(&log, "warning[W0610]")
        .into_iter()
        .map(|l| l.split(" shares ").next().unwrap())
        .collect();
    assert_eq!(
        reported,
        [
            "warning[W0610]: readout `R2`",
            "warning[W0610]: design-level oligo `other`"
        ],
        "{log}"
    );
    // `anchor` equals the readout `R2`: it is searched under its own name because it
    // carries the clause. One instance of `set` has the hit.
    let noted = lines(&log, "note: reference hits accepted");
    assert_eq!(noted.len(), 2, "{log}");
    assert!(
        noted[0].starts_with("note: reference hits accepted: design-level oligo `anchor` shares 14 nt or more with 1 transcript(s) of reference `offt` (longest run 20 nt: ")
            && noted[0].ends_with("accepted by `accept reference_hits` on oligo `anchor`: \"binds UNIQ2 by design\""),
        "{}",
        noted[0]
    );
    assert!(
        noted[1].starts_with(
            "note: reference hits accepted: design-level oligo `set (spare S2)` shares"
        ) && noted[1].ends_with("on oligo `set`: \"one of the set binds\""),
        "{}",
        noted[1]
    );
    assert_eq!(
        lines(&log, "warning[W0611]"),
        [
            "warning[W0611]: `accept reference_hits` on table `spare` is unnecessary: the reference check reads none of its sequences in this protocol (it reads the readouts of used slots and the component cells of bound rows; a design-level oligo built from the table takes the clause itself); remove the clause (reason given: \"never read\")",
            "warning[W0611]: `accept reference_hits` on oligo `clean` is unnecessary: none of its checked sequences shares 14 nt or more with a transcript of reference `offt`; remove the clause (reason given: \"stale\")",
        ],
        "{log}"
    );

    let summary = dir.json("out/summary.json");
    let accepted: Vec<(&str, &str, u64)> = summary["accepted_reference_hits"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            (
                a["name"].as_str().unwrap(),
                a["declared"].as_str().unwrap(),
                a["hits"].as_u64().unwrap(),
            )
        })
        .collect();
    assert_eq!(
        accepted,
        [("anchor", "anchor", 1), ("set (spare S2)", "set", 1)]
    );
    let sequences: Vec<&str> = warnings(&summary, "W0610")
        .iter()
        .map(|w| w["sequence"].as_str().unwrap())
        .collect();
    assert_eq!(sequences, ["R2", "other"]);
    assert_eq!(
        warnings(&summary, "W0611"),
        [
            &json!({"code": "W0611", "declaration": "table", "declared": "spare", "reason": "never read"}),
            &json!({"code": "W0611", "declaration": "oligo", "declared": "clean", "reason": "stale"}),
        ]
    );
    let lock = dir.json("out/enc.lock.json");
    let names: Vec<&str> = lock["source"]["accepted_reference_hits"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| a["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["spare", "anchor", "clean", "set"]);
}

/// Without a reference no check runs: nothing is accepted and nothing is called unnecessary.
/// The lock records the clauses all the same, those of an imported table included.
#[test]
fn without_a_reference_the_clauses_are_recorded_and_nothing_is_said() {
    let dir = Dir::new("literal", None);
    dir.write(
        "lib.upl",
        "library lib\ntable readout(arm: seq) {\n  R1 = [\"ATCCTCCTTCAATACATCCC\"]\n} accept reference_hits \"ordered as published\" from \"a paper\"\n",
    );
    dir.write(
        "p.upl",
        "protocol lit\nimport readout from \"lib.upl\"\ntargets {\n  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGG\" with readout R1\n}\nsite = windows(literal(), length: 25 nt)\noligo anchor per design = repeat(\"T\", 30) accept reference_hits \"binds poly(A) by design\"\noligo probe = rc(site) + readout.arm\nemit probe\n",
    );
    let out = dir.run(&["run", "p.upl", "-o", "out", "--no-report"]);
    let log = stderr(&out);
    assert_eq!(out.status.code(), Some(0), "{log}");
    assert!(
        !log.contains("W0610") && !log.contains("W0611") && !log.contains("accepted"),
        "{log}"
    );
    let summary = dir.json("out/summary.json");
    assert!(summary.get("accepted_reference_hits").is_none());
    assert!(warnings(&summary, "W0611").is_empty());
    assert_eq!(
        dir.json("out/lit.lock.json")["source"]["accepted_reference_hits"],
        json!([
            {"declaration": "table", "name": "readout", "reason": "ordered as published"},
            {"declaration": "oligo", "name": "anchor", "reason": "binds poly(A) by design"},
        ])
    );
    // `explain` shows them on their declarations.
    let out = dir.run(&["explain", "p.upl"]);
    let text = String::from_utf8_lossy(&out.stdout);
    assert!(
        text.contains("[reference hits accepted: \"ordered as published\"]")
            && text.contains("reference hits accepted: \"binds poly(A) by design\"]"),
        "{text}"
    );
}

/// `examples/accepted_hits.upl` against a reference with a poly(A) run planted in UNIQ2 (20
/// nt in place of the planted readout, next to two more A): the anchor is accepted with its
/// count. (The example names hg38; here its genes are those of
/// the test reference. The amplifier strand carries no clause: on hg38 its longest run is
/// under the threshold, and here it has none; nothing is unnecessary.)
#[test]
fn the_example_accepts_the_hits_of_its_anchor() {
    let example = std::fs::read_to_string(here().join("../../examples/accepted_hits.upl")).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(["check"])
        .arg(here().join("../../examples/accepted_hits.upl"))
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert!(stderr(&out).is_empty(), "{}", stderr(&out));

    let offt = here().join("../upl-exec/tests/refs/offt");
    let fasta = std::fs::read_to_string(offt.join("offt.fa")).unwrap();
    let planted = fasta.replace(PLANTED, &"A".repeat(PLANTED.len()));
    assert_ne!(planted, fasta);
    let dir = Dir::new("example", Some(&planted));
    let protocol = example
        .replace("reference hg38", "reference offt")
        .replace("gene GAPDH", "gene UNIQ1")
        .replace("gene ACTB", "gene UNIQ2")
        .replace("mrna()", "mrna(transcripts: all)");
    assert_eq!(protocol.matches("offt").count(), 1);
    dir.write("p.upl", &protocol);
    let out = dir.run(&["run", "p.upl", "-o", "out", "--no-report"]);
    let log = stderr(&out);
    assert!(matches!(out.status.code(), Some(0 | 3)), "{log}");
    let noted = lines(&log, "note: reference hits accepted");
    assert_eq!(noted.len(), 1, "{log}");
    assert!(
        noted[0].starts_with("note: reference hits accepted: design-level oligo `anchor` shares 14 nt or more with 1 transcript(s) of reference `offt` (longest run 22 nt: transcript UNIQ2-201, gene UNIQ2, as written); ")
            && noted[0].ends_with("on oligo `anchor`: \"binds the poly(A) tail of every mRNA by design\""),
        "{}",
        noted[0]
    );
    assert!(!log.contains("W0610") && !log.contains("W0611"), "{log}");
    // Every checked sequence is in `summary.json`, the amplifier strand included.
    let summary = dir.json("out/summary.json");
    let checked: Vec<(&str, u64, &str)> = summary["reference_check"][0]["sequences"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            (
                s["name"].as_str().unwrap(),
                s["threshold"].as_u64().unwrap(),
                s["result"].as_str().unwrap(),
            )
        })
        .collect();
    assert!(
        checked.contains(&("anchor", 14, "accepted"))
            && checked.contains(&("amplifier", 14, "below_threshold")),
        "{checked:?}"
    );
    let lock = dir.json("out/accepted_hits.lock.json");
    assert_eq!(
        lock["source"]["accepted_reference_hits"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
}

/// The reference check is a step of the run log and of `timings.json` (`summary.md`,
/// "Timings"): one line and one entry per check that ran, with its parts, and its seconds in
/// the total; nothing for a run without a sequence to check.
#[test]
fn the_reference_check_is_timed_and_logged() {
    let dir = Dir::new("timed", None);
    dir.write("p.upl", PROTOCOL);
    let out = dir.run(&["run", "p.upl", "-o", "out", "--no-report", "--timings"]);
    let log = stderr(&out);
    assert!(matches!(out.status.code(), Some(0 | 3)), "{log}");
    let steps: Vec<&str> = log
        .lines()
        .filter(|l| l.trim_start().starts_with("reference "))
        .collect();
    assert_eq!(steps.len(), 1, "{log}");
    assert!(
        steps[0].contains("auxiliary sequences")
            && steps[0].contains("2 sequence(s) against 27 transcript(s)  "),
        "{}",
        steps[0]
    );
    assert!(steps[0].ends_with(" s"), "{}", steps[0]);
    // The step line comes after the schedule and before what the check found.
    let at = |text: &str| log.find(text).unwrap_or_else(|| panic!("{text}:\n{log}"));
    assert!(at(" emit ") < at(steps[0]) && at(steps[0]) < at("warning[W0610]"));
    assert!(
        log.contains("(gene_table ") && log.contains(", transcripts ") && log.contains(", scan "),
        "{log}"
    );
    let timings = dir.json("out/timings.json");
    let checks = timings["reference_check"].as_array().unwrap();
    assert_eq!(checks.len(), 1, "{timings}");
    let check = &checks[0];
    assert_eq!(
        check["step"],
        "reference check of the auxiliary sequences (W0610)"
    );
    // The readouts of the two used slots, against every transcript of the reference.
    assert_eq!(check["sequences"], 2);
    assert_eq!(check["transcripts"], 27);
    let seconds = check["seconds"].as_f64().unwrap();
    for part in ["gene_table", "transcripts", "scan"] {
        assert!(check["parts"][part].is_number(), "{check}");
    }
    assert_eq!(timings["phases"]["reference_check"], seconds);
    // The total holds the check: it is no longer time nothing accounts for.
    assert!(timings["total"].as_f64().unwrap() >= seconds, "{timings}");

    // Without a sequence to check: no line, no entry.
    let plain = "protocol plain\nreference offt\ntargets {\n  gene UNIQ1\n}\n\
        site = windows(mrna(transcripts: all), length: 30 nt, step: 10 nt)\n\
        oligo probe = rc(site)\nselect {\n  take_evenly(5)\n}\nemit probe\n";
    dir.write("q.upl", plain);
    let out = dir.run(&["run", "q.upl", "-o", "plain", "--no-report", "--timings"]);
    let log = stderr(&out);
    assert!(matches!(out.status.code(), Some(0 | 3)), "{log}");
    assert!(!log.contains("sequence(s) against"), "{log}");
    let timings = dir.json("plain/timings.json");
    assert!(timings["reference_check"].is_null(), "{timings}");
    assert!(timings["phases"]["reference_check"].is_null(), "{timings}");
}
