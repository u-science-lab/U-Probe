//! `W0610` end to end (`compiler/spec/encoding.md` 7): a readout of a used slot that shares a
//! run of 14 nt or more with a transcript of the reference is reported after the design, on
//! stderr and in `summary.json`; the others are not; the run does not fail.

use std::path::PathBuf;
use std::process::Command;

use serde_json::Value;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// Four readouts; `R2` is 20 nt of UNIQ2 (chrB 37601-37620 of `offt`, the reverse complement
/// of its transcript), the others share no 12-mer with the reference. UNIQ1 takes the first
/// word of the code, bits 1 and 2: `R1` and `R2` are the readouts of used slots.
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

#[test]
fn planted_readout_is_reported_against_the_reference() {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-w0610-{}", std::process::id()));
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
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(&dir)
        .env("UPL_GENOMES", dir.join("genomes.yaml"))
        .args(["run", "p.upl", "-o", "out"])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(0), "{stderr}");
    let lines: Vec<&str> = stderr
        .lines()
        .filter(|l| l.starts_with("warning[W0610]"))
        .collect();
    assert_eq!(lines.len(), 1, "{stderr}");
    assert!(
        lines[0].starts_with(
            "warning[W0610]: readout `R2` shares 20 nt with transcript UNIQ2-201 (gene UNIQ2, reverse complement)"
        ),
        "{}",
        lines[0]
    );
    assert!(lines[0].contains("14 nt or more"), "{}", lines[0]);
    let summary: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("out/summary.json")).unwrap())
            .unwrap();
    let w: Vec<&Value> = summary["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|w| w["code"] == "W0610")
        .collect();
    assert_eq!(w.len(), 1, "{:#}", summary["warnings"]);
    assert_eq!(w[0]["sequence"], "R2");
    assert_eq!(w[0]["hits"][0]["transcript"], "UNIQ2-201");
    assert_eq!(w[0]["hits"][0]["gene"], "UNIQ2");
    assert_eq!(w[0]["hits"][0]["shared"], 20);
    assert_eq!(w[0]["max_shared"], 14);
    // The threshold and why (the reference is small: 14 nt, the floor).
    assert!(
        lines[0].contains(
            "a run of 14 nt or more is reported for a sequence of 20 nt (the shortest run reported, inferred from Moffitt 2016's 11-nt rule; reference `offt` has 23,551 transcript bases, too few to raise it; expression not weighed)"
        ),
        "{}",
        lines[0]
    );
    // One line for the check whatever it found, and every checked sequence in
    // `summary.json`: its longest run (none of 14 nt for `R1`), the threshold and the
    // transcript bases of the reference.
    let noted: Vec<&str> = stderr
        .lines()
        .filter(|l| l.starts_with("note: reference check of the "))
        .collect();
    assert_eq!(
        noted,
        ["note: reference check of the auxiliary sequences: 2 sequence(s) against reference `offt` (27 transcript(s), 23,551 bases); threshold 14 nt (the shortest run, of 14 nt at least and of the whole sequence at most, that a random sequence of that length is expected to share with a reference of this size at most 0.05 times); 1 at or above it; largest shared run 20 nt (readout `R2`: transcript UNIQ2-201, gene UNIQ2, reverse complement)"],
        "{stderr}"
    );
    assert_eq!(
        summary["reference_check"],
        serde_json::json!([{
            "checked": "auxiliary sequences",
            "reference": "offt",
            "transcripts": 27,
            "transcript_bases": 23551,
            "min_run": 14,
            "chance_level": 0.05,
            "at_or_above_threshold": 1,
            "largest_run": 20,
            "sequences": [
                {"name": "R1", "length": 20, "threshold": 14, "longest_run": null, "hits": 0, "result": "below_threshold"},
                {"name": "R2", "length": 20, "threshold": 14, "longest_run": 20, "hits": 1, "result": "warned",
                 "transcript": "UNIQ2-201", "gene": "UNIQ2", "orientation": "reverse complement"},
            ],
        }])
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn generated_readout_in_reference_is_reported() {
    let dir =
        std::env::temp_dir().join(format!("uprobe-upl-generated-w0610-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let offt = here().join("../upl-exec/tests/refs/offt");
    let protocol=format!("{}table myreadouts = orthogonal(count: 4, length: 20 nt, k: 8) as readout\ncodebook code{}",
        PROTOCOL.split_once("table myreadouts").unwrap().0,PROTOCOL.split_once("codebook code").unwrap().1);
    let enc = upl_check::analyze(&protocol).encoding.unwrap();
    let row = enc.generated[0]
        .tsv
        .lines()
        .nth(2)
        .unwrap()
        .split_once('\t')
        .unwrap()
        .1;
    let fasta = std::fs::read_to_string(offt.join("offt.fa"))
        .unwrap()
        .replace("CATTTTGGTACATGGTCTGG", row);
    std::fs::write(dir.join("test.fa"), fasta).unwrap();
    std::fs::write(
        dir.join("genomes.yaml"),
        format!(
            "offt:\n  fasta: {}\n  gtf: {}\n",
            dir.join("test.fa").display(),
            offt.join("offt.gtf").display()
        ),
    )
    .unwrap();
    std::fs::write(dir.join("p.upl"), protocol).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(&dir)
        .args([
            "run",
            "p.upl",
            "-g",
            "genomes.yaml",
            "-o",
            "out",
            "--no-report",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.success() && stderr.contains("warning[W0610]: readout `R2` shares 20 nt"),
        "{stderr}"
    );
    std::fs::remove_dir_all(dir).unwrap();
}
