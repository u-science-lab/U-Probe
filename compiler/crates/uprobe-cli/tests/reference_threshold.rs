//! The threshold of the reference check on a reference large enough to raise it
//! (`compiler/spec/encoding.md` 7, `upl.md` D96, D97): with 1.2 Mb of transcripts a 20-mer is
//! reported from 15 nt, so a 14-nt run is recorded and not warned, an acceptance of one is
//! `W0611`, and the counts are counts at the threshold. (On the references of the other
//! tests the threshold is 14 nt: `encoding_reference.rs`, `accept_reference_hits.rs`.)

use std::path::PathBuf;
use std::process::Command;

use serde_json::{json, Value};

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

const UNDER: &str = "ATACACGTCAGCACGAAACT";
const OVER: &str = "TGTTGGCCCAGTGTGAATCG";
const STALE: &str = "GATGCATACGCCTTTACTTG";
const KEPT: &str = "CGATTACGGCTAAGCTCCAT";

/// The length of the transcript `BULK-201`, the whole of `chrBulk`.
const BULK: usize = 1_200_000;

/// `chrBulk`: bases from a fixed generator, with the first `n` bases of each sequence planted
/// (followed by a base that ends the run).
fn bulk() -> Vec<u8> {
    let mut state = 610u64;
    let mut seq: Vec<u8> = (0..BULK)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(state >> 33) as usize % 4]
        })
        .collect();
    for (at, text, n) in [
        (100_000, UNDER, 14),
        (300_000, OVER, 16),
        (500_000, STALE, 14),
        (700_000, KEPT, 20),
    ] {
        let text = text.as_bytes();
        // No base of the sequence before the run, and not its next base after it.
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        seq[at - 1] = b'N';
        seq[at..at + n].copy_from_slice(&text[..n]);
        seq[at + n] = text.get(n).map_or(b'N', |b| other(*b));
    }
    seq
}

#[test]
fn a_large_reference_raises_the_threshold() {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-w0610-scaled-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let offt = here().join("../upl-exec/tests/refs/offt");
    let mut fasta = std::fs::read_to_string(offt.join("offt.fa")).unwrap();
    fasta.push_str(">chrBulk\n");
    for line in bulk().chunks(60) {
        fasta.push_str(std::str::from_utf8(line).unwrap());
        fasta.push('\n');
    }
    std::fs::write(dir.join("big.fa"), fasta).unwrap();
    let mut gtf = std::fs::read_to_string(offt.join("offt.gtf")).unwrap();
    let attributes =
        "gene_id \"BULK0001\"; gene_name \"BULK\"; gene_biotype \"lncRNA\";".to_string();
    gtf.push_str(&format!(
        "chrBulk\tsynthetic\tgene\t1\t{BULK}\t.\t+\t.\t{attributes}\n"
    ));
    for feature in ["transcript", "exon"] {
        gtf.push_str(&format!(
            "chrBulk\tsynthetic\t{feature}\t1\t{BULK}\t.\t+\t.\t{attributes} transcript_id \"BULK-201\"; transcript_biotype \"lncRNA\";\n"
        ));
    }
    std::fs::write(dir.join("big.gtf"), gtf).unwrap();
    std::fs::write(
        dir.join("genomes.yaml"),
        format!(
            "big:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n",
            dir.join("big.fa").display(),
            dir.join("big.gtf").display(),
            dir.join("idx").display()
        ),
    )
    .unwrap();
    let protocol = format!(
        r#"protocol scaled "design-level oligos against a reference of 1.2 Mb of transcripts"
reference big
targets {{
  gene UNIQ1
}}
site = windows(mrna(transcripts: all), length: 30 nt, step: 10 nt)
oligo under per design = "{UNDER}"
oligo over per design = "{OVER}"
oligo stale per design = "{STALE}" accept reference_hits "was needed at 14 nt"
oligo kept per design = "{KEPT}" accept reference_hits "binds BULK by design"
oligo probe = rc(site)
measure g = gc(site)
select {{
  take_evenly(5)
}}
emit probe
"#
    );
    std::fs::write(dir.join("p.upl"), protocol).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(&dir)
        .env("UPL_GENOMES", dir.join("genomes.yaml"))
        .args(["run", "p.upl", "-o", "out", "--no-report"])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr);
    assert!(matches!(out.status.code(), Some(0 | 3)), "{log}");
    let lines =
        |prefix: &str| -> Vec<&str> { log.lines().filter(|l| l.starts_with(prefix)).collect() };
    let bases = 23_551 + BULK;
    assert_eq!(upl_exec::reference_check::threshold(20, bases as u64), 15);

    // The line of the check: the size, the threshold, the count at it, the largest run.
    assert_eq!(
        lines("note: reference check of the "),
        ["note: reference check of the design-level oligos: 4 sequence(s) against reference `big` (28 transcript(s), 1,223,551 bases); threshold 15 nt (the shortest run, of 14 nt at least and of the whole sequence at most, that a random sequence of that length is expected to share with a reference of this size at most 0.05 times); 2 at or above it; largest shared run 20 nt (design-level oligo `kept`: transcript BULK-201, gene BULK, as written)"],
        "{log}"
    );
    // 16 nt is warned, with the threshold and why; 14 nt is not.
    let warned = lines("warning[W0610]");
    assert_eq!(warned.len(), 1, "{log}");
    assert!(
        warned[0].starts_with("warning[W0610]: design-level oligo `over` shares 16 nt with transcript BULK-201 (gene BULK, as written): ")
            && warned[0].contains("a run of 15 nt or more is reported for a sequence of 20 nt (the threshold grows with the reference: `big` has 1,223,551 transcript bases, and 15 nt is the shortest run, of at least 14 nt, that a random sequence of this length is expected to share with them at most 0.05 times; a shorter run is at chance level there; expression not weighed)"),
        "{}",
        warned[0]
    );
    // An accepted sequence: the count at the threshold, which the line names.
    assert_eq!(
        lines("note: reference hits accepted"),
        ["note: reference hits accepted: design-level oligo `kept` shares 15 nt or more with 1 transcript(s) of reference `big` (longest run 20 nt: transcript BULK-201, gene BULK, as written; the threshold is 15 nt for a sequence of 20 nt against the 1,223,551 transcript bases of this reference); accepted by `accept reference_hits` on oligo `kept`: \"binds BULK by design\""],
        "{log}"
    );
    // An acceptance of a run under the threshold accepts nothing.
    assert_eq!(
        lines("warning[W0611]"),
        ["warning[W0611]: `accept reference_hits` on oligo `stale` is unnecessary: none of its checked sequences shares 15 nt or more with a transcript of reference `big` (the longest shared run is 14 nt, of `stale`: under the threshold of 15 nt for a sequence of 20 nt against the 1,223,551 transcript bases of this reference, where a run that short is at chance level); remove the clause (reason given: \"was needed at 14 nt\")"],
        "{log}"
    );

    let summary: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("out/summary.json")).unwrap())
            .unwrap();
    let hit = |name: &str, run: u64, hits: u64, result: &str| {
        json!({"name": name, "length": 20, "threshold": 15, "longest_run": run, "hits": hits,
               "result": result, "transcript": "BULK-201", "gene": "BULK", "orientation": "as written"})
    };
    assert_eq!(
        summary["reference_check"],
        json!([{
            "checked": "design-level oligos",
            "reference": "big",
            "transcripts": 28,
            "transcript_bases": bases,
            "min_run": 14,
            "chance_level": 0.05,
            "at_or_above_threshold": 2,
            "largest_run": 20,
            "sequences": [
                hit("under", 14, 0, "below_threshold"),
                hit("over", 16, 1, "warned"),
                hit("stale", 14, 0, "below_threshold"),
                hit("kept", 20, 1, "accepted"),
            ],
        }])
    );
    assert_eq!(
        summary["accepted_reference_hits"],
        json!([{"name": "kept", "declaration": "oligo", "declared": "kept",
                "reason": "binds BULK by design", "hits": 1, "shared": 20, "max_shared": 15}])
    );
    let warnings = |code: &str| -> Vec<&Value> {
        summary["warnings"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|w| w["code"] == code)
            .collect()
    };
    assert_eq!(
        warnings("W0610"),
        [
            &json!({"code": "W0610", "sequence": "over", "max_shared": 15,
                 "hits": [{"transcript": "BULK-201", "gene": "BULK", "shared": 16, "orientation": "as written"}]})
        ]
    );
    assert_eq!(warnings("W0611").len(), 1);
    assert_eq!(warnings("W0611")[0]["declared"], "stale");
    let _ = std::fs::remove_dir_all(&dir);
}
