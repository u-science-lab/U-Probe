//! The codebook in the reports of `run` (`compiler/spec/encoding.md` 8): a MERFISH protocol
//! on the test reference `offt` writes a workbook with the sheets `codebook` and `imaging`
//! and an HTML report with a Codebook section; a protocol without a codebook writes neither.

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-enc-{}-{name}", std::process::id()));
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
    dir
}

fn run(dir: &Path, protocol: &str) {
    std::fs::write(dir.join("p.upl"), protocol).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(dir)
        .env("UPL_GENOMES", dir.join("genomes.yaml"))
        .args(["run", "p.upl", "-o", "out", "--report"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

/// The XML parts of a workbook.
fn parts(path: &Path) -> BTreeMap<String, String> {
    let bytes = std::fs::read(path).unwrap();
    let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).expect("a zip file");
    let mut out = BTreeMap::new();
    for i in 0..zip.len() {
        let mut file = zip.by_index(i).unwrap();
        let mut text = String::new();
        if file.read_to_string(&mut text).is_ok() {
            out.insert(file.name().unwrap().to_string(), text);
        }
    }
    out
}

const MERFISH: &str = r#"protocol mer "MERFISH on the test reference"
import merfish_moffitt2016 from "std:encoding"
reference offt
targets {
  gene UNIQ1
  gene UNIQ2
  gene PARA1
}
codebook code(binary(bits: 16, weight: 4, distance: 4), readouts: merfish_moffitt2016) from "test"
imaging two(rounds: 8, channels: ["Cy5", "Alexa750"], map: sequential)
experiment { image code with two }
site = windows(mrna(transcripts: all), length: 30 nt, step: 32 nt)
oligo probe = "A" + rc(code.readout(index + 1)) + rc(site) + rc(code.readout(index + 2))
measure g = gc(site)
select {
  take_evenly(10)
}
emit probe
"#;

const PLAIN: &str = r#"protocol plain "no codebook"
reference offt
targets {
  gene UNIQ1
}
site = windows(mrna(transcripts: all), length: 30 nt, step: 32 nt)
oligo probe = "TTTT" + rc(site)
measure g = gc(site)
select {
  take_evenly(10)
}
emit probe
"#;

#[test]
fn the_codebook_is_in_the_workbook_and_the_report() {
    let dir = scratch("merfish");
    run(&dir, MERFISH);
    let out = dir.join("out");
    let book = parts(&out.join("mer.xlsx"));
    let workbook = &book["xl/workbook.xml"];
    for sheet in ["Probes", "codebook", "imaging"] {
        assert!(
            workbook.contains(&format!("name=\"{sheet}\"")),
            "{workbook}"
        );
    }
    let strings = book
        .get("xl/sharedStrings.xml")
        .cloned()
        .unwrap_or_default();
    // The codebook sheet: the header of `mer.codebook.tsv`, the targets and the blanks.
    for text in [
        "target", "word", "slots", "readouts", "flags", "UNIQ1", "PARA1", "blank",
    ] {
        assert!(strings.contains(&format!(">{text}<")), "{text}");
    }
    // The imaging sheet: the header of `mer.rounds.tsv` and the channels.
    for text in ["round", "readout_probe", "Cy5", "Alexa750"] {
        assert!(strings.contains(&format!(">{text}<")), "{text}");
    }
    // Every row of the TSV files is a row of its sheet (the header included).
    let codebook = std::fs::read_to_string(out.join("mer.codebook.tsv")).unwrap();
    let rounds = std::fs::read_to_string(out.join("mer.rounds.tsv")).unwrap();
    let rows = |xml: &str| xml.matches("<row ").count();
    assert_eq!(
        rows(&book["xl/worksheets/sheet2.xml"]),
        codebook.lines().count()
    );
    assert_eq!(
        rows(&book["xl/worksheets/sheet3.xml"]),
        rounds.lines().count()
    );
    // The raw workbook (none here) and the report.
    let html = std::fs::read_to_string(out.join("mer_report.html")).unwrap();
    assert!(html.contains("<section class=\"panel\" id=\"codebook\">"));
    assert!(html.contains("<h2>Codebook</h2>"));
    for text in [
        "Construction",
        "Assignment",
        "Max load",
        "Spots per round",
        "UNIQ2",
    ] {
        assert!(html.contains(text), "{text}");
    }
    // summary.json still has the encoding section.
    let summary: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["encoding"]["targets"].as_array().unwrap().len(), 3);
    assert!(summary["encoding"].get("tables").is_none());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn without_a_codebook_the_reports_have_no_codebook() {
    let dir = scratch("plain");
    run(&dir, PLAIN);
    let out = dir.join("out");
    let book = parts(&out.join("plain.xlsx"));
    let workbook = &book["xl/workbook.xml"];
    assert!(!workbook.contains("name=\"codebook\""));
    assert!(!workbook.contains("name=\"imaging\""));
    let html = std::fs::read_to_string(out.join("plain_report.html")).unwrap();
    assert!(!html.contains("id=\"codebook\""));
    let _ = std::fs::remove_dir_all(&dir);
}
