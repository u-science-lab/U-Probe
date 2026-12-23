//! `isoform_coverage` against the emitted oligos, looked at on the lowered plan when a UPL
//! file is read from disk (`upl.md` 13, check 48): an error with a `transcript` target
//! (`E0538`), a warning without one (`W0021`), nothing for a YAML protocol.

use std::path::PathBuf;
use upl_front::{load, Options};

const PROTOCOL: &str = r#"protocol p
reference hg38
targets {
  TARGETS
}
site = windows(mrna(), length: 30 nt, parts: [a 15 nt, b 15 nt])
oligo probe = OLIGO
select {
  spacing(2 nt)
  isoform_coverage()
}
emit probe
"#;

const TRANSCRIPTS: &str =
    "transcript one = \"ENST1\" of GENE1\n  transcript two = \"ENST2\" of GENE1";

/// `(code, is an error, text at the span)` of the diagnostics of the protocol read from a
/// file, and whether the file still has a protocol.
fn found(name: &str, targets: &str, oligo: &str) -> (Vec<(String, bool, String)>, bool) {
    let dir = std::env::temp_dir().join(format!("upl-front-isoform-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path: PathBuf = dir.join("p.upl");
    std::fs::write(
        &path,
        PROTOCOL.replace("TARGETS", targets).replace("OLIGO", oligo),
    )
    .unwrap();
    let source = load(&path, &Options::default()).unwrap();
    let diagnostics = source
        .checker()
        .iter()
        .map(|d| {
            (
                d.code.to_string(),
                d.is_error(),
                source.text[d.span.start..d.span.end].to_string(),
            )
        })
        .collect();
    let usable = source.protocol().is_some() && !source.has_errors();
    let _ = std::fs::remove_dir_all(&dir);
    (diagnostics, usable)
}

#[test]
fn oligos_the_step_reads_are_accepted() {
    for (i, oligo) in [
        "rc(site)",
        "\"ACGT\" + rc(site.a) + \"TT\" + rc(site.b)",
        "rc(site.b) + rc(site.a)",
        "site.a + rc(site.b)",
    ]
    .iter()
    .enumerate()
    {
        for (kind, targets) in [("t", TRANSCRIPTS), ("g", "gene GENE1")] {
            let (diagnostics, usable) = found(&format!("ok-{kind}{i}"), targets, oligo);
            assert!(diagnostics.is_empty(), "{oligo}: {diagnostics:?}");
            assert!(usable);
        }
    }
}

#[test]
fn an_oligo_the_step_cannot_read_is_an_error_with_a_transcript_target() {
    for (i, oligo) in [
        "rc(site)[1 .. 20]",
        "rc(site.a + site.b)[1 .. 20]",
        "rc(site.a + \"ACGT\" + site.b)",
        "reverse(site)",
        "site",
        "\"ACGTACGTACGTACGTACGT\"",
    ]
    .iter()
    .enumerate()
    {
        let (diagnostics, usable) = found(&format!("err{i}"), TRANSCRIPTS, oligo);
        let mut expected = vec![("E0538".to_string(), true, "isoform_coverage()".to_string())];
        if *oligo == "site" {
            // The one emitted oligo is a copy of the RNA (`upl.md` 18, D106).
            expected.insert(0, ("W0023".to_string(), false, "probe".to_string()));
        }
        assert_eq!(diagnostics, expected, "{oligo}");
        assert!(!usable, "{oligo}");
    }
}

/// `rc` of a concatenation of whole window parts binds what the parts bind
/// (`rc(site.a + site.b)` is `rc(site.b) + rc(site.a)`): read with a `transcript` target.
/// Without one the result of 0.7.0, which does not read it, is kept (`upl.md` D58).
#[test]
fn rc_of_concatenated_parts_is_read_with_a_transcript_target() {
    for (i, oligo) in [
        "rc(site.a + site.b)",
        "\"ACGT\" + rc(site.a + site.b) + \"TT\"",
        "rc(site.b + site.a)",
    ]
    .iter()
    .enumerate()
    {
        let (diagnostics, usable) = found(&format!("cat-t{i}"), TRANSCRIPTS, oligo);
        assert!(diagnostics.is_empty(), "{oligo}: {diagnostics:?}");
        assert!(usable);
        let (diagnostics, usable) = found(&format!("cat-g{i}"), "gene GENE1", oligo);
        assert_eq!(
            diagnostics,
            vec![("W0021".to_string(), false, "isoform_coverage()".to_string())],
            "{oligo}"
        );
        assert!(usable);
    }
}

#[test]
fn without_a_transcript_target_it_is_a_warning() {
    let (diagnostics, usable) = found("warn", "gene GENE1", "rc(site)[1 .. 20]");
    assert_eq!(
        diagnostics,
        vec![("W0021".to_string(), false, "isoform_coverage()".to_string())]
    );
    assert!(usable);
}
