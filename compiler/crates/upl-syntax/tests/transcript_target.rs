//! `transcript NAME = "ID" of GENE` in `targets { }` (`spec/upl.md` 5.1): the contextual
//! words `transcript` and `of`.

use upl_syntax::ast::{DeclKind, TargetKind};
use upl_syntax::{format, parse};

const SRC: &str = "protocol p

targets {
  transcript RAC1_incl = \"ENST00000356142\" of RAC1 with isoform A
  transcript \"RAC1-skip\" = \"ENST00000348035.9\" of \"RAC1\" from \"Ensembl 113\"
  gene GAPDH with isoform C not encoded
}
";

/// `(name, id, gene)` of the transcript targets of `src`, which must parse.
fn transcripts(src: &str) -> Vec<(String, String, String)> {
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    parsed
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Targets(t) => Some(&t.targets),
            _ => None,
        })
        .flatten()
        .filter_map(|t| match &t.kind {
            TargetKind::Transcript { name, id, gene } => Some((
                name.text().to_string(),
                id.value.clone(),
                gene.text().to_string(),
            )),
            _ => None,
        })
        .collect()
}

#[test]
fn a_transcript_target_is_parsed_and_survives_the_formatter() {
    let found = transcripts(SRC);
    let expected = [
        ("RAC1_incl", "ENST00000356142", "RAC1"),
        ("RAC1-skip", "ENST00000348035.9", "RAC1"),
    ];
    assert_eq!(found.len(), expected.len());
    for ((name, id, gene), want) in found.iter().zip(expected) {
        assert_eq!((name.as_str(), id.as_str(), gene.as_str()), want);
    }
    assert_eq!(format(SRC).unwrap(), SRC);
    // Layout does not matter, and the formatter is idempotent.
    let messy = SRC
        .replace(
            " = \"ENST00000356142\" of RAC1",
            "=\"ENST00000356142\"\n   of   RAC1",
        )
        .replace("  transcript \"RAC1-skip\"", "transcript\n\"RAC1-skip\"");
    assert_eq!(transcripts(&messy), found);
    assert_eq!(format(&messy).unwrap(), SRC);
}

#[test]
fn transcript_and_of_are_not_reserved() {
    // A target, a table, a row and a gene may be called `transcript` or `of`; a row called
    // `transcript` does not start the next target.
    let src = "protocol p

targets {
  sequence transcript = \"ACGT\" with of transcript
  gene of with of of
  transcript transcript = \"T1\" of of with of transcript
  gene transcript2
}

table of(transcript: seq) shared {
  transcript = [\"ACGT\"]
  of = [\"ACGT\"]
}
";
    assert_eq!(
        transcripts(src),
        vec![("transcript".to_string(), "T1".to_string(), "of".to_string())]
    );
    assert_eq!(format(src).unwrap(), src);
}

#[test]
fn the_gene_is_required() {
    for (src, found) in [
        (
            "protocol p\ntargets { transcript a = \"T1\" with t r }\n",
            "with",
        ),
        ("protocol p\ntargets { transcript a = \"T1\" }\n", "}"),
        (
            "protocol p\ntargets { transcript a = \"T1\" in RAC1 }\n",
            "in",
        ),
    ] {
        let diagnostics = parse(src).diagnostics;
        assert_eq!(diagnostics.len(), 1, "{src}: {diagnostics:#?}");
        let d = &diagnostics[0];
        assert_eq!(d.code, "E0010", "{src}");
        assert!(d.message.contains("`of GENE`"), "{}", d.message);
        assert_eq!(&src[d.span.start..d.span.end], found, "{src}");
    }
}

#[test]
fn a_transcript_target_needs_a_name_and_an_id_string() {
    for (src, code) in [
        // The id without a name (the illustration `transcript "ENST..."`).
        (
            "protocol p\ntargets { transcript \"T1\" of RAC1 }\n",
            "E0010",
        ),
        // A bare id.
        (
            "protocol p\ntargets { transcript a = T1 of RAC1 }\n",
            "E0010",
        ),
        (
            "protocol p\ntargets { transcript a = \"T1\" of }\n",
            "E0020",
        ),
    ] {
        let diagnostics = parse(src).diagnostics;
        assert!(
            diagnostics.iter().any(|d| d.code == code),
            "{src}: {diagnostics:#?}"
        );
    }
}

#[test]
fn recovery_resumes_at_the_next_target() {
    let src = "protocol p\ntargets {\n  transcript a = \"T1\"\n  transcript b = \"T2\" of G\n}\n";
    let parsed = parse(src);
    assert_eq!(parsed.diagnostics.len(), 1, "{:#?}", parsed.diagnostics);
    let kept: Vec<_> = parsed
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Targets(t) => Some(t.targets.len()),
            _ => None,
        })
        .collect();
    assert_eq!(kept, vec![1]);
}

#[test]
fn another_identifier_where_a_target_starts_is_still_an_error() {
    let diagnostics = parse("protocol p\ntargets { isoform a = \"T1\" of G }\n").diagnostics;
    assert!(diagnostics
        .iter()
        .any(|d| d.code == "E0010" && d.message.contains("`transcript`")));
}
