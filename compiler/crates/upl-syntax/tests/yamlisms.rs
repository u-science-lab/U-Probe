//! Habits of the YAML protocol format written in a `.upl` file (`diagnostics.md`, "YAML
//! habits"): each one gets a diagnostic of its own at the offending token, with the UPL
//! spelling in the message, and no follow-up error for the same line.

use upl_syntax::diagnostic::render_text;
use upl_syntax::{parse, Diagnostic, Span};

/// The span of the `nth` (0-based) occurrence of `needle` in `src`.
fn nth_span(src: &str, needle: &str, nth: usize) -> Span {
    let (start, _) = src
        .match_indices(needle)
        .nth(nth)
        .unwrap_or_else(|| panic!("`{needle}` #{nth} not in source"));
    Span::new(start, start + needle.len())
}

/// Asserts that `src` yields exactly one diagnostic, with this code and span, whose message
/// shows the UPL spelling `upl`.
#[track_caller]
fn one(src: &str, code: &str, span: Span, upl: &str) -> Diagnostic {
    let diagnostics = parse(src).diagnostics;
    assert_eq!(
        diagnostics.len(),
        1,
        "expected one diagnostic, got {diagnostics:#?}"
    );
    let d = diagnostics.into_iter().next().unwrap();
    assert_eq!(
        (d.code, d.span),
        (code, span),
        "{d:#?}\nat `{}`",
        &src[d.span.start..d.span.end]
    );
    assert!(d.is_error());
    assert!(
        d.message.contains(&format!("`{upl}`")),
        "the message does not show `{upl}`: {}",
        d.message
    );
    d
}

/// Applies the fix of `d` to `src`.
#[track_caller]
fn fixed(src: &str, d: &Diagnostic) -> String {
    let fix = d.fix.as_ref().expect("the diagnostic has a fix");
    format!(
        "{}{}{}",
        &src[..fix.span.start],
        fix.replacement,
        &src[fix.span.end..]
    )
}

const TAIL: &str = "site = windows(mrna(), length: 30 nt)\noligo o = site\nemit o\n";

// ---- `key: value` where a declaration is expected (E0041) --------------------------------------

#[test]
fn keyword_with_a_colon() {
    let src = format!("protocol p\nreference: hg38\ntargets {{ gene A }}\n{TAIL}");
    let d = one(&src, "E0041", nth_span(&src, ":", 0), "reference hg38");
    // The fix deletes the colon, and the declaration is kept.
    assert!(parse(&fixed(&src, &d)).diagnostics.is_empty());
    assert_eq!(parse(&src).file.decls.len(), 5);
    let text = render_text(&[d], "p.upl", &src);
    assert!(
        text.contains("error[E0041]") && text.contains("fix: delete"),
        "{text}"
    );
}

#[test]
fn every_declaration_keyword_with_a_colon() {
    for (decl, upl) in [
        ("conditions: hyb(temperature: 37 C)", "conditions NAME(...)"),
        ("sample: liver(tpm: \"t.tsv\")", "sample NAME(...)"),
        ("part: a = site[1 .. 10]", "part NAME = EXPRESSION"),
        ("oligo: b = site", "oligo NAME = EXPRESSION"),
        ("measure: g = gc(o)", "measure NAME = function(...)"),
        ("require: gc(o) > 0.4", "require CONDITION"),
        ("select: { limit(3) }", "select { step(...) }"),
        ("summary: (report: none)", "summary(...)"),
        ("emit: o", "emit o"),
    ] {
        let src = format!("protocol p\n{decl}\n");
        let d = one(&src, "E0041", nth_span(&src, ":", 0), upl);
        assert!(parse(&fixed(&src, &d)).diagnostics.is_empty(), "{decl}");
    }
}

#[test]
fn site_with_a_colon() {
    let src = "protocol p\nsite: windows(mrna(), length: 30 nt)\nemit o\n";
    one(src, "E0041", nth_span(src, ":", 0), "site = windows(...)");
}

#[test]
fn name_key_in_place_of_the_protocol_header() {
    let src = format!("name: demo\nreference hg38\ntargets {{ gene A }}\n{TAIL}");
    one(&src, "E0041", nth_span(&src, "name", 0), "protocol demo");
    assert_eq!(parse(&src).file.decls.len(), 5);
}

#[test]
fn description_key() {
    let src = "protocol p\ndescription: \"A demo\"\nemit o\n";
    one(
        src,
        "E0041",
        nth_span(src, "description", 0),
        "protocol NAME \"A demo\"",
    );
}

#[test]
fn genome_key() {
    let src = format!("protocol p\ngenome: hg38\ntargets {{ gene A }}\n{TAIL}");
    one(&src, "E0041", nth_span(&src, "genome", 0), "reference hg38");
}

#[test]
fn targets_key_with_a_list() {
    let src = format!("protocol p\nreference hg38\ntargets:\n  - GAPDH\n  - \"HLA-A\"\n{TAIL}");
    one(
        &src,
        "E0041",
        nth_span(&src, ":", 0),
        "targets { gene GAPDH gene \"HLA-A\" }",
    );
    // The targets are kept, so that no "targets missing" follows.
    let file = parse(&src).file;
    assert_eq!(file.decls.len(), 5);
    assert!(upl_syntax::check_structure(&file).is_empty());

    // The same without indentation, and with entries that are no gene names.
    let src = "protocol p\ntargets:\n- GAPDH\n- chr19:1-500\n- probe1: ACGT\nemit o\n";
    one(
        src,
        "E0041",
        nth_span(src, ":", 0),
        "targets { gene GAPDH }",
    );
}

#[test]
fn section_keys_of_a_yaml_protocol() {
    for (yaml, upl) in [
        (
            "extracts:\n  target_region:\n    source: mRNA\n    length: 30\n",
            "site = windows(mrna(), length: 30 nt)",
        ),
        (
            "encoding:\n  GAPDH:\n    BC1: ACGT\n",
            "table NAME(column: seq) { ROW = [\"ACGT\"] }",
        ),
        (
            "probes:\n  main:\n    template: \"{a}\"\n    parts:\n      a:\n        expr: rc(target_region)\n",
            "oligo NAME = EXPRESSION",
        ),
        (
            "attributes:\n  gc:\n    target: main\n    type: gc_content\n",
            "measure NAME = function(...)",
        ),
        (
            "post_process:\n  filters:\n    gc:\n      condition: gc >= 0.4\n  remove_overlap:\n    location_interval: 0\n",
            "select { step(...) }",
        ),
        (
            "hybridization:\n  temperature: 37\n  sodium: 390\n",
            "conditions NAME(temperature: 37 C, sodium: 390 mM)",
        ),
        ("gene_expression:\n  file: tpm.tsv\n", "sample NAME(...)"),
        ("meta:\n  citations:\n    - doi\n", "from \"...\""),
    ] {
        // One diagnostic for the whole section; the declaration after it is parsed.
        let src = format!("protocol p\n{yaml}emit o\n");
        let key = yaml.split(':').next().unwrap();
        one(&src, "E0041", nth_span(&src, key, 0), upl);
        assert_eq!(parse(&src).file.decls.len(), 1, "{yaml}");
    }
}

#[test]
fn unknown_key_at_top_level() {
    let src = "protocol p\nstrand: sense\nemit o\n";
    one(src, "E0041", nth_span(src, "strand", 0), "reference NAME");
}

#[test]
fn a_whole_yaml_protocol_gives_one_diagnostic_per_section() {
    let src = "name: demo\ngenome: hg38\ntargets:\n  - GAPDH\nextracts:\n  target_region:\n    source: mRNA\n    length: 30\nprobes:\n  main:\n    template: \"{a}\"\nattributes:\n  gc:\n    type: gc_content\n";
    let diagnostics = parse(src).diagnostics;
    let codes: Vec<_> = diagnostics.iter().map(|d| d.code).collect();
    assert_eq!(codes, ["E0041"; 6], "{diagnostics:#?}");
}

// ---- `- item` (E0042) --------------------------------------------------------------------------

#[test]
fn list_item_at_top_level() {
    // One diagnostic for the list, at its first `-`.
    let src = "protocol p\n- GAPDH\n- ACTB\n- chr19:1-500\nemit o\n";
    one(src, "E0042", nth_span(src, "-", 0), "[a, b]");
    assert_eq!(parse(src).file.decls.len(), 1);
}

#[test]
fn list_item_in_a_targets_block() {
    let src = format!("protocol p\nreference hg38\ntargets {{\n  - GAPDH\n}}\n{TAIL}");
    let d = one(&src, "E0042", nth_span(&src, "-", 0), "gene GAPDH");
    assert!(parse(&fixed(&src, &d)).diagnostics.is_empty());
    assert!(upl_syntax::check_structure(&parse(&src).file).is_empty());
}

// ---- `#` comments (E0043) ----------------------------------------------------------------------

#[test]
fn hash_comment() {
    // The rest of the line is skipped: no error for the words of the comment.
    let src = format!("protocol p\n# the reference; see (Smith 2020)\nreference hg38 # GRCh38\ntargets {{ gene A }}\n{TAIL}");
    let diagnostics = parse(&src).diagnostics;
    let found: Vec<_> = diagnostics.iter().map(|d| (d.code, d.span)).collect();
    assert_eq!(
        found,
        [
            ("E0043", nth_span(&src, "#", 0)),
            ("E0043", nth_span(&src, "#", 1))
        ],
        "{diagnostics:#?}"
    );
    for d in &diagnostics {
        assert!(d.message.contains("`//`"), "{}", d.message);
        assert_eq!(d.fix.as_ref().unwrap().replacement, "//");
    }
    let repaired = src.replace('#', "//");
    assert!(parse(&repaired).diagnostics.is_empty());
    // A `#` inside a string is text.
    let src = format!("protocol p \"probe #1\"\nreference hg38\ntargets {{ gene A }}\n{TAIL}");
    assert!(parse(&src).diagnostics.is_empty());
}

// ---- quoted keys (E0044) -----------------------------------------------------------------------

#[test]
fn quoted_key_at_top_level() {
    let src = "protocol p\n\"genome\": \"hg38\"\nemit o\n";
    one(
        src,
        "E0044",
        nth_span(src, "\"genome\"", 0),
        "reference \"hg38\"",
    );
    let src = "\"name\": \"demo\"\nemit o\n";
    one(src, "E0044", nth_span(src, "\"name\"", 0), "protocol NAME");
}

#[test]
fn quoted_argument_name() {
    let src = "protocol p\nconditions hyb(\"temperature\": 37 C, sodium: 390 mM)\n";
    let d = one(
        src,
        "E0044",
        nth_span(src, "\"temperature\"", 0),
        "temperature: ...",
    );
    assert!(parse(&fixed(src, &d)).diagnostics.is_empty());
    // The argument is kept under its name.
    assert_eq!(parse(src).file.decls.len(), 1);
}

// ---- booleans (E0045) --------------------------------------------------------------------------

#[test]
fn yaml_boolean_as_an_argument() {
    for (word, upl) in [
        ("True", "true"),
        ("False", "false"),
        ("yes", "true"),
        ("No", "false"),
    ] {
        let src = format!("protocol p\nsummary(report: none, embed_raw: {word})\n");
        let d = one(&src, "E0045", nth_span(&src, word, 0), upl);
        assert!(parse(&fixed(&src, &d)).diagnostics.is_empty());
    }
    // `true` and `false` are the UPL words, and `yes` is a name like any other elsewhere.
    let src = "protocol p\nsummary(embed_raw: true)\npart yes = site\noligo o = yes + no\n";
    assert!(parse(src).diagnostics.is_empty());
}

#[test]
fn step_switched_with_true_or_false() {
    // YAML: `remove_overlap: true`, `enabled: false`. The step keyword is expected.
    let src = "protocol p\nselect {\n  remove_overlap: true\n  limit(3)\n  equal_space: false\n}\nemit o\n";
    let diagnostics = parse(src).diagnostics;
    let found: Vec<_> = diagnostics.iter().map(|d| (d.code, d.span)).collect();
    assert_eq!(
        found,
        [
            ("E0045", nth_span(src, "true", 0)),
            ("E0045", nth_span(src, "false", 0))
        ],
        "{diagnostics:#?}"
    );
    assert!(diagnostics[0].message.contains("`remove_overlap(...)`"));
    // The step between the two is kept.
    assert_eq!(parse(src).file.decls.len(), 2);
}

// ---- unchanged behaviour -----------------------------------------------------------------------

#[test]
fn text_that_is_no_yaml_habit_keeps_its_code() {
    let src = "protocol p\nfoo bar\nemit o\n";
    assert_eq!(parse(src).diagnostics[0].code, "E0012");
    let src = "foo\nemit o\n";
    assert_eq!(parse(src).diagnostics[0].code, "E0011");
    // A keyword as an argument name is still `E0013`.
    let src = "protocol p\nconditions hyb(table: 3)\n";
    assert_eq!(parse(src).diagnostics[0].code, "E0013");
}
