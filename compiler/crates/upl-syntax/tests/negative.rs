//! Invalid sources: the diagnostic code and span each one must produce, error recovery,
//! rendering, and inputs that must not crash the parser.

use upl_syntax::diagnostic::{render_text, to_json};
use upl_syntax::{check_structure, format, parse, Diagnostic, Span};

/// The span of the `nth` (0-based) occurrence of `needle` in `src`.
fn nth_span(src: &str, needle: &str, nth: usize) -> Span {
    let (start, _) = src
        .match_indices(needle)
        .nth(nth)
        .unwrap_or_else(|| panic!("`{needle}` #{nth} not in source"));
    Span::new(start, start + needle.len())
}

fn eof(src: &str) -> Span {
    Span::at(src.len())
}

fn codes_of(diagnostics: &[Diagnostic]) -> Vec<&'static str> {
    diagnostics.iter().map(|d| d.code).collect()
}

/// Asserts that `src` yields exactly one diagnostic, with this code and span.
#[track_caller]
fn one(src: &str, code: &str, span: Span) -> Diagnostic {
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
    assert!(format(src).is_err(), "a file with errors is not formatted");
    d
}

/// `one` with the span given as the first occurrence of `needle`.
#[track_caller]
fn at(src: &str, code: &str, needle: &str) -> Diagnostic {
    one(src, code, nth_span(src, needle, 0))
}

// ---- lexical -------------------------------------------------------------------------------------

#[test]
fn unterminated_string() {
    let src = "protocol p\nreference \"hg38\nemit a\n";
    at(src, "E0002", "\"hg38");
}

#[test]
fn unterminated_string_at_end_of_file() {
    let src = "protocol p \"half";
    at(src, "E0002", "\"half");
}

#[test]
fn invalid_escape() {
    let src = "protocol p \"tab\\tseparated\"\n";
    let d = at(src, "E0003", "\\t");
    assert_eq!(d.fix.unwrap().replacement, "\\\\");
}

#[test]
fn unexpected_character() {
    let src = "protocol p\nreference hg38;\n";
    at(src, "E0001", ";");
}

#[test]
fn block_comment_is_not_a_comment() {
    let src = "protocol p\n/ reference hg38\n";
    let diagnostics = parse(src).diagnostics;
    // `/` is the division of a `measure` expression (`upl.md` section 22), so a lone one
    // is a misplaced token; the message still names the comment syntax.
    assert_eq!(
        (diagnostics[0].code, diagnostics[0].span),
        ("E0012", nth_span(src, "/", 0))
    );
    assert!(diagnostics[0].message.contains("comments start with `//`"));
    let src = "protocol p
/* reference hg38 */
";
    let diagnostics = parse(src).diagnostics;
    assert_eq!(diagnostics[0].code, "E0012");
    assert!(diagnostics[0].message.contains("comments start with `//`"));
}

#[test]
fn percent_without_a_number() {
    let src = "protocol p\nconditions hyb(formamide: %)\n";
    let diagnostics = parse(src).diagnostics;
    assert_eq!(
        (diagnostics[0].code, diagnostics[0].span),
        ("E0001", nth_span(src, "%", 0))
    );
}

#[test]
fn non_ascii_outside_a_string() {
    let src = "protocol p\nconditions hyb(probe: 5 \u{b5}M)\n";
    let diagnostics = parse(src).diagnostics;
    assert_eq!(
        (diagnostics[0].code, diagnostics[0].span),
        ("E0004", nth_span(src, "\u{b5}", 0))
    );
    // Inside a string it is fine.
    assert!(parse("protocol p \"5 \u{b5}M probe\"\n")
        .diagnostics
        .is_empty());
}

#[test]
fn non_ascii_in_a_comment() {
    let src = "protocol p // 5'\u{2192}3'\n";
    at(src, "E0004", "\u{2192}");
}

#[test]
fn unknown_unit() {
    let src = "protocol p\nconditions hyb(temperature: 310 K, sodium: 390 mM)\n";
    let d = at(src, "E0005", "K");
    assert!(d.fix.is_none());
}

#[test]
fn unknown_unit_with_fix() {
    let src = "protocol p\nconditions hyb(temperature: 37 c)\n";
    let d = one(src, "E0005", nth_span(src, "c", 2));
    assert_eq!(d.fix.unwrap().replacement, "C");
    let src = "protocol p\nsite = windows(literal(), length: 20bp)\n";
    let d = at(src, "E0005", "bp");
    assert_eq!(d.fix.unwrap().replacement, "nt");
}

// ---- syntax --------------------------------------------------------------------------------------

#[test]
fn missing_equals() {
    let src = "protocol p\npart probe rc(site)\n";
    let d = at(src, "E0010", "rc");
    let fix = d.fix.unwrap();
    assert_eq!(
        (fix.span, fix.replacement.as_str()),
        (Span::at(src.find("rc").unwrap()), "= ")
    );
}

#[test]
fn missing_equals_in_site() {
    let src = "protocol p\nsite = windows(literal(), length: 20 nt)\nmeasure g gc(site)\n";
    at(src, "E0010", "gc");
}

#[test]
fn single_equals_in_a_condition() {
    let src = "protocol p\nrequire sites = 1\n";
    let d = at(src, "E0010", "=");
    assert_eq!(d.fix.unwrap().replacement, "==");
}

#[test]
fn from_needs_a_string() {
    let src = "protocol p\nreference hg38 from ucsc\n";
    at(src, "E0010", "ucsc");
}

#[test]
fn emit_list_ends_with_a_comma() {
    let src = "protocol p\nemit a,";
    one(src, "E0010", eof(src));
}

#[test]
fn select_step_must_be_a_call() {
    let src = "protocol p\nselect {\n  spacing\n}\n";
    at(src, "E0010", "}");
}

#[test]
fn missing_protocol_header() {
    let src = "reference hg38\n";
    at(src, "E0011", "reference");
    let empty = "// nothing here\n";
    one(empty, "E0011", eof(empty));
}

#[test]
fn expected_a_declaration() {
    let src = "protocol p\nreference hg38 mm10\nemit a\n";
    at(src, "E0012", "mm10");
}

#[test]
fn keyword_used_as_a_name() {
    let src = "protocol p\npart gene = rc(site)\n";
    at(src, "E0013", "gene");
    let src = "protocol p\nmeasure in = gc(site)\n";
    at(src, "E0013", "in");
}

#[test]
fn keyword_used_as_an_argument_name() {
    let src = "protocol p\nsample s(table: \"quant.sf\")\n";
    at(src, "E0013", "table");
}

#[test]
fn unbalanced_braces() {
    let src = "protocol p\ntargets {\n  gene GAPDH\nreference hg38\n";
    let d = at(src, "E0014", "reference");
    assert_eq!(d.labels.len(), 1);
    assert_eq!(d.labels[0].span, nth_span(src, "{", 0));
}

#[test]
fn unclosed_select_block_at_end_of_file() {
    let src = "protocol p\nselect {\n  spacing(0 nt)\n";
    let d = one(src, "E0014", eof(src));
    assert_eq!(d.labels[0].span, nth_span(src, "{", 0));
}

#[test]
fn unclosed_parenthesis() {
    let src = "protocol p\nmeasure g = gc(site\nemit a\n";
    let d = at(src, "E0014", "emit");
    assert_eq!(d.labels[0].span, nth_span(src, "(", 0));
}

#[test]
fn mismatched_closing_delimiter() {
    let src = "protocol p\nsummary(columns: [a, b)\n";
    let d = at(src, "E0014", ")");
    assert_eq!(d.labels[0].span, nth_span(src, "[", 0));
}

#[test]
fn unclosed_slice() {
    let src = "protocol p\npart x = site[1 .. 13\n";
    one(src, "E0014", eof(src));
}

#[test]
fn expected_an_expression() {
    let src = "protocol p\npart x =\nemit x\n";
    at(src, "E0015", "emit");
    let src = "protocol p\npart x = a + + b\n";
    one(src, "E0015", nth_span(src, "+", 1));
}

#[test]
fn keyword_used_as_an_enumeration_word() {
    let src = "protocol p\nsample s(file: \"q.tsv\", level: gene)\n";
    at(src, "E0015", "gene");
}

#[test]
fn trailing_comma() {
    let src = "protocol p\nsummary(columns: [a, b,], report: rna)\n";
    let d = one(src, "E0016", nth_span(src, ",", 1));
    assert_eq!(d.fix.unwrap().replacement, "");
    let src = "protocol p\nmeasure g = gc(site,)\n";
    at(src, "E0016", ",");
}

#[test]
fn positional_argument_after_a_named_one() {
    let src = "protocol p\nmeasure t = tm(at: hyb, probe)\n";
    let d = at(src, "E0017", "probe");
    assert_eq!(d.labels[0].span, nth_span(src, "at: hyb", 0));
}

#[test]
fn empty_blocks() {
    let src = "protocol p\ntargets { }\n";
    at(src, "E0018", "{ }");
    let src = "protocol p\ntable t(a: seq) {\n}\n";
    at(src, "E0018", "{\n}");
    let src = "protocol p\ntable t() { x = [\"A\"] }\n";
    at(src, "E0018", "()");
    // `select` may be empty.
    assert!(parse("protocol p\nselect { }\n").diagnostics.is_empty());
}

#[test]
fn range_without_an_end() {
    let src = "protocol p\nrequire tm in 35 C ..\nemit a\n";
    at(src, "E0019", "emit");
    let src = "protocol p\nsite = windows(literal(), length: 20 nt ..)\n";
    one(src, "E0019", nth_span(src, ")", 1));
}

#[test]
fn range_without_a_start() {
    let src = "protocol p\npart x = site[.. 13]\n";
    at(src, "E0019", "..");
}

#[test]
fn chained_range() {
    let src = "protocol p\nsite = windows(literal(), length: 1 nt .. 2 nt .. 3 nt)\n";
    one(src, "E0019", nth_span(src, "..", 1));
}

#[test]
fn in_without_a_range() {
    let src = "protocol p\nrequire tm in 35 C\n";
    one(src, "E0019", eof(src));
}

#[test]
fn part_length_range_needs_a_length() {
    let src = "protocol p\nsite = windows(literal(), parts: [gap 0 nt .. 5, arm 20 nt])\n";
    at(src, "E0019", "5");
}

#[test]
fn expected_a_name() {
    let src = "protocol p\nreference 38\n";
    at(src, "E0020", "38");
    let src = "protocol p\ntargets {\n  gene\n}\n";
    at(src, "E0020", "}");
}

#[test]
fn nesting_too_deep() {
    let src = format!(
        "protocol p\npart x = {}a{}\n",
        "(".repeat(200),
        ")".repeat(200)
    );
    let diagnostics = parse(&src).diagnostics;
    assert_eq!(codes_of(&diagnostics), ["E0021"]);
    let chain = format!("protocol p\npart x = a{}\n", " + a".repeat(300));
    assert_eq!(codes_of(&parse(&chain).diagnostics), ["E0021"]);
    let ok = format!("protocol p\npart x = a{}\n", " + a".repeat(200));
    assert!(parse(&ok).diagnostics.is_empty());
}

#[test]
fn unknown_column_type() {
    let src = "protocol p\ntable t(a: string) {\n  x = [\"A\"]\n}\n";
    at(src, "E0022", "string");
}

#[test]
fn invalid_table_cell() {
    let src = "protocol p\ntable t(a: seq) {\n  x = [ACGT]\n}\n";
    at(src, "E0023", "ACGT");
    let src = "protocol p\ntable t(a: int) {\n  x = [5 nt]\n}\n";
    at(src, "E0023", "5 nt");
}

#[test]
fn repeated_protocol_header() {
    let src = "protocol p\nreference hg38\nprotocol q\n";
    one(src, "E0024", nth_span(src, "protocol", 1));
}

// ---- recovery ------------------------------------------------------------------------------------

#[test]
fn recovery_reports_every_broken_declaration() {
    let src = "\
protocol p
reference
targets {
  gene GAPDH
}
part a rc(site)
part b = rc(site)
measure g = gc(site
require g in 0.4
emit a
";
    let parsed = parse(src);
    let found: Vec<_> = parsed
        .diagnostics
        .iter()
        .map(|d| (d.code, d.span))
        .collect();
    assert_eq!(
        found,
        [
            ("E0013", nth_span(src, "targets", 0)),
            ("E0010", nth_span(src, "rc", 0)),
            ("E0014", nth_span(src, "require", 0)),
            ("E0019", nth_span(src, "emit", 0)),
        ]
    );
    // The declarations between the errors are still in the tree.
    let kept: Vec<_> = parsed.file.decls.iter().map(|d| d.kind.keyword()).collect();
    assert_eq!(kept, ["targets", "part", "emit"]);
}

#[test]
fn recovery_inside_blocks() {
    let src = "\
protocol p
targets {
  gene
  gene GAPDH with
  region \"chr1:1-100\"
}
table t(a: seq, b: int) {
  r1 = [\"ACGT\", x]
  r2 = [\"ACGT\", 2]
  r3 [\"ACGT\", 3]
}
select {
  spacing(0 nt
  order(g ascending)
}
emit 5
";
    let parsed = parse(src);
    let found: Vec<_> = parsed
        .diagnostics
        .iter()
        .map(|d| (d.code, d.span))
        .collect();
    assert_eq!(
        found,
        [
            ("E0013", nth_span(src, "gene", 1)),
            ("E0013", nth_span(src, "region", 0)),
            ("E0023", nth_span(src, "x", 0)),
            ("E0010", nth_span(src, "[", 2)),
            ("E0010", nth_span(src, "order", 0)),
            ("E0010", nth_span(src, "5", 0)),
        ]
    );
    let kept: Vec<_> = parsed.file.decls.iter().map(|d| d.kind.keyword()).collect();
    assert_eq!(kept, ["targets", "table", "select"]);
    let upl_syntax::ast::DeclKind::Table(table) = &parsed.file.decls[1].kind else {
        panic!("table expected");
    };
    assert_eq!(table.rows.len(), 1);
    assert_eq!(table.rows[0].name.text(), "r2");
}

// ---- file structure ------------------------------------------------------------------------------

#[test]
fn structure_required_and_single_declarations() {
    let src = "protocol p\nreference hg38\nreference mm10\ntargets {\n  gene A\n}\n";
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty());
    let found: Vec<_> = check_structure(&parsed.file)
        .iter()
        .map(|d| (d.code, d.span))
        .collect();
    assert_eq!(
        found,
        [
            ("E0030", nth_span(src, "p", 1)),
            ("E0030", nth_span(src, "p", 1)),
            ("E0031", nth_span(src, "reference", 1)),
        ]
    );
}

// ---- rendering -----------------------------------------------------------------------------------

#[test]
fn text_rendering() {
    let src = "protocol p\ntargets {\n  gene GAPDH\nreference hg38\n";
    let diagnostics = parse(src).diagnostics;
    let text = render_text(&diagnostics, "demo.upl", src);
    let expected = "\
error[E0014]: unclosed `{`: expected a target or `}`, found keyword `reference`
  --> demo.upl:4:1
   |
 4 | reference hg38
   | ^^^^^^^^^
  note: demo.upl:2:9: the `{` opened here is not closed
   |
 2 | targets {
   |         -

";
    assert_eq!(text, expected);
}

#[test]
fn json_rendering() {
    let src = "protocol p\npart probe rc(site)\n";
    let diagnostics = parse(src).diagnostics;
    let json = to_json(&diagnostics, "demo.upl", src);
    let d = &json[0];
    assert_eq!(d["code"], "E0010");
    assert_eq!(d["severity"], "error");
    assert_eq!(d["file"], "demo.upl");
    assert_eq!(d["span"]["start"], 22);
    assert_eq!(d["span"]["from"]["line"], 2);
    assert_eq!(d["span"]["from"]["column"], 12);
    assert_eq!(d["fix"]["replacement"], "= ");
    // The type itself is serialisable too.
    let direct = serde_json::to_value(&diagnostics).unwrap();
    assert_eq!(direct[0]["span"]["start"], 22);
}

// ---- inputs that must not crash ------------------------------------------------------------------

#[test]
fn hostile_inputs_do_not_panic() {
    let deep = "(".repeat(50_000);
    let brackets = format!("protocol p\nsummary(columns: {})\n", "[".repeat(50_000));
    let cells = format!(
        "protocol p\ntable t(a: seq) {{ x = {} }}\n",
        "[".repeat(50_000)
    );
    let conds = format!("protocol p\nrequire {} a\n", "not (".repeat(50_000));
    let suffixes = format!("protocol p\npart x = a{}\n", ".b[1]".repeat(50_000));
    let inputs = [
        "",
        "\u{feff}protocol p",
        "protocol",
        "protocol p \"",
        "\"\\",
        "protocol p\nsite",
        "protocol p\nsite =",
        "protocol p\nemit",
        "protocol p\n}}}}))))]]]]",
        "protocol p\ntargets { { { {",
        "protocol p\ntable t(a: seq[) { }",
        "protocol p\nrequire not not not",
        "protocol p\npart x = 1e 5 .. .. -",
        "protocol p\npart x = 12345678901234567890123456789012345678901234567890 kcal/mol/mol",
        "protocol p\r\nreference hg38\r\n// c\r\n",
        "protocol p // \u{1F9EC}\nreference \u{4eba}\n",
        deep.as_str(),
        brackets.as_str(),
        cells.as_str(),
        conds.as_str(),
        suffixes.as_str(),
    ];
    for src in inputs {
        let parsed = parse(src);
        let _ = check_structure(&parsed.file);
        let _ = render_text(&parsed.diagnostics, "x.upl", src);
        let _ = to_json(&parsed.diagnostics, "x.upl", src);
        let _ = format(src);
    }
}
