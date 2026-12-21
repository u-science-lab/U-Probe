//! `accept reference_hits "reason"` (`compiler/spec/upl.md` 21.8): the clause parses where an
//! `oligo` or a `table` ends, formats to its canonical form and back, and its two words stay
//! ordinary names everywhere else.

use upl_syntax::ast::DeclKind;
use upl_syntax::format;

const SRC: &str = "protocol p
targets { sequence t = \"ACGTACGTACGTACGTACGT\" with accept reference_hits }
table accept(reference_hits: seq, accept: seq) { reference_hits = [\"ACGT\", \"ACGT\"] }
table amp(arm: seq) { B1 = [\"ACGTACGTAC\"] }   accept   reference_hits \"published, used as published\" from \"a paper\"
table gen = orthogonal(count: 2, length: 20 nt) as readout accept reference_hits \"generated\"
site = windows(literal(), length: 10 nt)
part reference_hits = \"AC\"
oligo anchor per design = repeat(\"T\", 30) accept reference_hits \"binds poly(A) by design\"
oligo bridge per design = accept.accept + reference_hits accept reference_hits \"reads both names\" from \"x\" from \"y\"
oligo plain per design = accept.reference_hits
oligo probe = rc(site) + accept.accept
emit probe
";

fn accepted(src: &str) -> Vec<(String, Option<String>)> {
    let parsed = upl_syntax::parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    parsed
        .file
        .decls
        .iter()
        .filter_map(|d| {
            let name = match &d.kind {
                DeclKind::Oligo(o) | DeclKind::Part(o) => &o.name.name,
                DeclKind::Table(t) => &t.name.name,
                _ => return None,
            };
            let reason = d.kind.accept().map(|a| a.reason.value.clone());
            Some((name.clone(), reason))
        })
        .collect()
}

#[test]
fn the_clause_parses_and_its_words_are_not_reserved() {
    let found = accepted(SRC);
    let reason = |name: &str| found.iter().find(|(n, _)| n == name).unwrap().1.clone();
    assert_eq!(reason("accept"), None);
    assert_eq!(
        reason("amp").as_deref(),
        Some("published, used as published")
    );
    assert_eq!(reason("gen").as_deref(), Some("generated"));
    assert_eq!(reason("reference_hits"), None);
    assert_eq!(reason("anchor").as_deref(), Some("binds poly(A) by design"));
    assert_eq!(reason("bridge").as_deref(), Some("reads both names"));
    assert_eq!(reason("plain"), None);
    assert_eq!(reason("probe"), None);
}

#[test]
fn the_clause_covers_the_span_and_keeps_from() {
    let parsed = upl_syntax::parse(SRC);
    let bridge = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Oligo(o) if o.name.name == "bridge" => Some(o),
            _ => None,
        })
        .unwrap();
    let a = bridge.accept.as_ref().unwrap();
    assert_eq!(
        &SRC[a.span.start..a.span.end],
        "accept reference_hits \"reads both names\""
    );
    assert_eq!(bridge.from.len(), 2);
}

#[test]
fn canonical_form_and_round_trip() {
    let formatted = format(SRC).unwrap();
    for line in [
        "} accept reference_hits \"published, used as published\" from \"a paper\"",
        "table gen = orthogonal(count: 2, length: 20 nt) as readout accept reference_hits \"generated\"",
        "oligo anchor per design = repeat(\"T\", 30) accept reference_hits \"binds poly(A) by design\"",
        "oligo plain per design = accept.reference_hits",
    ] {
        assert!(
            formatted.lines().any(|l| l == line),
            "{line}\n---\n{formatted}"
        );
    }
    // The clause and two `from` do not fit on the line of `bridge`: a continuation line.
    assert!(
        formatted.contains(
            "oligo bridge per design = accept.accept + reference_hits\n  accept reference_hits \"reads both names\" from \"x\" from \"y\"\n"
        ),
        "{formatted}"
    );
    assert_eq!(format(&formatted).unwrap(), formatted);
    assert_eq!(accepted(&formatted), accepted(SRC));
}

#[test]
fn a_long_reason_moves_to_a_continuation_line() {
    let src = "protocol p\noligo anchor per design = repeat(\"T\", 30) accept reference_hits \"a poly(T) anchor binds every poly(A) tail of the sample, which is what it is for\" from \"lab notes\"\n";
    let expected = "\
protocol p

oligo anchor per design = repeat(\"T\", 30)
  accept reference_hits \"a poly(T) anchor binds every poly(A) tail of the sample, which is what it is for\"
  from \"lab notes\"
";
    assert_eq!(format(src).unwrap(), expected);
    assert_eq!(format(expected).unwrap(), expected);
}

#[test]
fn a_reason_with_quotes_round_trips() {
    let src = "protocol p\n\noligo a per design = \"ACGT\" accept reference_hits \"the \\\"anchor\\\" of \\\\ the lab\"\n";
    assert_eq!(format(src).unwrap(), src);
}

fn errors(src: &str) -> Vec<String> {
    upl_syntax::parse(src)
        .diagnostics
        .iter()
        .map(|d| format!("{} {}", d.code, d.message))
        .collect()
}

#[test]
fn what_follows_accept_is_checked() {
    let head = "protocol p\noligo a per design = \"ACGT\" ";
    let found = errors(&format!("{head}accept \"why\"\n"));
    assert!(
        found.len() == 1
            && found[0].starts_with("E0010 expected `reference_hits \"reason\"` after `accept`"),
        "{found:?}"
    );
    let found = errors(&format!("{head}accept reference_hits\nemit a\n"));
    assert!(
        found.len() == 1
            && found[0].starts_with(
                "E0010 expected a string with the reason after `accept reference_hits`"
            ),
        "{found:?}"
    );
    // The clause comes before `from`, once.
    assert!(!errors(&format!("{head}from \"x\" accept reference_hits \"why\"\n")).is_empty());
    assert!(!errors(&format!(
        "{head}accept reference_hits \"a\" accept reference_hits \"b\"\n"
    ))
    .is_empty());
}

#[test]
fn the_ast_of_a_file_without_the_clause_is_unchanged() {
    let parsed = upl_syntax::parse(
        "protocol p\ntable t(a: seq) { r = [\"ACGT\"] }\noligo o per design = \"ACGT\"\n",
    );
    let json = serde_json::to_string(&parsed.file).unwrap();
    assert!(!json.contains("accept"), "{json}");
}
