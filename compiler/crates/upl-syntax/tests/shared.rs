//! `table NAME(columns) shared { rows }`: the contextual word `shared`.

use upl_syntax::ast::DeclKind;
use upl_syntax::{format, parse};

const SRC: &str = "protocol p

table readout(site30: seq) shared {
  A = [\"ACGT\"]
}
";

fn shared_of(src: &str) -> Vec<bool> {
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    parsed
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Table(t) => Some(t.shared),
            _ => None,
        })
        .collect()
}

#[test]
fn marker_is_parsed_and_survives_the_formatter() {
    assert_eq!(shared_of(SRC), vec![true]);
    assert_eq!(format(SRC).unwrap(), SRC);
    let messy = SRC.replace(") shared {", ")   shared\n{");
    assert_eq!(format(&messy).unwrap(), SRC);
    let plain = SRC.replace(" shared", "");
    assert_eq!(shared_of(&plain), vec![false]);
    assert_eq!(format(&plain).unwrap(), plain);
}

#[test]
fn shared_is_not_reserved() {
    // A table, a column and a row may be called `shared`.
    let src = "protocol p

table shared(shared: seq) shared {
  shared = [\"ACGT\"]
}
";
    assert_eq!(shared_of(src), vec![true]);
    assert_eq!(format(src).unwrap(), src);
}

#[test]
fn another_word_in_its_place_is_an_error() {
    let parsed = parse(&SRC.replace("shared", "common"));
    assert!(parsed.diagnostics.iter().any(|d| d.is_error()));
}
