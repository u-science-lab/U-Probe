//! Modifications in the syntax (`spec/upl.md` 7.1): the `text` column type, the kinds and
//! the position rules of `modify`. Nothing here is a reserved word.

use upl_syntax::ast::{BaseType, DeclKind};
use upl_syntax::{format, parse};

/// Every kind and every position rule, in canonical form.
const CANONICAL: &str = r#"protocol p

targets {
  sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC" with colour red
}

table colour(dye: text, text: seq) {
  red = ["ATTO 647N", "ACGT"]
}

site = windows(literal(), length: 20 nt)

part text = "TTAT"
part arm = colour.text

oligo probe = rc(site) + text + arm
oligo short = "ACGTACGT"

modify probe(
  five_prime: anchor("acrydite"),
  three_prime: blocker("inverted dT"),
  internal: [
    fluorophore(colour.dye, at: each("T"), of: text),
    nucleotide("LNA", at: every(2, start: 2), of: arm),
    label("biotin", at: [1, 3]),
    quencher("BHQ-1", at: 5),
    spacer("C3", after: boundary(text, arm)),
    phosphorothioate(after: every(7)),
    disulfide(after: 2)
  ] from "a paper"
)
modify short(five_prime: phosphate, three_prime: fluorophore("Quasar 670"))

emit probe, short
"#;

/// The same file as somebody might type it.
const TYPED: &str = r#"protocol p
targets { sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC" with colour red }
table colour(dye: text,
   text: seq) { red = ["ATTO 647N", "ACGT"]  }
site = windows(literal(), length: 20 nt)
part text = "TTAT"
part arm = colour.text
oligo probe = rc(site) + text + arm
oligo short = "ACGTACGT"
modify probe(five_prime: anchor( "acrydite" ), three_prime: blocker("inverted dT"),
  internal: [fluorophore(colour.dye, at: each("T"), of: text), nucleotide("LNA", at: every(2,start:2), of: arm),
   label("biotin", at: [1, 3]), quencher("BHQ-1", at: 5), spacer("C3", after: boundary(text, arm)), phosphorothioate(after: every(7)), disulfide(after: 2)] from "a paper")
modify short(five_prime: phosphate, three_prime: fluorophore("Quasar 670"))
emit probe, short
"#;

#[test]
fn the_canonical_form_is_a_fixed_point_and_typed_text_reaches_it() {
    assert_eq!(format(CANONICAL).unwrap(), CANONICAL);
    assert_eq!(format(TYPED).unwrap(), CANONICAL);
}

#[test]
fn formatting_keeps_the_syntax_tree() {
    // Spans differ between the two texts; the tree without them does not.
    fn shape(src: &str) -> String {
        let parsed = parse(src);
        assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
        fn strip(v: &mut serde_json::Value) {
            match v {
                serde_json::Value::Object(map) => {
                    for key in ["span", "trivia", "start", "end", "blank_before"] {
                        map.remove(key);
                    }
                    map.values_mut().for_each(strip);
                }
                serde_json::Value::Array(items) => items.iter_mut().for_each(strip),
                _ => {}
            }
        }
        let mut tree = serde_json::to_value(&parsed.file).unwrap();
        strip(&mut tree);
        tree.to_string()
    }
    let tree = shape(TYPED);
    assert_eq!(tree, shape(CANONICAL));
    for word in [
        "anchor",
        "blocker",
        "nucleotide",
        "every",
        "each",
        "boundary",
    ] {
        assert!(tree.contains(&format!("\"{word}\"")), "{word} in {tree}");
    }
}

#[test]
fn text_is_a_column_type_and_not_a_reserved_word() {
    let parsed = parse(CANONICAL);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    let table = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Table(t) => Some(t),
            _ => None,
        })
        .unwrap();
    // A column of type `text` called `dye`, and a `seq` column called `text`.
    let columns: Vec<(&str, BaseType)> = table
        .columns
        .iter()
        .map(|c| (c.name.name.as_str(), c.ty.base))
        .collect();
    assert_eq!(columns, [("dye", BaseType::Text), ("text", BaseType::Seq)]);
    // A part called `text` as well.
    assert!(parsed.file.decls.iter().any(|d| match &d.kind {
        DeclKind::Part(p) => p.name.name == "text",
        _ => false,
    }));
    let modified: Vec<&str> = parsed
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Modify(r) => Some(r.name.name.as_str()),
            _ => None,
        })
        .collect();
    assert_eq!(modified, ["probe", "short"]);
}

#[test]
fn an_unknown_column_type_lists_text() {
    let parsed = parse("protocol p\ntable t(a: string) { x = [\"y\"] }\n");
    let d = parsed
        .diagnostics
        .iter()
        .find(|d| d.code == "E0022")
        .expect("E0022");
    assert!(d.message.contains("`text`"), "{}", d.message);
}
