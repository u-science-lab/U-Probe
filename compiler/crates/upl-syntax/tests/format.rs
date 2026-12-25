//! The formatter on sources that are not in canonical form.

use upl_syntax::lexer::comment_texts;
use upl_syntax::{format, parse};

const MESSY: &str = include_str!("data/messy.upl");
const EXPECTED: &str = include_str!("data/messy.expected.upl");

#[test]
fn messy_source_is_normalised() {
    let formatted = format(MESSY).unwrap();
    assert_eq!(formatted, EXPECTED);
    assert_eq!(format(&formatted).unwrap(), formatted);
}

#[test]
fn every_comment_survives() {
    let mut before = comment_texts(MESSY);
    let mut after = comment_texts(&format(MESSY).unwrap());
    before.sort();
    after.sort();
    assert_eq!(before, after);
}

#[test]
fn comment_attachment() {
    let src = "\
protocol p
// lead 1

// lead 2
reference hg38 // trail
measure h = f(a, // trails a
  b // trails b
)
measure g = gc(site) // hoisted
  from \"x\"
// dangling
";
    let file = parse(src).file;
    let reference = &file.decls[0];
    let texts =
        |c: &[upl_syntax::ast::Comment]| c.iter().map(|c| c.text.clone()).collect::<Vec<_>>();
    assert_eq!(texts(&reference.trivia.leading), ["// lead 1", "// lead 2"]);
    assert!(reference.trivia.leading[0].blank_after && reference.trivia.leading[1].blank_before);
    assert_eq!(reference.trivia.trailing.as_ref().unwrap().text, "// trail");
    let upl_syntax::ast::DeclKind::Measure(h) = &file.decls[1].kind else {
        panic!()
    };
    assert_eq!(
        h.call().unwrap().args.args[0]
            .trivia
            .trailing
            .as_ref()
            .unwrap()
            .text,
        "// trails a"
    );
    assert_eq!(
        h.call().unwrap().args.args[1]
            .trivia
            .trailing
            .as_ref()
            .unwrap()
            .text,
        "// trails b"
    );
    assert_eq!(texts(&file.decls[2].trivia.leading), ["// hoisted"]);
    assert_eq!(texts(&file.dangling), ["// dangling"]);
}

#[test]
fn spans_cover_the_source_text() {
    let src = "protocol p\npart x = rc(site[1 .. 13]) from \"s\"\n";
    let file = parse(src).file;
    let decl = &file.decls[0];
    assert_eq!(
        &src[decl.span.start..decl.span.end],
        "part x = rc(site[1 .. 13]) from \"s\""
    );
    let upl_syntax::ast::DeclKind::Part(part) = &decl.kind else {
        panic!()
    };
    assert_eq!(
        &src[part.expr.span.start..part.expr.span.end],
        "rc(site[1 .. 13])"
    );
    assert_eq!(
        &src[part.from[0].span.start..part.from[0].span.end],
        "from \"s\""
    );
}

#[test]
fn long_lines_break_one_item_per_line() {
    let src = "protocol p\nmeasure target_mapped_genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense, max_gap: 10 nt)\n";
    let expected = "\
protocol p

measure target_mapped_genes = mapped_genes(
  site,
  method: end_to_end,
  mismatches: 2,
  strand: sense,
  max_gap: 10 nt
)
";
    assert_eq!(format(src).unwrap(), expected);
}

#[test]
fn from_moves_to_a_continuation_line_before_the_body_breaks() {
    let src = "protocol p\nconditions hyb(temperature: 37 C, sodium: 390 mM, probe: 30 nM, formamide: 10 %) from \"MiP-Seq preprint, Methods\"\n";
    let expected = "\
protocol p

conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 30 nM, formamide: 10 %)
  from \"MiP-Seq preprint, Methods\"
";
    assert_eq!(format(src).unwrap(), expected);
}

#[test]
fn numbers_and_names_are_kept_as_written() {
    let src = "protocol p\nreference \"hg38\"\nrequire x <= 1_000_000 nt and y >= 1.50e-3\n";
    let formatted = format(src).unwrap();
    assert!(formatted.contains("reference \"hg38\"\n"));
    assert!(formatted.contains("require x <= 1_000_000 nt and y >= 1.50e-3\n"));
}

#[test]
fn relax_is_parsed_and_formatted() {
    let src = "protocol p
targets { sequence a = \"ACGT\" }
site = windows(literal(), length: 2 nt)
oligo o = site
measure g = gc(site)
require g >= 0.4
select { spacing(1 nt) }
// why
relax when count<3 { level { require g >= 0.3 from \"note\" } // first
  level { spacing(0 nt) require g >= 0.2
  // last
  } }
emit o
";
    let formatted = format(src).unwrap();
    let expected = "\
// why
relax when count < 3 {
  level {
    require g >= 0.3 from \"note\"
  } // first
  level {
    spacing(0 nt)
    require g >= 0.2
    // last
  }
}

emit o
";
    assert!(formatted.ends_with(expected), "{formatted}");
    assert_eq!(format(&formatted).unwrap(), formatted);
    // `relax`, `when`, `count` and `level` stay ordinary names.
    let names = "protocol p
targets { sequence a = \"ACGT\" }
site = windows(literal(), length: 2 nt)
oligo relax = site
measure count = gc(site)
measure level = gc(site)
measure when = gc(site)
require count >= 0.4
emit relax
";
    assert!(parse(names).diagnostics.is_empty());
    // A broken block reports and recovers at the next declaration.
    let broken = src.replace("count<3", "count 3");
    let parsed = parse(&broken);
    assert!(!parsed.diagnostics.is_empty());
    assert!(parsed.file.decls.iter().any(|d| d.kind.keyword() == "emit"));
}
