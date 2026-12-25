//! `complex NAME(strands: [...], helices: [pair(a, b), ...], junction: E from "...")`
//! (`compiler/spec/upl.md` section 23): the declaration parses as a record, formats to its
//! canonical form and back, and `complex` stays an ordinary name everywhere else.

use upl_syntax::ast::{DeclKind, ExprKind, ValueKind};

const SRC: &str = "protocol p
targets { sequence t = \"ACGTACGTACGTACGTACGTACGTACGTAC\" }
conditions hyb(temperature: 37 C, sodium: 300 mM, probe: 50 nM)
site = windows(literal(), parts: [up 10 nt, down 10 nt])
part stem = \"TTCCCGCTTG\"
oligo left = rc(stem) + rc(site.up)
oligo right = rc(site.down) + stem
complex   twj ( strands : [target, left, right],
  helices: [pair(rc(site.up), site.up), pair(rc(site.down), site.down), pair(rc(stem), stem)],
     junction: -1.5 kcal/mol from \"assumed, not measured\" ) from \"a source\"
measure whole = complex_fraction(twj, at: hyb)
measure leak = complex_fraction(twj, without: target, at: hyb)
emit left, right
";

#[test]
fn the_declaration_parses_as_a_record_with_a_source_on_the_junction() {
    let parsed = upl_syntax::parse(SRC);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    let complex = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Complex(r) => Some((d, r)),
            _ => None,
        })
        .unwrap();
    let (decl, r) = complex;
    assert_eq!(decl.kind.keyword(), "complex");
    assert_eq!(r.name.name, "twj");
    assert_eq!(r.from.len(), 1);
    let names: Vec<&str> = r
        .args
        .args
        .iter()
        .map(|a| a.name.as_ref().unwrap().name.as_str())
        .collect();
    assert_eq!(names, ["strands", "helices", "junction"]);
    // `from` belongs to the argument, not to the declaration.
    let junction = &r.args.args[2];
    assert_eq!(junction.from.len(), 1);
    assert_eq!(junction.from[0].source.value, "assumed, not measured");
    assert!(r.args.args[0].from.is_empty());
    // A helix is a call `pair` with two positional sequence expressions.
    let ValueKind::List(helices) = &r.args.args[1].value.kind else {
        panic!("helices is a list");
    };
    assert_eq!(helices.len(), 3);
    for h in helices {
        let ValueKind::Expr(e) = &h.kind else {
            panic!("a helix is an expression");
        };
        let ExprKind::Call(c) = &e.kind else {
            panic!("a helix is a call");
        };
        assert_eq!(c.name.name, "pair");
        assert_eq!(c.args.args.len(), 2);
        assert!(c.args.args.iter().all(|a| a.name.is_none()));
    }
}

#[test]
fn the_canonical_form_round_trips() {
    let formatted = upl_syntax::format(SRC).expect("the source formats");
    assert!(
        formatted.contains(
            "complex twj(\n  strands: [target, left, right],\n  helices: [pair(rc(site.up), site.up), pair(rc(site.down), site.down), pair(rc(stem), stem)],\n  junction: -1.5 kcal/mol from \"assumed, not measured\"\n) from \"a source\"\n"
        ),
        "{formatted}"
    );
    // Formatting again changes nothing, and the tree is the tree of the source.
    assert_eq!(upl_syntax::format(&formatted).unwrap(), formatted);
    let (a, b) = (upl_syntax::parse(SRC), upl_syntax::parse(&formatted));
    let records = |p: &upl_syntax::Parse| -> Vec<String> {
        p.file
            .decls
            .iter()
            .filter_map(|d| match &d.kind {
                DeclKind::Complex(r) => Some(format!(
                    "{} {} {}",
                    r.name.name,
                    r.args.args.len(),
                    r.args.args[2].from[0].source.value
                )),
                _ => None,
            })
            .collect()
    };
    assert_eq!(records(&a), records(&b));
    // The complex stands between the oligos and the measurements.
    let order: Vec<&str> = b.file.decls.iter().map(|d| d.kind.keyword()).collect();
    let at = |k: &str| order.iter().position(|o| *o == k).unwrap();
    assert!(at("oligo") < at("complex") && at("complex") < at("measure"));
}

#[test]
fn complex_is_an_ordinary_name_elsewhere() {
    let src = "protocol p
targets { sequence t = \"ACGTACGTACGTACGTACGT\" with complex pair }
table complex(strands: seq, helices: seq, junction: seq) { pair = [\"ACGT\", \"ACGT\", \"ACGT\"] }
site = windows(literal(), length: 10 nt)
part pair = complex.strands + complex.helices
part without = complex.junction
oligo probe = rc(site) + pair + without
measure complex_gc = gc(probe)
emit probe
";
    let parsed = upl_syntax::parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    assert!(parsed
        .file
        .decls
        .iter()
        .all(|d| !matches!(d.kind, DeclKind::Complex(_))));
    assert_eq!(
        upl_syntax::format(src).unwrap().matches("complex").count(),
        6
    );
}

/// Copies of a strand, a concentration per strand and later steps (`upl.md` 23.5).
const SITES: &str = "protocol p
targets { sequence t = \"ACGTACGTACGTACGTACGTACGTACGTAC\" }
conditions mix(temperature: 22 C, sodium: 975 mM, strands : { primary : 1 uM, secondary: 4 uM })
conditions later(temperature: 37 C, sodium: 300 mM)
site = windows(literal(), length: 10 nt)
part arm = \"CTCAACCTTCAACCTACA\"
oligo probe = rc(site)
oligo primary per design = arm + \"TT\" + arm
oligo secondary per design = rc(arm)
complex amp(strands: [primary, secondary*2], helices: [pair(arm, rc(arm))], junction: 0 kcal/mol from \"none\")
measure occ = complex_occupancy(amp, at: mix, then : [later, mix], dilution: 20)
measure pick = if occ >= 0.5 then 1 else 0
emit probe
";

#[test]
fn copies_a_map_of_strands_and_then_parse_and_round_trip() {
    let parsed = upl_syntax::parse(SITES);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    // `secondary * 2` is a product of a name and a number inside the list of strands.
    let complex = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Complex(r) => Some(r),
            _ => None,
        })
        .unwrap();
    let ValueKind::List(strands) = &complex.args.args[0].value.kind else {
        panic!("strands is a list");
    };
    let ValueKind::Expr(copied) = &strands[1].kind else {
        panic!("a strand is an expression");
    };
    let ExprKind::Binary { op, lhs, rhs } = &copied.kind else {
        panic!("`secondary*2` is a product: {copied:?}");
    };
    assert_eq!(op.as_str(), "*");
    assert!(matches!(&lhs.kind, ExprKind::Name(n) if n == "secondary"));
    assert!(matches!(&rhs.kind, ExprKind::Number(n) if n.text == "2"));
    // `strands:` of the conditions is a map, and `then` before a colon an argument name.
    let conditions = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Conditions(r) if r.name.name == "mix" => Some(r),
            _ => None,
        })
        .unwrap();
    let strands = conditions.args.args.last().unwrap();
    assert_eq!(strands.name.as_ref().unwrap().name, "strands");
    let ValueKind::Map(entries) = &strands.value.kind else {
        panic!("strands is a map");
    };
    assert_eq!(entries.len(), 2);
    let measure = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Measure(m) if m.name.name == "occ" => Some(m),
            _ => None,
        })
        .unwrap();
    let dumped = format!("{measure:?}");
    assert!(dumped.contains("name: \"then\""), "{dumped}");

    let formatted = upl_syntax::format(SITES).expect("the source formats");
    for line in [
        "conditions mix(temperature: 22 C, sodium: 975 mM, strands: {primary: 1 uM, secondary: 4 uM})\n",
        "  strands: [primary, secondary * 2],\n",
        "measure occ = complex_occupancy(amp, at: mix, then: [later, mix], dilution: 20)\n",
        // The keyword is still the keyword of a conditional.
        "measure pick = if occ >= 0.5 then 1 else 0\n",
    ] {
        assert!(formatted.contains(line), "{line}\nnot in:\n{formatted}");
    }
    assert_eq!(upl_syntax::format(&formatted).unwrap(), formatted);
    assert!(upl_syntax::parse(&formatted).diagnostics.is_empty());
}

#[test]
fn another_keyword_is_still_no_argument_name() {
    let parsed = upl_syntax::parse(&SITES.replace("then : [later, mix]", "else: [later, mix]"));
    let codes: Vec<&str> = parsed.diagnostics.iter().map(|d| d.code).collect();
    assert_eq!(codes, ["E0013"], "{:?}", parsed.diagnostics);
}
