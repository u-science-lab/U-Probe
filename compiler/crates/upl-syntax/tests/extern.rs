//! `extern` blocks and calls in a plugin namespace: parsing, canonical form, contextual words
//! and syntax errors (`upl.md` section 15, `format.md`).

use upl_syntax::ast::{DeclKind, ExprKind, FlagKind, PTypeKind, SigKind, Unit};
use upl_syntax::{extern_sig_text, format, parse, Diagnostic};

const CANONICAL: &str = r#"protocol p

// Thermodynamics.
extern nupack {
  // Duplex energy of two strands.
  measure complex_dg(a: seq, b: seq, at: conditions, material: dna | rna = dna) -> kcal/mol
  measure pair_fraction(a: seq, b: seq, at: conditions) -> float // trailing
}

extern labtools {
  measure secondary_hits(s: seq, panel: int = -1, strict: bool = true) -> int heavy reference
  step    thin_by_family(by: measure, per_family: int, window: nt = 2.5 nt, seed: int) per_target
  // dangling
}

extern steps_only {
  step keep(seed: int) reference
}

extern empty {}

reference hg38

measure dimer = nupack.complex_dg(probe_odd, probe_even, at: hyb)

select {
  spacing(2 nt)
  labtools.thin_by_family(by: genes, per_family: 2, seed: 1) from "lab notebook"
}
"#;

fn errors(src: &str) -> Vec<Diagnostic> {
    parse(src).diagnostics
}

#[track_caller]
fn one(src: &str, code: &str, at: &str) -> Diagnostic {
    let diagnostics = errors(src);
    assert_eq!(diagnostics.len(), 1, "{diagnostics:#?}");
    let d = diagnostics.into_iter().next().unwrap();
    assert_eq!(d.code, code, "{d:#?}");
    assert_eq!(&src[d.span.start..d.span.end], at, "{d:#?}");
    d
}

#[test]
fn canonical_form_round_trips() {
    assert!(errors(CANONICAL).is_empty(), "{:#?}", errors(CANONICAL));
    assert_eq!(format(CANONICAL).unwrap(), CANONICAL);
}

#[test]
fn messy_extern_is_normalised() {
    let messy = "protocol p reference hg38\nextern  lab{step g ( seed:int )reference\n\
                 measure f(s:seq,w:nt=2nt,m:a|b=a)->kcal/mol reference   heavy }\n\
                 measure x=lab . f(site)";
    let expected = "protocol p\n\nextern lab {\n  step    g(seed: int) reference\n  \
                    measure f(s: seq, w: nt = 2 nt, m: a | b = a) -> kcal/mol heavy reference\n}\n\n\
                    reference hg38\n\nmeasure x = lab.f(site)\n";
    let once = format(messy).unwrap();
    assert_eq!(once, expected);
    assert_eq!(format(&once).unwrap(), once);
}

#[test]
fn long_signatures_break_at_every_comma() {
    let src = "protocol p extern lab { measure a_long_function_name(first_sequence: seq, \
               second_sequence: seq, at: conditions, material: dna | rna = dna, window: nt = 12 nt) -> kcal/mol heavy }";
    let out = format(src).unwrap();
    assert!(
        out.contains("  measure a_long_function_name(\n    first_sequence: seq,\n"),
        "{out}"
    );
    assert!(
        out.contains("    window: nt = 12 nt\n  ) -> kcal/mol heavy\n"),
        "{out}"
    );
    assert_eq!(format(&out).unwrap(), out);
}

#[test]
fn tree_of_a_block() {
    let parsed = parse(CANONICAL);
    let blocks: Vec<_> = parsed
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Extern(e) => Some(e),
            _ => None,
        })
        .collect();
    assert_eq!(blocks.len(), 4);
    let dg = &blocks[0].sigs[0];
    assert_eq!(
        (dg.kind, dg.name.name.as_str()),
        (SigKind::Measure, "complex_dg")
    );
    assert_eq!(
        dg.ret.as_ref().unwrap().kind,
        PTypeKind::Unit(Unit::KcalPerMol)
    );
    assert!(matches!(&dg.params[3].ty.kind, PTypeKind::Words(w) if w.len() == 2));
    assert!(
        matches!(&dg.params[3].default.as_ref().unwrap().kind, ExprKind::Name(n) if n == "dna")
    );
    assert_eq!(dg.trivia.leading.len(), 1);
    assert!(blocks[0].sigs[1].trivia.trailing.is_some());
    let hits = &blocks[1].sigs[0];
    let flags: Vec<FlagKind> = hits.flags.iter().map(|f| f.kind).collect();
    assert_eq!(flags, [FlagKind::Heavy, FlagKind::Reference]);
    assert_eq!(
        extern_sig_text(hits),
        "measure secondary_hits(s: seq, panel: int = -1, strict: bool = true) -> int heavy reference"
    );
    let step = &blocks[1].sigs[1];
    assert_eq!(step.kind, SigKind::Step);
    assert!(step.ret.is_none());
    assert_eq!(
        extern_sig_text(step),
        "step thin_by_family(by: measure, per_family: int, window: nt = 2.5 nt, seed: int) per_target"
    );
    assert_eq!(blocks[1].dangling.len(), 1);
    assert!(blocks[3].sigs.is_empty());
    // The namespace of a call.
    let call = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Measure(m) => Some(&m.call),
            _ => None,
        })
        .unwrap();
    assert_eq!(call.plugin.as_ref().unwrap().name, "nupack");
    assert_eq!(call.name.name, "complex_dg");
    assert_eq!(
        &CANONICAL[call.span.start..call.span.end],
        "nupack.complex_dg(probe_odd, probe_even, at: hyb)"
    );
}

#[test]
fn contextual_words_stay_usable_as_names() {
    // `step`, `heavy` and `per_target` are identifiers outside an extern block; `step:` is an
    // argument of `windows`. Inside a block they can still name parameters and functions.
    let src = "protocol p reference hg38 targets { gene step }\n\
               extern heavy { measure step(heavy: seq, per_target: int, step: nt) -> int heavy\n\
               step heavy(step: int) per_target }\n\
               site = windows(mrna(), length: 20 nt, step: 2 nt)\n\
               part heavy = site part step = heavy part per_target = step\n\
               measure m = heavy.step(heavy, per_target: 1, step: 2 nt)\n\
               oligo o = per_target emit o";
    assert!(errors(src).is_empty(), "{:#?}", errors(src));
    let out = format(src).unwrap();
    assert!(
        out.contains("  measure step(heavy: seq, per_target: int, step: nt) -> int heavy\n"),
        "{out}"
    );
    assert!(
        out.contains("  step    heavy(step: int) per_target\n"),
        "{out}"
    );
}

#[test]
fn reference_is_a_flag_inside_a_block_and_a_declaration_outside() {
    // Flag, then the closing brace, then the declaration.
    let src = "protocol p extern lab { measure f(s: seq) -> int reference } reference hg38";
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:#?}", parsed.diagnostics);
    assert_eq!(parsed.file.decls.len(), 2);
    // Flag followed by another flag, by `step` and by `measure`.
    let src = "protocol p extern lab { measure f(s: seq) -> int reference heavy\n\
               step g(seed: int) reference step h(seed: int) reference\n measure k(s: seq) -> int }";
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:#?}", parsed.diagnostics);
    let DeclKind::Extern(block) = &parsed.file.decls[0].kind else {
        panic!()
    };
    assert_eq!(block.sigs.len(), 4);
    assert_eq!(block.sigs[1].flags.len(), 1);
    // A missing brace: `reference NAME` is the next declaration, reported once.
    let src =
        "protocol p extern lab { measure f(s: seq) -> int\nreference hg38\ntargets { gene A }";
    let d = one(src, "E0014", "reference");
    assert_eq!(d.labels.len(), 1);
    assert_eq!(
        parse(src).file.decls.len(),
        2,
        "recovery keeps the declarations after the block"
    );
    let src = "protocol p extern lab { measure f(s: seq) -> int reference\nreference \"GRCh38\"";
    one(src, "E0014", "reference");
}

#[test]
fn syntax_errors() {
    one("protocol p extern { }", "E0010", "{");
    one("protocol p extern lab }", "E0010", "}");
    one(
        "protocol p extern lab { measure f(s: seq) int }",
        "E0010",
        "int",
    );
    one(
        "protocol p extern lab { step g(seed: int) -> int }",
        "E0010",
        "->",
    );
    one(
        "protocol p extern lab { measure f(s seq) -> int }",
        "E0010",
        "seq",
    );
    one(
        "protocol p extern lab { measure f(s: seq,) -> int }",
        "E0016",
        ",",
    );
    one(
        "protocol p extern lab { measure f(s: sequence) -> int }",
        "E0025",
        "sequence",
    );
    one(
        "protocol p extern lab { measure f(s: seq, n: integer) -> int }",
        "E0025",
        "integer",
    );
    one(
        "protocol p extern lab { measure f(s: seq) -> seq }",
        "E0025",
        "seq",
    );
    one(
        "protocol p extern lab { measure f(s: seq) -> a | b }",
        "E0025",
        "a | b",
    );
    one(
        "protocol p extern lab { measure f(s: seq, m: a | ) -> int }",
        "E0010",
        ")",
    );
    one(
        "protocol p extern lab { measure f(table: seq) -> int }",
        "E0013",
        "table",
    );
    one(
        "protocol p extern lab { function f(s: seq) -> int }",
        "E0010",
        "function",
    );
    one(
        "protocol p extern lab { measure f(s: seq) -> int fast }",
        "E0010",
        "fast",
    );
    one(
        "protocol p extern lab { measure f(s: seq) -> int\nmeasure x = gc(site)",
        "E0014",
        "measure",
    );
    one(
        "protocol p extern lab { measure f(s: seq) -> int",
        "E0014",
        "",
    );
    one("protocol p part q = kcal/mol", "E0015", "kcal/mol");
}

#[test]
fn errors_in_one_signature_keep_the_others() {
    let src = "protocol p extern lab { measure f(s: seqq) -> int\n step g(seed: int)\n measure h(s: seq) -> float }";
    let parsed = parse(src);
    assert_eq!(parsed.diagnostics.len(), 1);
    let DeclKind::Extern(block) = &parsed.file.decls[0].kind else {
        panic!()
    };
    let names: Vec<&str> = block.sigs.iter().map(|s| s.name.name.as_str()).collect();
    assert_eq!(names, ["g", "h"]);
}

#[test]
fn quantity_columns() {
    let src = "protocol p\n\ntable panel(count: int, min_tm: C, gap: nt, dg: kcal/mol[2]) {\n  a = [20, 47.5, 2, [-9, -7.5]]\n}\n";
    assert!(errors(src).is_empty(), "{:#?}", errors(src));
    assert_eq!(format(src).unwrap(), src);
    one(
        "protocol p table t(a: string) { r = [1] }",
        "E0022",
        "string",
    );
}

#[test]
fn truncated_source_never_panics() {
    for end in 0..CANONICAL.len() {
        if CANONICAL.is_char_boundary(end) {
            let _ = parse(&CANONICAL[..end]);
        }
    }
}
