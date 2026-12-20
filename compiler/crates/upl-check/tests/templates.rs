//! Templates (`compiler/spec/upl.md` section 20): a call is the body written out by hand,
//! a body is closed, a template can be imported, and a problem of a body with the arguments
//! of one call is reported at the call. Every error code has a case in `negative.rs`.

use std::collections::HashMap;
use upl_check::hir::Protocol;
use upl_check::import::{self, Loaded, Loader};
use upl_check::Analysis;
use upl_syntax::Diagnostic;

/// A protocol with 20-nt windows in two 10-nt parts, a table with a list of four 4-nt tags,
/// two sequences and an int column, a float, a temperature and a bool measurement, and the
/// given declarations.
fn source(body: &str) -> String {
    format!(
        "protocol t
targets {{
  sequence one = \"ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGC\" with code a
  sequence two = \"TTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCACG\" with code b
}}
table code(tags: seq[4], short: seq, long: seq, n: int) shared {{
  a = [[\"ACGT\", \"CCGT\", \"GGTT\", \"TTAA\"], \"AC\", \"ACGTAC\", 1]
  b = [[\"TGCA\", \"TTTT\", \"CCCC\", \"GGGG\"], \"GT\", \"GTACGT\", 2]
}}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM)
site = windows(literal(), length: 20 nt, parts: [left 10 nt, right 10 nt])
measure g = gc(site)
measure melt = tm(site, at: hyb)
measure hairpin = matches(site, \"GGGG\")
require g <= 0.8 and melt >= 20 C and not hairpin
{body}
emit probe
"
    )
}

fn errors(a: &Analysis) -> Vec<&Diagnostic> {
    a.diagnostics.iter().filter(|d| d.is_error()).collect()
}

fn checked(body: &str) -> Protocol {
    let a = upl_check::analyze(&source(body));
    let found: Vec<String> = errors(&a)
        .iter()
        .map(|d| format!("{} {}", d.code, d.message))
        .collect();
    assert!(found.is_empty(), "{body}: {found:?}");
    a.protocol.expect("checked")
}

fn codes(body: &str) -> Vec<&'static str> {
    let a = upl_check::analyze(&source(body));
    errors(&a).iter().map(|d| d.code).collect()
}

/// The resolved protocols of two bodies are the same: every declaration, its text, length,
/// dependencies and marks, and the order of the declarations.
fn same(with_templates: &str, by_hand: &str) {
    let (a, b) = (checked(with_templates), checked(by_hand));
    assert_eq!(
        upl_check::explain::to_json(&a),
        upl_check::explain::to_json(&b),
        "{with_templates}"
    );
    assert_eq!(
        upl_check::explain::to_text(&a),
        upl_check::explain::to_text(&b)
    );
    assert_eq!(a.order, b.order, "{with_templates}");
    assert_eq!(a.sequences.len(), b.sequences.len());
    for (x, y) in a.sequences.iter().zip(&b.sequences) {
        assert_eq!(x.name, y.name);
        assert_eq!(x.expr.text(), y.expr.text(), "{}", x.name);
        assert_eq!(x.len, y.len, "{}", x.name);
        assert_eq!(x.reads, y.reads, "{}", x.name);
        assert_eq!(x.index_dependent, y.index_dependent, "{}", x.name);
        assert_eq!(x.expr.sense, y.expr.sense, "{}", x.name);
    }
    for (x, y) in a.measures.iter().zip(&b.measures) {
        assert_eq!(x.call.text(), y.call.text(), "{}", x.name);
        assert_eq!(x.reads, y.reads, "{}", x.name);
        assert_eq!(x.index_dependent, y.index_dependent, "{}", x.name);
    }
}

#[test]
fn a_call_is_the_body_written_out() {
    // The illustration of the specification: a binding part and `copies` arms.
    same(
        "template tailed(binding: seq, arm: seq, copies: int) = binding + join(for k in 1 .. copies: \"TT\" + arm)
oligo probe = tailed(rc(site), code.short, copies: 2)",
        "oligo probe = rc(site) + \"TT\" + code.short + \"TT\" + code.short",
    );
    // Named sequence arguments, in any order; a parameter read twice.
    same(
        "template flank(inner: seq, outer: seq) = outer + inner + rc(outer)
oligo probe = flank(outer: code.short, inner: rc(site))",
        "oligo probe = code.short + rc(site) + rc(code.short)",
    );
    // A slice of an argument that is a sum, and positions computed from a parameter.
    same(
        "template window(s: seq, at: int) = s[at .. at + 4] + s[-2 .. -1]
oligo probe = window(site.left + site.right, at: 3) + rc(site)",
        "oligo probe = (site.left + site.right)[3 .. 7] + (site.left + site.right)[-2 .. -1] + rc(site)",
    );
    // No parameters: a constant.
    same(
        "template linker() = repeat(\"AT\", 2)
oligo probe = rc(site) + linker()",
        "oligo probe = rc(site) + repeat(\"AT\", 2)",
    );
}

#[test]
fn arguments_are_read_in_the_order_of_the_body() {
    // `second` is declared and passed first, but the body reads it last: the dependencies
    // and the order of the declarations are those of the written-out body.
    same(
        "template swap(x: seq, y: seq) = y + \"A\" + x
oligo probe = swap(second, first)
part second = rc(site.right)
part first = rc(site.left)",
        "oligo probe = first + \"A\" + second
part second = rc(site.right)
part first = rc(site.left)",
    );
    // Through a template that calls a template.
    same(
        "template swap(x: seq, y: seq) = y + x
template thrice(a: seq, b: seq) = swap(a, b) + swap(b, a)
oligo probe = thrice(second, first)
part second = rc(site.right)
part first = rc(site.left)",
        "oligo probe = first + second + second + first
part second = rc(site.right)
part first = rc(site.left)",
    );
}

#[test]
fn a_template_calls_a_template() {
    same(
        "template linked(a: seq, b: seq) = a + \"TT\" + b
template tailed(binding: seq, arm: seq, copies: int) = binding + join(for k in 1 .. copies: linked(\"A\", arm))
oligo probe = tailed(rc(site), code.short, copies: 2)",
        "oligo probe = rc(site) + \"A\" + \"TT\" + code.short + \"A\" + \"TT\" + code.short",
    );
    // An int template: its value is a compile-time int where its arguments are.
    same(
        "template shifted(k: int) = mod(k, 4) + 1
template padded(s: seq, k: int) = s + repeat(\"A\", shifted(k: k))
oligo probe = padded(rc(site), k: 6) + cycle(code.tags, shifted(k: index))",
        "oligo probe = rc(site) + repeat(\"A\", mod(6, 4) + 1) + cycle(code.tags, mod(index, 4) + 1)",
    );
    // Sixteen templates may call one another in a chain.
    let mut chain = String::from("template t1(s: seq) = s + \"A\"\n");
    for i in 2..=16 {
        chain.push_str(&format!("template t{i}(s: seq) = t{}(s) + \"A\"\n", i - 1));
    }
    same(
        &format!("{chain}oligo probe = t16(rc(site))"),
        &format!("oligo probe = rc(site){}", " + \"A\"".repeat(16)),
    );
}

#[test]
fn templates_work_with_conditionals_and_repetition() {
    // `index` is passed as an argument: the conditional of the body reads it, the oligo is
    // index-dependent as the written-out one is.
    let alternating = "template alternating(s: seq, tag: seq, unit: int) = if mod(unit, 2) == 1 then s + tag else tag + s
oligo probe = alternating(rc(site), cycle(code.tags, index), unit: index)";
    same(
        alternating,
        "oligo probe = if mod(index, 2) == 1 then rc(site) + cycle(code.tags, index) else cycle(code.tags, index) + rc(site)",
    );
    let p = checked(alternating);
    assert!(p.sequences[0].index_dependent);
    assert_eq!(p.sequences[0].len.map(|l| (l.min, l.max)), Some((24, 24)));

    // A constant argument makes the condition a constant: the length is that of the branch
    // taken, and the oligo does not depend on `index`.
    let p = checked(
        "template alternating(s: seq, tag: seq, unit: int) = if mod(unit, 2) == 1 then s + tag else s
oligo probe = alternating(rc(site), code.short, unit: 4)",
    );
    assert!(!p.sequences[0].index_dependent);
    assert_eq!(p.sequences[0].len.map(|l| (l.min, l.max)), Some((20, 20)));

    // A measurement, a constant and a table column as arguments of a condition.
    same(
        "template trimmed(s: seq, tm: C, floor: C, flag: bool, n: int) =
  if tm > floor and not flag then s[1 .. 15] else if n == 1 then s else rc(s)
oligo probe = trimmed(rc(site), tm: melt, floor: 60 C, flag: hairpin, n: code.n)",
        "oligo probe = if melt > 60 C and not hairpin then rc(site)[1 .. 15] else if code.n == 1 then rc(site) else rc(rc(site))",
    );
    // A table column as a slice position; a call inside `join`, with the loop variable as
    // an argument; a loop of the body around a parameter.
    same(
        "template head(s: seq, n: int) = s[1 .. n]
template spaced(s: seq, k: int) = s[k .. k + 1] + \"T\"
template tags(tag: seq, copies: int) = join(for k in 1 .. copies: tag + repeat(\"A\", k))
oligo probe = head(rc(site), n: code.n) + join(for k in 1 .. 3: spaced(site, k: k)) + tags(code.short, copies: 2)",
        "oligo probe = rc(site)[1 .. code.n] + site[1 .. 2] + \"T\" + site[2 .. 3] + \"T\" + site[3 .. 4] + \"T\" + code.short + repeat(\"A\", 1) + code.short + repeat(\"A\", 2)",
    );
    // In the sequence argument of a measurement.
    same(
        "template tailed(s: seq, arm: seq) = s + \"TT\" + arm
oligo probe = tailed(rc(site), code.short)
measure probe_gc = gc(tailed(rc(site), code.long))",
        "oligo probe = rc(site) + \"TT\" + code.short
measure probe_gc = gc(rc(site) + \"TT\" + code.long)",
    );
}

/// The rules of section 19 about `index` hold for an argument after the expansion.
#[test]
fn the_rules_about_index_hold_for_arguments() {
    let template = "template alternating(s: seq, tag: seq, unit: int) = if mod(unit, 2) == 1 then s + tag else tag + s
template picked(s: seq, m: float) = if m > 0.5 then s else rc(s)\n";
    for (body, code, at) in [
        // A condition cannot read a measurement of an index-dependent sequence.
        (
            "oligo probe = alternating(rc(site), code.short, unit: index)
measure probe_gc = gc(probe)
part x = picked(site.left, m: probe_gc)",
            "E0872",
            "picked(site.left, m: probe_gc)",
        ),
        // `require` cannot read what depends on `index`.
        (
            "oligo probe = alternating(rc(site), code.short, unit: index)
measure probe_gc = gc(probe)
require probe_gc <= 0.7",
            "E0506",
            "probe_gc",
        ),
        // `index` only in a `part` or `oligo`, also as an argument.
        (
            "oligo probe = rc(site)
measure probe_gc = gc(alternating(rc(site), code.short, unit: index))",
            "E0516",
            "index",
        ),
        // A list element chosen by an index-dependent argument needs `cycle`.
        (
            "template plus(k: int) = k + 1
oligo probe = rc(site) + code.tags[plus(k: index)]",
            "E0405",
            "code.tags[plus(k: index)]",
        ),
    ] {
        let src = source(&format!("{template}{body}"));
        let a = upl_check::analyze(&src);
        let found = errors(&a);
        assert_eq!(found.len(), 1, "{body}: {found:#?}");
        assert_eq!(found[0].code, code, "{body}: {}", found[0].message);
        assert_eq!(&src[found[0].span.start..found[0].span.end], at, "{body}");
    }
}

#[test]
fn a_body_is_closed() {
    // It does not see the names of the protocol, `site`, `index` or a loop variable of the
    // caller, also when the declaration is only ever called where they exist.
    for (body, at) in [
        ("template t(s: seq) = s + first\npart first = site.left\noligo probe = t(rc(site))", "first"),
        ("template t(s: seq) = s + site.left\noligo probe = t(rc(site))", "site.left"),
        ("template t(s: seq) = s + code.short\noligo probe = t(rc(site))", "code.short"),
        ("template t(s: seq) = repeat(s, index)\noligo probe = t(rc(site))", "index"),
        (
            "template t(s: seq) = repeat(s, k)\noligo probe = join(for k in 1 .. 2: t(site.left)) + site.right",
            "k",
        ),
        ("template t(s: seq) = if g > 0.5 then s else rc(s)\noligo probe = t(rc(site))", "g"),
    ] {
        let src = source(body);
        let a = upl_check::analyze(&src);
        let found = errors(&a);
        assert_eq!(found.len(), 1, "{body}: {found:#?}");
        assert_eq!(found[0].code, "E0879", "{body}");
        assert_eq!(&src[found[0].span.start..found[0].span.end], at, "{body}");
    }
    // The names of a body are its own: a parameter or a loop variable may be called like a
    // declaration of the protocol, and neither is visible after the call.
    same(
        "template t(first: seq, g: int) = join(for hairpin in 1 .. g: first)
part first = rc(site.left)
oligo probe = t(site.right, g: 2) + first",
        "part first = rc(site.left)
oligo probe = site.right + site.right + first",
    );
    assert_eq!(
        codes("template t(s: seq, n: int) = repeat(s, n)\noligo probe = t(rc(site), n: 2) + s"),
        ["E0300"]
    );
}

#[test]
fn a_declaration_is_checked_without_a_call() {
    // Types, names and the closed body are checked once, at the declaration.
    for (body, code) in [
        ("template t(s: seq, n: int) = s + n", "E0215"),
        ("template t(s: seq) = rc(s, s)", "E0202"),
        ("template t(s: seq, n: int) = cycle(s, n)", "E0200"),
        (
            "template t(s: seq, m: C) = if m > 0.5 then s else rc(s)",
            "E0203",
        ),
        ("template t(s: seq) = s + \"acgu\"", "E0212"),
        ("template t(s: seq) = s + unknown(s)", "E0301"),
        (
            "template t(s: seq) = u(s, n: 2)\ntemplate u(s: seq) = s",
            "E0302",
        ),
    ] {
        let found = codes(&format!("{body}\noligo probe = rc(site)"));
        assert_eq!(found, [code], "{body}");
    }
    // Nothing is reported for what only a call can decide.
    let a = upl_check::analyze(&source(
        "template t(s: seq, n: int, m: float, x: float) = join(for k in 1 .. n: s[k .. n + 2]) + repeat(s, mod(n, 3) + 1) + (if m > x then s else rc(s))
oligo probe = rc(site)",
    ));
    assert!(errors(&a).is_empty(), "{:#?}", a.diagnostics);
    let warned: Vec<&str> = a.diagnostics.iter().map(|d| d.code).collect();
    assert_eq!(warned, ["W0003", "W0020"]);
}

#[test]
fn a_problem_of_one_call_shows_the_call_and_the_place_in_the_body() {
    let body = "template head(s: seq, n: int) = s[1 .. n]
template wide(s: seq) = head(s, n: 15) + head(s, n: 5)
oligo probe = wide(site.left) + head(site, n: 15)";
    let src = source(body);
    let a = upl_check::analyze(&src);
    let found = errors(&a);
    let text = |span: upl_syntax::Span| &src[span.start..span.end];
    // One problem, although the body of `wide` calls `head` twice and the protocol calls it
    // once more with arguments that fit.
    assert_eq!(found.len(), 1, "{found:#?}");
    let d = found[0];
    assert_eq!(d.code, "E0402");
    assert!(
        d.message
            .contains("position 15 is outside `site.left`, whose length is 10 nt"),
        "{}",
        d.message
    );
    assert_eq!(text(d.span), "wide(site.left)");
    let labels: Vec<(&str, &str)> = d
        .labels
        .iter()
        .map(|l| (text(l.span), l.message.as_str()))
        .collect();
    assert_eq!(
        labels,
        [
            ("n", "in the body of template `head`"),
            ("head(s, n: 15)", "in the body of template `wide`"),
        ]
    );
    assert!(d.fix.is_none());
    let rendered = upl_syntax::diagnostic::render_text(&a.diagnostics, "t.upl", &src);
    assert!(
        rendered.contains("in the body of template `head`"),
        "{rendered}"
    );

    // A problem of the body for every value of a loop is reported once.
    let a = upl_check::analyze(&source(
        "template head(s: seq, n: int) = s[1 .. n]
oligo probe = join(for k in 1 .. 3: head(site.left, n: 20 + k)) + site.right",
    ));
    assert_eq!(errors(&a).len(), 1, "{:#?}", a.diagnostics);
}

#[test]
fn expansion_is_bounded() {
    // A parameter read twice doubles its argument: eleven nested calls make 2048 copies.
    let nested = |n: usize| {
        format!(
            "template twice(s: seq) = s + s\noligo probe = {}site.left{}",
            "twice(".repeat(n),
            ")".repeat(n)
        )
    };
    let p = checked(&nested(10));
    assert_eq!(p.sequences[0].len.map(|l| l.min), Some(10 * 1024));
    assert_eq!(codes(&nested(11)), ["E0874"]);
    assert_eq!(codes(&nested(20)), ["E0874"]);
    // The copies multiply with the repetitions around the call and inside the body.
    assert!(codes(
        "template twice(s: seq) = s + s\noligo probe = join(for k in 1 .. 512: twice(site.left))"
    )
    .is_empty());
    assert_eq!(
        codes("template twice(s: seq) = s + s\noligo probe = join(for k in 1 .. 513: twice(site.left))"),
        ["E0874"]
    );
    assert_eq!(
        codes("template many(s: seq, n: int) = join(for k in 1 .. n: s)\noligo probe = many(repeat(site.left, 2), n: 600)"),
        ["E0874"]
    );
    // Through the parameters of an enclosing body.
    assert_eq!(
        codes(
            "template twice(s: seq) = s + s
template many(s: seq) = join(for k in 1 .. 300: twice(s))
oligo probe = many(repeat(site.left, 2))"
        ),
        ["E0874"]
    );
    // Bodies that only call: one call expands at most 1024 templates.
    let fan = |levels: usize| {
        let mut out = String::from("template t1() = \"A\"\n");
        for i in 2..=levels {
            out.push_str(&format!(
                "template t{i}() = {}\n",
                vec![format!("t{}()", i - 1); 4].join(" + ")
            ));
        }
        format!("{out}oligo probe = rc(site) + t{levels}()")
    };
    assert!(codes(&fan(5)).is_empty());
    assert_eq!(codes(&fan(6)), ["E0874"]);
    assert_eq!(codes(&fan(16)), ["E0874"]);
}

#[test]
fn recursion_is_a_static_error_with_the_cycle() {
    let src = source(
        "template a(s: seq) = b(s) + \"A\"
template b(s: seq) = c(s)
template c(s: seq) = if 1 == 2 then a(s) else s
oligo probe = a(rc(site))",
    );
    let a = upl_check::analyze(&src);
    let found = errors(&a);
    assert_eq!(found.len(), 1, "{found:#?}");
    assert_eq!(found[0].code, "E0881");
    assert!(
        found[0].message.contains("a -> b -> c -> a"),
        "{}",
        found[0].message
    );
    assert_eq!(&src[found[0].span.start..found[0].span.end], "a");
    assert!(a.protocol.is_none());
}

#[test]
fn unused_templates_are_warned_about() {
    let a = upl_check::analyze(&source(
        "template used(s: seq) = helper(s)
template helper(s: seq) = s + \"A\"
template spare(s: seq) = s
oligo probe = used(rc(site))",
    ));
    let warned: Vec<(&str, &str)> = a
        .diagnostics
        .iter()
        .filter(|d| d.code != "W0003")
        .map(|d| (d.code, d.message.as_str()))
        .collect();
    assert_eq!(warned, [("W0020", "template `spare` is never called")]);
    assert!(a.protocol.is_some());
}

#[test]
fn a_loop_variable_is_not_visible_in_a_part_that_the_loop_reads() {
    // `tail` is checked on its own, whichever declaration reads it first.
    assert_eq!(
        codes("oligo probe = rc(site) + join(for k in 1 .. 3: tail)\npart tail = repeat(\"A\", k)"),
        ["E0300"]
    );
    assert_eq!(
        codes("part tail = repeat(\"A\", k)\noligo probe = rc(site) + join(for k in 1 .. 3: tail)"),
        ["E0300"]
    );
}

#[test]
fn the_explicit_form_keeps_the_templates() {
    let src = source(
        "template tailed(s: seq, arm: seq) = s + \"TT\" + arm\noligo probe = tailed(rc(site), code.short)",
    );
    let explicit = upl_check::format_explicit(&src).unwrap();
    assert!(explicit.contains("template tailed(s: seq, arm: seq) = s + \"TT\" + arm\n"));
    assert!(explicit.contains("oligo probe = tailed(rc(site), code.short)\n"));
    assert_eq!(upl_check::format_explicit(&explicit).unwrap(), explicit);
    let (a, b) = (upl_check::analyze(&src), upl_check::analyze(&explicit));
    assert_eq!(
        a.protocol.unwrap().sequences[0].expr.text(),
        b.protocol.unwrap().sequences[0].expr.text()
    );
}

// ---------------------------------------------------------------------------------------------
// Templates in libraries

/// Files in memory; the "checksum" of a file names it.
struct Files(HashMap<String, String>);

impl Loader for Files {
    fn load(&mut self, path: &str) -> Result<Loaded, String> {
        match self.0.get(path) {
            Some(text) => Ok(Loaded {
                text: text.clone(),
                sha256: format!("sha:{path}"),
            }),
            None => Err("no such file".to_string()),
        }
    }
}

fn with_files(main: &str, files: &[(&str, &str)]) -> Analysis {
    let mut files = Files(
        files
            .iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect(),
    );
    import::analyze(main, false, "main.upl", &mut files)
}

const LAYOUTS: &str = "library layouts \"probe layouts\"
import spacer from \"parts.upl\"
// Private to this library: a protocol that imports `tailed` does not see it.
template linked(a: seq, b: seq) = a + \"TT\" + b
template tailed(binding: seq, arm: seq, copies: int) =
  binding + join(for k in 1 .. copies: linked(\"A\", arm))
template doubled(s: seq) = twice(s)
import twice from \"lab/more.upl\"
";

const MORE: &str = "library more
template twice(s: seq) = linked(s) + linked(s)
template linked(s: seq) = s + \"G\"
";

const PARTS: &str = "library parts\npart spacer = \"TT\"\n";

const FILES: &[(&str, &str)] = &[
    ("layouts.upl", LAYOUTS),
    ("lab/more.upl", MORE),
    ("parts.upl", PARTS),
];

#[test]
fn an_imported_template_is_the_template_written_in_place() {
    let imported = with_files(
        &source(
            "import tailed, doubled from \"layouts.upl\"
oligo probe = tailed(rc(site), code.short, copies: 2) + doubled(code.long)",
        ),
        FILES,
    );
    assert!(
        imported.diagnostics.is_empty(),
        "{:#?}",
        imported.diagnostics
    );
    let a = imported.protocol.unwrap();
    let b = checked(
        "oligo probe = rc(site) + \"A\" + \"TT\" + code.short + \"A\" + \"TT\" + code.short + code.long + \"G\" + code.long + \"G\"",
    );
    assert_eq!(
        upl_check::explain::to_json(&a),
        upl_check::explain::to_json(&b)
    );
    assert_eq!(a.order, b.order);
    // What was imported, and every file the result depends on.
    let names: Vec<(&str, &str, &str)> = imported
        .imports
        .names
        .iter()
        .map(|n| (n.name.as_str(), n.kind, n.file.as_str()))
        .collect();
    assert_eq!(
        names,
        [
            ("tailed", "template", "layouts.upl"),
            ("doubled", "template", "layouts.upl")
        ]
    );
    let files: Vec<String> = imported.imports.list().into_iter().map(|f| f.0).collect();
    assert_eq!(files, ["lab/more.upl", "layouts.upl", "parts.upl"]);
    let json = import::explain_json(&a, &imported.imports);
    assert_eq!(json["imports"][0]["kind"], "template");
}

#[test]
fn the_templates_of_a_library_stay_in_the_library() {
    // `linked` of the library is not visible in the protocol, and a template the library
    // imports is not passed on.
    let hidden = with_files(
        &source("import tailed from \"layouts.upl\"\noligo probe = tailed(rc(site), code.short, copies: 1) + linked(site, site)"),
        FILES,
    );
    let found: Vec<&str> = errors(&hidden).iter().map(|d| d.code).collect();
    assert_eq!(found, ["E0301"]);
    let passed_on = with_files(
        &source("import twice from \"layouts.upl\"\noligo probe = twice(rc(site))"),
        FILES,
    );
    let found = errors(&passed_on);
    assert_eq!(found.len(), 1, "{found:#?}");
    assert_eq!(found[0].code, "E0806");
    assert!(
        found[0]
            .message
            .contains("an imported name is not passed on"),
        "{}",
        found[0].message
    );

    // The protocol and two libraries each have a `linked` of their own: every body calls
    // the one of its file.
    let own = with_files(
        &source(
            "import tailed from \"layouts.upl\"
import twice from \"lab/more.upl\"
template linked(a: seq) = a + \"CCC\"
oligo probe = tailed(rc(site), code.short, copies: 1) + twice(code.long) + linked(site.left)",
        ),
        FILES,
    );
    assert!(own.diagnostics.is_empty(), "{:#?}", own.diagnostics);
    assert_eq!(
        own.protocol.unwrap().sequences[0].expr.text(),
        "rc(site) + \"A\" + \"TT\" + code.short + code.long + \"G\" + code.long + \"G\" + site.left + \"CCC\""
    );
}

#[test]
fn an_imported_template_shares_the_namespace_of_the_protocol() {
    // A clash with a declaration of the file, with another import, and a second import.
    for (body, code) in [
        (
            "import tailed from \"layouts.upl\"\npart tailed = site.left\noligo probe = rc(site)",
            "E0807",
        ),
        (
            "import tailed from \"layouts.upl\"\ntemplate tailed(s: seq) = s\noligo probe = rc(site)",
            "E0807",
        ),
        (
            "import twice from \"lab/more.upl\"\nimport twice from \"other.upl\"\noligo probe = rc(site)",
            "E0807",
        ),
        (
            "import tailed, tailed from \"layouts.upl\"\noligo probe = rc(site)",
            "E0808",
        ),
    ] {
        let mut files = FILES.to_vec();
        files.push(("other.upl", "library other\ntemplate twice(s: seq) = s + s\n"));
        let a = with_files(&source(body), &files);
        let found: Vec<&str> = errors(&a).iter().map(|d| d.code).collect();
        assert_eq!(found, [code], "{body}");
    }
    // An imported template that nothing calls: the warning of its kind, at the import.
    let src =
        source("import tailed, doubled from \"layouts.upl\"\noligo probe = doubled(rc(site))");
    let a = with_files(&src, FILES);
    let [_, d] = &a.diagnostics[..] else {
        panic!("{:#?}", a.diagnostics);
    };
    assert_eq!(d.code, "W0020");
    assert_eq!(&src[d.span.start..d.span.end], "tailed");
    assert!(src[..d.span.start].ends_with("import "));
}

#[test]
fn a_problem_of_a_call_of_an_imported_template_points_into_both_files() {
    let lib = "library cut\ntemplate head(s: seq, n: int) = s[1 .. n]\n";
    let src =
        source("import head from \"cut.upl\"\noligo probe = head(site.left, n: 12) + site.right");
    let a = with_files(&src, &[("cut.upl", lib)]);
    let found = errors(&a);
    assert_eq!(found.len(), 1, "{found:#?}");
    let d = found[0];
    assert_eq!(d.code, "E0402");
    // The call in the protocol; the place in the body lies in the library, whose spans
    // start behind the protocol.
    assert_eq!(&src[d.span.start..d.span.end], "head(site.left, n: 12)");
    let label = &d.labels[0];
    assert_eq!(label.message, "in the body of template `head`");
    let base = a.imports.files[0].base;
    assert!(base > src.len());
    assert_eq!(&lib[label.span.start - base..label.span.end - base], "n");
}

#[test]
fn a_library_with_templates_is_checked_on_its_own() {
    let lib = |text: &str| with_files(text, FILES);
    // Clean, and without warnings about templates nothing calls.
    let a = lib(LAYOUTS);
    assert!(a.library);
    assert!(a.diagnostics.is_empty(), "{:#?}", a.diagnostics);
    assert!(a.protocol.is_none());
    // The body is checked; it does not read the declarations of its own library either.
    for (text, code) in [
        ("library l\ntemplate t(s: seq, n: int) = s + n\n", "E0215"),
        ("library l\ntemplate t(s: seq) = s + t(s)\n", "E0881"),
        ("library l\ntemplate t(s: seq, n: int) = s\n", "E0880"),
        (
            "library l\npart spacer = \"TT\"\ntemplate t(s: seq) = s + spacer\n",
            "E0879",
        ),
        (
            "library l\nimport spacer from \"parts.upl\"\ntemplate t(s: seq) = s + spacer\n",
            "E0879",
        ),
        (
            "library l\ntable r(arm: seq) { A = [\"ACGT\"] }\ntemplate t(s: seq) = s + r.arm\n",
            "E0879",
        ),
        (
            "library l\ntemplate t(s: seq) = s\npart t = \"AC\"\n",
            "E0100",
        ),
        (
            "library l\npart x = t(\"AC\")\ntemplate t(s: seq) = s\n",
            "E0810",
        ),
        ("library l\noligo x = \"AC\"\n", "E0809"),
    ] {
        let a = lib(text);
        let found: Vec<&str> = errors(&a).iter().map(|d| d.code).collect();
        assert_eq!(found, [code], "{text}");
    }
    let a = lib("library l\nmeasure g = gc(\"AC\")\n");
    assert!(
        errors(&a)[0].message.contains(
            "a library holds only `table`, `conditions`, constant `part`, `template`, `extern` and `import` declarations"
        ),
        "{}",
        errors(&a)[0].message
    );
    // A broken template of a library does not concern a protocol that imports another one.
    let broken =
        "library b\ntemplate good(s: seq) = s + \"A\"\ntemplate bad(s: seq) = s + nowhere\n";
    let a = with_files(
        &source("import good from \"b.upl\"\noligo probe = good(rc(site)) + code.short"),
        &[("b.upl", broken)],
    );
    assert!(a.diagnostics.is_empty(), "{:#?}", a.diagnostics);
    let a = with_files(
        &source("import bad from \"b.upl\"\noligo probe = bad(rc(site))"),
        &[("b.upl", broken)],
    );
    let found: Vec<&str> = errors(&a).iter().map(|d| d.code).collect();
    assert_eq!(found, ["E0879"]);
}
