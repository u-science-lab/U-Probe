//! Measure expressions (`compiler/spec/upl.md` section 22) in the checker: the type and
//! unit of every operation, what an operand may be, where a derived measurement may be
//! read, and what `explain` and the explicit form say. The diagnostics themselves
//! (`E0890`-`E0895`) are in `negative.rs`.

use upl_check::hir::{Arith, Type};

const HEAD: &str = r#"protocol p
reference hg38
targets {
  gene GAPDH with panel a
  gene ACTB with panel b
}
table panel(min_tm: C, n: int, tags: seq[2]) {
  a = [50, 4, ["AC", "GGT"]]
  b = [46.5, 6, ["TT", "C"]]
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM)
site = windows(mrna(), length: 30 nt, parts: [left 15 nt, right 15 nt])
oligo probe = rc(site)
measure g = gc(site)
measure runs = max_homopolymer(site)
measure t = tm(probe, at: hyb)
measure t2 = tm(rc(site.left), at: hyb)
measure e = fold(probe, at: hyb)
measure len = length(site)
measure ok = matches(site, "GG")
emit probe
"#;

fn analyze(body: &str) -> upl_check::Analysis {
    upl_check::analyze(&format!("{HEAD}{body}\n"))
}

fn codes(body: &str) -> Vec<&'static str> {
    analyze(body).diagnostics.iter().map(|d| d.code).collect()
}

fn errors(body: &str) -> Vec<&'static str> {
    analyze(body)
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| d.code)
        .collect()
}

/// The type of `measure x = EXPR`, as `explain` prints it.
fn type_of(expr: &str) -> String {
    let a = analyze(&format!("measure x = {expr}"));
    let p = a
        .protocol
        .unwrap_or_else(|| panic!("{expr}: {:?}", a.diagnostics));
    let m = p.measures.iter().find(|m| m.name == "x").unwrap();
    assert!(m.call.arith().is_some());
    m.ty.to_string()
}

#[test]
fn the_type_follows_the_units_of_the_operands() {
    let cases = [
        // Plain numbers: two ints stay an int, except under `/`.
        ("runs + 1", "int"),
        ("runs - runs", "int"),
        ("runs * 2", "int"),
        ("runs / 2", "float"),
        ("-runs", "int"),
        ("g + runs", "float"),
        ("g * 100", "float"),
        ("g - 50 %", "float"),
        ("1 / (1 + runs)", "float"),
        ("count(g > 0.5, ok)", "int"),
        ("g / (1 + count(g > 0.5))", "float"),
        // One dimension on both sides of `+` and `-`.
        ("t - t2", "temperature"),
        ("t + 2.5 C", "temperature"),
        ("e + 1 kcal/mol", "energy"),
        ("len - 2 nt", "length"),
        ("-e", "energy"),
        // A quantity scaled by a number keeps its unit, on either side of `*`.
        ("t * 2", "temperature"),
        ("0.5 * (t + t2)", "temperature"),
        ("(t + t2) / 2", "temperature"),
        ("e * g", "energy"),
        ("e / runs", "energy"),
        // A quantity divided by its own dimension is a plain ratio.
        ("e / 2 kcal/mol", "float"),
        ("len / 30 nt", "float"),
        ("(t - t2) * (e / 1 kcal/mol)", "temperature"),
    ];
    for (expr, ty) in cases {
        assert_eq!(type_of(expr), ty, "{expr}");
    }
}

#[test]
fn units_that_do_not_combine_are_refused() {
    for expr in [
        "t + g",
        "t + 1",
        "1 - t",
        "t + e",
        "e - len",
        "t * t2",
        "e * len",
        "1 / t",
        "g / e",
        "e / t",
        "t / t2",
        "t / 10 C",
        "t + 50 %",
        "(t - t2) + runs",
    ] {
        assert_eq!(errors(&format!("measure x = {expr}")), ["E0891"], "{expr}");
    }
    // One report for one mistake: the error does not spread to the enclosing operations.
    assert_eq!(errors("measure x = ((t + g) * 2 - 1) / 3"), ["E0891"]);
    // The message names both sides and what to write.
    let a = analyze("measure x = t - 5");
    let d = a.diagnostics.iter().find(|d| d.code == "E0891").unwrap();
    assert!(d.message.contains("`t` - `5`"), "{}", d.message);
    assert!(d.message.contains("with its unit (`C`)"), "{}", d.message);
    assert_eq!(d.labels.len(), 2);
}

#[test]
fn operands_are_numeric_measurements_and_literals() {
    for (expr, code) in [
        ("ok + 1", "E0890"),
        ("probe + 1", "E0311"),
        ("hyb * 2", "E0311"),
        ("gc(site) / 2", "E0890"),
        ("spread(t, t2) / 2 C", "E0890"),
        ("panel.n * g", "E0890"),
        ("site.left + 1", "E0890"),
        ("\"AT\" + g", "E0890"),
        ("site * 2", "E0890"),
        ("(if g > 0.5 then 1 else 0) + runs", "E0890"),
        ("index + runs", "E0300"),
        ("nothing * 2", "E0300"),
        ("x + 1", "E0103"),
        ("g / 0", "E0892"),
        ("g / 0.0", "E0892"),
        ("g / 0 %", "E0892"),
        ("e / 0 kcal/mol", "E0892"),
        ("g / (1 - 1)", "E0892"),
        ("g / -(2 * 0)", "E0892"),
        ("2 * 3", "E0893"),
        ("-(1 + 2) / 4", "E0893"),
        ("37 C", "E0893"),
    ] {
        assert_eq!(errors(&format!("measure x = {expr}")), [code], "{expr}");
    }
    // A divisor that is zero only for some candidates is not an error: the value is
    // undefined for those (`upl-exec/tests/measure_arith.rs`).
    assert_eq!(errors("measure x = g / (runs - 2)"), Vec::<&str>::new());
    assert_eq!(errors("measure x = g / count(ok)"), Vec::<&str>::new());
    // A name alone is a measurement under a second name.
    assert_eq!(type_of("(t)"), "temperature");
}

#[test]
fn arithmetic_is_written_only_in_a_measure() {
    for body in [
        "require g <= 1 - 0.4",
        "require g * 2 <= 1",
        "part x = repeat(site.left, 2 * 2)",
        "select { take_evenly(panel.n - 1) }",
        "measure x = count(g > 1 - 0.5)",
    ] {
        assert_eq!(errors(body), ["E0894"], "{body}");
    }
    // What was written with `+` and unary `-` before still is.
    assert_eq!(
        errors("part x = cycle(panel.tags, index + panel.n + -1)"),
        Vec::<&str>::new()
    );
}

#[test]
fn conditions_of_count_follow_the_rules_of_require() {
    for body in [
        "measure x = count(g > 0.5)",
        "measure x = count(g in 0.4 .. 0.6, not ok, t >= panel.min_tm, t > t2, runs == 3)",
        "measure x = count((g > 0.5 or ok) and e <= 2 kcal/mol)",
    ] {
        assert_eq!(errors(body), Vec::<&str>::new(), "{body}");
    }
    for (body, code) in [
        ("measure x = count(g)", "E0214"),
        ("measure x = count(t > 60)", "E0203"),
        ("measure x = count(t > 2 nt)", "E0204"),
        ("measure x = count(g > 40)", "E0219"),
        ("measure x = count(panel.n > 3)", "E0412"),
        ("measure x = count(probe > 1)", "E0311"),
        ("measure x = count(g in 0.6 .. 0.4)", "E0208"),
    ] {
        assert_eq!(errors(body), [code], "{body}");
    }
}

#[test]
fn a_derived_measurement_is_a_measurement_everywhere() {
    let body = r#"measure flags = count(g > 60 %, runs >= 4)
measure score = g / (1 + flags)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 1, strand: sense)
measure gap = spread(score, g)
part tail = if score > 0.3 then "AA" else "TTT"
measure again = score * 2 - flags
require score >= 0.1 and flags <= 1
require score <= g
select {
  spacing(2 nt, prefer: flags)
  pool_limit(genes, max_per_gene: 2, rank: [score descending])
  take_uniform(8, by: {score: 1, again: 0.5}, seed: 1)
  take_best(4, by: [score descending, flags ascending])
  order(score descending)
}
summary(columns: [score, flags, again, gap])"#;
    // `relax` replaces a requirement on a derived measurement like any other.
    let relaxed = analyze(
        "measure flags = count(g > 60 %, runs >= 4)\nmeasure score = g / (1 + flags)\n\
         require score >= 0.1\nrequire flags <= 1\nselect { take_best(4, by: score descending) }\n\
         relax when count < 3 { level { require score >= 0.05 } level { require flags <= 2 } }",
    );
    assert!(relaxed.protocol.is_some(), "{:#?}", relaxed.diagnostics);
    let a = analyze(body);
    let p = a.protocol.unwrap_or_else(|| {
        panic!(
            "{:#?}",
            a.diagnostics
                .iter()
                .filter(|d| d.is_error())
                .collect::<Vec<_>>()
        )
    });
    let m = |name: &str| p.measures.iter().find(|m| m.name == name).unwrap();
    assert_eq!(m("score").ty, Type::Float);
    assert_eq!(m("flags").ty, Type::Int);
    assert!(matches!(m("flags").call.arith(), Some(Arith::Count(c)) if c.len() == 2));
    assert_eq!(m("score").call.text(), "g / (1 + flags)");
    assert_eq!(m("again").call.text(), "score * 2 - flags");
    // The dependency order: a derived measurement after what it reads.
    let at = |name: &str| p.measures.iter().position(|m| m.name == name).unwrap();
    let order: Vec<usize> = p
        .order
        .iter()
        .filter_map(|i| match i {
            upl_check::hir::Item::Decl(upl_check::hir::DeclRef::Measure(i)) => Some(*i),
            _ => None,
        })
        .collect();
    let pos = |name: &str| order.iter().position(|i| *i == at(name)).unwrap();
    assert!(pos("g") < pos("flags") && pos("flags") < pos("score") && pos("score") < pos("again"));
}

#[test]
fn index_dependence_passes_through_an_expression() {
    let body = "oligo tagged = rc(site) + cycle(panel.tags, index)\nmeasure tg = gc(tagged)\nmeasure shift = tg - g\nmeasure over = count(tg > g)";
    let src = format!("{HEAD}{body}\n").replace("emit probe", "emit probe, tagged");
    let a = upl_check::analyze(&src);
    let p = a.protocol.unwrap_or_else(|| panic!("{:?}", a.diagnostics));
    for name in ["shift", "over"] {
        assert!(
            p.measures
                .iter()
                .find(|m| m.name == name)
                .unwrap()
                .index_dependent,
            "{name}"
        );
    }
    assert!(
        !p.measures
            .iter()
            .find(|m| m.name == "g")
            .unwrap()
            .index_dependent
    );
    // It exists only after selection: no requirement and no step reads it.
    for reader in [
        "require shift <= 0.1",
        "select { take_best(2, by: over ascending) }",
    ] {
        let a = upl_check::analyze(&format!("{src}{reader}\n"));
        let errors: Vec<&str> = a
            .diagnostics
            .iter()
            .filter(|d| d.is_error())
            .map(|d| d.code)
            .collect();
        assert_eq!(errors, ["E0506"], "{reader}");
    }
}

#[test]
fn an_expression_over_a_design_level_measurement_is_refused() {
    // A design-level measurement is one value per instance, not a column of candidates
    // (`upl.md` 21.4): nothing built per candidate reads it.
    let body = "oligo bridge per design = \"ACGTACGTACGTACGTACGT\"\nmeasure bridge_gc = gc(bridge)\nmeasure mixed = g - bridge_gc";
    let src = format!("{HEAD}{body}\n").replace("emit probe", "emit probe, bridge");
    let a = upl_check::analyze(&src);
    let errors: Vec<&str> = a
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| d.code)
        .collect();
    // (`E0565`: the fixture emits the design-level oligo, which is beside the point.)
    assert!(errors.contains(&"E0569"), "{errors:?}");
}

#[test]
fn the_range_of_a_count_is_known() {
    let codes = |body: &str| -> Vec<&'static str> {
        codes(body).into_iter().filter(|c| *c != "W0003").collect()
    };
    assert_eq!(
        codes("measure flags = count(g > 0.5, ok)\nrequire flags <= 1"),
        Vec::<&str>::new()
    );
    assert!(codes("measure flags = count(g > 0.5, ok)\nrequire flags <= 2").contains(&"W0015"));
    assert!(codes("measure flags = count(g > 0.5, ok)\nrequire flags > 2").contains(&"E0219"));
    assert!(codes("measure flags = count(g > 0.5, ok)\nrequire flags < 0").contains(&"E0219"));
    // An expression has no known range.
    assert_eq!(
        codes("measure flags = count(g > 0.5, ok)\nmeasure s = g / (1 + flags)\nrequire s <= 40"),
        Vec::<&str>::new()
    );
}

#[test]
fn lookup_takes_a_table_of_sequences() {
    let ok = "part pair = site[15 .. 16]\nmeasure w = lookup(pair, {\"AT\": 1.0, \"TA\": 0.8, \"GC\": -1, \"CG\": 0}, otherwise: 0.5)\nmeasure s = w / (1 + runs)";
    let a = analyze(ok);
    assert!(
        a.diagnostics.iter().all(|d| !d.is_error()),
        "{:?}",
        a.diagnostics
    );
    let p = a.protocol.unwrap();
    let w = p.measures.iter().find(|m| m.name == "w").unwrap();
    assert_eq!(w.ty, Type::Float);
    assert_eq!(
        w.call.text(),
        "lookup(pair, {AT: 1.0, TA: 0.8, GC: -1, CG: 0}, otherwise: 0.5)"
    );
    for (call, code) in [
        ("lookup(site[1 .. 2], {\"AT\": 1.0})", "E0201"),
        (
            "lookup(site[1 .. 2], {\"AT\": 1.0, \"at\": 2}, otherwise: 0)",
            "E0895",
        ),
        ("lookup(site[1 .. 2], {\"AU\": 1.0}, otherwise: 0)", "E0895"),
        ("lookup(site[1 .. 2], {\"\": 1.0}, otherwise: 0)", "E0895"),
        (
            "lookup(site[1 .. 2], {\"AT\": 1.0, \"TAG\": 1}, otherwise: 0)",
            "E0895",
        ),
        ("lookup(site[1 .. 3], {\"AT\": 1.0}, otherwise: 0)", "E0895"),
        ("lookup(site, {\"AT\": 1.0}, otherwise: 0)", "E0895"),
        ("lookup(site[1 .. 2], {}, otherwise: 0)", "E0895"),
        (
            "lookup(site[1 .. 2], {\"AT\": 1.0, \"AT\": 2}, otherwise: 0)",
            "E0110",
        ),
        ("lookup(site[1 .. 2], {\"AT\": 2 C}, otherwise: 0)", "E0205"),
        (
            "lookup(site[1 .. 2], {\"AT\": 1.0}, otherwise: panel.n)",
            "E0412",
        ),
        ("lookup(site[1 .. 2], [1.0], otherwise: 0)", "E0200"),
        ("lookup(g, {\"AT\": 1.0}, otherwise: 0)", "E0200"),
    ] {
        assert_eq!(errors(&format!("measure w = {call}")), [code], "{call}");
    }
    // A key is a name: an identifier that is a sequence is the key its string is, and the
    // canonical text writes it bare.
    assert_eq!(
        errors("measure w = lookup(site[1 .. 2], {AT: 1.0, \"TA\": 1.0}, otherwise: 0)"),
        Vec::<&str>::new()
    );
    assert_eq!(
        errors("measure w = lookup(site[1 .. 2], {AT: 1.0, \"AT\": 1.0}, otherwise: 0)"),
        ["E0110"]
    );
}

#[test]
fn explain_prints_the_expression() {
    let a = analyze("measure flags = count(g > 60 %, runs >= 4)\nmeasure score = (g) / (1 + flags) from \"the paper\"");
    let p = a.protocol.unwrap();
    let json = upl_check::explain::to_json(&p);
    let decls = json["declarations"].as_array().unwrap();
    let score = decls
        .iter()
        .find(|d| d["kind"] == "measure" && d["name"] == "score")
        .unwrap();
    assert_eq!(score["function"], "arith");
    assert_eq!(score["expr"], "g / (1 + flags)");
    assert_eq!(score["type"], "float");
    assert_eq!(score["reads"], serde_json::json!(["g", "flags"]));
    assert_eq!(score["from"], serde_json::json!(["the paper"]));
    assert_eq!(score["index_dependent"], false);
    assert_eq!(score["args"][0]["value"], "g / (1 + flags)");
    let flags = decls
        .iter()
        .find(|d| d["kind"] == "measure" && d["name"] == "flags")
        .unwrap();
    assert_eq!(flags["expr"], "count(g > 60 %, runs >= 4)");
    assert_eq!(flags["type"], "int");
    // A measurement that is a call has no `expr`.
    let g = decls
        .iter()
        .find(|d| d["kind"] == "measure" && d["name"] == "g")
        .unwrap();
    assert!(g.get("expr").is_none());
    let text = upl_check::explain::to_text(&p);
    assert!(
        text.contains("measure score = g / (1 + flags)    [float; derived]\n"),
        "{text}"
    );
    assert!(text.contains("measure flags = count(g > 60 %, runs >= 4)    [int; derived]\n"));
}

#[test]
fn the_explicit_form_keeps_the_expression_and_checks_to_the_same_protocol() {
    let src = format!(
        "{HEAD}measure flags = count(g > 60 %, runs >= 4)\nmeasure score = g / (1 + flags)\nselect {{ take_best(3, by: score descending) }}\n"
    );
    let explicit = upl_check::format_explicit(&src).unwrap();
    assert!(
        explicit.contains("measure score = g / (1 + flags)\n"),
        "{explicit}"
    );
    assert!(explicit.contains("measure flags = count(g > 60 %, runs >= 4)\n"));
    // Defaults of the calls around it are written out as before.
    assert!(explicit.contains("measure runs = max_homopolymer(site, bases: \"ACGT\")"));
    let (a, b) = (upl_check::analyze(&src), upl_check::analyze(&explicit));
    assert!(
        b.diagnostics.iter().all(|d| !d.is_error()),
        "{:?}",
        b.diagnostics
    );
    let text = |a: &upl_check::Analysis| {
        a.protocol
            .as_ref()
            .unwrap()
            .measures
            .iter()
            .map(|m| format!("{} = {}", m.name, m.call.text()))
            .collect::<Vec<_>>()
    };
    assert_eq!(text(&a), text(&b));
}

/// A table column that is refused as an operand (`E0890`) is still a read of its table: no
/// "no expression reads table" (`W0003`) next to the error.
#[test]
fn a_refused_table_column_is_not_followed_by_an_unused_table() {
    let src = r#"protocol p
targets { sequence t = "ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGG" with base_panel t }
table base_panel(busy_from: nt, busy_to: nt) {
  t = [40, 80]
}
site = windows(literal(), length: 20 nt)
oligo probe = rc(site)
measure last = end(site)
measure gap_before = base_panel.busy_from - last
require gap_before >= 5 nt
emit probe
"#;
    let found: Vec<&str> = upl_check::analyze(src)
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect();
    assert_eq!(found, ["E0890"]);
    // A table that nothing names keeps its warning.
    let unused = src
        .replace("measure gap_before = base_panel.busy_from - last\n", "")
        .replace("require gap_before >= 5 nt\n", "");
    let found: Vec<&str> = upl_check::analyze(&unused)
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect();
    assert!(found.contains(&"W0003"), "{found:?}");
}

/// `pM` is a concentration like `nM`: `1 pM` is `0.001 nM`.
#[test]
fn picomolar_is_a_concentration_unit() {
    let src = |probe: &str| {
        format!(
            r#"protocol p
targets {{ sequence t = "ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGG" }}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: {probe})
site = windows(literal(), length: 20 nt)
oligo probe = rc(site)
measure bound = bound_fraction(site, at: hyb, target: dna)
require bound >= 1 %
emit probe
"#
        )
    };
    let value = |probe: &str| {
        let a = upl_check::analyze(&src(probe));
        assert!(a.diagnostics.is_empty(), "{probe}: {:#?}", a.diagnostics);
        let p = a.protocol.unwrap();
        let arg = p.conditions[0].call.arg("probe").unwrap().value.clone();
        arg.expr().and_then(|e| e.constant()).unwrap()
    };
    let pm = value("250 pM");
    assert!((pm - 2.5e-10).abs() < 1e-22, "{pm}");
    assert!((value("1 pM") - value("0.001 nM")).abs() < 1e-24);
    assert_eq!(
        upl_check::builtins::unit_exp10(upl_syntax::ast::Unit::Picomolar),
        -12
    );
}
