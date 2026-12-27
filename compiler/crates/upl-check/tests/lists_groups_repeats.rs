//! Table columns, `abs`, `min` and `max` in measure expressions (`upl.md` 22.6), groups of
//! a select step (`per:`, section 10), `nearest_junction` (9.2) and `max_tandem_repeat`
//! (section 9) in the checker: types, what is accepted where, the text of the messages and
//! what `explain` says. One case per diagnostic code is in `negative.rs`.

use upl_check::hir::{Arith, Type};

const HEAD: &str = r#"protocol p
reference hg38
targets {
  transcript a = "ENST00000356142" of RAC1 with panel A with code A
  transcript b = "ENST00000348035" of RAC1 with panel B with code B
}
table panel(at: nt[], starts: nt[], ends: nt[], three: int[3], weights: float[], max_tm: C, n: int, margin: nt, half: nt) {
  A = [[310, 742], [300, 730], [331, 761], [1, 2, 3], [0.5], 60, 2, 75, 12.5]
  B = [[], [], [], [4, 5, 6], [], 62.5, 3, 50, 10]
}
table code(tags: seq[4]) {
  A = [["ACGTACGTAC", "CCGTACGTAA", "GGTTACGTCA", "TTAAACGTGA"]]
  B = [["ACGTACGTCC", "CCGTACGTGG", "GGTTACGTTT", "TTAAACGTAC"]]
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM)
site = windows(mrna(), length: 30 nt, parts: [up 15 nt, down 15 nt])
oligo probe = rc(site)
measure g = gc(site)
measure runs = max_homopolymer(site)
measure t = tm(probe, at: hyb)
measure pos = end(site.up)
measure first = start(site)
measure last = end(site)
measure ok = matches(site, "GG")
emit probe
"#;

fn analyze(body: &str) -> upl_check::Analysis {
    upl_check::analyze(&format!("{HEAD}{body}\n"))
}

fn errors(body: &str) -> Vec<&'static str> {
    analyze(body)
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| d.code)
        .collect()
}

/// The warnings, without those about what the head leaves unread (`W0001`, `W0003`).
fn warnings(body: &str) -> Vec<&'static str> {
    analyze(body)
        .diagnostics
        .iter()
        .filter(|d| !d.is_error() && !matches!(d.code, "W0001" | "W0003"))
        .map(|d| d.code)
        .collect()
}

fn message(body: &str, code: &str) -> String {
    let a = analyze(body);
    a.diagnostics
        .iter()
        .find(|d| d.code == code)
        .unwrap_or_else(|| panic!("no {code} in {:?}", a.diagnostics))
        .message
        .clone()
}

fn protocol(body: &str) -> upl_check::hir::Protocol {
    let a = analyze(body);
    a.protocol
        .unwrap_or_else(|| panic!("{body}: {:?}", a.diagnostics))
}

fn type_of(expr: &str) -> String {
    let p = protocol(&format!("measure x = {expr}"));
    let m = p.measures.iter().find(|m| m.name == "x").unwrap();
    assert!(m.call.arith().is_some(), "{expr}");
    m.ty.to_string()
}

// ---- table columns as operands -----------------------------------------------------------

#[test]
fn a_number_column_is_an_operand_with_the_type_of_the_column() {
    for (expr, ty) in [
        ("panel.max_tm - t", "temperature"),
        ("t - panel.max_tm", "temperature"),
        ("pos + panel.margin", "length"),
        ("runs * panel.n", "int"),
        ("g * panel.n", "float"),
        ("(pos - panel.margin) / panel.half", "float"),
        ("-panel.margin + pos", "length"),
    ] {
        assert_eq!(type_of(expr), ty, "{expr}");
    }
    // The units are checked as for a measurement.
    assert_eq!(errors("measure x = t + panel.n"), ["E0891"]);
    assert_eq!(errors("measure x = t - panel.margin"), ["E0891"]);
    // The expression still reads a measurement: a number per target is no column.
    assert_eq!(errors("measure x = panel.n * 2"), ["E0893"]);
    assert_eq!(errors("measure x = min(panel.three)"), ["E0893"]);
    // A column in a measure expression is a read of its table (no `W0003`), and the
    // measurement reads nothing else.
    let p = protocol("measure room = panel.max_tm - t\nrequire room >= 2 C");
    let m = p.measures.iter().find(|m| m.name == "room").unwrap();
    assert!(m.reads.iter().any(|r| p.decl_name(*r) == "t"));
    assert!(m.reads.iter().any(|r| p.decl_name(*r) == "panel"));
    assert!(!m.index_dependent);
}

#[test]
fn the_table_of_an_operand_is_bound_by_every_target() {
    let src = format!("{HEAD}measure room = panel.max_tm - t\nrequire room >= 2 C\n")
        .replace("of RAC1 with panel B with code B", "of RAC1 with code B");
    let a = upl_check::analyze(&src);
    let found: Vec<&str> = a
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| d.code)
        .collect();
    assert_eq!(found, ["E0407"]);
    let d = a.diagnostics.iter().find(|d| d.code == "E0407").unwrap();
    assert!(
        d.message.contains("target `b` binds no row"),
        "{}",
        d.message
    );
}

#[test]
fn what_is_no_number_is_no_operand() {
    for expr in ["code.tags + g", "site.up + g", "min(g, site.up)"] {
        assert_eq!(errors(&format!("measure x = {expr}")), ["E0890"], "{expr}");
    }
    let m = message("measure x = site.up + g", "E0890");
    assert!(m.contains("`site.up`, a part of the site"), "{m}");
    assert!(m.contains("measure it first"), "{m}");
    // Columns stay out of the arguments of a measurement function and off the left of a
    // comparison: the expression is named in a `measure`.
    assert_eq!(
        errors("measure x = max_homopolymer(site, positions: 1 .. panel.n)"),
        ["E0412"]
    );
    assert_eq!(errors("require panel.max_tm >= t"), ["E0412"]);
}

// ---- abs, min, max ---------------------------------------------------------------------------

#[test]
fn abs_and_the_extremes_of_several_values() {
    for (expr, ty) in [
        ("abs(pos - first)", "length"),
        ("abs(g - 0.5)", "float"),
        ("abs(runs - 3)", "int"),
        ("min(runs, 4)", "int"),
        ("max(runs, g)", "float"),
        ("min(t, panel.max_tm, 55 C)", "temperature"),
        ("max(pos - first, last - pos)", "length"),
        ("g / max(1, runs)", "float"),
        ("min(runs, count(ok, g > 0.5))", "int"),
        ("abs(min(pos, 50 nt) - max(first, 20 nt))", "length"),
    ] {
        assert_eq!(type_of(expr), ty, "{expr}");
    }
    for (expr, code) in [
        ("min(t, g)", "E0891"),
        ("min(t, 55)", "E0891"),
        ("max(pos, t)", "E0891"),
        ("abs()", "E0898"),
        ("abs(g, runs)", "E0898"),
        ("abs(g, otherwise: 0)", "E0898"),
        ("min()", "E0898"),
        ("min(g, runs, otherwise: 0)", "E0898"),
        ("min(g, 1 .. 2)", "E0898"),
        ("min(g, [1, 2])", "E0898"),
        ("max(g, runs, by: 2)", "E0898"),
        ("min(g)", "E0896"),
        ("max(g + runs)", "E0896"),
        ("min(ok, runs)", "E0890"),
        ("min(gc(site), 1)", "E0890"),
        ("min(g, 2) / 0", "E0892"),
        ("min(1, 2) + abs(-3)", "E0893"),
    ] {
        assert_eq!(errors(&format!("measure x = {expr}")), [code], "{expr}");
    }
    let m = message("measure x = min(g)", "E0896");
    assert!(m.contains("`min` of one value reduces a list"), "{m}");
    assert!(m.contains("`min(a, b)`"), "{m}");
    // The three words are functions only in a measure expression and are not reserved.
    assert_eq!(errors("part x = min(site.up, site.down)"), ["E0301"]);
    assert_eq!(errors("measure x = count(min(g, 1) > 0.5)"), ["E0301"]);
    assert_eq!(
        errors("measure min = gc(site)\nmeasure abs = min + 1\nmeasure max = abs(abs - min)"),
        [] as [&str; 0]
    );
}

#[test]
fn the_tree_of_an_expression_is_what_is_written() {
    let p = protocol("measure x = min(abs(pos - panel.at), otherwise: 100 nt) - panel.margin");
    let m = p.measures.iter().find(|m| m.name == "x").unwrap();
    let Some(Arith::Binary(_, lhs, rhs)) = m.call.arith() else {
        panic!()
    };
    let Arith::Reduce {
        body, otherwise, ..
    } = &**lhs
    else {
        panic!("{lhs:?}")
    };
    assert!(matches!(&**body, Arith::Abs(_)));
    assert_eq!(otherwise.as_ref().unwrap().constant(), Some(100.0));
    assert!(
        matches!(&**rhs, Arith::Operand(e) if e.ty == Type::Quantity(upl_check::builtins::Dim::Length))
    );
    assert_eq!(
        m.call.arith().unwrap().text(),
        "min(abs(pos - panel.at), otherwise: 100 nt) - panel.margin"
    );
    assert_eq!(m.ty.to_string(), "length");
}

// ---- reductions over list columns ------------------------------------------------------------

#[test]
fn a_reduction_reads_the_elements_of_its_list_columns() {
    for (expr, ty) in [
        (
            "min(abs(pos - panel.at), otherwise: 1_000_000 nt)",
            "length",
        ),
        ("max(panel.at - pos, otherwise: 0 nt)", "length"),
        (
            "min(max(panel.starts - last, first - panel.ends), otherwise: 1000 nt)",
            "length",
        ),
        ("min(runs + panel.three)", "int"),
        ("max(g * panel.three)", "float"),
        ("max(runs * panel.three, otherwise: 0.5)", "float"),
        ("min(g * panel.weights, otherwise: 1)", "float"),
        (
            "min(abs(pos - panel.at), otherwise: 100 nt) - panel.margin",
            "length",
        ),
        (
            "min(abs(pos - panel.at) / panel.half, otherwise: 10)",
            "float",
        ),
    ] {
        assert_eq!(type_of(expr), ty, "{expr}");
    }
}

#[test]
fn a_list_column_outside_a_reduction_is_refused() {
    for expr in [
        "pos - panel.at",
        "abs(pos - panel.at)",
        "max(pos - panel.at, 0 nt)",
        "runs + panel.three",
        "min(abs(pos - panel.at), otherwise: 0 nt) + panel.at",
    ] {
        assert_eq!(errors(&format!("measure x = {expr}")), ["E0896"], "{expr}");
    }
    let m = message("measure x = pos - panel.at", "E0896");
    assert!(m.contains("`panel.at` is a list"), "{m}");
    assert!(m.contains("min(abs(position - panel.at))"), "{m}");
    // One reduction reads the list; a second one inside it has nothing left to reduce.
    for expr in [
        "min(max(pos - panel.at), otherwise: 0 nt)",
        "max(min(abs(pos - panel.at)) + panel.starts)",
    ] {
        assert_eq!(errors(&format!("measure x = {expr}")), ["E0896"], "{expr}");
    }
    // A measurement named inside a reduction is a value of the candidate, whatever its own
    // expression reads.
    assert_eq!(
        errors(
            "measure near = min(abs(pos - panel.at), otherwise: 0 nt)\n\
             measure x = max(near - panel.ends, otherwise: 0 nt)\nrequire x >= 0 nt"
        ),
        [] as [&str; 0]
    );
}

#[test]
fn the_lists_of_one_reduction_have_one_length_in_every_row() {
    // `at`, `from` and `to` have 2 and 0 elements in the two rows; `three` always 3.
    assert_eq!(
        errors("measure x = min(max(panel.starts - last, first - panel.ends), otherwise: 0 nt)"),
        [] as [&str; 0]
    );
    let body = "measure x = min(runs * panel.three + g * panel.weights)";
    assert_eq!(errors(body), ["E0897"]);
    let m = message(body, "E0897");
    assert!(
        m.contains("row `A` has 3 element(s) in `panel.three` and 1 in `panel.weights`"),
        "{m}"
    );
    // Two tables are never side by side.
    let src = format!("{HEAD}measure x = min(abs(pos - panel.at) + other.gap, otherwise: 0 nt)\n")
        .replace(
            "table code",
            "table other(gap: nt[]) {\n  A = [[1, 2]]\n}\ntable code",
        )
        .replace(
            "with panel A with code A",
            "with panel A with code A with other A",
        )
        .replace(
            "with panel B with code B",
            "with panel B with code B with other A",
        );
    let a = upl_check::analyze(&src);
    let d = a.diagnostics.iter().find(|d| d.code == "E0897").unwrap();
    assert!(d.message.contains("lists of two tables"), "{}", d.message);
}

#[test]
fn an_empty_list_needs_otherwise() {
    // Row `B` has no element in `at`: undefined without `otherwise:`, and said so.
    let body = "measure near = min(abs(pos - panel.at))\nrequire near >= 75 nt";
    assert_eq!(errors(body), [] as [&str; 0]);
    assert_eq!(warnings(body), ["W0045"]);
    let m = message(body, "W0045");
    assert!(
        m.contains("row `B` of `panel` has no element in `at`"),
        "{m}"
    );
    assert!(
        m.contains("min(abs(pos - panel.at), otherwise: ...)"),
        "{m}"
    );
    // With it, and for a list that is never empty, nothing is said.
    for body in [
        "measure near = min(abs(pos - panel.at), otherwise: 1_000_000 nt)\nrequire near >= 75 nt",
        "measure near = min(runs + panel.three)\nrequire near >= 2",
    ] {
        assert_eq!(warnings(body), [] as [&str; 0], "{body}");
    }
    // `otherwise:` is a constant of the type of the reduction.
    for (expr, code) in [
        ("min(abs(pos - panel.at), otherwise: 5)", "E0891"),
        ("min(abs(pos - panel.at), otherwise: 5 C)", "E0891"),
        ("min(abs(pos - panel.at), otherwise: pos)", "E0898"),
        ("min(abs(pos - panel.at), otherwise: panel.margin)", "E0898"),
        ("min(abs(pos - panel.at), otherwise: 1 nt .. 2 nt)", "E0898"),
        (
            "min(abs(pos - panel.at), otherwise: 1 nt, otherwise: 2 nt)",
            "E0898",
        ),
    ] {
        assert_eq!(errors(&format!("measure x = {expr}")), [code], "{expr}");
    }
}

#[test]
fn a_list_of_any_length_holds_numbers_and_is_read_by_reductions_only() {
    // Declared for sequences or text.
    for ty in ["seq[]", "text[]"] {
        let src = format!("{HEAD}measure x = g + 1\nrequire x > 0\n")
            .replace("tags: seq[4]", &format!("tags: seq[4], more: {ty}"))
            .replace("\"TTAAACGTGA\"]]", "\"TTAAACGTGA\"], []]")
            .replace("\"TTAAACGTAC\"]]", "\"TTAAACGTAC\"], []]");
        let a = upl_check::analyze(&src);
        assert!(
            a.diagnostics.iter().any(|d| d.code == "E0899"),
            "{ty}: {:?}",
            a.diagnostics
        );
    }
    // Read where a list has to state its length, or where one number is expected.
    for body in [
        "part x = cycle(panel.at, index)",
        "part x = site[1 .. panel.at]",
        "require pos >= panel.at",
        "measure x = count(pos >= panel.at)",
        "select { take_evenly(panel.at) }",
        "select { spacing(panel.at) }",
    ] {
        let found = errors(body);
        assert!(found.contains(&"E0899"), "{body}: {found:?}");
    }
    let m = message("require pos >= panel.at", "E0899");
    assert!(
        m.contains("`panel.at` is a list of any length (`nt[]`)"),
        "{m}"
    );
    // A list with a stated length is read by index as before, and by a reduction.
    assert_eq!(
        errors(
            "part x = cycle(code.tags, index)\nmeasure y = min(runs + panel.three)\nrequire y > 0"
        ),
        [] as [&str; 0]
    );
    // An empty list is a cell of a `T[]` column only.
    let src = HEAD.replace("[1, 2, 3]", "[]");
    let a = upl_check::analyze(&src);
    assert!(
        a.diagnostics.iter().any(|d| d.code == "E0211"),
        "{:?}",
        a.diagnostics
    );
}

// ---- groups of a select step -----------------------------------------------------------------

const JUNCTION: &str =
    "measure to_junction = junction_distance(site.up, absent_from: sibling_targets())\n\
     measure junction = nearest_junction(site.up, absent_from: sibling_targets())\n\
     require to_junction <= 6 nt\n";

#[test]
fn nearest_junction_is_a_position_under_the_rules_of_the_junction_measurements() {
    let p = protocol(&format!(
        "{JUNCTION}select {{ take_best(1, by: g descending, per: junction) }}"
    ));
    let m = p.measures.iter().find(|m| m.name == "junction").unwrap();
    assert_eq!(m.ty.to_string(), "length");
    assert_eq!(m.call.name, "nearest_junction");
    // Of the site or a site part, on a target with an exon structure.
    assert_eq!(errors("measure j = nearest_junction(probe)"), ["E0545"]);
    let literal = "protocol p\ntargets { sequence s = \"ACGTACGTACGTACGTACGTACGTACGTACGT\" }\n\
                   site = windows(literal(), length: 20 nt)\noligo probe = rc(site)\n\
                   measure j = nearest_junction(site)\nrequire j > 1 nt\nemit probe\n";
    let found: Vec<&str> = upl_check::analyze(literal)
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| d.code)
        .collect();
    assert_eq!(found, ["E0546"]);
    // A position is at least 1 nt, and arithmetic with it gives the signed offset.
    assert_eq!(
        errors("measure j = nearest_junction(site.up)\nrequire j >= 0 nt"),
        [] as [&str; 0]
    );
    assert_eq!(
        warnings("measure j = nearest_junction(site.up)\nrequire j >= 0 nt"),
        ["W0015"]
    );
    assert_eq!(
        errors("measure j = nearest_junction(site.up)\nrequire j < 1 nt"),
        ["E0219"]
    );
    let p = protocol(
        "measure j = nearest_junction(site.up)\nmeasure offset = pos - j\nrequire offset >= 0 nt",
    );
    let m = p.measures.iter().find(|m| m.name == "offset").unwrap();
    assert_eq!(m.ty.to_string(), "length");
}

#[test]
fn the_key_of_per_is_discrete() {
    let step = |key: &str, decls: &str| {
        format!("{JUNCTION}{decls}select {{ take_best(1, by: g descending, per: {key}) }}")
    };
    for (key, decls) in [
        ("junction", ""),
        ("runs", ""),
        ("ok", ""),
        ("pos", ""),
        ("to_junction", ""),
        ("class", "measure class = count(g > 0.5, runs > 3)\n"),
        ("offset", "measure offset = pos - junction\n"),
        (
            "side",
            "measure side = abs(pos - junction) * panel.n + 2 nt\n",
        ),
        (
            "near",
            "measure near = min(abs(pos - panel.at), otherwise: 0 nt)\n",
        ),
        ("span", "measure span = spread(first, last)\n"),
        ("capped", "measure capped = min(runs, 4)\n"),
    ] {
        assert_eq!(errors(&step(key, decls)), [] as [&str; 0], "{key}");
    }
    for (key, decls) in [
        ("g", ""),
        ("t", ""),
        ("score", "measure score = g / (1 + runs)\n"),
        ("halved", "measure halved = pos / 2\n"),
        ("scaled", "measure scaled = pos * 0.5\n"),
        ("shifted", "measure shifted = pos - panel.half\n"),
        ("ratio", "measure ratio = runs / 2\n"),
    ] {
        assert_eq!(errors(&step(key, decls)), ["E0507"], "{key}");
    }
    let m = message(&step("g", ""), "E0507");
    assert!(m.contains("the value must be discrete"), "{m}");
    assert!(m.contains("`g` is a float that need not be whole"), "{m}");
    // What is no measurement is no key, and the units are not numbered yet.
    assert_eq!(errors(&step("probe", "")), ["E0311"]);
    assert_eq!(errors(&step("nothing", "")), ["E0300"]);
    let numbered = "part tag = cycle(code.tags, index)\nmeasure tagged = max_homopolymer(tag)\n";
    assert_eq!(errors(&step("tagged", numbered)), ["E0506"]);
    // Both steps take it; `take_uniform` and `spacing` do not.
    assert_eq!(
        errors(&format!(
            "{JUNCTION}select {{ take_evenly(2, per: junction) }}"
        )),
        [] as [&str; 0]
    );
    assert_eq!(
        errors(&format!(
            "{JUNCTION}select {{ take_uniform(2, by: {{g: 1}}, seed: 1, per: junction) }}"
        )),
        ["E0302"]
    );
    assert_eq!(
        errors(&format!(
            "{JUNCTION}select {{ spacing(2 nt, per: junction) }}"
        )),
        ["E0302"]
    );
}

#[test]
fn a_step_with_per_gives_distinct_no_bound() {
    let distinct = "part tag = distinct(code.tags, index)\n";
    // One per junction: how many junctions a target has is not known before the run.
    let grouped =
        format!("{JUNCTION}{distinct}select {{ take_best(1, by: g descending, per: junction) }}")
            .replace("oligo probe = rc(site)", "oligo probe = rc(site) + tag");
    let a = upl_check::analyze(&format!("{HEAD}{grouped}\n").replace(
        "oligo probe = rc(site)\nmeasure",
        "oligo probe = rc(site) + tag\nmeasure",
    ));
    let found: Vec<&str> = a
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| d.code)
        .collect();
    assert_eq!(found, ["E0576"], "{:?}", a.diagnostics);
    // A step without `per:` after it bounds the target; above the list it is `E0577`.
    for (count, expected) in [(4, vec![]), (5, vec!["E0577"])] {
        let src = format!(
            "{HEAD}{JUNCTION}{distinct}select {{ take_best(1, by: g descending, per: junction)  take_evenly({count}) }}\n"
        )
        .replace("oligo probe = rc(site)\nmeasure", "oligo probe = rc(site) + tag\nmeasure");
        let found: Vec<&str> = upl_check::analyze(&src)
            .diagnostics
            .iter()
            .filter(|d| d.is_error())
            .map(|d| d.code)
            .collect();
        assert_eq!(found, expected, "take_evenly({count})");
    }
}

#[test]
fn relax_keeps_the_groups() {
    let body = format!(
        "{JUNCTION}require g in 0.40 .. 0.60\n\
         select {{ spacing(2 nt)  take_best(1, by: g descending, per: junction) }}\n\
         relax when count < 2 {{ level {{ require g in 0.30 .. 0.70 }} level {{ require to_junction <= 8 nt }} }}"
    );
    assert_eq!(errors(&body), [] as [&str; 0]);
    assert_eq!(warnings(&body), [] as [&str; 0]);
    let p = protocol(&body);
    assert_eq!(p.relax.as_ref().unwrap().levels.len(), 2);
}

// ---- tandem repeats --------------------------------------------------------------------------

#[test]
fn max_tandem_repeat_takes_a_unit_length_or_a_range() {
    for unit in ["3 nt", "3 nt .. 4 nt", "2 nt .. 2 nt", "2 nt .. 12 nt"] {
        let body = format!("measure r = max_tandem_repeat(site, unit: {unit})\nrequire r < 3");
        let p = protocol(&body);
        let m = p.measures.iter().find(|m| m.name == "r").unwrap();
        assert_eq!(m.ty.to_string(), "int", "{unit}");
    }
    for (args, code) in [
        ("site", "E0201"),
        ("site, unit: 1 nt", "E0207"),
        ("site, unit: 1 nt .. 4 nt", "E0207"),
        ("site, unit: 0 nt", "E0207"),
        ("site, unit: 4 nt .. 3 nt", "E0208"),
        ("site, unit: 3", "E0203"),
        ("site, unit: 3 C", "E0204"),
        ("site, unit: panel.margin", "E0412"),
        ("site, unit: 3 nt, bases: \"AC\"", "E0302"),
    ] {
        let found = errors(&format!(
            "measure r = max_tandem_repeat({args})\nrequire r < 3"
        ));
        assert_eq!(found, [code], "{args}");
    }
    // A count: never below 0, a class for `per:`, an operand, and usable on any sequence.
    assert_eq!(
        errors("measure r = max_tandem_repeat(site, unit: 3 nt)\nrequire r >= 0"),
        [] as [&str; 0]
    );
    assert_eq!(
        warnings("measure r = max_tandem_repeat(site, unit: 3 nt)\nrequire r >= 0"),
        ["W0015"]
    );
    assert_eq!(
        errors("measure r = max_tandem_repeat(site, unit: 3 nt)\nrequire r < 0"),
        ["E0219"]
    );
    assert_eq!(
        errors(
            "measure r = max_tandem_repeat(probe, unit: 3 nt .. 4 nt)\n\
             measure flags = count(r >= 3, runs > 4)\nmeasure s = g / (1 + flags + r)\n\
             select { take_best(2, by: s descending, per: r) }"
        ),
        [] as [&str; 0]
    );
}

// ---- explain ---------------------------------------------------------------------------------

#[test]
fn explain_shows_the_expression_the_column_types_and_the_group() {
    let body = format!(
        "{JUNCTION}measure near = min(abs(pos - panel.at), otherwise: 1_000_000 nt)\n\
         measure r = max_tandem_repeat(site, unit: 3 nt .. 4 nt)\n\
         require near >= 75 nt\nrequire r < 3\n\
         select {{ take_best(1, by: g descending, per: junction) }}"
    );
    let p = protocol(&body);
    let text = upl_check::explain::to_text(&p);
    for line in [
        "table panel(at: nt[], starts: nt[], ends: nt[], three: int[3], weights: float[],",
        "measure near = min(abs(pos - panel.at), otherwise: 1_000_000 nt)    [length; derived]",
        "measure junction = nearest_junction    [length]",
        "measure r = max_tandem_repeat    [int]",
    ] {
        assert!(text.contains(line), "`{line}` is not in:\n{text}");
    }
    let json = upl_check::explain::to_json(&p);
    let decls = json["declarations"].as_array().unwrap();
    let named = |name: &str| decls.iter().find(|d| d["name"] == name).unwrap();
    let near = named("near");
    assert_eq!(
        near["expr"],
        "min(abs(pos - panel.at), otherwise: 1_000_000 nt)"
    );
    assert_eq!(near["type"], "length");
    assert_eq!(near["reads"], serde_json::json!(["pos", "panel"]));
    assert_eq!(named("panel")["columns"][0]["type"], "nt[]");
    assert_eq!(named("panel")["rows"][1]["cells"][0], serde_json::json!([]));
    let unit = &named("r")["args"][1];
    assert_eq!(unit["name"], "unit");
    assert_eq!(unit["value"], "3 nt .. 4 nt");
    let select = decls.iter().find(|d| d["kind"] == "select").unwrap();
    let per = select["steps"][0]["args"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["name"] == "per")
        .unwrap();
    assert_eq!(per["value"], "junction");
    assert_eq!(per["type"], "measurement of length");
}
