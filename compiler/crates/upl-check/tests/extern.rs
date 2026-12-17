//! External calls and per-target parameters in the checked protocol (HIR) and in `explain`.

use upl_check::builtins::Cost;
use upl_check::hir::{ExprKind, ExternType, OnError, Pos};
use upl_syntax::ast::Unit;
use upl_syntax::diagnostic::render_text;

fn example() -> String {
    let path =
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/extern_demo.upl");
    std::fs::read_to_string(path).unwrap()
}

fn protocol(src: &str) -> upl_check::hir::Protocol {
    let a = upl_check::analyze(src);
    assert!(
        !a.has_errors(),
        "{}",
        render_text(&a.diagnostics, "test", src)
    );
    a.protocol.unwrap()
}

const BASE: &str = "protocol p reference hg38 targets { region \"chr1:1-5000\" with t a  region \"chr2:1-5000\" with t b }
table t(lo: int, hi: int, n: int, floor: C, gap: nt) { a = [1, 20, 5, 50, 2]  b = [3, -2, 8, 46.5, 4] }
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM)
site = windows(genome(), length: 30 nt .. 32 nt)
";

#[test]
fn the_example_records_every_external_call() {
    let p = protocol(&example());
    assert_eq!(p.plugins.len(), 1);
    let plugin = &p.plugins[0];
    assert_eq!(plugin.name, "demo");
    let names: Vec<(&str, &str, bool)> = plugin
        .functions
        .iter()
        .map(|f| (f.kind, f.name.as_str(), f.used))
        .collect();
    assert_eq!(
        names,
        [
            ("measure", "gc_skew", true),
            ("measure", "toy_tm", true),
            ("measure", "pair_score", true),
            ("step", "thin", true)
        ]
    );

    let tm = p.measures.iter().find(|m| m.name == "tm_est").unwrap();
    assert_eq!(tm.call.name, "demo.toy_tm");
    assert!(tm.call.is_external());
    assert_eq!(tm.call.plugin(), Some("demo"));
    assert_eq!(tm.call.cost(), Cost::Medium);
    assert!(!tm.call.needs_reference());
    assert_eq!(tm.ty.to_string(), "temperature");
    let x = tm.call.external.as_ref().unwrap();
    assert_eq!(x.function, "toy_tm");
    assert_eq!(
        x.signature,
        "measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C"
    );
    assert_eq!(x.on_error, OnError::Drop);
    assert_eq!(x.result, Some(ExternType::Unit(Unit::Celsius)));
    assert_eq!(x.params.len(), 3);
    assert_eq!(
        x.params[2].ty,
        ExternType::Words(vec!["basic".into(), "salt".into()])
    );
    assert_eq!(tm.call.word("model"), Some("salt"));

    let hairpin = p.measures.iter().find(|m| m.name == "hairpin").unwrap();
    assert_eq!(hairpin.call.cost(), Cost::Heavy);
    let x = hairpin.call.external.as_ref().unwrap();
    assert_eq!(x.on_error, OnError::Fail);
    // The default of the declaration is filled in like a built-in default.
    let window = hairpin.call.arg("window").unwrap();
    assert!(window.defaulted);
    assert_eq!(window.value.text(), "2 nt");
    assert_eq!(window.value.expr().unwrap().constant(), Some(2.0));

    let steps = p.select.as_ref().unwrap();
    assert!(!steps[0].call.is_external());
    assert_eq!(steps[1].call.name, "demo.thin");
    assert!(!steps[1].call.external.as_ref().unwrap().per_target);
    assert_eq!(
        steps[1].call.text(),
        "demo.thin(by: tm_est, keep_every: 2, seed: 7)"
    );

    // Per-target parameters.
    let binding = p.sequences.iter().find(|s| s.name == "binding").unwrap();
    let len = binding.len.unwrap();
    assert_eq!((len.min, len.max), (30, 36));
    assert_eq!(binding.expr.text(), "rc(site)[1 .. panel.binding]");
    let count = steps[2].call.arg("count").unwrap();
    assert!(matches!(
        count.value.expr().unwrap().kind,
        ExprKind::Cell { .. }
    ));
}

#[test]
fn built_in_calls_have_a_cost_class_and_a_reference_flag() {
    let src = format!(
        "{BASE}oligo o = rc(site) emit o
measure g = gc(site) measure f = fold(o, at: hyb) measure s = mapped_sites(site)"
    );
    let p = protocol(&src);
    let by_name = |n: &str| &p.measures.iter().find(|m| m.name == n).unwrap().call;
    assert_eq!(
        (by_name("g").cost(), by_name("g").needs_reference()),
        (Cost::Cheap, false)
    );
    assert_eq!(by_name("f").cost(), Cost::Medium);
    assert_eq!(
        (by_name("s").cost(), by_name("s").needs_reference()),
        (Cost::Heavy, true)
    );
    assert!(!by_name("s").is_external());
}

#[test]
fn flags_and_units_reach_the_hir() {
    let src = format!(
        "{BASE}extern lab {{
  measure hits(s: seq, within: nt, floor: C = 40 C, strict: bool = false) -> kcal/mol heavy reference
  step family(by: measure, limit: int, tm: C) per_target reference
}}
oligo o = rc(site) emit o
measure h = lab.hits(o, within: t.gap, strict: true)
require h <= -3 kcal/mol
select {{ lab.family(by: h, limit: t.n, tm: t.floor) }}"
    );
    let a = upl_check::analyze(&src);
    // `within: t.gap` on a measurement is not a per-target position.
    let codes: Vec<&str> = a.diagnostics.iter().map(|d| d.code).collect();
    assert_eq!(
        codes,
        ["E0412"],
        "{}",
        render_text(&a.diagnostics, "t", &src)
    );

    let src = src.replace("within: t.gap", "within: 12 nt");
    let p = protocol(&src);
    let h = &p.measures[0];
    assert_eq!(h.ty.to_string(), "energy");
    let x = h.call.external.as_ref().unwrap();
    assert!(x.needs_reference && h.call.needs_reference());
    assert_eq!(x.cost, Cost::Heavy);
    assert_eq!(x.params[1].ty, ExternType::Unit(Unit::Nt));
    assert_eq!(h.call.arg("floor").unwrap().value.text(), "40 C");
    assert_eq!(h.call.word("strict"), Some("true"));
    let step = &p.select.as_ref().unwrap()[0].call;
    let x = step.external.as_ref().unwrap();
    assert!(x.per_target && x.needs_reference);
    assert_eq!(step.arg("tm").unwrap().value.ty.to_string(), "temperature");
}

#[test]
fn slices_by_table_columns_use_the_range_over_all_rows() {
    // Rows: a = [1 .. 20], b = [3 .. -2]; the site is 30 to 32 nt long.
    let src = format!("{BASE}oligo o = site[t.lo .. t.hi] emit o");
    let p = protocol(&src);
    let o = &p.sequences[0];
    // a: 20 nt; b: 3 .. n-1, 27 to 29 nt for n = 30 .. 32.
    let len = o.len.unwrap();
    assert_eq!((len.min, len.max), (20, 29));
    let ExprKind::Slice(_, from, to) = &o.expr.kind else {
        panic!()
    };
    assert!(matches!(from, Pos::Cell { min: 1, max: 3, .. }));
    assert!(matches!(
        to,
        Pos::Cell {
            min: -2,
            max: 20,
            ..
        }
    ));
    assert_eq!(o.expr.text(), "site[t.lo .. t.hi]");

    // Columns of two tables: every combination of rows.
    let src = format!(
        "{BASE}oligo o = site[t.lo .. 25] emit o part q = site[2 .. t.n] measure g = gc(q)"
    );
    let p = protocol(&src);
    let len = p.sequences[0].len.unwrap();
    assert_eq!((len.min, len.max), (23, 25));
    let len = p.sequences[1].len.unwrap();
    assert_eq!((len.min, len.max), (4, 7));
}

#[test]
fn table_columns_in_requirements_and_steps() {
    let src = format!(
        "{BASE}oligo o = rc(site) emit o
measure tm_o = tm(o, at: hyb) measure n = max_homopolymer(o)
require tm_o >= t.floor and n <= t.n
require tm_o in t.floor .. 70 C
select {{ spacing(t.gap) take_evenly(t.n) }}"
    );
    let p = protocol(&src);
    assert_eq!(p.requires[0].cond.text(), "tm_o >= t.floor and n <= t.n");
    assert!(p.requires[0].reads.len() >= 2);

    // The types of the columns are checked like any value.
    for (edit, code) in [
        (("tm_o >= t.floor", "tm_o >= t.n"), "E0206"),
        (("n <= t.n", "n <= t.floor"), "E0206"),
        (("spacing(t.gap)", "spacing(t.n)"), "E0200"),
        (("take_evenly(t.n)", "take_evenly(t.gap)"), "E0205"),
    ] {
        let changed = src.replace(edit.0, edit.1);
        let a = upl_check::analyze(&changed);
        assert!(
            a.diagnostics.iter().any(|d| d.code == code),
            "{edit:?}: expected {code}\n{}",
            render_text(&a.diagnostics, "t", &changed)
        );
    }
}

#[test]
fn avoid_clusters_takes_one_measurement_or_a_list() {
    let src = format!(
        "{BASE}oligo a = rc(site[1 .. 15]) oligo b = rc(site[16 .. 30]) emit a, b
measure sa = mapped_sites(a) measure sb = mapped_sites(b)
select {{ avoid_clusters(SITES, on_target: {{\"chr1:1-5000\": [\"chr1:1-5000\"]}}) }}"
    );
    for (sites, text) in [("sa", "sa"), ("[sa, sb]", "[sa, sb]"), ("[sb]", "[sb]")] {
        let p = protocol(&src.replace("SITES", sites));
        let step = &p.select.as_ref().unwrap()[0].call;
        assert_eq!(step.arg("m").unwrap().value.text(), text);
        assert!(step
            .text()
            .starts_with(&format!("avoid_clusters({text}, on_target:")));
    }
}

#[test]
fn explain_marks_external_calls_and_lists_plugins() {
    let p = protocol(&example());
    let json = upl_check::explain::to_json(&p);
    assert_eq!(json["plugins"][0]["name"], "demo");
    assert_eq!(json["plugins"][0]["functions"].as_array().unwrap().len(), 4);
    assert_eq!(
        json["plugins"][0]["functions"][3]["signature"],
        "step thin(by: measure, keep_every: int, seed: int)"
    );
    let declarations = json["declarations"].as_array().unwrap();
    let hairpin = declarations
        .iter()
        .find(|d| d["name"] == "hairpin")
        .unwrap();
    assert_eq!(hairpin["function"], "demo.pair_score");
    assert_eq!(hairpin["external"]["plugin"], "demo");
    assert_eq!(hairpin["external"]["function"], "pair_score");
    assert_eq!(hairpin["external"]["cost"], "heavy");
    assert_eq!(hairpin["external"]["needs_reference"], false);
    assert_eq!(hairpin["external"]["on_error"], "fail");
    let select = declarations.iter().find(|d| d["kind"] == "select").unwrap();
    assert!(select["steps"][0].get("external").is_none());
    assert_eq!(select["steps"][1]["external"]["plugin"], "demo");
    assert_eq!(select["steps"][1]["external"]["per_target"], false);
    assert!(json["after_binding"]
        .as_array()
        .unwrap()
        .iter()
        .any(|f| f["fact"] == "plugin_installed" && f["subject"] == "demo"));
    // The table column types.
    let table = declarations.iter().find(|d| d["kind"] == "table").unwrap();
    assert_eq!(table["columns"][1]["type"], "C");

    let text = upl_check::explain::to_text(&p);
    assert!(text.contains("plugin demo    [external; must be registered"));
    assert!(
        text.contains("measure hairpin = demo.pair_score    [int; external: plugin demo, heavy]")
    );
    assert!(text.contains("  demo.thin    [external: plugin demo, medium]"));
}

#[test]
fn the_same_signature_is_one_table_entry() {
    // Checking twice does not build a second signature: calls compare equal.
    let a = protocol(&example());
    let b = protocol(&example());
    assert!(std::ptr::eq(
        a.measures[0].call.name,
        b.measures[0].call.name
    ));
}
