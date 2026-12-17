//! The checks of the select step `take_best(count, per_target:, by:)`.

const BASE: &str = r#"protocol p
reference hg38
targets {
  gene GAPDH
  gene ACTB
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM)
site = windows(mrna(transcripts: mane), length: 30 nt)
oligo probe = rc(site)
measure gc_site = gc(site)
measure tm_site = tm(probe, at: hyb)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)
measure homopolymer = matches(site, "A{5}|T{5}")
require not homopolymer
select {
  spacing(2 nt)
  take_best(20, by: genes ascending)
}
emit probe
"#;

const STEP: &str = "take_best(20, by: genes ascending)";

/// The diagnostics `(code, text under the primary span)` of the base with another step.
fn check(step: &str) -> (Vec<(String, String)>, bool) {
    let src = BASE.replacen(STEP, step, 1);
    let a = upl_check::analyze(&src);
    let found = a
        .diagnostics
        .iter()
        .map(|d| {
            let at = src.get(d.span.start..d.span.end).unwrap_or("");
            (d.code.to_string(), at.to_string())
        })
        .collect();
    (found, a.protocol.is_some())
}

fn accepted(step: &str) {
    let (found, ok) = check(step);
    assert!(found.is_empty() && ok, "`{step}`: {found:?}");
}

fn rejected(step: &str, code: &str, at: &str) {
    let (found, ok) = check(step);
    assert!(
        found.iter().any(|(c, a)| c == code && a == at),
        "`{step}`: no {code} at `{at}`; got {found:?}"
    );
    assert_eq!(ok, code.starts_with('W'), "`{step}`: {found:?}");
}

#[test]
fn the_forms_of_take_best_are_accepted() {
    accepted(STEP);
    accepted("take_best(20, by: tm_site descending)");
    accepted("take_best(20, by: [genes ascending, tm_site descending])");
    accepted("take_best(per_target: {GAPDH: 3, ACTB: 5}, by: gc_site ascending)");
    accepted("take_best(20, per_target: {GAPDH: 3}, by: [gc_site ascending])");
}

#[test]
fn take_best_works_with_relax() {
    let src = format!(
        "{BASE}require gc_site in 0.4 .. 0.6\nrelax when count < 20 {{ level {{ require gc_site in 0.3 .. 0.7 }} }}\n"
    );
    let a = upl_check::analyze(&src);
    assert!(a.protocol.is_some(), "{:?}", a.diagnostics);
    assert!(!a.diagnostics.iter().any(|d| d.code == "E0527"));
}

#[test]
fn every_error_path_has_its_code() {
    // No count at all.
    rejected("take_best(by: genes ascending)", "E0512", "take_best");
    // `by` is required.
    rejected("take_best(20)", "E0201", "take_best");
    // An empty list of keys.
    rejected("take_best(20, by: [])", "E0512", "[]");
    // The count: an integer, at least 1, without a unit.
    rejected("take_best(2.5, by: genes ascending)", "E0200", "2.5");
    rejected("take_best(20 nt, by: genes ascending)", "E0205", "20 nt");
    rejected("take_best(0, by: genes ascending)", "E0207", "0");
    rejected(
        "take_best(per_target: {GAPDH: 0}, by: genes ascending)",
        "E0207",
        "0",
    );
    // `per_target` names declared targets, each once.
    rejected(
        "take_best(per_target: {GAPDHH: 3}, by: genes ascending)",
        "E0304",
        "GAPDHH",
    );
    rejected(
        "take_best(per_target: {GAPDH: 3, GAPDH: 4}, by: genes ascending)",
        "E0110",
        "GAPDH",
    );
    // A key is `measurement ascending | descending` on a declared, numeric measurement.
    rejected("take_best(20, by: genes)", "E0200", "genes");
    rejected("take_best(20, by: nothing ascending)", "E0300", "nothing");
    rejected(
        "take_best(20, by: homopolymer ascending)",
        "E0507",
        "homopolymer",
    );
    rejected(
        "take_best(20, by: [genes ascending, homopolymer descending])",
        "E0507",
        "homopolymer",
    );
}

#[test]
fn a_lower_is_better_key_sorted_descending_is_warned_about() {
    rejected(
        "take_best(20, by: genes descending)",
        "W0005",
        "genes descending",
    );
    rejected(
        "take_best(20, by: [tm_site descending, genes descending])",
        "W0005",
        "genes descending",
    );
}
