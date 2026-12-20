//! Conditionals and compile-time repetition in the plan (`compiler/spec/upl.md` section 19,
//! `compiler/spec/plan.md`): constant conditions fold, `join` and `repeat` are ordinary
//! concatenations, a condition on a measurement is a dependency of the build, and every pass
//! keeps the result.

mod common;
use common::*;
use std::path::PathBuf;
use upl_plan::*;

const SOURCE: &str = include_str!("data/control_flow.upl");

fn build_text(plan: &Plan, name: &str) -> String {
    let c = plan
        .column_named(name)
        .unwrap_or_else(|| panic!("no column `{name}`"))
        .id;
    let builds = plan.nodes.iter().flat_map(|n| match &n.op {
        Op::Build(b) => vec![b],
        Op::Finalize(f) => f.builds.iter().collect(),
        _ => Vec::new(),
    });
    builds
        .into_iter()
        .find(|b| b.out == c)
        .map(|b| plan.seq_text(&b.expr))
        .unwrap_or_else(|| panic!("`{name}` is not built"))
}

/// The unoptimised and the optimised plan of `data/control_flow.upl` are pinned
/// (`UPDATE_SNAPSHOTS=1 cargo test -p upl-plan` rewrites them).
#[test]
fn plan_snapshots() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/snapshots");
    let plans = [
        ("control_flow.literal.plan.txt", lowered(SOURCE).to_text()),
        ("control_flow.plan.txt", planned(SOURCE, None).to_text()),
    ];
    for (file, text) in plans {
        let path = dir.join(file);
        if std::env::var_os("UPDATE_SNAPSHOTS").is_some() {
            std::fs::write(&path, &text).unwrap();
        }
        let expected = std::fs::read_to_string(&path)
            .unwrap_or_else(|_| panic!("no snapshot {file}; run with UPDATE_SNAPSHOTS=1"));
        assert_eq!(
            text, expected,
            "{file}: the plan changed; review and update the snapshot"
        );
    }
}

#[test]
fn a_constant_condition_folds_to_the_branch_taken() {
    let literal = lowered(SOURCE);
    assert_eq!(
        build_text(&literal, "cap"),
        "if mod(7, 4) == 3 then \"ACG\" else rc(site.left)"
    );
    assert_eq!(
        build_text(&literal, "marks"),
        "(if 1 == 2 then \"GG\" else \"A\") + (if 2 == 2 then \"GG\" else \"A\") + (if 3 == 2 then \"GG\" else \"A\")"
    );
    let folded = planned(SOURCE, Some(&["fold"]));
    assert_eq!(build_text(&folded, "cap"), "\"ACG\"");
    assert_eq!(build_text(&folded, "marks"), "\"AGGA\"");
    assert_eq!(build_text(&folded, "pad"), "\"ATATAT\"");
    // A condition that reads `index`, a table column or a measurement stays.
    assert_eq!(
        build_text(&folded, "arm"),
        "if site_tm > 60 C then rc(site)[1 .. 15] else rc(site)"
    );
    assert_eq!(
        build_text(&folded, "spacer"),
        "if code.n == 1 then code.short else code.long"
    );
    assert_eq!(
        build_text(&folded, "tag"),
        "cycle(code.tags, (if mod(index, 2) == 1 then 1 else code.n + 2))"
    );
    // The static lengths were exact before folding and are unchanged by it.
    for name in ["cap", "marks", "pad"] {
        let (a, b) = (
            literal.column_named(name).unwrap(),
            folded.column_named(name).unwrap(),
        );
        assert_eq!(a.len_by_target, b.len_by_target, "{name}");
        assert!(a.len.unwrap().is_exact(), "{name}");
    }
}

#[test]
fn a_folded_branch_keeps_the_index_mark() {
    // The branch that reads `index` is never taken: after `fold` the build reads no `index`,
    // stays marked and stays in `Finalize`, and the plan verifies after every pass.
    let src = protocol(
        "oligo probe = if 1 == 1 then rc(site) else rc(site) + (if index == 1 then \"A\" else \"C\")\nemit probe",
    );
    let literal = lowered(&src);
    assert!(literal.column_named("probe").unwrap().index_dependent);
    let optimised = planned(&src, None);
    let probe = optimised.column_named("probe").unwrap();
    assert!(probe.index_dependent);
    assert_eq!(build_text(&optimised, "probe"), "rc(site)");
    let f = optimised.finalize().unwrap();
    assert!(f.builds.iter().any(|b| b.out == probe.id));
    assert_eq!(probe.len.unwrap().text(), "20");
}

#[test]
fn join_and_repeat_are_concatenations() {
    let literal = lowered(SOURCE);
    assert_eq!(
        build_text(&literal, "tags"),
        "rc(cycle(code.tags, index + 1)) + rc(cycle(code.tags, index + 2)) + rc(cycle(code.tags, index + 3))"
    );
    assert_eq!(build_text(&literal, "pad"), "\"AT\" + \"AT\" + \"AT\"");
    // Nothing of the plan says `join` or `repeat`.
    let json = lowered(SOURCE).to_json().to_string();
    assert!(!json.contains("join(") && !json.contains("repeat("));
}

/// The comprehension and the hand-written concatenation are the same protocol: identical
/// plans, unoptimised and optimised, for the bundled MERFISH example.
#[test]
fn a_comprehension_has_the_plan_of_the_hand_written_concatenation() {
    let (_, written) = examples()
        .into_iter()
        .find(|(name, _)| name == "merfish")
        .expect("examples/merfish.upl");
    let by_hand =
        "  + rc(code.readout(index + 2))\n  + rc(code.readout(index + 3))\n  + \"NNNNNNNNNNNNNNNNNNNN\"";
    assert!(written.contains(by_hand), "merfish.upl changed");
    let joined = written
        .replace(
            by_hand,
            "  + join(for k in 2 .. 3: rc(code.readout(index + k)))\n  + repeat(\"N\", 20)",
        )
        .replace(
            "\"NNNNNNNNNNNNNNNNNNNN\"\n  + \"A\"\n  + rc(code.readout(index + 1))",
            "repeat(\"NNNNN\", 4)\n  + \"A\"\n  + join(for k in 1 .. 1: rc(code.readout(index + k)))",
        );
    assert!(joined.contains("join(for k in 1 .. 1") && joined.contains("join(for k in 2 .. 3"));
    // Source positions differ; everything else is equal.
    let json = |plan: Plan| {
        let mut json = plan.to_json();
        fn drop_spans(v: &mut serde_json::Value) {
            match v {
                serde_json::Value::Object(m) => {
                    m.remove("span");
                    m.remove("spans");
                    m.values_mut().for_each(drop_spans);
                }
                serde_json::Value::Array(a) => a.iter_mut().for_each(drop_spans),
                _ => {}
            }
        }
        drop_spans(&mut json);
        json
    };
    // Unoptimised, the 20-nt literal is still four pieces; `fold` joins them.
    let (a, b) = (planned(&written, None), planned(&joined, None));
    assert_eq!(a.to_text(), b.to_text());
    assert_eq!(json(a), json(b));
    let literal_text = |src: &str| {
        lowered(src)
            .to_text()
            .replace("\"NNNNN\" + \"NNNNN\" + \"NNNNN\" + \"NNNNN\"", "\"NNNNNNNNNNNNNNNNNNNN\"")
            .replace(
                "\"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\" + \"N\"",
                "\"NNNNNNNNNNNNNNNNNNNN\"",
            )
    };
    assert_eq!(literal_text(&written), literal_text(&joined));
}

#[test]
fn a_condition_on_a_measurement_orders_the_plan() {
    for (what, plan) in [
        ("lowered", lowered(SOURCE)),
        ("optimised", planned(SOURCE, None)),
        ("filters only", planned(SOURCE, Some(&["filters"]))),
    ] {
        let (tm, arm, gc) = (
            node_of(&plan, "site_tm"),
            node_of(&plan, "arm"),
            node_of(&plan, "arm_gc"),
        );
        assert!(tm < arm && arm < gc, "{what}: {tm} {arm} {gc}");
        let filter = filter_at(&plan, "arm_gc in 0.3 .. 0.7");
        assert!(gc < filter, "{what}");
        // The build reads the measurement column.
        let Op::Build(b) = &plan.nodes[arm].op else {
            panic!("{what}: not a build");
        };
        let mut reads = Vec::new();
        b.expr.columns(&mut reads);
        assert!(
            reads.contains(&plan.column_named("site_tm").unwrap().id),
            "{what}"
        );
    }
    // Both measurements are cheap, yet they are not one group: the build stands between.
    let optimised = planned(SOURCE, None);
    let batch = |name: &str| match &optimised.nodes[node_of(&optimised, name)].op {
        Op::Measure(m) => m.batch,
        _ => None,
    };
    assert!(batch("site_tm").is_some());
    // With the raw table embedded nothing moves, and the order is still a dependency order.
    let raw = SOURCE.replace(
        "summary(columns: [arm_gc])",
        "summary(columns: [arm_gc], embed_raw: true)",
    );
    let plan = planned(&raw, None);
    assert!(node_of(&plan, "site_tm") < node_of(&plan, "arm"));
    assert!(node_of(&plan, "arm") < node_of(&plan, "arm_gc"));
}

#[test]
fn a_measurement_read_only_by_a_condition_is_live() {
    let optimised = planned(SOURCE, None);
    // `site_tm` is read by no filter, step or summary column: only by the condition of `arm`.
    assert!(optimised.column_named("site_tm").is_some());
    assert!(matches!(
        optimised.nodes[node_of(&optimised, "site_tm")].op,
        Op::Measure(_)
    ));
    // `unread` is read by nothing and goes.
    assert!(lowered(SOURCE).column_named("unread").is_some());
    assert!(optimised.column_named("unread").is_none());
    // Without the conditional the measurement is dead as before.
    let plain = SOURCE.replace(
        "part arm = if site_tm > 60 C then rc(site)[1 .. 15] else rc(site)",
        "part arm = rc(site)",
    );
    assert!(planned(&plain, None).column_named("site_tm").is_none());
}

#[test]
fn static_lengths_are_exact_per_target_where_the_condition_is() {
    let plan = lowered(SOURCE);
    let lens = |name: &str| -> Vec<String> {
        plan.column_named(name)
            .unwrap()
            .len_by_target
            .iter()
            .map(|l| l.text())
            .collect()
    };
    // `code.n` is 1 for GAPDH (the 2-nt spacer) and 2 for ACTB (the 6-nt one).
    assert_eq!(lens("spacer"), ["2", "6"]);
    // A condition on a measurement or on `index` leaves the range of the branches.
    assert_eq!(lens("arm"), ["15..20", "15..20"]);
    assert_eq!(lens("tag"), ["4", "4"]);
    // Both branches of the oligo's conditional have the same length.
    assert_eq!(lens("probe"), ["46..51", "50..55"]);
}

/// The abstract interpreter of `common` runs the unoptimised plan and the plan after every
/// subset of passes on the same candidates: identical rows in identical order.
#[test]
fn every_pass_keeps_the_rows() {
    let literal = lowered(SOURCE);
    let pool = value_pool(&literal);
    let mut emitted = 0;
    for mask in 0..(1u32 << PASSES.len()) {
        let passes: Vec<&str> = PASSES
            .iter()
            .enumerate()
            .filter(|(i, _)| mask >> i & 1 == 1)
            .map(|(_, p)| p.name)
            .collect();
        let optimised = planned(SOURCE, Some(&passes));
        for seed in 0..4u64 {
            let cands = candidates(&literal, &mut Rng(u64::from(mask) * 31 + seed));
            let a = run(&literal, &cands, &pool);
            let b = run(&optimised, &cands, &pool);
            assert_same_output(&format!("passes {passes:?}, seed {seed}"), &a, &b);
            emitted += a.len();
        }
    }
    assert!(emitted > 200, "only {emitted} rows emitted");
}
