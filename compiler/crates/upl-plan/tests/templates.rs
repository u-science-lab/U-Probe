//! Templates in the plan (`compiler/spec/upl.md` section 20): there are none. A protocol
//! written with templates lowers to the plan of the protocol with the bodies written out,
//! unoptimised and after every pass, and the plan verifies.

mod common;
use common::*;
use upl_plan::*;

/// `data/control_flow.upl`, whose plans are pinned, and the same protocol with every
/// sequence written through a template.
const BY_HAND: &str = include_str!("data/control_flow.upl");
const TEMPLATES: &str = include_str!("data/templates.upl");

fn without_spans(plan: Plan) -> serde_json::Value {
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
    let mut json = plan.to_json();
    drop_spans(&mut json);
    json
}

#[test]
fn the_plan_is_the_plan_of_the_bodies_written_out() {
    assert!(TEMPLATES.matches("\ntemplate ").count() == 9 && !BY_HAND.contains("template "));
    // The printed plan is what the plan hash of the lock file is taken of: byte for byte
    // the pinned plans of `control_flow.upl`.
    let snapshots = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/snapshots");
    let pinned = |file: &str| std::fs::read_to_string(snapshots.join(file)).unwrap();
    assert_eq!(
        lowered(TEMPLATES).to_text(),
        pinned("control_flow.literal.plan.txt")
    );
    assert_eq!(
        planned(TEMPLATES, None).to_text(),
        pinned("control_flow.plan.txt")
    );
    // Source positions differ; everything else of the plan is equal, after any passes.
    assert_eq!(
        without_spans(lowered(TEMPLATES)),
        without_spans(lowered(BY_HAND))
    );
    for mask in 0..(1u32 << PASSES.len()) {
        let passes: Vec<&str> = PASSES
            .iter()
            .enumerate()
            .filter(|(i, _)| mask >> i & 1 == 1)
            .map(|(_, p)| p.name)
            .collect();
        let (a, b) = (
            planned(TEMPLATES, Some(&passes)),
            planned(BY_HAND, Some(&passes)),
        );
        assert_eq!(a.to_text(), b.to_text(), "passes {passes:?}");
        assert_eq!(without_spans(a), without_spans(b), "passes {passes:?}");
    }
    // Nothing of the plan names a template.
    let json = lowered(TEMPLATES).to_json().to_string();
    for name in [
        "trimmed",
        "chosen",
        "capped",
        "alternating",
        "assembled",
        "slot(",
    ] {
        assert!(!json.contains(name), "{name}");
    }
}

/// `index` passed as an argument: the build is index-dependent and runs in `Finalize`; a
/// constant in its place folds the condition and the build runs before selection. The plan
/// verifier accepts both after every pass (`lowered` and `planned` assert it).
#[test]
fn an_index_dependent_argument_is_built_after_selection() {
    let template =
        "template alternating(s: seq, tag: seq, unit: int) = if mod(unit, 2) == 1 then s + tag else tag + s\n";
    let per_unit = protocol(&format!(
        "{template}oligo probe = alternating(rc(site), \"ACGT\", unit: index)\nemit probe"
    ));
    let by_hand = protocol(
        "oligo probe = if mod(index, 2) == 1 then rc(site) + \"ACGT\" else \"ACGT\" + rc(site)\nemit probe",
    );
    for passes in [Some(&[][..]), Some(&["fold"][..]), None] {
        let (a, b) = (planned(&per_unit, passes), planned(&by_hand, passes));
        assert_eq!(a.to_text(), b.to_text());
        let probe = a.column_named("probe").unwrap();
        assert!(probe.index_dependent);
        assert_eq!(probe.len.unwrap().text(), "24");
        let finalize = a.finalize().unwrap();
        assert!(finalize.builds.iter().any(|build| build.out == probe.id));
    }

    let constant = protocol(&format!(
        "{template}oligo probe = alternating(rc(site), \"ACGT\", unit: 3)\nmeasure g = gc(probe)\nrequire g <= 0.7\nemit probe"
    ));
    let plan = planned(&constant, None);
    let probe = plan.column_named("probe").unwrap();
    assert!(!probe.index_dependent);
    // Built before selection, measured and filtered on: a node of its own.
    let (build, filter) = (node_of(&plan, "probe"), filter_at(&plan, "g <= 0.7"));
    assert!(build < filter);
    let Op::Build(b) = &plan.nodes[build].op else {
        panic!("not a build");
    };
    assert_eq!(plan.seq_text(&b.expr), "rc(site) + \"ACGT\"");
}
