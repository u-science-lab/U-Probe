//! `take_best` in the plan: lowering, printing, verification after every pass.

mod common;

use common::{planned, protocol};
use upl_plan::{Effect, Op, Scope, Value};

const BODY: &str = "oligo probe = rc(site)\n\
    measure g = gc(site)\n\
    measure t = tm(probe, at: hyb)\n\
    select {\n  spacing(2 nt)\n  take_best(5, per_target: {GAPDH: 3}, by: [g ascending, t descending])\n}\n\
    emit probe";

#[test]
fn take_best_is_a_per_target_step_that_removes_rows() {
    for passes in [Some(&[][..]), None] {
        let plan = planned(&protocol(BODY), passes);
        let step = plan
            .nodes
            .iter()
            .find_map(|n| match &n.op {
                Op::Select(s) if s.function == "take_best" => Some(s),
                _ => None,
            })
            .expect("a take_best node");
        assert!(matches!(step.scope, Scope::PerTarget));
        assert!(matches!(step.effect, Effect::Remove));
        let by = step.args.iter().find(|(name, _)| name == "by").unwrap();
        let Value::List(keys) = &by.1 else {
            panic!("`by` is a list of sort keys")
        };
        assert!(matches!(
            keys[0],
            Value::SortKey {
                descending: false,
                ..
            }
        ));
        assert!(matches!(
            keys[1],
            Value::SortKey {
                descending: true,
                ..
            }
        ));
        let text = plan.to_text();
        assert!(
            text.contains(
                "select   take_best(5, per_target: {GAPDH: 3}, by: [g ascending, t descending])  [per target; cheap]"
            ),
            "{text}"
        );
    }
}

#[test]
fn a_single_key_prints_as_written() {
    let body = BODY.replace("by: [g ascending, t descending]", "by: t descending");
    let text = planned(&protocol(&body), None).to_text();
    assert!(
        text.contains("take_best(5, per_target: {GAPDH: 3}, by: t descending)"),
        "{text}"
    );
}
