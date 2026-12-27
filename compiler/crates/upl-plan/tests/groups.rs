//! Table columns, `abs`, `min`, `max` and reductions in measure expressions (`upl.md` 22.6),
//! `per:` of a select step (section 10), `nearest_junction` and `max_tandem_repeat` in the
//! plan: lowering, every pass, the verifier and the printers. That the optimised plan emits
//! the rows of the literal one is in `equivalence.rs`, which runs `data/groups.upl` too.

mod common;
use common::*;
use upl_plan::{Arith, CostClass, Extreme, Op, Operand, ParamValue, Value, PASSES};

fn arith_of<'a>(plan: &'a upl_plan::Plan, name: &str) -> &'a Arith {
    let out = plan.column_named(name).unwrap().id;
    plan.measures()
        .into_iter()
        .find(|m| m.out == out)
        .and_then(|m| m.arith())
        .unwrap_or_else(|| panic!("`{name}` is not derived"))
}

fn param(plan: &upl_plan::Plan, name: &str) -> usize {
    plan.params
        .iter()
        .position(|p| p.name == name)
        .unwrap_or_else(|| panic!("no parameter `{name}`"))
}

#[test]
fn columns_lower_to_parameters_and_a_reduction_to_one_node() {
    let plan = lowered(GROUPS);
    let at = param(&plan, "panel.at");
    // A list of any length is a list parameter with the count 0; each target has its own.
    assert_eq!(plan.params[at].count, Some(0));
    assert_eq!(plan.params[param(&plan, "panel.three")].count, Some(3));
    assert_eq!(plan.params[param(&plan, "panel.margin")].count, None);
    let lengths: Vec<usize> = plan
        .targets
        .iter()
        .map(|t| match &t.values[at] {
            ParamValue::List(items) => items.len(),
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(lengths, [2, 0]);

    let pos = plan.column_named("pos").unwrap().id;
    let Arith::Reduce {
        op,
        body,
        otherwise,
    } = arith_of(&plan, "near")
    else {
        panic!()
    };
    assert_eq!(*op, Extreme::Min);
    assert!(matches!(otherwise, Some(Operand::Number { .. })));
    let Arith::Abs(inner) = &**body else { panic!() };
    let Arith::Binary { lhs, rhs, .. } = &**inner else {
        panic!()
    };
    assert_eq!(**lhs, Arith::Operand(Operand::Column(pos)));
    assert_eq!(**rhs, Arith::Operand(Operand::Param(at)));
    assert_eq!(body.list_params(&plan.params), [at]);
    assert!(matches!(
        arith_of(&plan, "near_or_nothing"),
        Arith::Reduce {
            otherwise: None,
            ..
        }
    ));
    // Two lists side by side, in the order of the expression.
    let Arith::Reduce { body, .. } = arith_of(&plan, "gap") else {
        panic!()
    };
    assert_eq!(
        body.list_params(&plan.params),
        [param(&plan, "panel.starts"), param(&plan, "panel.ends")]
    );
    // `min` of several values is no reduction.
    let Arith::Extreme { op, args } = arith_of(&plan, "capped") else {
        panic!()
    };
    assert_eq!((*op, args.len()), (Extreme::Min, 3));

    // The measurement reads the columns of its operands, is cheap and derived, and has the
    // type of the expression.
    let m = plan
        .measures()
        .into_iter()
        .find(|m| m.out == plan.column_named("near").unwrap().id)
        .unwrap();
    assert_eq!(
        (m.function.as_str(), m.backend.as_str()),
        ("arith", "derived")
    );
    assert_eq!(m.cost, CostClass::Cheap);
    assert_eq!(m.reads(), [pos]);
    assert_eq!(plan.column_named("near").unwrap().ty.name(), "length");
    assert_eq!(plan.column_named("most").unwrap().ty.name(), "int");
    assert_eq!(plan.column_named("room").unwrap().ty.name(), "temperature");
}

#[test]
fn the_new_measurements_are_cheap_native_and_once_per_sequence() {
    let plan = lowered(GROUPS);
    for (name, function) in [
        ("repeats", "max_tandem_repeat"),
        ("junction", "nearest_junction"),
    ] {
        let out = plan.column_named(name).unwrap().id;
        let m = plan.measures().into_iter().find(|m| m.out == out).unwrap();
        assert_eq!(m.function, function);
        assert_eq!((m.backend.as_str(), m.cost), ("native", CostClass::Cheap));
        assert_eq!(m.dedup_key.len(), 1, "{name}");
        assert!(!m.needs_reference || function == "nearest_junction");
    }
    assert_eq!(plan.column_named("repeats").unwrap().ty.name(), "int");
    assert_eq!(plan.column_named("junction").unwrap().ty.name(), "length");
}

#[test]
fn per_is_an_argument_of_the_step_that_the_step_reads() {
    let plan = planned(GROUPS, None);
    let steps: Vec<_> = plan
        .nodes
        .iter()
        .filter_map(|n| match &n.op {
            Op::Select(s) => Some(s),
            _ => None,
        })
        .collect();
    let per = |function: &str| {
        let step = steps.iter().find(|s| s.function == function).unwrap();
        let key = step
            .args
            .iter()
            .find(|(name, _)| name == "per")
            .map(|(_, v)| v.clone());
        (key, step.reads())
    };
    let junction = plan.column_named("junction").unwrap().id;
    let class = plan.column_named("class").unwrap().id;
    let (key, reads) = per("take_best");
    assert_eq!(key, Some(Value::Column(junction)));
    assert!(reads.contains(&junction));
    let (key, reads) = per("take_evenly");
    assert_eq!(key, Some(Value::Column(class)));
    assert!(reads.contains(&class));
    assert_eq!(per("spacing").0, None);
    // `dead` keeps what only `per:` reads: `junction` is in no `require` and no sort key.
    let only_per = GROUPS
        .replace("measure offset = abs(pos - junction)\n", "")
        .replace("  order(offset ascending)\n", "")
        .replace("capped, offset, load", "capped, load");
    let plan = planned(&only_per, None);
    assert!(plan.column_named("junction").is_some());
    assert!(
        node_of(&plan, "junction")
            < plan
                .nodes
                .iter()
                .position(|n| matches!(n.op, Op::Select(_)))
                .unwrap()
    );
}

#[test]
fn every_pass_handles_the_expressions() {
    let literal = lowered(GROUPS);
    assert!(literal.column_named("unread").is_some());
    for pass in PASSES {
        planned(GROUPS, Some(&[pass.name]));
    }
    let plan = planned(GROUPS, None);
    let text = plan.to_text();
    // dead.
    assert!(plan.column_named("unread").is_none(), "{text}");
    // cse: the same reduction and the same measurement are one column each; a reduction
    // with another `otherwise:` is another column.
    assert_eq!(plan.column_named("near").unwrap().aliases, ["near_again"]);
    assert_eq!(
        plan.column_named("repeats").unwrap().aliases,
        ["repeats_again"]
    );
    assert_ne!(
        plan.column_named("near").unwrap().id,
        plan.column_named("near_or_nothing").unwrap().id
    );
    // filters: the cheap requirements on the new measurements stand before the alignment,
    // and an expression never before what it reads.
    let at = |name: &str| node_of(&plan, name);
    let genes = at("genes");
    for filter in [
        "clearance >= 0 nt",
        "repeats < 3",
        "pairs < 4",
        "most <= 20",
        "room >= 2 C",
        "to_junction <= 6 nt",
    ] {
        assert!(filter_at(&plan, filter) < genes, "{filter}\n{text}");
    }
    assert!(at("pos") < at("near") && at("near") < at("clearance"));
    assert!(at("genes") < at("load") && at("repeats") < at("load"));
    assert!(at("junction") < at("offset"));
    // finalize: nothing here depends on the index.
    assert!(text.contains("0 build(s), 0 measurement(s)"), "{text}");
}

#[test]
fn the_text_and_the_json_print_what_was_written() {
    let plan = planned(GROUPS, None);
    let text = plan.to_text();
    for line in [
        "  panel.at: length[]  a = [310 nt, 742 nt]; b = []",
        "  panel.three: int[3]  a = [1, 2, 3]; b = [4, 5, 6]",
        "near: length = min(abs(pos - panel.at), otherwise: 1000000 nt)  [cheap; derived;",
        "near_or_nothing: length = min(abs(pos - panel.at))  [cheap; derived;",
        "gap: length = min(max(panel.starts - last, first - panel.ends), otherwise: 1000 nt)",
        "most: int = max(runs * panel.three) + panel.n",
        "capped: int = min(runs, 4, panel.n)",
        "offset: length = abs(pos - junction)",
        "load: int = max(genes - 1, 0) * 2 + repeats",
        "repeats: int = max_tandem_repeat(site, unit: 3 nt .. 4 nt)  [cheap; native; once per distinct (site);",
        "pairs: int = max_tandem_repeat(body, unit: 2 nt)",
        "junction: length = nearest_junction(site.up, absent_from: sibling_targets())  [cheap; native;",
        "take_best(1, by: [load ascending, room descending], per: junction)  [per target; cheap]",
        "take_evenly(panel.n, per: class)  [per target; cheap]",
    ] {
        assert!(text.contains(line), "`{line}` is not in:\n{text}");
    }
    let json = plan.to_json();
    let at = &json["params"][param(&plan, "panel.at")];
    assert_eq!(at["count"], 0);
    assert_eq!(at["type"], "length");
    let nodes = json["nodes"].as_array().unwrap();
    let defining = |name: &str| &nodes[node_of(&plan, name)];
    let near = &defining("near")["args"][0][1]["arith"]["reduce"];
    assert_eq!(near["op"], "min");
    assert_eq!(
        near["otherwise"]["number"]["exact"],
        serde_json::json!({"number": "1000000", "unit": "nt"})
    );
    assert_eq!(near["body"]["abs"]["binary"]["op"], "sub");
    assert_eq!(
        near["body"]["abs"]["binary"]["rhs"]["operand"]["param"],
        param(&plan, "panel.at")
    );
    // Without `otherwise:` the key is absent, not null.
    let bare = defining("near_or_nothing")["args"][0][1]["arith"]["reduce"]
        .as_object()
        .unwrap();
    assert_eq!(
        bare.keys().map(String::as_str).collect::<Vec<_>>(),
        ["body", "op"]
    );
    let capped = &defining("capped")["args"][0][1]["arith"]["extreme"];
    assert_eq!(capped["op"], "min");
    assert_eq!(capped["args"].as_array().unwrap().len(), 3);
    assert_eq!(defining("repeats")["args"][1][0], "unit");
    assert!(defining("repeats")["args"][1][1]["range"].is_array());
    let step = nodes.iter().find(|n| n["function"] == "take_best").unwrap();
    let per = step["args"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a[0] == "per")
        .unwrap();
    assert_eq!(per[1]["column"], plan.column_named("junction").unwrap().id);
    // A step without `per:` has the arguments it always had.
    let spacing = nodes.iter().find(|n| n["function"] == "spacing").unwrap();
    assert!(spacing["args"]
        .as_array()
        .unwrap()
        .iter()
        .all(|a| a[0] != "per"));
}

#[test]
fn the_verifier_holds_a_list_inside_one_reduction_of_lists_of_one_length() {
    let rules = |plan: &upl_plan::Plan| match plan.verify() {
        Ok(()) => Vec::new(),
        Err(errors) => errors.iter().map(|e| e.rule).collect::<Vec<_>>(),
    };
    // The optimised plan: every measurement stands once (nothing is repeated in `finalize`).
    let plan = planned(GROUPS, None);
    assert!(rules(&plan).is_empty());
    let set = |plan: &mut upl_plan::Plan, name: &str, tree: Arith| {
        let out = plan.column_named(name).unwrap().id;
        for node in &mut plan.nodes {
            if let Op::Measure(m) = &mut node.op {
                if m.out == out {
                    m.args[0].1 = Value::Arith(tree.clone());
                }
            }
        }
    };
    let Arith::Reduce { body, .. } = arith_of(&plan, "near").clone() else {
        panic!()
    };
    // The list outside a reduction.
    let mut broken = plan.clone();
    set(&mut broken, "near", (*body).clone());
    assert_eq!(rules(&broken), ["param"]);
    // A reduction inside a reduction.
    let mut broken = plan.clone();
    let inner = arith_of(&plan, "near").clone();
    set(
        &mut broken,
        "near",
        Arith::Reduce {
            op: Extreme::Max,
            body: Box::new(inner),
            otherwise: None,
        },
    );
    assert_eq!(rules(&broken), ["param"]);
    // Two lists of one reduction with different lengths for a target.
    let mut broken = plan.clone();
    let ends = param(&plan, "panel.ends");
    let ParamValue::List(items) = &mut broken.targets[0].values[ends] else {
        panic!()
    };
    items.pop();
    assert_eq!(rules(&broken), ["param"]);
    // An extreme of one value.
    let mut broken = plan.clone();
    let Arith::Extreme { op, args } = arith_of(&plan, "capped").clone() else {
        panic!()
    };
    set(
        &mut broken,
        "capped",
        Arith::Extreme {
            op,
            args: args[..1].to_vec(),
        },
    );
    assert_eq!(rules(&broken), ["type"]);
}
