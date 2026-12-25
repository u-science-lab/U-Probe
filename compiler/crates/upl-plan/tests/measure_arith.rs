//! Derived measurements (`upl.md` section 22) in the plan: lowering, every pass, the
//! verifier, the printers, and the result of an optimised plan against the literal one.

mod common;
use common::*;
use upl_plan::{Arith, ArithOp, CostClass, Op, Operand, Value, PASSES};

fn measures_in_order(plan: &upl_plan::Plan) -> Vec<&str> {
    plan.nodes
        .iter()
        .filter_map(|n| match &n.op {
            Op::Measure(m) => Some(plan.columns[m.out].name.as_str()),
            _ => None,
        })
        .collect()
}

fn arith_of<'a>(plan: &'a upl_plan::Plan, name: &str) -> &'a Arith {
    let out = plan.column_named(name).unwrap().id;
    plan.measures()
        .into_iter()
        .find(|m| m.out == out)
        .and_then(|m| m.arith())
        .unwrap_or_else(|| panic!("`{name}` is not derived"))
}

#[test]
fn an_expression_lowers_to_one_derived_measurement() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure g = gc(site)\nmeasure h = max_homopolymer(site)\n\
         measure flags = count(g > 60 %, h >= 4)\nmeasure score = g / (1 + flags)\n\
         select { take_best(3, by: score descending) }\nemit probe",
    );
    let plan = lowered(&src);
    let out = plan.column_named("score").unwrap();
    assert_eq!(out.ty.name(), "float");
    let m = plan
        .measures()
        .into_iter()
        .find(|m| m.out == out.id)
        .unwrap();
    assert_eq!(m.function, "arith");
    assert_eq!(m.backend, "derived");
    assert_eq!(m.cost, CostClass::Cheap);
    assert!(m.dedup_key.is_empty() && m.external.is_none() && !m.needs_reference);
    let (g, flags) = (
        plan.column_named("g").unwrap().id,
        plan.column_named("flags").unwrap().id,
    );
    assert_eq!(m.reads(), [g, flags]);
    let Arith::Binary { op, lhs, rhs } = arith_of(&plan, "score") else {
        panic!()
    };
    assert_eq!(*op, ArithOp::Div);
    assert_eq!(**lhs, Arith::Operand(Operand::Column(g)));
    assert!(matches!(
        &**rhs,
        Arith::Binary {
            op: ArithOp::Add,
            ..
        }
    ));
    // The count holds the conditions of `require`, and is an int.
    assert_eq!(plan.column_named("flags").unwrap().ty.name(), "int");
    let Arith::Count(conds) = arith_of(&plan, "flags") else {
        panic!()
    };
    assert_eq!(conds.len(), 2);
    assert_eq!(plan.cond_text(&conds[0]), "g > 0.6");
    // The select step reads the derived column like any other.
    let Some(Op::Select(step)) = plan
        .nodes
        .iter()
        .map(|n| &n.op)
        .find(|op| matches!(op, Op::Select(_)))
    else {
        panic!()
    };
    assert_eq!(step.reads(), [out.id]);
}

#[test]
fn the_text_form_writes_the_expression_with_the_parentheses_it_needs() {
    let cases = [
        ("a / (1 + b)", "a / (1 + b)"),
        ("(a + b) * 2", "(a + b) * 2"),
        ("a + b * 2", "a + b * 2"),
        ("(a * b) + 2", "a * b + 2"),
        ("a - (b - 1)", "a - (b - 1)"),
        ("a - b - 1", "a - b - 1"),
        ("a / b / 2", "a / b / 2"),
        ("a / (b / 2)", "a / (b / 2)"),
        ("-a * b", "-a * b"),
        ("-(a * b)", "-(a * b)"),
        ("a - -b", "a - -b"),
        ("a * -2", "a * -2"),
        (
            "1 + count(a > 0.5 or b > 0.5, not a > 0.1)",
            "1 + count(a > 0.5 or b > 0.5, not a > 0.1)",
        ),
    ];
    for (written, printed) in cases {
        let src = protocol(&format!(
            "oligo probe = rc(site)\nmeasure a = gc(site.left)\nmeasure b = gc(site.right)\n\
             measure x = {written}\nemit probe"
        ));
        let plan = lowered(&src);
        assert_eq!(plan.arith_text(arith_of(&plan, "x")), printed, "{written}");
        assert!(
            plan.to_text()
                .contains(&format!(" = {printed}  [cheap; derived")),
            "{}",
            plan.to_text()
        );
    }
}

#[test]
fn json_holds_the_tree_and_existing_measurements_are_unchanged() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure g = gc(site)\nmeasure w = lookup(site[1 .. 2], {\"AT\": 1.0}, otherwise: 0.5)\n\
         measure s = w / (1 + count(g > 60 %))\nemit probe",
    );
    let json = planned(&src, None).to_json();
    let nodes = json["nodes"].as_array().unwrap();
    let node = |function: &str| {
        nodes
            .iter()
            .find(|n| n["function"] == function)
            .unwrap_or_else(|| panic!("{function}"))
    };
    let s = node("arith");
    assert_eq!(s["backend"], "derived");
    assert_eq!(s["cost"], "cheap");
    let tree = &s["args"][0];
    assert_eq!(tree[0], "value");
    assert_eq!(tree[1]["arith"]["binary"]["op"], "div");
    let count = &tree[1]["arith"]["binary"]["rhs"]["binary"]["rhs"]["count"];
    assert_eq!(count[0]["compare"]["op"], "gt");
    assert_eq!(
        count[0]["compare"]["rhs"]["number"]["exact"],
        serde_json::json!({"number": "60", "unit": "%"})
    );
    let w = node("lookup");
    assert_eq!(
        w["args"][1][1]["map"][0][0],
        serde_json::json!({"seq": "AT"})
    );
    // A measurement that is a call has the keys it always had: nothing new is serialised.
    let g = node("gc");
    let keys: Vec<&str> = g.as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(
        keys,
        [
            "args",
            "backend",
            "batch",
            "cost",
            "dedup_key",
            "details",
            "dynamic_details",
            "external",
            "from",
            "function",
            "id",
            "needs_reference",
            "on_error",
            "op",
            "out",
            "stage"
        ]
    );
}

#[test]
fn every_pass_handles_derived_measurements() {
    let literal = lowered(ARITH);
    // As written: every measurement before the one filter, the index-free ones again in
    // `finalize`.
    assert!(measures_in_order(&literal).contains(&"unread"));
    for pass in PASSES {
        planned(ARITH, Some(&[pass.name]));
    }
    let plan = planned(ARITH, None);
    let text = plan.to_text();
    // dead: nothing reads `unread`.
    assert!(plan.column_named("unread").is_none(), "{text}");
    // cse: the same expression is one column with two names.
    assert_eq!(plan.column_named("flags").unwrap().aliases, ["flags_again"]);
    let outs = &plan.emit().unwrap().columns;
    let column = |name: &str| outs.iter().find(|c| c.name == name).unwrap().column;
    assert_eq!(column("flags"), column("flags_again"));
    // The reader of the merged name reads the kept column.
    let Arith::Binary { rhs, .. } = arith_of(&plan, "slow_score") else {
        panic!()
    };
    assert_eq!(**rhs, Arith::Operand(Operand::Column(column("flags"))));
    // filters: a derived measurement has the class of its most expensive input, so the
    // filter on cheap flags stands before the fold, the alignment and the plugin, and a
    // derived measurement never stands before something it reads.
    let order = measures_in_order(&plan);
    let at = |name: &str| node_of(&plan, name);
    assert!(filter_at(&plan, "flags <= 2") < at("f"), "{text}");
    assert!(filter_at(&plan, "flags <= 2") < at("genes"));
    assert!(at("genes") < at("penalty") && at("f") < at("penalty"));
    assert!(at("penalty") < at("final") && at("sc") < at("final") && at("score") < at("final"));
    assert!(at("sl") < at("slow_score"));
    assert_eq!(
        order.last(),
        Some(&"slow_score"),
        "the heavy plugin and its reader come last"
    );
    // finalize: only the index-dependent measurement and the expression over it.
    let f = plan.finalize().unwrap();
    let names: Vec<&str> = f
        .measures
        .iter()
        .map(|m| plan.columns[m.out].name.as_str())
        .collect();
    assert_eq!(names, ["probe_gc", "probe_bias"]);
    assert!(plan.column_named("probe_bias").unwrap().index_dependent);
    // batch: a derived measurement is a batch of its own, as `spread` is.
    for b in plan.batches.iter().filter(|b| b.backend == "derived") {
        assert_eq!(b.measures.len(), 1);
        assert!(b.sequences.is_empty());
    }
    // A per-target bound inside `count` is a parameter of the plan.
    let Arith::Count(conds) = arith_of(&plan, "flags") else {
        panic!()
    };
    assert_eq!(
        plan.cond_text(&conds[2]),
        "t < panel.min_tm or not t2 >= 40 C"
    );
    let mut params = Vec::new();
    Value::Arith(arith_of(&plan, "flags").clone()).params(&mut params);
    assert_eq!(params.len(), 1);
    assert_eq!(plan.params[params[0]].name, "panel.min_tm");
}

#[test]
fn optimised_and_literal_plans_emit_the_same_rows() {
    let literal = lowered(ARITH);
    let pool = value_pool(&literal);
    let mut emitted = 0;
    let mut defined = 0;
    let mut undefined = 0;
    for seed in 0..40u64 {
        let cands = candidates(&literal, &mut Rng(seed * 101 + 3));
        let a = run(&literal, &cands, &pool);
        // Every pass alone, every pass with the ones before it, and all of them.
        for n in 0..=PASSES.len() {
            let upto: Vec<&str> = PASSES[..n].iter().map(|p| p.name).collect();
            let b = run(&planned(ARITH, Some(&upto)), &cands, &pool);
            assert_same_output(&format!("seed {seed}, passes {upto:?}"), &a, &b);
        }
        for pass in PASSES {
            let b = run(&planned(ARITH, Some(&[pass.name])), &cands, &pool);
            assert_same_output(&format!("seed {seed}, pass {}", pass.name), &a, &b);
        }
        emitted += a.len();
        for (_, row) in &a {
            for (name, value) in row {
                if name == "ratio" || name == "final" {
                    if value == "undefined" {
                        undefined += 1;
                    } else {
                        defined += 1;
                    }
                }
            }
        }
    }
    // Not vacuous: rows are emitted, with defined and undefined derived values among them.
    assert!(emitted > 40, "only {emitted} rows");
    assert!(
        defined > 20 && undefined > 0,
        "{defined} defined, {undefined} undefined"
    );
}
