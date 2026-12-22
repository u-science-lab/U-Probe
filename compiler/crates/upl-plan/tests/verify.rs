//! The verifier rejects malformed plans: a hand-built plan, and plans broken by hand.

mod common;
use common::*;
use upl_plan::*;

fn rules(plan: &Plan) -> Vec<&'static str> {
    match plan.verify() {
        Ok(()) => Vec::new(),
        Err(errors) => errors.iter().map(|e| e.rule).collect(),
    }
}

fn column(id: ColumnId, name: &str, ty: Type, origin: Origin, len: Option<u64>) -> Column {
    Column {
        id,
        name: name.into(),
        ty,
        unit: ty.unit(),
        origin,
        index_dependent: false,
        len: len.map(Len::exact),
        len_by_target: len.map(Len::exact).into_iter().collect(),
        aliases: Vec::new(),
    }
}

/// site -> probe = rc(site) -> g = gc(site) -> filter g <= 0.6 -> spacing -> finalize -> emit.
fn hand_built() -> Plan {
    let length = Type::Quantity(Dim::Length);
    let mut plan = Plan {
        legacy_salt: false,
        protocol: "hand".into(),
        description: None,
        reference: Some("hg38".into()),
        reference_files: None,
        min_intron: None,
        passes: Vec::new(),
        params: Vec::new(),
        targets: vec![Target {
            name: "GAPDH".into(),
            kind: "gene",
            sequence: None,
            transcript: None,
            gene: None,
            rows: Vec::new(),
            values: Vec::new(),
        }],
        columns: vec![
            column(0, "site", Type::Seq, Origin::Site, Some(20)),
            column(1, "start", length, Origin::Position { end: false }, None),
            column(2, "end", length, Origin::Position { end: true }, None),
            column(3, "probe", Type::Seq, Origin::Oligo, Some(20)),
            column(4, "g", Type::Float, Origin::Measure, None),
            Column {
                index_dependent: true,
                ..column(5, "index", Type::Int, Origin::Index, None)
            },
        ],
        nodes: Vec::new(),
        batches: Vec::new(),
        notes: Vec::new(),
        relax: None,
        spans: Default::default(),
        design: Vec::new(),
    };
    let out = |name: &str, column| OutColumn {
        name: name.into(),
        column,
    };
    plan.push(Op::Extract(Extract {
        source: "mrna".into(),
        source_args: Vec::new(),
        length: Len::exact(20),
        step: 1,
        parts: Vec::new(),
        site: 0,
        start: 1,
        end: 2,
        from: Vec::new(),
    }));
    plan.push(Op::Build(Build {
        out: 3,
        expr: SeqExpr::Rc(Box::new(SeqExpr::Column(0))),
        from: Vec::new(),
    }));
    plan.push(Op::Measure(Measure {
        out: 4,
        function: "gc".into(),
        args: vec![("s".into(), Value::Column(0))],
        cost: CostClass::Cheap,
        needs_reference: false,
        external: None,
        on_error: None,
        details: Vec::new(),
        dynamic_details: false,
        dedup_key: vec![0],
        backend: "native".into(),
        batch: None,
        from: Vec::new(),
    }));
    plan.push(Op::Filter(Filter {
        cond: Cond::Compare {
            lhs: Operand::Column(4),
            op: Cmp::Le,
            rhs: Operand::Number {
                value: 0.6,
                ty: Type::Float,
                exact: None,
            },
        },
        waits_for: vec![4],
        requires: Vec::new(),
    }));
    plan.push(Op::Select(Step {
        function: "spacing".into(),
        args: vec![(
            "gap".into(),
            Value::Quantity {
                value: 2.0,
                dim: Dim::Length,
                exact: None,
            },
        )],
        scope: Scope::PerTarget,
        effect: Effect::Remove,
        cost: CostClass::Cheap,
        needs_reference: false,
        external: None,
        adds: Vec::new(),
        from: Vec::new(),
    }));
    plan.push(Op::Finalize(Finalize {
        index: 5,
        builds: Vec::new(),
        measures: Vec::new(),
    }));
    plan.push(Op::Emit(Emit {
        oligos: vec![EmitOligo {
            name: "probe".into(),
            column: 3,
            modification: None,
            layout: None,
        }],
        columns: vec![
            out("start", 1),
            out("end", 2),
            out("index", 5),
            out("probe", 3),
            out("g", 4),
        ],
        summary: Summary {
            columns: vec![out("g", 4)],
            stats: vec!["mean".into()],
            report: "none".into(),
            embed_raw: false,
        },
    }));
    plan
}

/// Swaps two nodes and renumbers.
fn swapped(mut plan: Plan, a: usize, b: usize) -> Plan {
    plan.nodes.swap(a, b);
    plan.renumber();
    plan
}

#[test]
fn a_hand_built_plan_verifies_runs_and_optimises() {
    let plan = hand_built();
    assert_eq!(rules(&plan), Vec::<&str>::new());
    let optimised = optimise(plan.clone(), None).unwrap();
    optimised.assert_valid("optimised");
    let cands = candidates(&plan, &mut Rng(3));
    let pool = value_pool(&plan);
    assert_same_output(
        "hand-built",
        &run(&plan, &cands, &pool),
        &run(&optimised, &cands, &pool),
    );
}

#[test]
fn a_filter_must_stand_after_what_it_reads() {
    // The filter in front of the measurement of `g`.
    assert_eq!(rules(&swapped(hand_built(), 2, 3)), ["defined"]);
    let mut plan = hand_built();
    let Op::Filter(f) = &mut plan.nodes[3].op else {
        unreachable!()
    };
    f.waits_for.clear();
    assert_eq!(rules(&plan), ["filter"]);
}

#[test]
fn nothing_filters_or_measures_after_selection_began() {
    // The filter after `spacing`: the step would see candidates that do not survive.
    assert_eq!(rules(&swapped(hand_built(), 3, 4)), ["selection"]);
    // A select step after `Finalize`.
    assert_eq!(rules(&swapped(hand_built(), 4, 5)), ["shape"]);
}

#[test]
fn shape_errors() {
    let mut plan = hand_built();
    plan.nodes.pop();
    assert_eq!(rules(&plan), ["shape"]);
    let mut plan = hand_built();
    plan.nodes[2].id = 9;
    assert_eq!(rules(&plan), ["shape"]);
    let mut plan = hand_built();
    plan.nodes.remove(5);
    plan.renumber();
    assert_eq!(rules(&plan), ["shape"]);
    let mut plan = hand_built();
    plan.columns[4].id = 0;
    assert_eq!(rules(&plan), ["shape"]);
}

#[test]
fn columns_are_defined_once_and_before_use() {
    // The build twice.
    let mut plan = hand_built();
    let again = plan.nodes[1].clone();
    plan.nodes.insert(2, again);
    plan.renumber();
    assert_eq!(rules(&plan), ["defined"]);
    // A column that does not exist.
    let mut plan = hand_built();
    let Op::Build(b) = &mut plan.nodes[1].op else {
        unreachable!()
    };
    b.expr = SeqExpr::Column(17);
    assert_eq!(rules(&plan), ["defined"]);
    // A column no node defines.
    let mut plan = hand_built();
    plan.columns
        .push(column(6, "orphan", Type::Float, Origin::Measure, None));
    assert_eq!(rules(&plan), ["defined"]);
    // `Emit` reads a measurement that was removed.
    let mut plan = hand_built();
    plan.nodes.remove(3);
    plan.nodes.remove(2);
    plan.renumber();
    assert!(rules(&plan).contains(&"defined"));
    // `Finalize` may repeat an index-free build only as the same operation.
    let mut plan = hand_built();
    let Op::Finalize(f) = &mut plan.nodes[5].op else {
        unreachable!()
    };
    f.builds.push(Build {
        out: 3,
        expr: SeqExpr::Rc(Box::new(SeqExpr::Column(0))),
        from: Vec::new(),
    });
    assert_eq!(rules(&plan), Vec::<&str>::new());
    let Op::Finalize(f) = &mut plan.nodes[5].op else {
        unreachable!()
    };
    f.builds[0].expr = SeqExpr::Reverse(Box::new(SeqExpr::Column(0)));
    assert_eq!(rules(&plan), ["defined"]);
}

#[test]
fn types_are_checked() {
    // A sequence compared with a number.
    let mut plan = hand_built();
    let Op::Filter(f) = &mut plan.nodes[3].op else {
        unreachable!()
    };
    f.cond = Cond::Test(4);
    assert_eq!(rules(&plan), ["type"]);
    // A float compared with a temperature.
    let mut plan = hand_built();
    let Op::Filter(f) = &mut plan.nodes[3].op else {
        unreachable!()
    };
    let Cond::Compare { rhs, .. } = &mut f.cond else {
        unreachable!()
    };
    *rhs = Operand::Number {
        value: 37.0,
        ty: Type::Quantity(Dim::Temperature),
        exact: None,
    };
    assert_eq!(rules(&plan), ["type"]);
    // A measurement used as a sequence.
    let mut plan = hand_built();
    plan.nodes.swap(1, 2);
    plan.renumber();
    let Op::Build(b) = &mut plan.nodes[2].op else {
        unreachable!()
    };
    b.expr = SeqExpr::Column(4);
    assert!(rules(&plan).contains(&"type"));
    // The dedup key is not the sequence arguments.
    let mut plan = hand_built();
    let Op::Measure(m) = &mut plan.nodes[2].op else {
        unreachable!()
    };
    m.dedup_key.clear();
    assert_eq!(rules(&plan), ["type"]);
    // `on_error` without a plugin.
    let mut plan = hand_built();
    let Op::Measure(m) = &mut plan.nodes[2].op else {
        unreachable!()
    };
    m.on_error = Some(OnError::Drop);
    assert_eq!(rules(&plan), ["type"]);
    // An oligo that is not a sequence.
    let mut plan = hand_built();
    let Op::Emit(e) = &mut plan.nodes[6].op else {
        unreachable!()
    };
    e.oligos[0].column = 4;
    assert_eq!(rules(&plan), ["type"]);
}

#[test]
fn index_dependent_columns_exist_only_after_finalize() {
    // An oligo that reads `index`, built before selection.
    let src = "protocol t\nreference hg38\ntargets {\n  gene GAPDH with code x\n}\n\
        table code(tags: seq[2]) {\n  x = [[\"AC\", \"GGT\"]]\n}\n\
        site = windows(mrna(), length: 20 nt)\noligo probe = rc(site) + cycle(code.tags, index)\n\
        measure n = length(probe)\nmeasure g = gc(site)\nrequire g <= 0.6\nselect {\n  spacing(2 nt, prefer: g)\n}\nemit probe\n";
    let good = planned(src, None);
    let mut plan = good.clone();
    let Op::Finalize(f) = &mut plan
        .nodes
        .iter_mut()
        .find(|n| n.stage == Stage::Finalize)
        .unwrap()
        .op
    else {
        unreachable!()
    };
    let build = f.builds.remove(0);
    plan.nodes.insert(
        1,
        Node {
            id: 0,
            stage: Stage::Candidates,
            op: Op::Build(build),
        },
    );
    plan.renumber();
    let found = rules(&plan);
    assert!(found.contains(&"index"), "{found:?}");

    // A step that reads an index-dependent measurement.
    let mut plan = good.clone();
    let n = plan.column_named("n").unwrap().id;
    for node in &mut plan.nodes {
        if let Op::Select(s) = &mut node.op {
            s.args[1].1 = Value::Column(n);
        }
    }
    let found = rules(&plan);
    assert!(
        found.contains(&"selection") && found.contains(&"defined"),
        "{found:?}"
    );

    // A filter on an index-dependent measurement, and a column with the wrong mark.
    let mut plan = good.clone();
    let g = plan.column_named("g").unwrap().id;
    plan.columns[g].index_dependent = true;
    let found = rules(&plan);
    assert!(
        found.contains(&"index") && found.contains(&"filter"),
        "{found:?}"
    );
}

#[test]
fn parameters_lengths_and_batches_are_checked() {
    let good = planned(MIX, None);
    // A parameter that does not exist.
    let mut plan = good.clone();
    for node in &mut plan.nodes {
        if let Op::Select(s) = &mut node.op {
            if s.function == "take_evenly" {
                s.args[0].1 = Value::Param(99);
            }
        }
    }
    assert_eq!(rules(&plan), ["param"]);
    // A target without its row of the parameter table.
    let mut plan = good.clone();
    plan.targets[1].values.pop();
    assert_eq!(rules(&plan), ["param"]);
    // A value of the wrong type.
    let mut plan = good.clone();
    plan.targets[0].values[0] = ParamValue::Seq("ACGT".into());
    assert!(rules(&plan).contains(&"param"));
    // A static length that is not that of the expression for the target.
    let mut plan = good.clone();
    let body = plan.column_named("body").unwrap().id;
    plan.columns[body].len_by_target[1] = Len::exact(18);
    plan.columns[body].len = Some(Len::exact(18));
    assert!(rules(&plan).contains(&"length"));
    // A batch that spans a filter.
    let mut plan = good.clone();
    let (t, t2) = (
        plan.column_named("t").unwrap().id,
        plan.column_named("t2").unwrap().id,
    );
    let merged = plan
        .measures()
        .iter()
        .find(|m| m.out == t)
        .unwrap()
        .batch
        .unwrap();
    for node in &mut plan.nodes {
        if let Op::Measure(m) = &mut node.op {
            if m.out == t2 {
                m.batch = Some(merged);
            }
        }
    }
    plan.batches[merged].measures.push(t2);
    let found = rules(&plan);
    assert!(found.contains(&"batch"), "{found:?}");
    // A measurement that names a batch it is not in.
    let mut plan = good;
    plan.batches[0].measures.clear();
    assert!(rules(&plan).contains(&"batch"));
}
