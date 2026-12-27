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
        complexes: Vec::new(),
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
        lna: Vec::new(),
        lna_as_dna: None,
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
        lna: Vec::new(),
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

/// `distinct` (`upl.md` 21.9): only inside `Finalize`, over a `seq` list parameter, and a
/// design-wide list is one value for every target.
#[test]
fn distinct_stands_in_finalize_over_one_list() {
    let src = "protocol t\ntargets {\n  sequence a = \"ACGTTGCAAGGCTTAACGGATCGATTTGCAGGCATCGGATT\"\n  \
        sequence b = \"TTGACCGGATTACGCATGCAAGGCTTAACGGATCGATTTGC\"\n}\n\
        table pool(s: seq) {\n  P1 = [\"ACGTAC\"]\n  P2 = [\"GGTTCA\"]\n  P3 = [\"CATGGA\"]\n  P4 = [\"TTAGCC\"]\n}\n\
        site = windows(literal(), length: 20 nt)\noligo probe = rc(site) + distinct(pool.s, index)\n\
        measure g = gc(site)\nrequire g <= 0.9\nselect {\n  spacing(2 nt)\n  take_evenly(2)\n}\nemit probe\n";
    for passes in [None, Some(&[][..])] {
        let good = planned(src, passes);
        assert_eq!(rules(&good), [] as [&str; 0]);
        let finalize = good.finalize().unwrap();
        assert!(finalize.builds.iter().any(|b| matches!(
            &b.expr,
            SeqExpr::Concat(items) if items.iter().any(|i| matches!(
                i,
                SeqExpr::Distinct { design_wide: true, .. }
            ))
        )));
        // The whole column, the rows in order, the same list for every target.
        assert_eq!(good.params.len(), 1);
        assert_eq!(good.params[0].count, Some(4));
        assert_eq!(good.targets[0].values, good.targets[1].values);
        assert!(good
            .to_text()
            .contains("distinct(pool.s, index of the design)"));

        // Built before the units are numbered.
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
        let at = f.builds.iter().position(|b| b.expr.reads_index()).unwrap();
        let build = f.builds.remove(at);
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
        assert!(
            found.contains(&"distinct") && found.contains(&"index"),
            "{found:?}"
        );

        // A design-wide list that is not the same for every target.
        let mut plan = good.clone();
        if let ParamValue::List(items) = &mut plan.targets[1].values[0] {
            items.reverse();
        }
        assert_eq!(rules(&plan), ["distinct"]);

        // A list that is no list.
        let mut plan = good.clone();
        plan.params[0].count = None;
        assert!(rules(&plan).contains(&"param"));
    }
}

/// On a list column of a table the targets bind, `distinct` reads the row of the target:
/// the parameter `cycle` reads, not a design-wide one.
#[test]
fn distinct_within_a_target_reads_the_parameter_of_cycle() {
    let src = |call: &str| {
        format!(
            "protocol t\ntargets {{\n  sequence a = \"ACGTTGCAAGGCTTAACGGATCGATTTGCAGGCATCGGATT\" with code x\n}}\n\
             table code(tags: seq[2]) {{\n  x = [[\"ACGTAC\", \"GGTTCA\"]]\n}}\n\
             site = windows(literal(), length: 20 nt)\noligo probe = rc(site) + {call}\n\
             select {{\n  spacing(2 nt)\n  take_evenly(2)\n}}\nemit probe\n"
        )
    };
    let distinct = planned(&src("distinct(code.tags, index)"), None);
    let cycle = planned(&src("cycle(code.tags, index)"), None);
    assert_eq!(rules(&distinct), [] as [&str; 0]);
    assert_eq!(distinct.params, cycle.params);
    assert_eq!(distinct.targets, cycle.targets);
    assert!(distinct.to_text().contains("distinct(code.tags, index)"));
    // Nothing but the build differs: the passes treat it as they treat `cycle`.
    assert_eq!(distinct.nodes.len(), cycle.nodes.len());
    assert_eq!(distinct.passes, cycle.passes);
}

/// A complex measurement (`upl.md` 23) carries the sequences of the complex it names.
#[test]
fn a_complex_measurement_matches_its_complex() {
    let src = "protocol t\ntargets {\n  sequence a = \"ACGTTGCAAGGCTTAACGGATCGATTTGCAGGCATCGGATT\"\n}\n\
        conditions hyb(temperature: 37 C, sodium: 300 mM, probe: 50 nM)\n\
        experiment {\n  target rna\n}\n\
        site = windows(literal(), parts: [up 10 nt, down 10 nt])\npart stem = \"TTCCCGCTTG\"\n\
        oligo left = rc(stem) + rc(site.up)\noligo right = rc(site.down) + stem\n\
        complex twj(strands: [target, left, right], helices: [pair(rc(site.up), site.up), \
        pair(rc(site.down), site.down), pair(rc(stem), stem)], junction: 0 kcal/mol from \"assumed\")\n\
        measure whole = complex_fraction(twj, at: hyb)\n\
        measure leak = complex_fraction(twj, without: target, at: hyb)\n\
        require whole >= 0.5\nselect {\n  spacing(2 nt)\n}\nemit left, right\n";
    for passes in [None, Some(&[][..])] {
        let good = planned(src, passes);
        assert_eq!(rules(&good), [] as [&str; 0]);
        assert_eq!(good.complexes.len(), 1);
        let c = &good.complexes[0];
        assert_eq!(c.strands, ["target", "left", "right"]);
        assert_eq!(c.helices.len(), 3);
        assert_eq!(c.junctions.len(), 1);
        assert!(c.junctions[0].closed);
        assert_eq!(c.target.as_deref(), Some("rna"));
        let text = good.to_text();
        assert!(
            text.contains("junction h0 h1 h2  [3-way junction; 0 kcal/mol"),
            "{text}"
        );
        assert!(text.contains("thermo/complex"), "{text}");

        // The complex is gone, or is another one.
        let mut plan = good.clone();
        plan.complexes.clear();
        // Once per measurement (an unoptimised plan measures again in `Finalize`).
        let found = rules(&plan);
        assert!(
            found.len() >= 2 && found.iter().all(|r| *r == "complex"),
            "{found:?}"
        );
        let mut plan = good.clone();
        plan.complexes[0].strands.pop();
        assert!(rules(&plan).contains(&"complex"));
        let mut plan = good.clone();
        plan.complexes[0].helices[0].b = 7;
        assert!(rules(&plan).contains(&"complex"));
        let mut plan = good.clone();
        plan.complexes[0].junction = f64::NAN;
        assert!(rules(&plan).contains(&"complex"));
    }
}

/// Copies, later steps and the occupancy of a site (`upl.md` 23.5) go with `model: sites`
/// on one helix between two oligos.
#[test]
fn a_complex_of_identical_sites_is_one_helix_between_two_oligos() {
    let src =
        "protocol t\ntargets {\n  sequence a = \"ACGTTGCAAGGCTTAACGGATCGATTTGCAGGCATCGGATT\"\n}\n\
        conditions hyb(temperature: 37 C, sodium: 300 mM, probe: 50 nM)\n\
        conditions mix(temperature: 22 C, sodium: 300 mM, strands: {probe: 1 uM, reader: 2 uM})\n\
        experiment {\n  target rna\n}\n\
        site = windows(literal(), length: 20 nt)\npart tag = \"TTCCCGCTTG\"\n\
        oligo probe = tag + \"A\" + rc(site) + \"A\" + tag\noligo reader = rc(tag)\n\
        complex read(strands: [probe, reader * 2], helices: [pair(tag, rc(tag))], \
        junction: 0 kcal/mol from \"assumed\")\n\
        measure lit = complex_occupancy(read, at: mix, then: [hyb], dilution: 5)\n\
        select {\n  spacing(2 nt)\n}\nemit probe, reader\n";
    for passes in [None, Some(&[][..])] {
        let good = planned(src, passes);
        assert_eq!(rules(&good), [] as [&str; 0]);
        let c = &good.complexes[0];
        assert_eq!(c.copies, [1, 2]);
        assert_eq!(c.sites(), 2);
        let text = good.to_text();
        assert!(
            text.contains("strands  probe, reader * 2 (anchor probe)"),
            "{text}"
        );
        assert!(
            text.contains("sites    2 identical, independent, on probe"),
            "{text}"
        );
        assert!(text.contains("model: sites"), "{text}");
        // The key of a concentration is a strand, not a target.
        let json = serde_json::to_string(&good).unwrap();
        assert!(json.contains(r#"{"strand":"reader"}"#), "{json}");

        type Args = Vec<(String, Value)>;
        let edit = |change: &dyn Fn(&mut Args)| {
            let mut plan = good.clone();
            for node in &mut plan.nodes {
                if let Op::Measure(m) = &mut node.op {
                    if m.function == "complex_occupancy" {
                        change(&mut m.args);
                    }
                }
            }
            rules(&plan)
        };
        // Without the mark of the evaluation, with another one, or without the steps the
        // dilution is before.
        assert!(edit(&|a| a.retain(|(n, _)| n != "model")).contains(&"complex"));
        assert!(edit(&|a| {
            for (n, v) in a.iter_mut() {
                if n == "model" {
                    *v = Value::Word("states".into());
                }
            }
        })
        .contains(&"complex"));
        assert!(edit(&|a| a.retain(|(n, _)| n != "then")).contains(&"complex"));
        assert!(edit(&|a| {
            for (n, v) in a.iter_mut() {
                if n == "dilution" {
                    *v = Value::Float {
                        value: 0.5,
                        exact: None,
                    };
                }
            }
        })
        .contains(&"complex"));
        assert!(edit(&|a| {
            for (n, v) in a.iter_mut() {
                if n == "then" {
                    *v = Value::List(Vec::new());
                }
            }
        })
        .contains(&"complex"));
        assert!(
            edit(&|a| a.push(("without".into(), Value::Word("reader".into()))))
                .contains(&"complex")
        );
        // Copies on the first strand, or for a strand that is not there.
        let mut plan = good.clone();
        plan.complexes[0].copies = vec![2, 1];
        assert!(rules(&plan).contains(&"complex"));
        let mut plan = good.clone();
        plan.complexes[0].copies = vec![1, 2, 2];
        assert!(rules(&plan).contains(&"complex"));
        // Copies next to another strand.
        let mut plan = good.clone();
        plan.complexes[0].target = Some("rna".into());
        assert!(rules(&plan).contains(&"complex"));
    }
}
