//! One behaviour per pass, on small sources.

mod common;
use common::*;
use upl_plan::*;

const EXTERN: &str =
    "extern lab {\n  measure score(s: seq) -> float\n  measure deep(s: seq) -> float heavy\n}\n";

fn measures_in_order(plan: &Plan) -> Vec<String> {
    plan.nodes
        .iter()
        .filter_map(|n| match &n.op {
            Op::Measure(m) => Some(plan.columns[m.out].name.clone()),
            _ => None,
        })
        .collect()
}

fn out_names(plan: &Plan) -> Vec<String> {
    plan.emit()
        .unwrap()
        .columns
        .iter()
        .map(|c| c.name.clone())
        .collect()
}

#[test]
fn a_dead_measurement_disappears() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure g = gc(site)\nmeasure x = fold(rc(site.left), at: hyb)\n\
         require g <= 0.6\nemit probe\nsummary(columns: [g])",
    );
    let literal = lowered(&src);
    assert!(literal.column_named("x").is_some());
    assert!(
        literal.column_named("rc(site.left)").is_some(),
        "the argument is an unnamed build"
    );
    assert!(out_names(&literal).contains(&"x".to_string()));

    let plan = planned(&src, Some(&["dead"]));
    assert!(plan.column_named("x").is_none());
    assert!(
        plan.column_named("rc(site.left)").is_none(),
        "its unnamed build goes too"
    );
    assert!(!out_names(&plan).contains(&"x".to_string()));
    assert_eq!(measures_in_order(&plan), ["g"]);
    assert!(plan
        .finalize()
        .unwrap()
        .measures
        .iter()
        .all(|m| plan.columns[m.out].name != "x"));
}

#[test]
fn a_summarised_measurement_no_filter_reads_is_kept_and_computed_for_survivors() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure g = gc(site)\nmeasure s = fold(site.left, at: hyb)\n\
         require g <= 0.6\nemit probe\nsummary(columns: [s])",
    );
    let plan = planned(&src, None);
    assert!(out_names(&plan).contains(&"s".to_string()));
    assert!(
        node_of(&plan, "s") > filter_at(&plan, "g <= 0.6"),
        "{}",
        plan.to_text()
    );
    // Without `summary`, every numeric measurement is summarised, hence kept.
    let src = protocol("oligo probe = rc(site)\nmeasure s = fold(site.left, at: hyb)\nemit probe");
    assert_eq!(measures_in_order(&planned(&src, None)), ["s"]);
}

#[test]
fn a_cheap_filter_runs_before_an_align_measurement_and_after_its_own_inputs() {
    let src = protocol(
        "oligo probe = rc(site)\n\
         measure genes = mapped_genes(site, method: end_to_end, mismatches: 1, strand: sense)\n\
         measure f = fold(site, at: hyb)\nmeasure g = gc(site)\n\
         require genes <= 1\nrequire f <= 2 kcal/mol and g in 0.4 .. 0.6\nemit probe",
    );
    let literal = lowered(&src);
    assert_eq!(measures_in_order(&literal), ["genes", "f", "g"]);
    let only = literal
        .nodes
        .iter()
        .filter(|n| matches!(n.op, Op::Filter(_)))
        .count();
    assert_eq!(only, 1);

    let plan = planned(&src, Some(&["filters"]));
    assert_eq!(
        measures_in_order(&plan),
        ["g", "f", "genes"],
        "cheap, fold, align"
    );
    let (g, f, genes) = (
        node_of(&plan, "g"),
        node_of(&plan, "f"),
        node_of(&plan, "genes"),
    );
    let (fg, ff, fgenes) = (
        filter_at(&plan, "g in 0.4 .. 0.6"),
        filter_at(&plan, "f <= 2 kcal/mol"),
        filter_at(&plan, "genes <= 1"),
    );
    assert_eq!(
        (fg, ff, fgenes),
        (g + 1, f + 1, genes + 1),
        "{}",
        plan.to_text()
    );
    assert!(fg < f && ff < genes);
    // Each filter names what it waits for.
    let Op::Filter(filter) = &plan.nodes[ff].op else {
        unreachable!()
    };
    assert_eq!(filter.waits_for, [plan.column_named("f").unwrap().id]);
    assert_eq!(
        filter.requires[0].text,
        "f <= 2 kcal/mol and g in 0.4 .. 0.6"
    );
}

#[test]
fn a_derived_measurement_has_the_class_of_its_inputs() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure a = fold(site.left, at: hyb)\nmeasure b = fold(site.right, at: hyb)\n\
         measure d = spread(a, b)\nmeasure g = gc(site)\nrequire d <= 1 kcal/mol\nrequire g <= 0.6\nemit probe",
    );
    let plan = planned(&src, None);
    assert_eq!(measures_in_order(&plan), ["g", "a", "b", "d"]);
    assert!(filter_at(&plan, "g <= 0.6") < node_of(&plan, "a"));
    // `a` and `b` share a back end with no filter between them: one batch of two.
    let batch = plan.batches.iter().find(|b| b.backend == "fold").unwrap();
    assert_eq!(batch.measures.len(), 2);
    let names: Vec<&str> = batch
        .sequences
        .iter()
        .map(|c| plan.columns[*c].name.as_str())
        .collect();
    assert_eq!(names, ["site.left", "site.right"]);
    let d = plan
        .measures()
        .into_iter()
        .find(|m| m.function == "spread")
        .unwrap();
    assert!(d.dedup_key.is_empty() && d.backend == "derived");
}

#[test]
fn duplicated_measurement_calls_merge() {
    let src = protocol(
        "part p = rc(site)\noligo probe = p\nmeasure a = gc(rc(site))\nmeasure b = gc(rc(site))\nmeasure c = gc(p)\n\
         require a <= 0.6\nrequire b >= 0.2\nemit probe",
    );
    let literal = lowered(&src);
    assert_eq!(measures_in_order(&literal).len(), 3);
    let plan = planned(&src, Some(&["cse"]));
    assert_eq!(measures_in_order(&plan), ["a"], "{}", plan.to_text());
    let a = plan.column_named("a").unwrap();
    assert_eq!(a.aliases, ["b", "c"]);
    // The unnamed `rc(site)` is the part `p`; the output keeps all three names on one column.
    assert!(plan.columns.iter().all(|c| c.origin != Origin::Temp));
    let outs = &plan.emit().unwrap().columns;
    for name in ["a", "b", "c"] {
        assert_eq!(outs.iter().find(|c| c.name == name).unwrap().column, a.id);
    }
    // Both requirements now read the one column.
    let Op::Filter(f) = &plan.nodes[filter_at(&plan, "a <= 0.6 and a >= 0.2")].op else {
        unreachable!()
    };
    assert_eq!(f.waits_for, [a.id]);
}

#[test]
fn an_index_dependent_oligo_is_built_only_in_finalize() {
    let src = "protocol t\nreference hg38\ntargets {\n  gene GAPDH with code x\n}\n\
        table code(tags: seq[2]) {\n  x = [[\"AC\", \"GGT\"]]\n}\n\
        site = windows(mrna(), length: 20 nt)\npart binding = rc(site)\n\
        oligo probe = binding + cycle(code.tags, index)\nmeasure n = length(probe)\nmeasure g = gc(binding)\nemit probe\n";
    let literal = lowered(src);
    let names = |p: &Plan| -> (Vec<String>, Vec<String>) {
        let f = p.finalize().unwrap();
        (
            f.builds
                .iter()
                .map(|b| p.columns[b.out].name.clone())
                .collect(),
            f.measures
                .iter()
                .map(|m| p.columns[m.out].name.clone())
                .collect(),
        )
    };
    // Literal: `binding` is built before selection and, with everything else, again after.
    assert_eq!(
        names(&literal),
        (
            vec!["binding".to_string(), "probe".into()],
            vec!["n".to_string(), "g".into()]
        )
    );
    assert!(literal
        .nodes
        .iter()
        .all(|n| !matches!(&n.op, Op::Build(b) if literal.columns[b.out].name == "probe")));
    node_of(&literal, "binding");

    let plan = planned(src, Some(&["finalize"]));
    assert_eq!(
        names(&plan),
        (vec!["probe".to_string()], vec!["n".to_string()])
    );
    node_of(&plan, "binding");
    let probe = plan.column_named("probe").unwrap();
    assert!(probe.index_dependent && plan.column_named("n").unwrap().index_dependent);
    assert!(!plan.column_named("binding").unwrap().index_dependent);
    // `cycle` over elements of 2 and 3 nt: the length is a range.
    assert_eq!(probe.len, Some(Len { min: 22, max: 23 }));
    // In the schedule the index is assigned before the oligo is built.
    let schedule = plan.schedule();
    let at = |action: &str| {
        schedule
            .iter()
            .position(|s| s.action == action && s.stage == Stage::Finalize)
    };
    assert!(at("assign_index").unwrap() < at("build").unwrap());
    assert!(schedule[at("build").unwrap()]
        .reads
        .contains(&plan.finalize().unwrap().index));
}

#[test]
fn an_external_heavy_measurement_is_scheduled_last() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure deep = lab.deep(site)\n\
             measure genes = mapped_genes(site, method: end_to_end, mismatches: 1, strand: sense)\n\
             measure sc = lab.score(site)\nmeasure g = gc(site)\n\
             require deep <= 1\nrequire genes <= 1\nrequire sc <= 1\nrequire g <= 0.6\nemit probe",
    )
    .replace("reference hg38", &format!("{EXTERN}reference hg38"));
    let plan = planned(&src, None);
    assert_eq!(
        measures_in_order(&plan),
        ["g", "sc", "genes", "deep"],
        "{}",
        plan.to_text()
    );
    let classes: Vec<CostClass> = plan.measures().iter().map(|m| m.cost).collect();
    assert_eq!(
        classes,
        [
            CostClass::Cheap,
            CostClass::Fold,
            CostClass::Align,
            CostClass::HeavyExternal
        ]
    );
    let deep = plan.measures().into_iter().last().unwrap();
    let x = deep.external.as_ref().unwrap();
    assert_eq!((x.plugin.as_str(), x.function.as_str()), ("lab", "deep"));
    assert_eq!(x.signature, "measure deep(s: seq) -> float heavy");
    // Three filters stand in front of it.
    assert_eq!(
        plan.nodes[..node_of(&plan, "deep")]
            .iter()
            .filter(|n| matches!(n.op, Op::Filter(_)))
            .count(),
        3
    );
}

#[test]
fn on_error_drop_keeps_its_implicit_filter_in_place() {
    // `sc` is read by nothing: still it removes the candidates the plugin fails on.
    let src = protocol(
        "oligo probe = rc(site)\nmeasure sc = lab.score(site)\nmeasure quiet = lab.score(site.left, on_error: fail)\n\
         measure g = gc(site)\nrequire g <= 0.6\nemit probe\nsummary(columns: [g])",
    )
    .replace("reference hg38", &format!("{EXTERN}reference hg38"));
    let plan = planned(&src, None);
    assert_eq!(
        measures_in_order(&plan),
        ["g", "sc"],
        "`quiet` is dead, `sc` is not"
    );
    let sc = plan
        .measures()
        .into_iter()
        .find(|m| m.function == "lab.score")
        .unwrap();
    assert_eq!(sc.on_error, Some(OnError::Drop));
    let at = node_of(&plan, "sc");
    assert!(plan.nodes[at].op.removes_rows());
    assert!(
        at > filter_at(&plan, "g <= 0.6"),
        "the cheap filter runs first"
    );
    assert!(
        plan.nodes[at].stage == Stage::Candidates,
        "before selection"
    );
    let step = plan.schedule().into_iter().find(|s| s.node == at).unwrap();
    assert_eq!(step.rows, Rows::Remove);
    // A measurement that drops closes its batch: nothing after it joins.
    assert_eq!(plan.batches[sc.batch.unwrap()].measures, [sc.out]);
}

#[test]
fn per_target_table_parameters_give_exact_lengths_per_target() {
    let (_, src) = examples()
        .into_iter()
        .find(|(n, _)| n == "extern_demo")
        .unwrap();
    // The checked protocol only has the range over all rows.
    let hir = upl_check::analyze(&src).protocol.unwrap();
    let binding = hir.sequences.iter().find(|s| s.name == "binding").unwrap();
    assert_eq!(
        (binding.len.unwrap().min, binding.len.unwrap().max),
        (30, 36)
    );

    let plan = planned(&src, None);
    let lens = |name: &str| plan.column_named(name).unwrap().len_by_target.clone();
    assert_eq!(lens("binding"), [Len::exact(30), Len::exact(36)]);
    assert_eq!(lens("probe"), [Len::exact(34), Len::exact(40)]);
    assert_eq!(
        plan.column_named("probe").unwrap().len,
        Some(Len { min: 34, max: 40 })
    );
    // The parameter table: one row per target, base units.
    let p = plan
        .params
        .iter()
        .find(|p| p.name == "panel.min_tm")
        .unwrap();
    assert_eq!(p.ty, Type::Quantity(Dim::Temperature));
    let values: Vec<f64> = plan
        .targets
        .iter()
        .map(|t| t.values[p.id].number().unwrap())
        .collect();
    assert_eq!(values, [50.0, 46.5]);
    // Used by a filter and by a step.
    let Op::Filter(f) = &plan.nodes[filter_at(&plan, "tm_est >= panel.min_tm")].op else {
        unreachable!()
    };
    assert!(matches!(&f.cond, Cond::Compare { rhs: Operand::Param(id), .. } if *id == p.id));
    let take = plan.nodes.iter().find_map(|n| match &n.op {
        Op::Select(s) if s.function == "take_evenly" => Some(s),
        _ => None,
    });
    assert!(matches!(take.unwrap().args[0].1, Value::Param(_)));
    // The plugin step is called once for the pool; conditions are a record in base units.
    let thin = plan.nodes.iter().find_map(|n| match &n.op {
        Op::Select(s) if s.function == "demo.thin" => Some(s),
        _ => None,
    });
    assert_eq!(thin.unwrap().scope, Scope::Pool);
    let tm = plan
        .measures()
        .into_iter()
        .find(|m| m.function == "demo.toy_tm")
        .unwrap();
    let Some(Value::Record { name, fields, .. }) = tm.conditions() else {
        panic!("no conditions")
    };
    assert_eq!(name.as_deref(), Some("hyb"));
    let sodium = fields.iter().find(|(n, _)| n == "sodium").unwrap();
    assert_eq!(
        sodium.1,
        Value::Quantity {
            value: 0.39,
            dim: Dim::Concentration,
            // The decimal as written travels with the value (`spec/plan.md`, section 1).
            exact: Some(upl_plan::Exact::new("390", Some("mM"))),
        }
    );
}

#[test]
fn static_lengths_decide_requirements_on_length() {
    let body = |bound: &str| {
        protocol(&format!(
            "oligo probe = \"AC\" + \"G\" + rc(site)\nmeasure n = length(probe)\nmeasure g = gc(site)\n\
             require n {bound}\nrequire g <= 0.6\nemit probe\nsummary(columns: [g])"
        ))
    };
    // 23 nt for every candidate: `n <= 30 nt` always holds.
    let plan = planned(&body("<= 30 nt"), None);
    assert_eq!(plan.notes.len(), 1);
    assert_eq!(plan.notes[0].code, "W0101");
    assert!(plan.notes[0]
        .message
        .contains("`n <= 30 nt` holds for every candidate"));
    assert!(plan.column_named("n").is_none(), "then nothing reads `n`");
    assert_eq!(
        plan.nodes
            .iter()
            .filter(|n| matches!(n.op, Op::Filter(_)))
            .count(),
        1
    );
    let build = plan.nodes.iter().find_map(|n| match &n.op {
        Op::Build(b) => Some(plan.seq_text(&b.expr)),
        _ => None,
    });
    assert_eq!(
        build.as_deref(),
        Some("\"ACG\" + rc(site)"),
        "literals are folded"
    );

    // `n >= 30 nt` never holds: the constant filter runs first and nothing is measured for nothing.
    let plan = planned(&body(">= 30 nt"), None);
    assert_eq!(plan.notes[0].code, "W0102");
    assert_eq!(filter_at(&plan, "false"), 1, "{}", plan.to_text());

    // An undecided bound stays a filter.
    let src = protocol(
        "oligo probe = rc(site)\nmeasure n = length(site.left)\nrequire n <= 10 nt or n >= 12 nt\nemit probe",
    );
    assert_eq!(planned(&src, None).notes[0].code, "W0101");
    let plan = planned(
        &MIX.replace("require blen <= 30 nt", "require blen <= 19 nt"),
        None,
    );
    assert!(
        plan.notes.is_empty(),
        "18 nt for one target, 20 nt for the other: undecided"
    );
    filter_at(&plan, "blen <= 19 nt");
}

#[test]
fn embed_raw_keeps_every_measurement_in_front_of_the_filters() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure f = fold(site, at: hyb)\nmeasure g = gc(site)\n\
         require f <= 2 kcal/mol\nrequire g <= 0.6\nemit probe\nsummary(embed_raw: true)",
    );
    let plan = planned(&src, None);
    assert_eq!(measures_in_order(&plan), ["f", "g"]);
    assert!(filter_at(&plan, "f <= 2 kcal/mol") > node_of(&plan, "g"));
    assert_eq!(
        plan.nodes
            .iter()
            .filter(|n| matches!(n.op, Op::Filter(_)))
            .count(),
        2,
        "still split"
    );
}

#[test]
fn passes_run_in_canonical_order_and_unknown_names_are_rejected() {
    let src = protocol("oligo probe = rc(site)\nemit probe");
    let plan = optimise(lowered(&src), Some(&["batch", "fold"])).unwrap();
    assert_eq!(plan.passes, ["fold", "batch"]);
    let err = optimise(lowered(&src), Some(&["inline"])).unwrap_err();
    assert!(
        err.contains("unknown pass `inline`")
            && err.contains("fold, dead, cse, finalize, filters, batch")
    );
    assert!(
        upl_plan::compile(&upl_check::analyze(&src).protocol.unwrap(), Some(&[]))
            .unwrap()
            .passes
            .is_empty()
    );
}

#[test]
fn the_schedule_lists_the_columns_alive_after_each_step() {
    let src = protocol(
        "oligo probe = rc(site)\nmeasure t = tm(rc(site.left), at: hyb)\nrequire t >= 40 C\nemit probe\nsummary(columns: [])",
    );
    let plan = planned(&src, Some(&["finalize", "filters"]));
    let schedule = plan.schedule();
    let id = |name: &str| plan.column_named(name).unwrap().id;
    let alive_after = |action: &str| {
        let s = schedule
            .iter()
            .find(|s| s.action == action && s.stage == Stage::Candidates)
            .unwrap();
        s.alive.clone()
    };
    // The unnamed argument lives from its build to the measurement that reads it.
    let build = schedule
        .iter()
        .find(|s| s.defines == [id("rc(site.left)")])
        .unwrap();
    assert!(build.alive.contains(&id("rc(site.left)")));
    assert!(!alive_after("measure").contains(&id("rc(site.left)")));
    assert!(
        alive_after("measure").contains(&id("t")) && alive_after("filter").contains(&id("t")),
        "emitted"
    );
    assert!(
        alive_after("filter").contains(&id("site")),
        "the probe is built after the filter"
    );
    assert!(
        !alive_after("filter").contains(&id("site.right")),
        "nothing reads it"
    );
    for s in &schedule {
        assert!(matches!(plan.action(s), Action::Extract(_)) == (s.action == "extract"));
    }
}
