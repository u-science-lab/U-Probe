//! Design-level oligos (`compiler/spec/upl.md` 21, `plan.md` 11) in the plan: one group per
//! level, nothing of them among the candidates' columns, no key without them.

use upl_plan::{Op, Plan};

const SRC: &str = "protocol p
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\" with readout R1
  sequence b = \"TTGACCGTAGCATCGGATACCTGAAGCTTGCATGCCTGCA\" with readout R2
}
table readout(arm: seq, min_gc: float) {
  R1 = [\"ACACTACCACCATTTCCTAT\", 0.3]
  R2 = [\"AAACACACACTAAACCACCC\", 0.3]
  R3 = [\"ATCCTCCTTCAATACATCCC\", 0.3]
}
site = windows(literal(), length: 25 nt)
part spacer = \"TT\"
part arm_rc = rc(readout.arm)
oligo readout_probe per row of readout = readout.arm
oligo bridge per design = repeat(\"ACGT\", 3) + spacer
oligo primer per target = \"AA\" + arm_rc
oligo probe = rc(site) + spacer + rc(readout_probe)
modify readout_probe(three_prime: fluorophore(\"Cy5\"))
measure target_gc = gc(site)
measure readout_gc = gc(readout_probe)
measure bridge_gc = gc(bridge)
require target_gc in 0.2 .. 0.8
require readout_gc >= readout.min_gc
emit probe
";

fn plan(src: &str, passes: Option<&[&str]>) -> Plan {
    let a = upl_check::analyze(src);
    let protocol = a
        .protocol
        .unwrap_or_else(|| panic!("errors: {:#?}", a.diagnostics));
    let plan = upl_plan::compile(&protocol, passes).unwrap();
    plan.assert_valid("compiled");
    plan
}

#[test]
fn one_group_per_level_with_its_instances() {
    for passes in [None, Some(&[][..])] {
        let plan = plan(SRC, passes);
        let groups: Vec<(String, Vec<&str>)> = plan
            .design
            .iter()
            .map(|g| {
                (
                    g.per(),
                    g.instances.iter().map(|i| i.name.as_str()).collect(),
                )
            })
            .collect();
        assert_eq!(
            groups,
            [
                ("per design".to_string(), vec![""]),
                ("per target".to_string(), vec!["a", "b"]),
                ("per row of readout".to_string(), vec!["R1", "R2", "R3"]),
            ]
        );
        // Every row, bound or not; the instance says who binds it.
        let rows = &plan.design[2];
        let owners: Vec<Vec<String>> = rows.instances.iter().map(|i| i.targets.clone()).collect();
        assert_eq!(
            owners,
            [vec!["a".to_string()], vec!["b".to_string()], vec![]]
        );
        assert_eq!(rows.oligos[0].name, "readout_probe");
        assert!(rows.oligos[0].modification.is_some());
        assert_eq!(rows.oligos[0].measures[0].name, "readout_gc");
        assert_eq!(
            rows.requires.as_ref().unwrap().requires[0].text,
            "readout_gc >= readout.min_gc"
        );
        assert!(plan.design[0].requires.is_none());
        // The candidates' plan: the probe has the row's cell written out; no column for a
        // design-level oligo, its measurement, or the part only it reads.
        let names: Vec<&str> = plan.columns.iter().map(|c| c.name.as_str()).collect();
        for absent in [
            "readout_probe",
            "bridge",
            "primer",
            "arm_rc",
            "readout_gc",
            "bridge_gc",
        ] {
            assert!(!names.contains(&absent), "{absent} in {names:?}");
        }
        assert!(names.contains(&"spacer"));
        let filters: Vec<String> = plan
            .nodes
            .iter()
            .filter_map(|n| match &n.op {
                Op::Filter(f) => Some(plan.cond_text(&f.cond)),
                _ => None,
            })
            .collect();
        assert_eq!(filters, ["target_gc in 0.2 .. 0.8"]);
        let text = plan.to_text();
        assert!(
            text.contains("probe[47] = rc(site) + spacer + rc(readout.arm)"),
            "{text}"
        );
        assert!(text.contains("design-level oligos (built and checked once"));
        assert!(text.contains("  per row of readout (3 instance(s): R1, R2, R3)"));
        assert!(
            text.contains("oligo    readout_probe[20]  modify(three_prime: fluorophore(\"Cy5\"))")
        );
        assert!(text.contains("build    primer[22] = \"AA\" + rc(readout.arm)"));
    }
}

#[test]
fn the_plan_of_a_protocol_without_them_has_no_key() {
    let without = SRC
        .lines()
        .filter(|l| {
            ![
                "oligo readout_probe",
                "oligo bridge",
                "oligo primer",
                "modify",
                "measure readout_gc",
                "measure bridge_gc",
                "require readout_gc",
                "part arm_rc",
            ]
            .iter()
            .any(|p| l.starts_with(p))
        })
        .map(|l| l.replace("rc(readout_probe)", "rc(readout.arm)"))
        .collect::<Vec<_>>()
        .join("\n");
    let plain = plan(&without, None);
    assert!(plain.design.is_empty());
    let json = serde_json::to_value(&plain).unwrap();
    assert!(json.get("design").is_none());
    assert!(!plain.to_text().contains("design-level"));
    // With them: the candidates' part of the plan is the same plan.
    let with = plan(SRC, None);
    let mut json_with = serde_json::to_value(&with).unwrap();
    assert!(json_with["design"].is_array());
    json_with.as_object_mut().unwrap().remove("design");
    assert_eq!(json_with, json);
}

/// Two modifications of one oligo with `of:` the same part, on an oligo built per candidate
/// and on a design-level one; two measurements of a design-level oligo over the same unnamed
/// expression.
const TWICE: &str = "protocol p
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\"
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM)
site = windows(literal(), length: 25 nt)
part binding = rc(site)
part arm = \"ATCCTCCTTCAATACATCCC\"
part tail = \"ACACTACCACCATTTCCTAT\"
oligo probe = binding + arm
oligo reagent per design = arm + tail
modify probe(internal: [nucleotide(\"LNA\", at: 2, of: arm), fluorophore(\"Cy5\", at: 5, of: arm)])
modify reagent(internal: [
  nucleotide(\"LNA\", at: 2, of: arm),
  fluorophore(\"Cy5\", at: 5, of: arm),
  quencher(\"BHQ2\", at: 3, of: tail)
])
measure target_gc = gc(site)
measure reagent_gc = gc(rc(reagent))
measure reagent_tm = tm(rc(reagent), at: hyb)
require target_gc in 0.2 .. 0.8
emit probe
";

/// Every `{\"column\": N}` under the key `of` of a modification record.
fn of_columns(value: &serde_json::Value, out: &mut Vec<u64>) {
    match value {
        serde_json::Value::Array(items) => {
            if let [serde_json::Value::String(key), v] = items.as_slice() {
                if key == "of" {
                    out.push(v["column"].as_u64().expect("`of:` names a column"));
                }
            }
            items.iter().for_each(|v| of_columns(v, out));
        }
        serde_json::Value::Object(map) => map.values().for_each(|v| of_columns(v, out)),
        _ => {}
    }
}

/// A part that is no column of a design group is written out wherever an argument names it
/// (`plan.md` 11), and no pass merges builds there: two `of: arm` built `arm` twice. Now the
/// same unnamed build is one node and one column (`upl.md` D87).
#[test]
fn an_unnamed_build_of_a_design_group_is_built_once() {
    for passes in [None, Some(&[][..])] {
        let plan = plan(TWICE, passes);
        let group = &plan.design[0];
        assert_eq!(group.per(), "per design");
        let builds: Vec<(&str, String)> = group
            .nodes
            .iter()
            .filter_map(|n| match &n.op {
                Op::Build(b) => Some((
                    group.columns[b.out].name.as_str(),
                    serde_json::to_string(&b.expr).unwrap(),
                )),
                _ => None,
            })
            .collect();
        let named = |name: &str| builds.iter().filter(|(n, _)| *n == name).count();
        assert_eq!(named("reagent"), 1, "{builds:?}");
        assert_eq!(named("arm"), 1, "{builds:?}");
        assert_eq!(named("tail"), 1, "{builds:?}");
        assert_eq!(named("rc(reagent)"), 1, "{builds:?}");
        assert_eq!(builds.len(), 4, "{builds:?}");
        // No two builds of the group have the same name and expression, and every column
        // is the output of one node.
        for (i, a) in builds.iter().enumerate() {
            assert!(!builds[i + 1..].contains(a), "{a:?} is built twice");
        }
        assert_eq!(group.columns.len(), group.nodes.len());
        // Both `of: arm` read the one column; `of: tail` another.
        let json = plan.to_json();
        let mut of = Vec::new();
        of_columns(&json["design"][0]["oligos"][0]["modification"], &mut of);
        assert_eq!(of.len(), 3, "{of:?}");
        assert_eq!(of[0], of[1]);
        assert_ne!(of[0], of[2]);
        assert_eq!(group.columns[of[0] as usize].name, "arm");
        assert_eq!(group.columns[of[2] as usize].name, "tail");
        // Both measurements read the one `rc(reagent)`.
        let reads: Vec<Vec<usize>> = group
            .nodes
            .iter()
            .filter_map(|n| match &n.op {
                Op::Measure(m) => Some(m.dedup_key.clone()),
                _ => None,
            })
            .collect();
        assert_eq!(reads.len(), 2);
        assert_eq!(reads[0], reads[1]);
        // Among the candidates the part is a named column, built once, as before.
        let candidates = plan
            .nodes
            .iter()
            .filter(|n| matches!(&n.op, Op::Build(b) if plan.columns[b.out].name == "arm"))
            .count();
        assert_eq!(candidates, 1);
        let mut of = Vec::new();
        of_columns(&json["nodes"], &mut of);
        of_columns(&json["emit"], &mut of);
        assert!(of.len() >= 2 && of.iter().all(|c| *c == of[0]), "{of:?}");
    }
}

/// `accept reference_hits` (`upl.md` 21.8) is no part of the plan: the same nodes, the same
/// serialisation with and without the clause.
#[test]
fn accepted_reference_hits_do_not_change_the_plan() {
    let with = SRC
        .replace(
            "oligo bridge per design = repeat(\"ACGT\", 3) + spacer",
            "oligo bridge per design = repeat(\"ACGT\", 3) + spacer accept reference_hits \"a repeat\"",
        )
        .replace(
            "  R3 = [\"ATCCTCCTTCAATACATCCC\", 0.3]\n}",
            "  R3 = [\"ATCCTCCTTCAATACATCCC\", 0.3]\n} accept reference_hits \"published\"",
        );
    assert_ne!(with, SRC);
    assert_eq!(with.matches("accept reference_hits").count(), 2);
    for passes in [None, Some(&[][..])] {
        let (a, b) = (plan(SRC, passes), plan(&with, passes));
        assert_eq!(
            serde_json::to_string(&a).unwrap(),
            serde_json::to_string(&b).unwrap()
        );
        assert_eq!(a.to_text(), b.to_text());
    }
}

/// `per element of TABLE.COLUMN` (`upl.md` 21.9): a group of its own after the rows of its
/// table, one instance per sequence of the column, the element a `seq` parameter.
#[test]
fn an_element_group_has_one_instance_per_sequence_of_the_column() {
    let src = "protocol stems
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\" with stems A
}
table stems(jfs: seq[2], limit: kcal/mol) {
  A = [[\"TTCCCGCTTG\", \"CGCGCGGATC\"], -8]
  B = [[\"CACGTCGATC\", \"AGAGGGATGT\"], -9]
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM)
site = windows(literal(), length: 25 nt)
oligo stem per element of stems.jfs = stems.jfs
oligo row_tag per row of stems = stems.jfs[1]
measure stem_cross = cross_dg(stem, with: rc(stem), at: hyb)
require stem_cross >= stems.limit
oligo probe = rc(site) + cycle(stems.jfs, index)
emit probe
";
    for passes in [None, Some(&[][..])] {
        let p = plan(src, passes);
        let levels: Vec<String> = p.design.iter().map(|g| g.per()).collect();
        assert_eq!(levels, ["per row of stems", "per element of stems.jfs"]);
        let g = &p.design[1];
        assert_eq!(
            (g.level, g.table.as_deref(), g.column.as_deref()),
            ("element", Some("stems"), Some("jfs"))
        );
        let names: Vec<&str> = g.instances.iter().map(|i| i.name.as_str()).collect();
        assert_eq!(names, ["A[1]", "A[2]", "B[1]", "B[2]"]);
        // The targets that bind the row of the element.
        assert_eq!(g.instances[0].targets, ["a"]);
        assert!(g.instances[2].targets.is_empty());
        // The element is a plain sequence; the other columns are those of its row.
        let jfs = g.params.iter().find(|p| p.column == "jfs").unwrap();
        assert_eq!((jfs.ty, jfs.count), (upl_plan::Type::Seq, None));
        assert_eq!(
            g.instances[3].values[jfs.id],
            upl_plan::ParamValue::Seq("AGAGGGATGT".into())
        );
        let limit = g.params.iter().find(|p| p.column == "limit").unwrap();
        assert_eq!(g.instances[1].values[limit.id].number(), Some(-8.0));
        assert_eq!(g.instances[2].values[limit.id].number(), Some(-9.0));
        // The candidates still read the list of the row their target binds.
        let list = p.params.iter().find(|p| p.column == "jfs").unwrap();
        assert_eq!(list.count, Some(2));
        let text = p.to_text();
        assert!(
            text.contains("  per element of stems.jfs (4 instance(s): A[1], A[2], B[1], B[2])"),
            "{text}"
        );
        assert!(
            text.contains("cross_dg(stem, with: rc(stem), at: hyb)  [fold; thermo/nn; every instance against the others]"),
            "{text}"
        );
        let json = serde_json::to_value(&p).unwrap();
        assert_eq!(json["design"][1]["column"], "jfs");
        assert!(json["design"][0].get("column").is_none());
    }
}
