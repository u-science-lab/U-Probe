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
