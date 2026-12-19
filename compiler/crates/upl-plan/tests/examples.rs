//! The ten bundled examples lower, verify and optimise; the optimised text plan of three of
//! them is pinned by snapshots (`UPDATE_SNAPSHOTS=1 cargo test -p upl-plan` rewrites them).

mod common;
use common::*;
use std::path::PathBuf;
use upl_plan::{Op, Stage, PASSES};

#[test]
fn all_examples_lower_verify_and_optimise() {
    for (name, src) in examples() {
        let literal = lowered(&src);
        let optimised = planned(&src, None);
        assert!(literal.passes.is_empty());
        let names: Vec<&str> = PASSES.iter().map(|p| p.name).collect();
        assert_eq!(optimised.passes, names, "{name}");
        // The literal plan: everything measured, one conjunction, then selection.
        let filters = literal
            .nodes
            .iter()
            .filter(|n| matches!(n.op, Op::Filter(_)))
            .count();
        assert!(filters <= 1, "{name}: one conjunction");
        // The optimised plan evaluates nothing twice and still emits every oligo.
        let f = optimised.finalize().unwrap();
        assert!(
            f.builds
                .iter()
                .all(|b| optimised.columns[b.out].index_dependent),
            "{name}"
        );
        assert!(
            f.measures
                .iter()
                .all(|m| optimised.columns[m.out].index_dependent),
            "{name}"
        );
        let oligos = |p: &upl_plan::Plan| -> Vec<String> {
            p.emit()
                .unwrap()
                .oligos
                .iter()
                .map(|o| o.name.clone())
                .collect()
        };
        assert_eq!(oligos(&literal), oligos(&optimised), "{name}");
        // Text and JSON render; the schedule covers every node and ends with the emit.
        assert!(optimised
            .to_text()
            .starts_with(&format!("plan {}", optimised.protocol)));
        let json = optimised.to_json();
        assert_eq!(
            json["nodes"].as_array().unwrap().len(),
            optimised.nodes.len()
        );
        let schedule = optimised.schedule();
        assert_eq!(schedule.last().unwrap().action, "emit");
        assert!(
            schedule.last().unwrap().alive.is_empty(),
            "{name}: nothing outlives the emit"
        );
        assert!(
            schedule.windows(2).all(|w| w[0].stage <= w[1].stage),
            "{name}"
        );
        assert_eq!(
            schedule
                .iter()
                .filter(|s| s.stage == Stage::Finalize)
                .count(),
            1 + f.builds.len() + f.measures.len()
        );
        // No example trips a static-length note.
        assert!(optimised.notes.is_empty(), "{name}: {:?}", optimised.notes);
    }
}

#[test]
fn optimised_text_plans_match_the_snapshots() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/snapshots");
    for (name, src) in examples() {
        if !["smfish_stellaris", "hcr_v3", "extern_demo"].contains(&name.as_str()) {
            continue;
        }
        let text = planned(&src, None).to_text();
        let path = dir.join(format!("{name}.plan.txt"));
        if std::env::var_os("UPDATE_SNAPSHOTS").is_some() {
            std::fs::write(&path, &text).unwrap();
        }
        let expected = std::fs::read_to_string(&path).unwrap_or_else(|_| {
            panic!(
                "no snapshot {}; run with UPDATE_SNAPSHOTS=1",
                path.display()
            )
        });
        assert_eq!(
            text, expected,
            "{name}: the plan changed; review and update the snapshot"
        );
    }
}

#[test]
fn every_code_of_the_passes_is_documented() {
    let doc = std::fs::read_to_string(
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../spec/diagnostics.md"),
    )
    .unwrap();
    for (code, title) in upl_plan::passes::CODES {
        assert!(
            doc.contains(&format!("| `{code}` | {title} |")),
            "{code} is not in diagnostics.md"
        );
    }
    let plan_doc = std::fs::read_to_string(
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../spec/plan.md"),
    )
    .unwrap();
    for pass in PASSES {
        assert!(
            plan_doc.contains(&format!("`{}`", pass.name)),
            "pass {} is not in plan.md",
            pass.name
        );
    }
}

#[test]
fn generated_readouts_lower_like_written_rows() {
    let src = include_str!("../../../examples/encoding/orthogonal.upl");
    let enc = upl_check::analyze(src).encoding.unwrap();
    let rows = enc.generated[0]
        .tsv
        .lines()
        .skip(1)
        .map(|line| {
            let (name, s) = line.split_once('\t').unwrap();
            format!("{name} = [\"{s}\"]")
        })
        .collect::<Vec<_>>()
        .join("\n");
    let written = format!(
        "{}table extra(probe: readout) {{\n{rows}\n}} from \"lab\"\ncodebook code{}",
        src.split_once("table extra").unwrap().0,
        src.split_once("codebook code").unwrap().1
    );
    assert_eq!(
        planned(src, None).to_text(),
        planned(&written, None).to_text()
    );
}
