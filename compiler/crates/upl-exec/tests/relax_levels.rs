//! `relax` in `summary.json` (`compiler/spec/summary.md`): the level a target was evaluated
//! up to (`level_reached`) and the highest level a unit of its final table comes from
//! (`level_used`) are two numbers; the column `relaxed` agrees with the second.

use upl_exec::{run, Options, Outcome};

const EASY: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCAT";
const HARD: &str = "ATATATTTAAATATTTATAAGCGCATTATATAAATTTATATATAAATTAGCGCTTATATAAATTATTTAAATATATTTAAAGGCCTTTAAATATATATAT";
const MIXED: &str = "ACGTTGCAGTCCATGGCATCGATCATATTTAAATTTATATATAAATTAGCGCTTATATAAATTATTTAAACCGTAGGCTTAACGGATCCATGCAAGCTTGG";

fn go(relax: &str) -> Outcome {
    let src = format!(
        "protocol relax_levels
         targets {{ sequence easy = \"{EASY}\" sequence hard = \"{HARD}\" sequence mixed = \"{MIXED}\" }}
         site = windows(literal(), length: 20 nt)
         oligo probe = rc(site)
         measure gc = gc(site)
         measure runs = max_homopolymer(site)
         require gc in 0.4 .. 0.6
         require runs <= 3
         select {{ spacing(2 nt) take_evenly(4) }}
         {relax}
         emit probe"
    );
    let analysis = upl_check::analyze(&src);
    let protocol = analysis.protocol.expect("the protocol checks");
    let plan = upl_plan::compile(&protocol, None).unwrap();
    run(&plan, &Options::default()).unwrap_or_else(|d| panic!("{d:?}"))
}

/// The highest value of the column `relaxed` per target.
fn column_levels(tsv: &str) -> std::collections::HashMap<String, u64> {
    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let (target, relaxed) = (
        header.iter().position(|h| *h == "target").unwrap(),
        header.iter().position(|h| *h == "relaxed").unwrap(),
    );
    let mut out = std::collections::HashMap::new();
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let level: u64 = cells[relaxed].parse().unwrap();
        let entry = out.entry(cells[target].to_string()).or_insert(0);
        *entry = level.max(*entry);
    }
    out
}

fn check(outcome: &Outcome, levels: u64) {
    let column = column_levels(outcome.tsv.as_ref().unwrap());
    for target in ["easy", "hard", "mixed"] {
        let entry = &outcome.summary["relax"]["targets"][target];
        let (reached, used) = (
            entry["level_reached"].as_u64().unwrap(),
            entry["level_used"].as_u64().unwrap(),
        );
        assert!(used <= reached && reached <= levels, "{target}: {entry}");
        // The rows of the table say the same as `level_used`.
        assert_eq!(used, column.get(target).copied().unwrap_or(0), "{target}");
        let by_level = entry["by_level"].as_array().unwrap();
        assert_eq!(
            used as usize,
            by_level.iter().rposition(|n| n != 0).unwrap_or(0),
            "{target}: {entry}"
        );
        // The per-target block of the summary carries both numbers under longer names.
        let short = &outcome.summary["targets"][target];
        assert_eq!(short["relax_level_reached"], reached, "{target}");
        assert_eq!(short["relax_level_used"], used, "{target}");
        // The names that stood for "reached" and read like "used" are gone.
        assert!(short.get("relaxed").is_none(), "{short}");
        assert!(entry.get("level").is_none(), "{entry}");
    }
}

/// Levels that are evaluated and admit nothing: every row is level 0, and the summary must
/// not say the target was relaxed to level 2.
#[test]
fn a_level_that_admits_nothing_is_reached_but_not_used() {
    let outcome = go("relax when count < 4 {
        level { require gc in 0.39 .. 0.6 }
        level { require gc in 0.39 .. 0.61 }
    }");
    check(&outcome, 2);
    let hard = &outcome.summary["relax"]["targets"]["hard"];
    assert_eq!(hard["level_reached"], 2, "{hard}");
    assert_eq!(hard["level_used"], 0, "{hard}");
    assert_eq!(hard["reached_threshold"], false);
    let easy = &outcome.summary["relax"]["targets"]["easy"];
    assert_eq!(
        (&easy["level_reached"], &easy["level_used"]),
        (&0.into(), &0.into())
    );
    assert_eq!(outcome.summary["upl_summary_version"], 3);
}

/// Levels that admit units: used is the level of the loosest unit kept.
#[test]
fn a_level_that_admits_units_is_used() {
    let outcome = go("relax when count < 4 {
        level { require gc in 0.3 .. 0.7 }
        level {
            require gc in 0.15 .. 0.8
            require runs <= 4
            spacing(0 nt)
        }
    }");
    check(&outcome, 2);
    let hard = &outcome.summary["relax"]["targets"]["hard"];
    assert!(hard["level_used"].as_u64().unwrap() >= 1, "{hard}");
}
