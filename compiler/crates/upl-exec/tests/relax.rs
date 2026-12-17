//! `relax` (`compiler/spec/upl.md` 16): staged re-evaluation on literal targets.

use upl_exec::{run, Options, Outcome, Status};

const EASY: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCAT";
const HARD: &str = "ATATATTTAAATATTTATAAGCGCATTATATAAATTTATATATAAATTAGCGCTTATATAAATTATTTAAATATATTTAAAGGCCTTTAAATATATATAT";
const MIXED: &str = "ACGTTGCAGTCCATGGCATCGATCATATTTAAATTTATATATAAATTAGCGCTTATATAAATTATTTAAACCGTAGGCTTAACGGATCCATGCAAGCTTGG";

fn protocol(relax: &str) -> String {
    format!(
        "protocol relax_lit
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
    )
}

const RELAX: &str = "relax when count < 4 {
    level { require gc in 0.3 .. 0.7 }
    level {
        require gc in 0.15 .. 0.8
        require runs <= 4
        spacing(0 nt)
    }
}";

fn go(src: &str, optimise: bool) -> Outcome {
    let analysis = upl_check::analyze(src);
    let protocol = analysis.protocol.unwrap_or_else(|| {
        panic!(
            "{:?}",
            analysis
                .diagnostics
                .iter()
                .map(|d| d.message.clone())
                .collect::<Vec<_>>()
        )
    });
    let passes: Option<&[&str]> = if optimise { None } else { Some(&[]) };
    let plan = upl_plan::compile(&protocol, passes).unwrap();
    run(&plan, &Options::default()).unwrap_or_else(|d| {
        panic!(
            "{:?}",
            d.iter().map(|d| d.message.clone()).collect::<Vec<_>>()
        )
    })
}

/// The rows of a table as maps from header to cell.
fn rows(tsv: &str) -> Vec<std::collections::HashMap<String, String>> {
    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            header
                .iter()
                .zip(l.split('\t'))
                .map(|(h, c)| (h.to_string(), c.to_string()))
                .collect()
        })
        .collect()
}

#[test]
fn a_protocol_without_relax_has_no_relaxed_column() {
    let outcome = go(&protocol(""), true);
    let tsv = outcome.tsv.unwrap();
    assert!(!tsv.lines().next().unwrap().contains("relaxed"));
    assert!(outcome.summary.get("relax").is_none());
}

#[test]
fn levels_fill_short_targets_and_keep_earlier_units() {
    let strict = go(&protocol(""), true);
    let relaxed = go(&protocol(RELAX), true);
    let (strict_rows, relaxed_rows) = (
        rows(&strict.tsv.unwrap()),
        rows(relaxed.tsv.as_ref().unwrap()),
    );
    // Every unit of the strict design is in the relaxed one, at level 0.
    for row in &strict_rows {
        let same = relaxed_rows
            .iter()
            .find(|r| r["target"] == row["target"] && r["start"] == row["start"])
            .unwrap_or_else(|| panic!("{} {} was not kept", row["target"], row["start"]));
        assert_eq!(same["relaxed"], "0");
        assert_eq!(same["probe"], row["probe"]);
    }
    // A target that reached its count is untouched.
    let easy = |rows: &[std::collections::HashMap<String, String>]| {
        rows.iter()
            .filter(|r| r["target"] == "easy")
            .map(|r| r["start"].clone())
            .collect::<Vec<_>>()
    };
    assert_eq!(easy(&strict_rows), easy(&relaxed_rows));
    assert_eq!(easy(&relaxed_rows).len(), 4);
    // Units admitted by a level satisfy that level and not the one before.
    let mut levels = std::collections::BTreeSet::new();
    for row in &relaxed_rows {
        let (gc, runs): (f64, i64) = (row["gc"].parse().unwrap(), row["runs"].parse().unwrap());
        let level: usize = row["relaxed"].parse().unwrap();
        levels.insert(level);
        let passes = [
            (0.4..=0.6).contains(&gc) && runs <= 3,
            (0.3..=0.7).contains(&gc) && runs <= 3,
            (0.15..=0.8).contains(&gc) && runs <= 4,
        ];
        assert!(passes[level], "{row:?}");
    }
    assert!(levels.contains(&0) && levels.len() > 1, "{levels:?}");
    // `index` counts along each target over all levels; no two units of a target overlap.
    for target in ["easy", "hard", "mixed"] {
        let of: Vec<_> = relaxed_rows
            .iter()
            .filter(|r| r["target"] == target)
            .collect();
        let mut last_end = 0;
        for (i, row) in of.iter().enumerate() {
            assert_eq!(row["index"], (i + 1).to_string());
            let (start, end): (i64, i64) =
                (row["start"].parse().unwrap(), row["end"].parse().unwrap());
            assert!(start > last_end, "{target}: units overlap");
            last_end = end;
        }
        assert!(of.len() <= 4);
    }
    // The summary names the level each target reached.
    let report = &relaxed.summary["relax"];
    assert_eq!(report["targets"]["easy"]["level_reached"], 0);
    assert!(report["targets"]["hard"]["level_reached"].as_u64().unwrap() >= 1);
    assert_eq!(relaxed.summary["targets"]["easy"]["relax_level_used"], 0);
    let by_level: u64 = report["targets"]["mixed"]["by_level"]
        .as_array()
        .unwrap()
        .iter()
        .map(|n| n.as_u64().unwrap())
        .sum();
    assert_eq!(
        by_level,
        report["targets"]["mixed"]["final"].as_u64().unwrap()
    );
    // Measurements of candidates already measured are not computed again.
    assert!(report["measurements"]["reused"].as_u64().unwrap() > 0);
    // Two measurements, three targets of 81 windows: each value at most once.
    assert!(report["measurements"]["computed"].as_u64().unwrap() <= 2 * 3 * 81);
}

#[test]
fn the_result_is_the_same_with_and_without_passes_and_on_every_run() {
    let a = go(&protocol(RELAX), true);
    let b = go(&protocol(RELAX), false);
    let c = go(&protocol(RELAX), true);
    assert_eq!(a.tsv, b.tsv);
    assert_eq!(a.tsv, c.tsv);
    assert_eq!(a.summary["relax"]["targets"], b.summary["relax"]["targets"]);
    assert_eq!(a.summary_text(), c.summary_text());
}

#[test]
fn only_targets_below_the_count_are_relaxed() {
    let src = protocol("relax when count < 1 { level { require gc in 0.3 .. 0.7 } }");
    let outcome = go(&src, true);
    assert_ne!(outcome.status, Status::Error);
    let report = &outcome.summary["relax"]["targets"];
    for target in ["easy", "hard", "mixed"] {
        let strict = report[target]["by_level"][0].as_u64().unwrap();
        assert_eq!(
            report[target]["level_reached"].as_u64().unwrap(),
            u64::from(strict == 0)
        );
    }
    assert_eq!(report["easy"]["level_reached"], 0);
}

#[test]
fn the_plan_shows_the_levels() {
    let protocol = upl_check::analyze(&protocol(RELAX)).protocol.unwrap();
    let plan = upl_plan::compile(&protocol, None).unwrap();
    let text = plan.to_text();
    assert!(text.contains("relax when count < 4"), "{text}");
    assert!(text.contains("level 2: targets still below the count"));
    assert!(text.contains("spacing(0 nt)  (was: spacing(2 nt))"));
    assert_eq!(
        plan.to_json()["relax"]["levels"].as_array().unwrap().len(),
        2
    );
    // A level that makes a requirement always true changes the plan's shape: no passes.
    let folded = upl_check::analyze(&self::protocol(
        "relax when count < 4 { level { require gc in 0.0 .. 1.0 } }",
    ))
    .protocol
    .unwrap();
    let plan = upl_plan::compile(&folded, None).unwrap();
    if plan.passes.is_empty() {
        assert!(plan.notes.iter().any(|d| d.code == "W0104"));
    }
    let outcome = run(&plan, &Options::default()).unwrap();
    assert_ne!(outcome.status, Status::Error);
}
