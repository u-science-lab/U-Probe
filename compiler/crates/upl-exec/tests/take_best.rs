//! `take_best(count, per_target:, by:)` (`compiler/spec/upl.md` 10) on literal targets.

use std::collections::HashMap;
use upl_exec::{run, Options, Outcome, Status};

const ONE: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCAT";
const TWO: &str = "ACGTTGCAGTCCATGGCATCGATCATATTTAAATTTATATATAAATTAGCGCTTATATAAATTATTTAAACCGTAGGCTTAACGGATCCATGCAAGCTTGG";
const SHORT: &str = "ACGTTGCAGTCCATGGCATCGATC";

fn protocol(targets: &str, select: &str, tail: &str) -> String {
    format!(
        "protocol best
         targets {{ {targets} }}
         site = windows(literal(), length: 20 nt)
         oligo probe = rc(site)
         measure gc = gc(site)
         measure runs = max_homopolymer(site)
         select {{ {select} }}
         {tail}
         emit probe"
    )
}

fn targets() -> String {
    format!("sequence one = \"{ONE}\" sequence two = \"{TWO}\" sequence short = \"{SHORT}\"")
}

fn go(src: &str, optimise: bool) -> Outcome {
    let analysis = upl_check::analyze(src);
    let messages: Vec<String> = analysis
        .diagnostics
        .iter()
        .map(|d| d.message.clone())
        .collect();
    let protocol = analysis.protocol.unwrap_or_else(|| panic!("{messages:?}"));
    let passes: Option<&[&str]> = if optimise { None } else { Some(&[]) };
    let plan = upl_plan::compile(&protocol, passes).unwrap();
    run(&plan, &Options::default()).unwrap_or_else(|d| {
        panic!(
            "{:?}",
            d.iter().map(|d| d.message.clone()).collect::<Vec<_>>()
        )
    })
}

type Row = HashMap<String, String>;

fn rows(outcome: &Outcome) -> Vec<Row> {
    let tsv = outcome.tsv.as_ref().unwrap();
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

fn of<'a>(rows: &'a [Row], target: &str) -> Vec<&'a Row> {
    rows.iter().filter(|r| r["target"] == target).collect()
}

fn num(row: &Row, column: &str) -> f64 {
    row[column].parse().unwrap()
}

fn start(row: &Row) -> i64 {
    row["start"].parse().unwrap()
}

/// The expected choice: the `n` first of the rows sorted by `key` (lower first), then start.
fn expect(all: &[&Row], n: usize, key: impl Fn(&Row) -> f64) -> Vec<i64> {
    let mut sorted: Vec<&Row> = all.to_vec();
    sorted.sort_by(|a, b| {
        key(a)
            .partial_cmp(&key(b))
            .unwrap()
            .then(start(a).cmp(&start(b)))
    });
    let mut starts: Vec<i64> = sorted.iter().take(n).map(|r| start(r)).collect();
    starts.sort_unstable();
    starts
}

fn starts(rows: &[&Row]) -> Vec<i64> {
    rows.iter().map(|r| start(r)).collect()
}

#[test]
fn keeps_the_best_per_target_with_ties_decided_along_the_target() {
    let all = go(&protocol(&targets(), "spacing(0 nt)", ""), true);
    let best = go(
        &protocol(
            &targets(),
            "spacing(0 nt) take_best(3, by: runs ascending)",
            "",
        ),
        true,
    );
    let (all, best) = (rows(&all), rows(&best));
    for target in ["one", "two"] {
        let pool = of(&all, target);
        assert!(pool.len() > 3);
        // `runs` is a small integer: several windows tie, the 5'-most of them win.
        let distinct: std::collections::BTreeSet<i64> =
            pool.iter().map(|r| num(r, "runs") as i64).collect();
        assert!(distinct.len() < pool.len());
        let kept = of(&best, target);
        // The step filters and does not sort: the kept units are still along the target.
        assert_eq!(starts(&kept), expect(&pool, 3, |r| num(r, "runs")));
    }
}

#[test]
fn descending_and_a_list_of_keys() {
    let all = rows(&go(&protocol(&targets(), "spacing(0 nt)", ""), true));
    let best = rows(&go(
        &protocol(
            &targets(),
            "spacing(0 nt) take_best(2, by: gc descending)",
            "",
        ),
        true,
    ));
    let two = rows(&go(
        &protocol(
            &targets(),
            "spacing(0 nt) take_best(2, by: [runs ascending, gc descending])",
            "",
        ),
        true,
    ));
    for target in ["one", "two"] {
        let pool = of(&all, target);
        assert_eq!(
            starts(&of(&best, target)),
            expect(&pool, 2, |r| -num(r, "gc"))
        );
        assert_eq!(
            starts(&of(&two, target)),
            expect(&pool, 2, |r| num(r, "runs") * 10.0 - num(r, "gc"))
        );
    }
}

#[test]
fn per_target_counts_and_fewer_than_asked_is_partial() {
    let src = protocol(
        &targets(),
        "spacing(0 nt) take_best(2, per_target: {two: 3}, by: gc ascending)",
        "",
    );
    let outcome = go(&src, true);
    let table = rows(&outcome);
    assert_eq!(of(&table, "one").len(), 2);
    assert_eq!(of(&table, "two").len(), 3);
    // `short` has one window of 20 nt after spacing: all of it is kept, the run is partial.
    assert_eq!(of(&table, "short").len(), 1);
    assert_eq!(outcome.status, Status::Partial);
    let enough = go(
        &protocol(
            &format!("sequence one = \"{ONE}\" sequence two = \"{TWO}\""),
            "spacing(0 nt) take_best(2, by: gc ascending)",
            "",
        ),
        true,
    );
    assert_eq!(enough.status, Status::Ok);
}

#[test]
fn the_choice_does_not_depend_on_the_incoming_order_or_on_the_passes() {
    let plain = "spacing(0 nt) take_best(3, by: runs ascending)";
    let shuffled = "spacing(0 nt) order(gc descending) take_best(3, by: runs ascending)";
    let a = go(&protocol(&targets(), plain, ""), true);
    let b = go(&protocol(&targets(), plain, ""), false);
    assert_eq!(a.tsv, b.tsv);
    assert_eq!(a.tsv, go(&protocol(&targets(), plain, ""), true).tsv);
    let (a, c) = (
        rows(&a),
        rows(&go(&protocol(&targets(), shuffled, ""), true)),
    );
    for target in ["one", "two", "short"] {
        let mut after_order = starts(&of(&c, target));
        // After `order` the kept units stay in the order `order` gave them.
        let gcs: Vec<f64> = of(&c, target).iter().map(|r| num(r, "gc")).collect();
        assert!(gcs.windows(2).all(|w| w[0] >= w[1]));
        after_order.sort_unstable();
        assert_eq!(starts(&of(&a, target)), after_order);
    }
}

#[test]
fn relax_keeps_earlier_units_and_fills_with_the_best() {
    let select = "spacing(2 nt) take_best(4, by: runs ascending)";
    let strict = protocol(&targets(), select, "require gc in 0.45 .. 0.55");
    let relaxed = protocol(
        &targets(),
        select,
        "require gc in 0.45 .. 0.55
         relax when count < 4 { level { require gc in 0.2 .. 0.8 } }",
    );
    let (strict, relaxed) = (rows(&go(&strict, true)), rows(&go(&relaxed, true)));
    let mut filled = false;
    for target in ["one", "two"] {
        let (before, after) = (of(&strict, target), of(&relaxed, target));
        for row in &before {
            let same = after
                .iter()
                .find(|r| r["start"] == row["start"])
                .unwrap_or_else(|| panic!("{target} {} was not kept", row["start"]));
            assert_eq!(same["relaxed"], "0");
        }
        assert!(after.len() <= 4);
        filled |= after.len() > before.len();
    }
    assert!(filled, "no target was filled by the level");
}
