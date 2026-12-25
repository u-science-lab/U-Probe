//! Derived measurements (`compiler/spec/upl.md` section 22) on literal targets: the values,
//! division by zero, undefined operands, `count`, `lookup`, selection by a computed score,
//! and the same table with and without the optimisation passes.

use std::collections::HashMap;
use upl_exec::{run, Options, Outcome};

const ONE: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCAT";
const TWO: &str = "ACGTTGCAGTCCATGGCATCGATCATATTTAAATTTATATATAAATTAGCGCTTATATAAATTATTTAAACCGTAGGCTTAACGGATCCATGCAAGCTTGG";

fn protocol(body: &str) -> String {
    with_targets("", "", body)
}

/// `bind`: the `with` clause of both targets; `head`: declarations before the site.
fn with_targets(bind: &str, head: &str, body: &str) -> String {
    format!(
        "protocol derived
         targets {{ sequence one = \"{ONE}\" {bind} sequence two = \"{TWO}\" {bind} }}
         {head}
         conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM)
         site = windows(literal(), length: 20 nt)
         part pair = site[10 .. 11]
         oligo probe = rc(site)
         measure g = gc(site)
         measure runs = max_homopolymer(site)
         measure t = tm(site, at: hyb)
         {body}
         emit probe"
    )
}

fn go(src: &str, optimise: bool) -> Outcome {
    let analysis = upl_check::analyze(src);
    let messages: Vec<String> = analysis
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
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

fn num(row: &Row, column: &str) -> f64 {
    row[column]
        .parse()
        .unwrap_or_else(|_| panic!("`{column}` is `{}`", row[column]))
}

/// The table of the optimised plan, after checking that the plan as written gives the
/// same bytes.
fn table(body: &str) -> Vec<Row> {
    let src = protocol(body);
    let optimised = go(&src, true);
    let literal = go(&src, false);
    assert_eq!(
        optimised.tsv, literal.tsv,
        "the table differs between the optimised plan and the plan as written"
    );
    rows(&optimised)
}

#[test]
fn arithmetic_is_evaluated_row_by_row() {
    let all = table(
        "measure sum = g + runs
         measure difference = runs - g
         measure product = g * runs
         measure quotient = runs / 4
         measure mixed = (g + 1) * (runs - 1) / 2 - -g
         measure warmer = t + 2.5 C
         measure half = t / 2
         measure doubled = 2 * runs",
    );
    assert!(all.len() > 100);
    for r in &all {
        let (g, runs, t) = (num(r, "g"), num(r, "runs"), num(r, "t"));
        assert_eq!(num(r, "sum"), g + runs);
        assert_eq!(num(r, "difference"), runs - g);
        assert_eq!(num(r, "product"), g * runs);
        assert_eq!(num(r, "quotient"), runs / 4.0);
        assert_eq!(num(r, "mixed"), (g + 1.0) * (runs - 1.0) / 2.0 - -g);
        assert_eq!(num(r, "warmer"), t + 2.5);
        assert_eq!(num(r, "half"), t / 2.0);
        // Two ints stay an int: no decimal point in the table.
        assert_eq!(r["doubled"], (2 * runs as i64).to_string());
        // Two ints divide to a float.
        assert!(r["quotient"].contains('.'), "{}", r["quotient"]);
    }
}

#[test]
fn a_zero_divisor_and_an_undefined_operand_give_an_undefined_value() {
    // `runs - 2` is zero for the windows whose longest run is 2. `far` is the distance to
    // a junction, which a literal target does not have: undefined for every candidate.
    let all = table(
        "measure ratio = g / (runs - 2)
         measure chained = ratio + 1
         measure flag = count(ratio > 0, chained > 0, not ratio > 0)
         measure zero = (runs - runs) * g",
    );
    let (mut defined, mut undefined) = (0, 0);
    for r in &all {
        let (g, runs) = (num(r, "g"), num(r, "runs"));
        assert_eq!(r["zero"], "0.0", "no negative zero");
        if runs == 2.0 {
            // Empty cells: the quotient, and everything computed from it.
            assert_eq!(r["ratio"], "");
            assert_eq!(r["chained"], "");
            // A comparison on an undefined value is false, also under `not` (`not x > 0`
            // holds): one of the three conditions.
            assert_eq!(r["flag"], "1");
            undefined += 1;
        } else {
            assert_eq!(num(r, "ratio"), g / (runs - 2.0));
            assert_eq!(num(r, "chained"), g / (runs - 2.0) + 1.0);
            let ratio = g / (runs - 2.0);
            let expected =
                u8::from(ratio > 0.0) + u8::from(ratio + 1.0 > 0.0) + u8::from(ratio <= 0.0);
            assert_eq!(r["flag"], expected.to_string());
            defined += 1;
        }
    }
    assert!(defined > 20 && undefined > 20, "{defined} / {undefined}");
}

#[test]
fn an_undefined_value_fails_a_requirement_and_ranks_last() {
    let src = "measure ratio = g / (runs - 2)";
    let kept = table(&format!("{src}\nrequire ratio > -1000"));
    assert!(!kept.is_empty());
    assert!(kept.iter().all(|r| num(r, "runs") != 2.0));
    // Without the requirement the undefined ones are candidates, and `take_best` takes
    // them only after every defined one.
    let all = table(src);
    let defined = |target: &str| {
        all.iter()
            .filter(|r| r["target"] == target && !r["ratio"].is_empty())
            .count()
    };
    let n = defined("two");
    let total = all.iter().filter(|r| r["target"] == "two").count();
    assert!(n > 3 && n < total, "{n} of {total}");
    let best = table(&format!(
        "{src}\nselect {{ take_best(per_target: {{two: {n}}}, by: ratio descending) }}"
    ));
    let two: Vec<&Row> = best.iter().filter(|r| r["target"] == "two").collect();
    assert_eq!(two.len(), n);
    assert!(two.iter().all(|r| !r["ratio"].is_empty()));
}

#[test]
fn count_is_the_number_of_conditions_that_hold() {
    let all = table(
        "measure at_start = matches(site, \"^AT\")
         measure flags = count(g > 50 %, runs >= 3, t < 50 C or t > 60 C, at_start, not at_start, g in 0.4 .. 0.6)",
    );
    let mut seen = std::collections::BTreeSet::new();
    for r in &all {
        let (g, runs, t) = (num(r, "g"), num(r, "runs"), num(r, "t"));
        let at_start = r["site"].starts_with("AT");
        let expected = [
            g > 0.5,
            runs >= 3.0,
            !(50.0..=60.0).contains(&t),
            at_start,
            !at_start,
            (0.4..=0.6).contains(&g),
        ]
        .iter()
        .filter(|b| **b)
        .count();
        assert_eq!(r["flags"], expected.to_string(), "{r:?}");
        seen.insert(expected);
    }
    assert!(seen.len() >= 3, "{seen:?}");
}

#[test]
fn lookup_is_the_value_of_the_equal_key() {
    let all = table(
        "measure weight = lookup(pair, {\"AT\": 1.0, \"TA\": 0.75, \"GC\": 0.25, \"CG\": -2}, otherwise: 0.5)",
    );
    let mut seen = std::collections::BTreeSet::new();
    for r in &all {
        let expected = match r["pair"].as_str() {
            "AT" => 1.0,
            "TA" => 0.75,
            "GC" => 0.25,
            "CG" => -2.0,
            _ => 0.5,
        };
        assert_eq!(num(r, "weight"), expected, "{}", r["pair"]);
        assert_eq!(r["pair"], r["site"][9..11]);
        seen.insert(r["pair"].clone());
    }
    assert!(seen.len() > 8, "{seen:?}");
}

/// The gap of the study: a score from a table lookup and soft flags, and the best
/// candidates by it.
#[test]
fn candidates_are_chosen_by_a_score_with_soft_flags() {
    let measures = "measure weight = lookup(pair, {\"AT\": 1.0, \"TA\": 1.0, \"GC\": 0.1, \"CG\": 0.1}, otherwise: 0.5)
         measure flags = count(g < 40 % or g > 60 %, runs >= 3, t < 52 C)
         measure score = weight / (1 + flags)";
    let all = table(measures);
    for r in &all {
        assert_eq!(
            num(r, "score"),
            num(r, "weight") / (1.0 + num(r, "flags")),
            "{r:?}"
        );
    }
    // Flags are soft: candidates with flags are still in the table.
    assert!(all.iter().any(|r| r["flags"] != "0"));
    let best = table(&format!(
        "{measures}\nselect {{ take_best(6, by: score descending) order(score descending) }}"
    ));
    for target in ["one", "two"] {
        let mut scores: Vec<f64> = all
            .iter()
            .filter(|r| r["target"] == target)
            .map(|r| num(r, "score"))
            .collect();
        scores.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let kept: Vec<f64> = best
            .iter()
            .filter(|r| r["target"] == target)
            .map(|r| num(r, "score"))
            .collect();
        assert_eq!(kept.len(), 6);
        let mut sorted = kept.clone();
        sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
        assert_eq!(sorted, scores[..6], "the six highest scores of `{target}`");
    }
    // `order` sorted the whole table by the score, highest first.
    let column: Vec<f64> = best.iter().map(|r| num(r, "score")).collect();
    assert!(column.windows(2).all(|w| w[0] >= w[1]), "{column:?}");
    // Lowest first, as a preference of `spacing`, and as a weight of `take_uniform`.
    let spaced = table(&format!(
        "{measures}\nmeasure cost = 1 - score\nselect {{ spacing(0 nt, prefer: cost) take_uniform(4, by: {{score: 1}}, normalize: none, iterations: 10, seed: 1) }}"
    ));
    assert_eq!(spaced.len(), 8);
}

#[test]
fn a_derived_measurement_of_an_index_dependent_one_is_computed_after_selection() {
    let src = with_targets(
        "with tags x",
        "table tags(list: seq[3]) { x = [[\"A\", \"GGC\", \"GCGCG\"]] }",
        "oligo tagged = rc(site) + cycle(tags.list, index)
         measure tagged_gc = gc(tagged)
         measure shift = tagged_gc - g
         measure over = count(tagged_gc > g)
         select { spacing(5 nt) }",
    )
    .replace("emit probe", "emit probe, tagged");
    let optimised = go(&src, true);
    assert_eq!(optimised.tsv, go(&src, false).tsv);
    let all = rows(&optimised);
    assert!(all.len() > 4);
    for r in &all {
        assert_eq!(num(r, "shift"), num(r, "tagged_gc") - num(r, "g"));
        assert_eq!(
            r["over"],
            u8::from(num(r, "tagged_gc") > num(r, "g")).to_string()
        );
    }
}

#[test]
fn every_subset_of_the_passes_gives_the_same_table() {
    let src = protocol(
        "measure weight = lookup(pair, {\"AT\": 1.0, \"TA\": 0.9}, otherwise: 0.5)
         measure flags = count(g > 55 %, runs >= 3)
         measure again = count(g > 55 %, runs >= 3)
         measure score = weight / (1 + flags)
         measure ratio = g / (runs - 2)
         measure unread = again * 2
         require score >= 0.2
         require ratio < 1 or again == 0
         select { spacing(3 nt, prefer: flags) take_best(5, by: [score descending, ratio ascending]) }
         summary(columns: [score, ratio, again])",
    );
    let analysis = upl_check::analyze(&src);
    let protocol = analysis.protocol.expect("checks");
    let names = ["fold", "dead", "cse", "finalize", "filters", "batch"];
    let table_of = |passes: &[&str]| {
        let plan = upl_plan::compile(&protocol, Some(passes)).unwrap();
        run(&plan, &Options::default())
            .unwrap_or_else(|d| panic!("{passes:?}: {:?}", d[0].message))
            .tsv
            .unwrap()
    };
    // `dead` leaves out the columns nothing reads (`plan.md` 8.1): compare the columns of
    // the optimised table, which every plan has.
    let full = table_of(&names);
    let wanted: Vec<String> = full
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_string)
        .collect();
    assert!(wanted.iter().any(|h| h == "score") && !wanted.iter().any(|h| h == "unread"));
    let common = |tsv: &str| -> Vec<Vec<String>> {
        let mut lines = tsv.lines();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let keep: Vec<usize> = wanted
            .iter()
            .map(|w| header.iter().position(|h| h == w).expect("column"))
            .collect();
        lines
            .map(|l| {
                let cells: Vec<&str> = l.split('\t').collect();
                keep.iter().map(|i| cells[*i].to_string()).collect()
            })
            .collect()
    };
    let literal = table_of(&[]);
    assert!(literal.lines().count() > 5);
    for mask in 0u32..64 {
        let passes: Vec<&str> = names
            .iter()
            .enumerate()
            .filter(|(i, _)| mask >> i & 1 == 1)
            .map(|(_, n)| *n)
            .collect();
        assert_eq!(common(&table_of(&passes)), common(&literal), "{passes:?}");
    }
}
