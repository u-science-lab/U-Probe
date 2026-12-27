//! Table columns, `abs`, `min`, `max` and reductions in measure expressions (`upl.md` 22.6),
//! `max_tandem_repeat` (section 9) and `per:` of `take_best` / `take_evenly` (section 10),
//! run on literal targets and held against what the definitions give when computed here.

use std::collections::{BTreeMap, HashMap};
use upl_exec::{run, Options, Outcome, Status};

/// A deterministic sequence of `n` bases with a few tandem repeats written into it.
fn sequence(seed: u64, n: usize) -> String {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    let mut out = String::new();
    while out.len() < n {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        match state % 23 {
            0 => out.push_str(&"CAG".repeat(2 + (state >> 8) as usize % 4)),
            1 => out.push_str(&"GATA".repeat(2 + (state >> 8) as usize % 3)),
            2 => out.push_str(&"AC".repeat(2 + (state >> 8) as usize % 5)),
            3 => out.push_str(&"T".repeat(3 + (state >> 8) as usize % 6)),
            4 => out.push_str(&"GGGCC".repeat(2)),
            _ => out.push(b"ACGT"[(state >> 16) as usize % 4] as char),
        }
    }
    out.truncate(n);
    out
}

const AT_ONE: [f64; 3] = [40.0, 121.0, 200.0];
const STARTS_ONE: [f64; 2] = [30.0, 150.0];
const ENDS_ONE: [f64; 2] = [61.0, 170.0];
const THREE: [[f64; 3]; 2] = [[1.0, -2.0, 3.0], [4.0, 5.0, -6.0]];
const MARGIN: [f64; 2] = [25.0, 12.5];
const N: [f64; 2] = [2.0, 3.0];

fn head() -> String {
    format!(
        "protocol lists
         targets {{
           sequence one = \"{}\" with panel a
           sequence two = \"{}\" with panel b
         }}
         table panel(at: nt[], starts: nt[], ends: nt[], three: int[3], margin: nt, n: int) {{
           a = [[40, 121, 200], [30, 150], [61, 170], [1, -2, 3], 25, 2]
           b = [[], [], [], [4, 5, -6], 12.5, 3]
         }}
         site = windows(literal(), length: 24 nt, parts: [up 12 nt, down 12 nt])
         oligo probe = rc(site)
         measure g = gc(site)
         measure runs = max_homopolymer(site)
         measure pos = end(site.up)
         measure first = start(site)
         measure last = end(site)
         ",
        sequence(7, 260),
        sequence(11, 230)
    )
}

fn go(body: &str, optimise: bool) -> Outcome {
    let src = format!("{}{body}\nemit probe\n", head());
    let analysis = upl_check::analyze(&src);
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

/// A numeric cell; `None` for an undefined value (an empty cell).
fn num(row: &Row, column: &str) -> Option<f64> {
    let cell = &row[column];
    (!cell.is_empty()).then(|| {
        cell.parse()
            .unwrap_or_else(|_| panic!("{column} = `{cell}`"))
    })
}

fn same(found: Option<f64>, expected: Option<f64>, what: &str, row: &Row) {
    let ok = match (found, expected) {
        (Some(a), Some(b)) => (a - b).abs() <= 1e-9 * b.abs().max(1.0),
        (None, None) => true,
        _ => false,
    };
    assert!(
        ok,
        "{what} of {} at {}: {found:?}, expected {expected:?}",
        row["target"], row["start"]
    );
}

fn fold(values: impl Iterator<Item = f64>, max: bool) -> Option<f64> {
    values.fold(None, |best, v| match best {
        None => Some(v),
        Some(b) => Some(if max { b.max(v) } else { b.min(v) }),
    })
}

#[test]
fn expressions_over_columns_give_what_the_definition_gives() {
    let body = "measure near = min(abs(pos - panel.at), otherwise: 100000 nt)
         measure near_or_nothing = min(abs(pos - panel.at))
         measure far = max(abs(pos - panel.at), otherwise: -1 nt)
         measure gap = min(max(panel.starts - last, first - panel.ends), otherwise: 1000 nt)
         measure clearance = near - panel.margin
         measure most = max(runs * panel.three) + panel.n
         measure least = min(runs * panel.three - 1)
         measure capped = min(runs, 4, panel.n)
         measure widest = max(pos - first, last - pos, panel.margin)
         measure off = abs(g - 0.5) * panel.n
         measure signed = pos - panel.margin - 100 nt
         measure size = abs(signed)
         summary(columns: [near, near_or_nothing, far, gap, clearance, most, least, capped, widest, off, signed, size])";
    let outcome = go(body, true);
    assert_eq!(outcome.status, Status::Ok);
    let table = rows(&outcome);
    assert!(table.len() > 400, "{}", table.len());
    let mut undefined = 0;
    for row in &table {
        let t = usize::from(row["target"] == "two");
        let at: &[f64] = if t == 0 { &AT_ONE } else { &[] };
        let (starts, ends): (&[f64], &[f64]) = if t == 0 {
            (&STARTS_ONE, &ENDS_ONE)
        } else {
            (&[], &[])
        };
        let (pos, first, last) = (
            num(row, "pos").unwrap(),
            num(row, "first").unwrap(),
            num(row, "last").unwrap(),
        );
        let (runs, g) = (num(row, "runs").unwrap(), num(row, "g").unwrap());
        assert_eq!((pos, last), (first + 11.0, first + 23.0));
        let near = fold(at.iter().map(|a| (pos - a).abs()), false);
        same(num(row, "near"), near.or(Some(100_000.0)), "near", row);
        same(num(row, "near_or_nothing"), near, "near_or_nothing", row);
        undefined += usize::from(near.is_none());
        let far = fold(at.iter().map(|a| (pos - a).abs()), true);
        same(num(row, "far"), far.or(Some(-1.0)), "far", row);
        let gap = fold(
            starts
                .iter()
                .zip(ends)
                .map(|(s, e)| (s - last).max(first - e)),
            false,
        );
        same(num(row, "gap"), gap.or(Some(1000.0)), "gap", row);
        same(
            num(row, "clearance"),
            Some(near.unwrap_or(100_000.0) - MARGIN[t]),
            "clearance",
            row,
        );
        same(
            num(row, "most"),
            Some(fold(THREE[t].iter().map(|x| runs * x), true).unwrap() + N[t]),
            "most",
            row,
        );
        same(
            num(row, "least"),
            fold(THREE[t].iter().map(|x| runs * x - 1.0), false),
            "least",
            row,
        );
        same(
            num(row, "capped"),
            Some(runs.min(4.0).min(N[t])),
            "capped",
            row,
        );
        same(
            num(row, "widest"),
            Some((pos - first).max(last - pos).max(MARGIN[t])),
            "widest",
            row,
        );
        same(num(row, "off"), Some((g - 0.5).abs() * N[t]), "off", row);
        let signed = pos - MARGIN[t] - 100.0;
        same(num(row, "signed"), Some(signed), "signed", row);
        same(num(row, "size"), Some(signed.abs()), "size", row);
    }
    // Target `two` lists nothing: every one of its rows is undefined without `otherwise:`.
    assert_eq!(
        undefined,
        table.iter().filter(|r| r["target"] == "two").count()
    );
    assert!(undefined > 100);
    // The literal plan gives the same table, byte for byte.
    assert_eq!(outcome.tsv, go(body, false).tsv);
}

#[test]
fn a_requirement_on_a_reduction_holds_for_any_number_of_elements() {
    let body = "measure near = min(abs(pos - panel.at), otherwise: 100000 nt)
         measure near_or_nothing = min(abs(pos - panel.at))
         require near >= 30 nt";
    let all = rows(&go(
        "measure near = min(abs(pos - panel.at), otherwise: 100000 nt)",
        true,
    ));
    let kept = rows(&go(body, true));
    let expected: Vec<&Row> = all
        .iter()
        .filter(|r| {
            let pos = num(r, "pos").unwrap();
            r["target"] == "two" || AT_ONE.iter().all(|a| (pos - a).abs() >= 30.0)
        })
        .collect();
    assert!(expected.len() < all.len() && expected.iter().any(|r| r["target"] == "one"));
    let key = |r: &Row| (r["target"].clone(), r["start"].clone());
    assert_eq!(
        kept.iter().map(key).collect::<Vec<_>>(),
        expected.iter().map(|r| key(r)).collect::<Vec<_>>()
    );
    // An undefined value fails every comparison: without `otherwise:` the target that lists
    // nothing loses all its candidates, whichever way the requirement points.
    for require in ["near_or_nothing >= 30 nt", "near_or_nothing < 30 nt"] {
        let outcome = go(
            &format!("measure near_or_nothing = min(abs(pos - panel.at))\nrequire {require}"),
            true,
        );
        let kept = rows(&outcome);
        assert!(kept.iter().all(|r| r["target"] == "one"), "{require}");
        assert!(!kept.is_empty(), "{require}");
    }
}

/// The definition of `max_tandem_repeat`, as written in the specification: over every unit
/// length and every start, the number of whole copies of the unit that stand one after
/// another, for a unit of `A`, `C`, `G`, `T` that is not one base repeated.
fn tandem(seq: &str, lo: usize, hi: usize) -> usize {
    let s: Vec<u8> = seq.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let mut best = 0;
    for k in lo..=hi {
        for i in 0..s.len().saturating_sub(k - 1) {
            let unit = &s[i..i + k];
            if unit.iter().any(|b| !b"ACGT".contains(b)) || unit.iter().all(|b| *b == unit[0]) {
                continue;
            }
            let mut copies = 1;
            while s.len() >= i + (copies + 1) * k
                && &s[i + copies * k..i + (copies + 1) * k] == unit
            {
                copies += 1;
            }
            best = best.max(copies);
        }
    }
    best
}

#[test]
fn tandem_repeats_are_those_of_the_definition() {
    // The definition itself, on the cases the specification names.
    for (seq, lo, hi, expected) in [
        ("CAGCAGCAG", 3, 3, 3),
        ("ACGACGAC", 3, 3, 2),
        ("TTCAGCAGCAGCATT", 3, 3, 3),
        ("AAAAAAAA", 2, 4, 0),
        ("ACGTTGCA", 3, 4, 1),
        ("AC", 3, 4, 0),
        ("ACACACAC", 2, 2, 4),
        ("ACACACAC", 4, 4, 2),
        ("CAGCAGNCAGCAG", 3, 3, 2),
        ("cagCAGcag", 3, 3, 3),
        ("GATAGATAGATA", 3, 4, 3),
    ] {
        assert_eq!(tandem(seq, lo, hi), expected, "{seq} {lo}..{hi}");
        assert_eq!(
            upl_seq::max_tandem_repeat(seq.as_bytes(), lo, hi),
            expected,
            "{seq} {lo}..{hi}"
        );
    }
    let body = "measure two = max_tandem_repeat(site, unit: 2 nt)
         measure three_four = max_tandem_repeat(site, unit: 3 nt .. 4 nt)
         measure wide = max_tandem_repeat(probe, unit: 2 nt .. 12 nt)
         measure half = max_tandem_repeat(site.up, unit: 5 nt .. 5 nt)
         measure long = max_tandem_repeat(site.up, unit: 13 nt)
         summary(columns: [two, three_four, wide, half, long])";
    let outcome = go(body, true);
    let table = rows(&outcome);
    let mut seen: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for row in &table {
        let site = &row["site"];
        for (column, seq, lo, hi) in [
            ("two", site, 2, 2),
            ("three_four", site, 3, 4),
            ("wide", &row["probe"], 2, 12),
            ("half", &row["site.up"], 5, 5),
            ("long", &row["site.up"], 13, 13),
        ] {
            let expected = tandem(seq, lo, hi);
            assert_eq!(num(row, column), Some(expected as f64), "{column} of {seq}");
            *seen.entry((lo, expected)).or_default() += 1;
        }
    }
    // The table holds the cases that matter: none, one, and several copies.
    for case in [
        (3, 1),
        (3, 2),
        (3, 3),
        (3, 4),
        (2, 1),
        (2, 3),
        (2, 5),
        (13, 0),
    ] {
        assert!(seen.contains_key(&case), "{case:?} in {seen:?}");
    }
    // Requiring on it removes exactly the rows above the bound, on either plan.
    let required = format!("{body}\nrequire three_four < 3");
    let kept = rows(&go(&required, true));
    assert_eq!(
        kept.len(),
        table
            .iter()
            .filter(|r| num(r, "three_four").unwrap() < 3.0)
            .count()
    );
    assert!(kept.len() < table.len());
    // The literal plan keeps the unread measurements of the head as columns; the rows and
    // the values are the same.
    let literal = rows(&go(&required, false));
    assert_eq!(literal.len(), kept.len());
    for (a, b) in kept.iter().zip(&literal) {
        for column in [
            "target",
            "start",
            "probe",
            "two",
            "three_four",
            "wide",
            "half",
            "long",
        ] {
            assert_eq!(a[column], b[column], "{column}");
        }
    }
}

fn key_of(row: &Row) -> (String, i64) {
    (row["target"].clone(), row["start"].parse().unwrap())
}

/// The rows of each group `(target, value of column)`, in table order.
fn grouped<'a>(table: &'a [Row], column: &str) -> BTreeMap<(String, String), Vec<&'a Row>> {
    let mut out: BTreeMap<(String, String), Vec<&Row>> = BTreeMap::new();
    for row in table {
        out.entry((row["target"].clone(), row[column].clone()))
            .or_default()
            .push(row);
    }
    out
}

const CLASS: &str = "measure repeats = max_tandem_repeat(site, unit: 2 nt .. 4 nt)
         measure class = count(g > 45 %, runs > 3, pos > 120 nt)
         measure score = g / (1 + runs)\n";

#[test]
fn take_best_per_group_is_take_best_of_every_group() {
    for (n, by) in [
        (1, "score descending"),
        (2, "runs ascending"),
        (3, "g ascending"),
    ] {
        let pool = rows(&go(&format!("{CLASS}select {{ spacing(1 nt) }}"), true));
        let step =
            format!("{CLASS}select {{ spacing(1 nt) take_best({n}, by: {by}, per: class) }}");
        let outcome = go(&step, true);
        assert_eq!(outcome.status, Status::Ok);
        let kept = rows(&outcome);
        let (column, descending) = by.split_once(' ').unwrap();
        let mut expected = Vec::new();
        let groups = grouped(&pool, "class");
        assert!(groups.len() >= 6, "{} groups", groups.len());
        for members in groups.values() {
            let mut sorted = members.clone();
            sorted.sort_by(|a, b| {
                let (x, y) = (num(a, column).unwrap(), num(b, column).unwrap());
                let by_value = x.partial_cmp(&y).unwrap();
                let by_value = if descending == "descending" {
                    by_value.reverse()
                } else {
                    by_value
                };
                by_value.then(key_of(a).1.cmp(&key_of(b).1))
            });
            expected.extend(sorted.iter().take(n).map(|r| key_of(r)));
        }
        // The kept rows stay in the order of the table: by target, then along it.
        let order = |k: &(String, i64)| (k.0 != "one", k.1);
        expected.sort_by_key(order);
        let found: Vec<(String, i64)> = kept.iter().map(key_of).collect();
        assert_eq!(found, expected, "take_best({n}, by: {by}, per: class)");
        // Some group has fewer than `n` rows now and then; the run is not short for it.
        assert!(found.len() < pool.len());
        assert_eq!(outcome.tsv, go(&step, false).tsv);
        // The same step on each group alone, by a requirement on the key.
        for (target, class) in groups.keys() {
            let alone = rows(&go(
                &format!("{CLASS}require class == {class}\nselect {{ spacing(1 nt) take_best({n}, by: {by}) }}"),
                true,
            ));
            // `spacing` runs before the step in both, but on other rows when the class is
            // required first: compare where the pool of the group is the same.
            let pool_alone = rows(&go(
                &format!("{CLASS}require class == {class}\nselect {{ spacing(1 nt) }}"),
                true,
            ));
            let same_pool = pool_alone
                .iter()
                .filter(|r| &r["target"] == target)
                .map(key_of)
                .eq(groups[&(target.clone(), class.clone())]
                    .iter()
                    .map(|r| key_of(r)));
            if same_pool {
                let a: Vec<_> = alone
                    .iter()
                    .filter(|r| &r["target"] == target)
                    .map(key_of)
                    .collect();
                let b: Vec<_> = kept
                    .iter()
                    .filter(|r| &r["target"] == target && &r["class"] == class)
                    .map(key_of)
                    .collect();
                assert_eq!(a, b, "{target}, class {class}");
            }
        }
    }
}

#[test]
fn take_evenly_per_group_is_take_evenly_of_every_group() {
    // No step before it: the pool of a group is the pool of the protocol that requires the
    // class, so the two are compared group by group.
    let step = format!("{CLASS}select {{ take_evenly(3, per: class) }}");
    let outcome = go(&step, true);
    assert_eq!(outcome.status, Status::Ok);
    let kept = rows(&outcome);
    let pool = rows(&go(CLASS, true));
    let groups = grouped(&pool, "class");
    let mut compared = 0;
    for ((target, class), members) in &groups {
        let alone = rows(&go(
            &format!("{CLASS}require class == {class}\nselect {{ take_evenly(3) }}"),
            true,
        ));
        let a: Vec<_> = alone
            .iter()
            .filter(|r| &r["target"] == target)
            .map(key_of)
            .collect();
        let b: Vec<_> = kept
            .iter()
            .filter(|r| &r["target"] == target && &r["class"] == class)
            .map(key_of)
            .collect();
        assert_eq!(a, b, "{target}, class {class}");
        assert_eq!(b.len(), members.len().min(3));
        compared += 1;
    }
    assert!(compared >= 6);
    // In table order, on either plan.
    let found: Vec<(bool, i64)> = kept
        .iter()
        .map(|r| (r["target"] != "one", key_of(r).1))
        .collect();
    let mut sorted = found.clone();
    sorted.sort();
    assert_eq!(found, sorted);
    assert_eq!(outcome.tsv, go(&step, false).tsv);
    // A count per target from a table column counts per group too.
    let by_column = rows(&go(
        &format!("{CLASS}select {{ take_evenly(panel.n, per: class) }}"),
        true,
    ));
    for ((target, _), members) in &grouped(&by_column, "class") {
        let n = if target == "one" { 2 } else { 3 };
        let all = groups[&(target.clone(), members[0]["class"].clone())].len();
        assert_eq!(members.len(), all.min(n));
    }
}

#[test]
fn undefined_keys_are_one_group_and_a_bool_or_a_position_is_a_key() {
    // `nearest` is undefined for every row of `two` (its list is empty): one group.
    let body = "measure nearest = min(abs(pos - panel.at))
         measure wide = matches(site, \"GG\")
         measure score = g / (1 + runs)\n";
    let pool = rows(&go(body, true));
    let kept = rows(&go(
        &format!("{body}select {{ take_best(1, by: score descending, per: nearest) }}"),
        true,
    ));
    let two: Vec<&Row> = kept.iter().filter(|r| r["target"] == "two").collect();
    assert_eq!(two.len(), 1);
    assert_eq!(two[0]["nearest"], "");
    let best = pool
        .iter()
        .filter(|r| r["target"] == "two")
        .map(|r| num(r, "score").unwrap())
        .fold(f64::MIN, f64::max);
    assert_eq!(num(two[0], "score"), Some(best));
    // `one`: one row per distance to the nearest listed position.
    let distances: std::collections::BTreeSet<String> = pool
        .iter()
        .filter(|r| r["target"] == "one")
        .map(|r| r["nearest"].clone())
        .collect();
    assert_eq!(kept.len() - 1, distances.len());
    // A bool key: at most two groups per target.
    let by_bool = rows(&go(
        &format!("{body}select {{ take_best(2, by: score descending, per: wide) }}"),
        true,
    ));
    for members in grouped(&by_bool, "wide").values() {
        assert_eq!(members.len(), 2);
    }
    assert_eq!(grouped(&by_bool, "wide").len(), 4);
    // A position as the key: every window is its own group, nothing is removed.
    let by_pos = rows(&go(
        &format!("{body}select {{ take_best(1, by: score descending, per: pos) }}"),
        true,
    ));
    assert_eq!(by_pos.len(), pool.len());
}

#[test]
fn relax_fills_within_the_groups() {
    let select = "select { take_best(1, by: score descending, per: class) }";
    let strict = format!("{CLASS}require g in 0.48 .. 0.52\n{select}");
    let relaxed = format!(
        "{CLASS}require g in 0.48 .. 0.52\n{select}
         relax when count < 8 {{ level {{ require g in 0.2 .. 0.8 }} }}"
    );
    let loose = format!("{CLASS}require g in 0.2 .. 0.8\n{select}");
    let (before, after, loose) = (
        rows(&go(&strict, true)),
        rows(&go(&relaxed, true)),
        rows(&go(&loose, true)),
    );
    let (before_groups, after_groups, loose_groups) = (
        grouped(&before, "class"),
        grouped(&after, "class"),
        grouped(&loose, "class"),
    );
    let mut filled = 0;
    for (group, members) in &after_groups {
        // One unit per group at every level.
        assert_eq!(members.len(), 1, "{group:?}");
        match before_groups.get(group) {
            // A group that had its unit keeps that unit, as written.
            Some(kept) => {
                assert_eq!(key_of(members[0]), key_of(kept[0]), "{group:?}");
                assert_eq!(members[0]["relaxed"], "0");
            }
            // A group the strict requirement left empty gets the best of the level.
            None => {
                assert_eq!(
                    key_of(members[0]),
                    key_of(loose_groups[group][0]),
                    "{group:?}"
                );
                assert_eq!(members[0]["relaxed"], "1");
                filled += 1;
            }
        }
    }
    assert!(filled > 0, "the level filled no group");
    // Every group of the loosened pool is there (both targets were short of 8).
    assert_eq!(
        after_groups.keys().collect::<Vec<_>>(),
        loose_groups.keys().collect::<Vec<_>>()
    );
    assert_eq!(go(&relaxed, true).tsv, go(&relaxed, false).tsv);
}
