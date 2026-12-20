//! Conditionals and compile-time repetition at run time (`compiler/spec/upl.md` section 19),
//! on literal targets: the sequences are the ones the source says, optimised or not.

use std::collections::HashMap;
use upl_exec::{run, Options, Outcome};

const ONE: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCATCGATCGGATCCGTACG";
const TWO: &str = "TTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCATATTTAAATTTATATATAATTTAAATATTTAACGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGAC";

fn protocol(body: &str) -> String {
    format!(
        "protocol flow
         targets {{
           sequence one = \"{ONE}\" with code a
           sequence two = \"{TWO}\" with code b
         }}
         table code(tags: seq[3], odd: seq, even: seq, n: int) shared {{
           a = [[\"AAAA\", \"CCCC\", \"GGGG\"], \"ACAC\", \"TGTGTG\", 1]
           b = [[\"TTTT\", \"ACGT\", \"CATG\"], \"GAGA\", \"CTCTCT\", 2]
         }}
         site = windows(literal(), length: 20 nt)
         measure g = gc(site)
         {body}
         select {{ spacing(2 nt) }}
         emit probe"
    )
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

/// The rows of the probe table; the optimised and the unoptimised run must agree.
fn rows(body: &str) -> Vec<Row> {
    let src = protocol(body);
    let (a, b) = (go(&src, true), go(&src, false));
    assert_eq!(a.tsv, b.tsv, "optimisation changed the output");
    let tsv = a.tsv.expect("probes");
    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<Row> = lines
        .map(|l| {
            header
                .iter()
                .zip(l.split('\t'))
                .map(|(h, c)| (h.to_string(), c.to_string()))
                .collect()
        })
        .collect();
    for target in ["one", "two"] {
        let n = rows.iter().filter(|r| r["target"] == target).count();
        assert!(n >= 2, "{target}: {n} probe(s); both parities are needed");
    }
    rows
}

fn rc(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

/// The 20-nt window of a row, from its 1-based inclusive coordinates.
fn site(row: &Row) -> &'static str {
    let target = if row["target"] == "one" { ONE } else { TWO };
    let start: usize = row["start"].parse().unwrap();
    let end: usize = row["end"].parse().unwrap();
    assert_eq!(end - start + 1, 20);
    &target[start - 1..end]
}

fn index(row: &Row) -> usize {
    row["index"].parse().unwrap()
}

fn tags(row: &Row) -> [&'static str; 3] {
    if row["target"] == "one" {
        ["AAAA", "CCCC", "GGGG"]
    } else {
        ["TTTT", "ACGT", "CATG"]
    }
}

#[test]
fn odd_and_even_probes_take_their_branch() {
    let rows = rows(
        "part initiator = if mod(index, 2) == 1 then code.odd else code.even
         oligo probe = initiator + \"TT\" + rc(site)",
    );
    for row in &rows {
        let one = row["target"] == "one";
        let expected = match (index(row) % 2 == 1, one) {
            (true, true) => "ACAC",
            (false, true) => "TGTGTG",
            (true, false) => "GAGA",
            (false, false) => "CTCTCT",
        };
        assert_eq!(row["initiator"], expected, "{row:?}");
        assert_eq!(row["probe"], format!("{expected}TT{}", rc(site(row))));
    }
    // Both branches were taken, and the two lengths are in the table.
    let lens: std::collections::BTreeSet<usize> = rows.iter().map(|r| r["probe"].len()).collect();
    assert_eq!(lens.into_iter().collect::<Vec<_>>(), [26, 28]);
}

#[test]
fn a_conditional_inside_an_oligo_and_an_int_conditional() {
    let rows = rows(
        "part tag = cycle(code.tags, if mod(index, 3) == 0 then code.n else index + 1)
         oligo probe = (if index == 1 then \"GG\" + rc(site) else if index <= 3 then rc(site) + \"CC\" else rc(site)) + tag",
    );
    assert!(
        rows.iter().any(|r| index(r) > 3),
        "the last branch is taken"
    );
    for row in &rows {
        let (i, n) = (index(row), if row["target"] == "one" { 1 } else { 2 });
        let k = if i % 3 == 0 { n } else { i + 1 };
        let tag = tags(row)[(k - 1) % 3];
        assert_eq!(row["tag"], tag, "{row:?}");
        let body = match i {
            1 => format!("GG{}", rc(site(row))),
            2 | 3 => format!("{}CC", rc(site(row))),
            _ => rc(site(row)),
        };
        assert_eq!(row["probe"], format!("{body}{tag}"), "{row:?}");
    }
}

#[test]
fn a_condition_on_a_measurement_chooses_per_candidate() {
    let rows = rows(
        "part arm = if g >= 0.5 then rc(site)[1 .. 15] else rc(site)
         measure arm_len = length(arm)
         oligo probe = arm + \"A\"",
    );
    let mut seen = [false, false];
    for row in &rows {
        let s = site(row);
        let gc = s.chars().filter(|c| "GC".contains(*c)).count();
        // `g >= 0.5` on a 20-nt window: at least 10 G or C.
        let strong = gc >= 10;
        seen[usize::from(strong)] = true;
        let expected = if strong {
            rc(s)[..15].to_string()
        } else {
            rc(s)
        };
        assert_eq!(row["arm"], expected, "{row:?}");
        assert_eq!(row["probe"], format!("{expected}A"));
        // The measurement of the conditional part sees the branch taken.
        assert_eq!(row["arm_len"], expected.len().to_string());
    }
    assert_eq!(seen, [true, true], "both branches are taken");
}

#[test]
fn a_comprehension_is_the_hand_written_concatenation() {
    let joined = rows(
        "part readouts = join(for k in 1 .. 3: rc(cycle(code.tags, index + k)) + \"A\")
         part pad = repeat(\"AT\", 3) + repeat(code.odd, 2)
         oligo probe = pad + rc(site) + readouts",
    );
    let written = rows(
        "part readouts = rc(cycle(code.tags, index + 1)) + \"A\" + rc(cycle(code.tags, index + 2)) + \"A\" + rc(cycle(code.tags, index + 3)) + \"A\"
         part pad = \"ATATAT\" + code.odd + code.odd
         oligo probe = pad + rc(site) + readouts",
    );
    assert_eq!(joined, written);
    for row in &joined {
        let t = tags(row);
        let readouts: String = (1..=3)
            .map(|k| format!("{}A", rc(t[(index(row) + k - 1) % 3])))
            .collect();
        assert_eq!(row["readouts"], readouts, "{row:?}");
        let odd = if row["target"] == "one" {
            "ACAC"
        } else {
            "GAGA"
        };
        assert_eq!(row["pad"], format!("ATATAT{odd}{odd}"));
        assert_eq!(
            row["probe"],
            format!("{}{}{readouts}", row["pad"], rc(site(row)))
        );
    }
}

#[test]
fn a_constant_condition_takes_its_branch_for_every_probe() {
    let rows = rows(
        "part tag = if 1 == 1 then code.tags[1] else join(for k in 1 .. 2: cycle(code.tags, index + k))
         oligo probe = rc(site) + tag",
    );
    for row in &rows {
        assert_eq!(row["tag"], tags(row)[0]);
    }
}
