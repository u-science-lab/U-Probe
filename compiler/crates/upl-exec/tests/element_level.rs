//! The element level, `cross_dg` / `cross_bound` and `distinct` (`compiler/spec/upl.md` 21.9)
//! end to end on literal targets: one instance per element, the cross value against the
//! pairwise `dimer_dg`, the level with a single instance, `distinct` within a target and
//! design-wide, and the run-time rule behind the static bound (`E0579`).

use upl_exec::{run, Options, Outcome, Status};
use upl_plan::{ParamValue, Plan};

const TARGETS: &str = "targets {
  sequence a = \"GACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT\" with stems A
  sequence b = \"ACGACGCGCTCATTCCCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCTGAGACTAGAAGACAGATAGTGCACACGACCGGCGTCGGAGAAACTCTATT\" with stems B
}
";

/// Six stems, three per target; the first three are the published ones of the 3WJ study,
/// two of which pair across pairs (`TTCCCGCTTG` with the partner of `CGCTTGTCGG`).
const STEMS: &str = "table stems(jfs: seq[3], limit: kcal/mol) {
  A = [[\"TTCCCGCTTG\", \"CGCGCGGATC\", \"CGCTTGTCGG\"], -8]
  B = [[\"CACGTCGATC\", \"AGAGGGATGT\", \"TCTTGCCCGG\"], -8]
}
";

const REST: &str =
    "conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
site = windows(literal(), parts: [up 20 nt, down 20 nt])
oligo stem per element of stems.jfs = stems.jfs
measure stem_cross = cross_dg(stem, with: rc(stem), at: hyb)
measure stem_same = cross_dg(stem, with: stem, at: hyb)
measure stem_bound = cross_bound(stem, with: rc(stem), at: hyb)
require stem_cross >= stems.limit
part jfs = distinct(stems.jfs, index)
oligo probe_5 = \"CTCAACCTT\" + rc(jfs) + rc(site.up)
oligo probe_3 = rc(site.down) + jfs + \"CAACCTACA\"
select {
  spacing(2 nt)
  take_evenly(3)
}
emit probe_5, probe_3
";

fn plan(src: &str) -> Plan {
    let a = upl_check::analyze(src);
    let protocol = a
        .protocol
        .unwrap_or_else(|| panic!("errors: {:#?}", a.diagnostics));
    upl_plan::compile(&protocol, None).unwrap()
}

fn outcome(src: &str) -> Outcome {
    run(&plan(src), &Options::default()).unwrap()
}

fn rows(tsv: &str) -> Vec<Vec<&str>> {
    tsv.lines().map(|l| l.split('\t').collect()).collect()
}

/// The cells of a named column, header excluded.
fn column<'a>(table: &[Vec<&'a str>], name: &str) -> Vec<&'a str> {
    let at = table[0]
        .iter()
        .position(|h| *h == name)
        .unwrap_or_else(|| panic!("no column `{name}` in {:?}", table[0]));
    table[1..].iter().map(|r| r[at]).collect()
}

fn source() -> String {
    format!("protocol stems\n{TARGETS}{STEMS}{REST}")
}

#[test]
fn one_instance_per_element_in_row_then_element_order() {
    let out = outcome(&source());
    assert_eq!(out.status, Status::Partial);
    let design = out.design.as_ref().unwrap();
    let table = rows(&design.tsv);
    assert_eq!(
        table[0],
        [
            "oligo",
            "level",
            "table",
            "row",
            "targets",
            "sequence",
            "length",
            "stem_cross",
            "stem_cross.partner",
            "stem_same",
            "stem_same.partner",
            "stem_bound",
            "stem_bound.partner"
        ]
    );
    let head: Vec<Vec<&str>> = table[1..].iter().map(|r| r[..7].to_vec()).collect();
    assert_eq!(
        head,
        [
            vec!["stem", "element", "stems", "A[1]", "a", "TTCCCGCTTG", "10"],
            vec!["stem", "element", "stems", "A[2]", "a", "CGCGCGGATC", "10"],
            vec!["stem", "element", "stems", "A[3]", "a", "CGCTTGTCGG", "10"],
            vec!["stem", "element", "stems", "B[1]", "b", "CACGTCGATC", "10"],
            vec!["stem", "element", "stems", "B[2]", "b", "AGAGGGATGT", "10"],
            vec!["stem", "element", "stems", "B[3]", "b", "TCTTGCCCGG", "10"],
        ]
    );
    let entry = &out.summary["design_oligos"]["oligos"][0];
    assert_eq!(entry["level"], "element");
    assert_eq!(entry["table"], "stems");
    assert_eq!(entry["column"], "jfs");
    assert_eq!(entry["instances"], 6);
    let requirement = &out.summary["design_oligos"]["requirements"][0];
    assert_eq!(requirement["level"], "element");
    assert_eq!(requirement["instances"], 6);
    assert_eq!(requirement["failed"], 0);
    // The model is the one `dimer_dg` uses: an entry of the lock file's back ends.
    let thermo = out.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo")
        .expect("the thermodynamic back end is locked");
    assert_eq!(thermo["flags_used"]["stem_cross"]["function"], "cross_dg");
}

/// The same six stems as twelve oligos of the design and every ordered pair measured with
/// the existing `dimer_dg(a, with: b)`: the cross value of an instance is the minimum over
/// the other instances, and its partner is where that minimum is.
#[test]
fn the_cross_value_is_the_minimum_of_the_pairwise_dimer_measurements() {
    let stems = [
        "TTCCCGCTTG",
        "CGCGCGGATC",
        "CGCTTGTCGG",
        "CACGTCGATC",
        "AGAGGGATGT",
        "TCTTGCCCGG",
    ];
    let names = ["A[1]", "A[2]", "A[3]", "B[1]", "B[2]", "B[3]"];
    let mut pairwise = String::from(
        "protocol pairs\ntargets {\n  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\"\n}\n\
         conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)\n\
         site = windows(literal(), length: 25 nt)\noligo probe = rc(site)\nemit probe\n",
    );
    for (i, s) in stems.iter().enumerate() {
        pairwise.push_str(&format!("oligo s{i} per design = \"{s}\"\n"));
        pairwise.push_str(&format!("oligo r{i} per design = rc(s{i})\n"));
    }
    for i in 0..stems.len() {
        for j in 0..stems.len() {
            pairwise.push_str(&format!(
                "measure x_{i}_{j} = dimer_dg(s{i}, with: r{j}, at: hyb)\n\
                 measure y_{i}_{j} = dimer_dg(s{i}, with: s{j}, at: hyb)\n"
            ));
        }
    }
    let pairs = outcome(&pairwise);
    let pair_table = rows(&pairs.design.as_ref().unwrap().tsv);
    // The value of a measurement of `s<i>` stands on the row of `s<i>`.
    let pair = |kind: &str, i: usize, j: usize| -> f64 {
        let cells = column(&pair_table, &format!("{kind}_{i}_{j}"));
        let row = pair_table[1..]
            .iter()
            .position(|r| r[0] == format!("s{i}"))
            .unwrap();
        cells[row].parse().unwrap()
    };

    let out = outcome(&source());
    let table = rows(&out.design.as_ref().unwrap().tsv);
    let mut checked = 0;
    let mut below_zero = 0;
    for (kind, name) in [("x", "stem_cross"), ("y", "stem_same")] {
        let values = column(&table, name);
        let partners = column(&table, &format!("{name}.partner"));
        for i in 0..stems.len() {
            let mut worst: Option<(f64, usize)> = None;
            for j in (0..stems.len()).filter(|j| *j != i) {
                let dg = pair(kind, i, j);
                if worst.is_none_or(|(w, _)| dg < w) {
                    worst = Some((dg, j));
                }
            }
            let (dg, j) = worst.unwrap();
            let value: f64 = values[i].parse().unwrap();
            assert_eq!(value, dg, "{name} of {}", names[i]);
            assert_eq!(partners[i], names[j], "{name} of {}", names[i]);
            checked += 1;
            if dg < 0.0 {
                below_zero += 1;
            }
        }
    }
    assert_eq!(checked, 12);
    // The comparison is not one of zeros: these stems do pair across pairs.
    assert!(below_zero >= 6, "{below_zero}");
    // The pair of its own stem is not part of the value: a stem with its own partner strand
    // is a full duplex, far below every cross value.
    let own = pair("x", 0, 0);
    let cross: f64 = column(&table, "stem_cross")[0].parse().unwrap();
    assert!(own < cross - 3.0, "{own} against {cross}");

    // `cross_bound` is the bound fraction of that same duplex: against the same partner,
    // between 0 and 1, and larger where the duplex is more stable.
    let bound: Vec<f64> = column(&table, "stem_bound")
        .iter()
        .map(|v| v.parse().unwrap())
        .collect();
    let dg: Vec<f64> = column(&table, "stem_cross")
        .iter()
        .map(|v| v.parse().unwrap())
        .collect();
    assert_eq!(
        column(&table, "stem_bound.partner"),
        column(&table, "stem_cross.partner")
    );
    for i in 0..bound.len() {
        assert!(bound[i] > 0.0 && bound[i] < 1.0, "{}", bound[i]);
        for j in 0..bound.len() {
            if dg[i] < dg[j] {
                assert!(bound[i] > bound[j], "{i} {j}");
            }
        }
    }
}

#[test]
fn a_stem_that_pairs_across_pairs_stops_the_run_before_any_window() {
    let src = source().replace("-8]\n  B", "-4]\n  B");
    let out = outcome(&src);
    assert_eq!(out.status, Status::Error);
    assert!(out.tsv.is_none());
    let errors: Vec<_> = out.notes.iter().filter(|d| d.is_error()).collect();
    assert_eq!(errors.len(), 1);
    assert_eq!(errors[0].code, "E0568");
    assert_eq!(
        &src[errors[0].span.start..errors[0].span.end],
        "require stem_cross >= stems.limit"
    );
    // The limit is read from the row of the element; the rows of `B` keep theirs.
    assert!(
        errors[0]
            .message
            .contains("2 of 6 instance(s) built `per element of stems.jfs` (A[1]: stem_cross = "),
        "{}",
        errors[0].message
    );
    assert!(errors[0].message.contains("A[2]: stem_cross = "));
}

#[test]
fn a_level_with_a_single_instance_has_no_cross_value() {
    let src = "protocol single
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\"
}
table stems(s: seq) {
  only = [\"TTCCCGCTTG\"]
}
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
site = windows(literal(), length: 25 nt)
oligo stem per element of stems.s = stems.s
measure stem_cross = cross_dg(stem, with: rc(stem), at: hyb)
oligo probe = rc(site)
emit probe
";
    let a = upl_check::analyze(src);
    let warnings: Vec<&str> = a.diagnostics.iter().map(|d| d.code).collect();
    assert_eq!(warnings, ["W0034"]);
    let out = outcome(src);
    assert_eq!(out.status, Status::Ok);
    let table = rows(&out.design.as_ref().unwrap().tsv);
    assert_eq!(
        table[1][..7],
        ["stem", "element", "stems", "only", "", "TTCCCGCTTG", "10"]
    );
    assert_eq!(column(&table, "stem_cross"), [""]);
    assert_eq!(column(&table, "stem_cross.partner"), [""]);
    // An undefined value fails a requirement, as everywhere.
    let required = format!("{src}require stem_cross >= -4 kcal/mol\n");
    let out = outcome(&required);
    assert_eq!(out.status, Status::Error);
    let error = out.notes.iter().find(|d| d.is_error()).unwrap();
    assert_eq!(error.code, "E0568");
    assert!(
        error.message.contains("only: stem_cross = undefined"),
        "{}",
        error.message
    );
}

#[test]
fn distinct_gives_the_units_of_a_target_the_elements_of_its_row_in_order() {
    let out = outcome(&source());
    let table = rows(out.tsv.as_ref().unwrap());
    let units: Vec<(&str, &str, &str)> = column(&table, "target")
        .into_iter()
        .zip(column(&table, "index"))
        .zip(column(&table, "jfs"))
        .map(|((t, i), s)| (t, i, s))
        .collect();
    assert_eq!(
        units,
        [
            ("a", "1", "TTCCCGCTTG"),
            ("a", "2", "CGCGCGGATC"),
            ("b", "1", "CACGTCGATC"),
            ("b", "2", "AGAGGGATGT"),
        ]
    );
    // The two strands of a pair are complementary by construction.
    let (p5, p3) = (column(&table, "probe_5"), column(&table, "probe_3"));
    assert!(p5[0].starts_with("CTCAACCTTCAAGCGGGAA"), "{}", p5[0]);
    assert!(p3[0].ends_with("TTCCCGCTTGCAACCTACA"), "{}", p3[0]);
}

const POOL: &str = "protocol pool
targets {
  sequence a = \"GACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT\"
  sequence b = \"ACGACGCGCTCATTCCCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCTGAGACTAGAAGACAGATAGTGCACACGACCGGCGTCGGAGAAACTCTATT\"
}
table stems(s: seq) {
  S1 = [\"TTCCCGCTTG\"]
  S2 = [\"CGCGCGGATC\"]
  S3 = [\"CACGTCGATC\"]
  S4 = [\"AGAGGGATGT\"]
  S5 = [\"TCTTGCCCGG\"]
}
site = windows(literal(), parts: [up 20 nt, down 20 nt])
part jfs = distinct(stems.s, index)
oligo probe = rc(site) + jfs
select {
  spacing(2 nt)
  take_evenly(2)
}
emit probe
";

#[test]
fn distinct_on_a_table_no_target_binds_is_distinct_through_the_whole_design() {
    let out = outcome(POOL);
    let table = rows(out.tsv.as_ref().unwrap());
    let units: Vec<(&str, &str, &str)> = column(&table, "target")
        .into_iter()
        .zip(column(&table, "index"))
        .zip(column(&table, "jfs"))
        .map(|((t, i), s)| (t, i, s))
        .collect();
    // `index` starts again with every target; the element does not.
    assert_eq!(
        units,
        [
            ("a", "1", "TTCCCGCTTG"),
            ("a", "2", "CGCGCGGATC"),
            ("b", "1", "CACGTCGATC"),
            ("b", "2", "AGAGGGATGT"),
        ]
    );
    let mut drawn = column(&table, "jfs");
    drawn.sort_unstable();
    drawn.dedup();
    assert_eq!(drawn.len(), 4);
}

/// The checker bounds the units from `select`, so a plan it accepted never reaches the end
/// of a list. The executor holds the same rule on the units a run kept: with the list of a
/// checked plan cut short, the run stops and says which unit has no element.
#[test]
fn a_list_shorter_than_the_units_kept_stops_the_run() {
    let short = |plan: &mut Plan, keep: usize| {
        let at = plan
            .params
            .iter()
            .position(|p| p.column == "s" || p.column == "jfs");
        let at = at.expect("the list is a parameter");
        for target in &mut plan.targets {
            if let ParamValue::List(items) = &mut target.values[at] {
                items.truncate(keep);
            }
        }
        plan.params[at].count = Some(keep);
    };
    // Design-wide: two targets of two units, three sequences.
    let mut design_wide = plan(POOL);
    short(&mut design_wide, 3);
    let errors = match run(&design_wide, &Options::default()) {
        Ok(out) => {
            assert_eq!(out.status, Status::Error);
            out.notes
        }
        Err(errors) => errors,
    };
    let error = errors.iter().find(|d| d.is_error()).unwrap();
    assert_eq!(error.code, "E0579");
    assert!(
        error.message.contains(
            "`distinct(stems.s, index)` is past the end of its list: unit 2 of target `b` is \
             unit 4 of the design, and `stems.s` holds 3 sequence(s)"
        ),
        "{}",
        error.message
    );
    // Within a target: two units, one sequence.
    let mut within = plan(&source());
    short(&mut within, 1);
    let errors = match run(&within, &Options::default()) {
        Ok(out) => {
            assert_eq!(out.status, Status::Error);
            out.notes
        }
        Err(errors) => errors,
    };
    let error = errors.iter().find(|d| d.is_error()).unwrap();
    assert_eq!(error.code, "E0579");
    assert!(
        error
            .message
            .contains("target `a` has a unit 2, and `stems.jfs` holds 1 sequence(s)"),
        "{}",
        error.message
    );
}

/// The raw pass numbers every candidate (`Options::raw`), far past any list: there
/// `distinct` wraps like `cycle`, so the raw table of a report can always be written.
#[test]
fn the_raw_pass_wraps_instead_of_stopping() {
    let options = Options {
        raw: true,
        ..Options::default()
    };
    let out = run(&plan(POOL), &options).unwrap();
    assert_ne!(out.status, Status::Error, "{:?}", out.notes);
    let table = rows(out.tsv.as_ref().unwrap());
    assert!(table.len() > 100, "{}", table.len());
    assert!(column(&table, "jfs").iter().all(|s| s.len() == 10));
}

/// A level of `relax` fills a target under the same `take_evenly`: the units it adds draw
/// the next elements, and the count stays within the list.
#[test]
fn relax_fills_a_target_within_the_same_bound() {
    let src = POOL.replace(
        "oligo probe = rc(site) + jfs\n",
        "oligo probe = rc(site) + jfs\nmeasure site_gc = gc(site)\nrequire site_gc in 0.50 .. 0.52\n",
    ) + "relax when count < 2 {\n  level {\n    require site_gc in 0.30 .. 0.70\n  }\n}\n";
    let out = outcome(&src);
    let table = rows(out.tsv.as_ref().unwrap());
    let per_target = |t: &str| column(&table, "target").iter().filter(|x| **x == t).count();
    assert_eq!((per_target("a"), per_target("b")), (2, 2));
    let mut drawn = column(&table, "jfs");
    drawn.sort_unstable();
    drawn.dedup();
    assert_eq!(drawn.len(), 4);
    assert!(column(&table, "relaxed").contains(&"1"));
}
