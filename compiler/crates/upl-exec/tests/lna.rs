//! LNA in the measurements (`compiler/spec/upl.md` 7.2, `compiler/spec/thermo.md` 18): every
//! value of a measured part, `rc(part)`, slice, concatenation and oligo equals a direct call
//! of `upl-thermo` with a mask built by hand; an RNA target and a hairpin stay the DNA
//! values; a part with different LNA on two oligos is scored as DNA and reported; a protocol
//! without LNA has the plan it had.

use std::collections::HashMap;
use upl_exec::{run, Options, Outcome};
use upl_thermo::{Alignment, Conditions, LnaColumns, Model, Spec};

const ONE: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCAT";
const TAIL: &str = "TTCCACTAACCATACAACTATT";

fn protocol(modify: &str, measures: &str, select: &str) -> String {
    format!(
        "protocol lna
         targets {{ sequence one = \"{ONE}\" }}
         conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
         site = windows(literal(), length: 20 nt, step: 3 nt)
         part binding = rc(site)
         part tail = \"{TAIL}\"
         oligo probe = binding + tail
         {modify}
         {measures}
         select {{ {select} }}
         emit probe"
    )
}

fn analyze(src: &str) -> (upl_plan::Plan, Vec<String>) {
    let analysis = upl_check::analyze(src);
    let messages: Vec<String> = analysis
        .diagnostics
        .iter()
        .map(|d| format!("{}: {}", d.code, d.message))
        .collect();
    let protocol = analysis.protocol.unwrap_or_else(|| panic!("{messages:?}"));
    (upl_plan::compile(&protocol, None).unwrap(), messages)
}

fn go(src: &str) -> (Outcome, Vec<String>) {
    let (plan, messages) = analyze(src);
    let options = Options {
        threads: 2,
        ..Options::default()
    };
    let out = run(&plan, &options).unwrap_or_else(|d| {
        panic!(
            "{:?}",
            d.iter().map(|d| d.message.clone()).collect::<Vec<_>>()
        )
    });
    (out, messages)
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
        .unwrap_or_else(|_| panic!("{column}: {}", row[column]))
}

fn hyb() -> Conditions {
    Conditions {
        temperature_c: 37.0,
        monovalent_m: 0.39,
        formamide_pct: 10.0,
        strand_m: 2.6e-9,
        ..Default::default()
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * (1.0 + b.abs())
}

/// `every(3, start: 6)` in a 20-nt part: bases 6, 9, 12, 15, 18.
fn binding_mask() -> Vec<bool> {
    (1..=20).map(|i| i >= 6 && (i - 6) % 3 == 0).collect()
}

fn thermo(out: &Outcome) -> &serde_json::Value {
    out.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo")
        .unwrap_or_else(|| panic!("{:#}", out.lock["backends"]))
}

fn flags(out: &Outcome, measure: &str) -> Vec<String> {
    thermo(out)["flags_used"][measure]["flags"]
        .as_array()
        .unwrap_or_else(|| panic!("no flags of `{measure}`"))
        .iter()
        .map(|f| f.as_str().unwrap().to_string())
        .collect()
}

const MODIFY: &str =
    "modify probe(internal: [nucleotide(\"LNA\", at: every(3, start: 6), of: binding)])";

const MEASURES: &str = "measure part_dg = duplex_dg(binding, target: dna, at: hyb)
         measure rc_dg = duplex_dg(rc(binding), target: dna, at: hyb)
         measure slice_dg = duplex_dg(binding[4 .. 17], target: dna, at: hyb)
         measure back_dg = duplex_dg(binding[-9 .. -1], target: dna, at: hyb)
         measure cat_dg = duplex_dg(binding + \"ACGTCA\", target: dna, at: hyb)
         measure oligo_dg = duplex_dg(probe, target: dna, at: hyb)
         measure on = bound_fraction(binding, target: dna, at: hyb)
         measure self_dg = dimer_dg(probe, at: hyb)
         measure pair_dg = dimer_dg(tail, with: binding, at: hyb)
         measure tail_dg = duplex_dg(tail, target: dna, at: hyb)
         measure site_dg = duplex_dg(rc(site), target: dna, at: hyb)
         measure rna_dg = duplex_dg(binding, target: rna, at: hyb)
         measure hp = hairpin_dg(probe, at: hyb)";

/// Each value is the one `upl-thermo` gives for the sequence with the mask written by hand.
#[test]
fn measured_pieces_equal_direct_calls_with_hand_built_masks() {
    let (out, messages) = go(&protocol(MODIFY, MEASURES, ""));
    let all = rows(&out);
    assert!(all.len() > 20, "{}", all.len());
    let dna = Model::new(Spec::dna());
    let rna = Model::new(Spec::rna());
    let (eng, hybrid) = (dna.at(hyb()).unwrap(), rna.at(hyb()).unwrap());
    let mask = binding_mask();
    let none = |n: usize| vec![false; n];
    let perfect = |s: &[u8], m: &[bool]| {
        eng.evaluate_dg_lna(&Alignment::perfect(s).unwrap(), &LnaColumns::perfect(m))
            .unwrap()
            .dg
    };
    let mut moved = 0;
    for row in &all {
        let binding = row["binding"].as_bytes();
        let probe = row["probe"].as_bytes();
        let site = row["site"].as_bytes();
        assert_eq!(probe.len(), 20 + TAIL.len());
        // The part.
        let part = perfect(binding, &mask);
        assert!(close(num(row, "part_dg"), part), "part");
        // `rc(binding)` is the complementary strand: unmodified, and paired with `binding`,
        // which carries the LNAs. The same duplex, the LNAs on the other row.
        let aln = Alignment::perfect(site).unwrap();
        let other = eng
            .evaluate_dg_lna(&aln, &LnaColumns::antiparallel(&mask, &none(20)))
            .unwrap()
            .dg;
        assert!(close(num(row, "rc_dg"), other), "rc");
        assert!(close(other, part), "one duplex read from either strand");
        // Slices take the positions that fall in them.
        assert!(
            close(num(row, "slice_dg"), perfect(&binding[3..17], &mask[3..17])),
            "slice"
        );
        assert!(
            close(num(row, "back_dg"), perfect(&binding[11..], &mask[11..])),
            "slice from the 3' end"
        );
        // A concatenation: each operand with its own.
        let cat = [binding, b"ACGTCA"].concat();
        let cat_mask = [mask.clone(), none(6)].concat();
        assert!(
            close(num(row, "cat_dg"), perfect(&cat, &cat_mask)),
            "concat"
        );
        // The oligo: the positions of its `modify`.
        let oligo_mask = [mask.clone(), none(TAIL.len())].concat();
        assert!(
            close(num(row, "oligo_dg"), perfect(probe, &oligo_mask)),
            "oligo"
        );
        // The bound fraction: the LNA duplex against the DNA hairpin.
        let fold = eng.hairpin(binding).unwrap().energy.dg.min(0.0);
        let theta = upl_thermo::bound_fraction(part, fold, 37.0, 2.6e-9);
        assert!(close(num(row, "on"), theta), "bound fraction");
        // Two strands: each with its own LNA; the tail has none.
        let own = eng
            .best_duplex_lna(probe, probe, &oligo_mask, &oligo_mask)
            .unwrap()
            .map_or(0.0, |d| d.energy.dg.min(0.0));
        assert!(close(num(row, "self_dg"), own), "self dimer");
        let pair = eng
            .best_duplex_lna(binding, TAIL.as_bytes(), &mask, &none(TAIL.len()))
            .unwrap()
            .map_or(0.0, |d| d.energy.dg.min(0.0));
        assert!(close(num(row, "pair_dg"), pair), "dimer with a partner");
        // No piece of a modified oligo with LNA on it: unchanged, bit for bit.
        let plain = |s: &[u8]| eng.evaluate_dg(&Alignment::perfect(s).unwrap()).unwrap().dg;
        assert_eq!(num(row, "tail_dg"), plain(TAIL.as_bytes()));
        assert_eq!(num(row, "site_dg"), plain(binding));
        // An RNA target and a hairpin: the values of unmodified DNA.
        let on_rna = hybrid
            .evaluate_dg(&Alignment::perfect(binding).unwrap())
            .unwrap()
            .dg;
        assert_eq!(num(row, "rna_dg"), on_rna);
        assert_eq!(
            num(row, "hp"),
            eng.hairpin(probe).unwrap().energy.dg.min(0.0)
        );
        if (part - plain(binding)).abs() > 0.5 {
            moved += 1;
        }
    }
    assert_eq!(moved, all.len(), "five LNAs change every duplex");

    // Warnings: only where the LNA is read and not scored.
    let warned: Vec<&String> = messages.iter().filter(|m| m.starts_with("W00")).collect();
    assert_eq!(warned.len(), 2, "{warned:#?}");
    assert!(
        warned[0].starts_with("W0026: `duplex_dg` measures `binding` as unmodified DNA")
            && warned[0].contains("no nearest-neighbour parameters exist for LNA opposite RNA"),
        "{}",
        warned[0]
    );
    assert!(
        warned[1].starts_with("W0026: `hairpin_dg` measures `probe` as unmodified DNA")
            && warned[1].contains("a hairpin or fold is scored as DNA"),
        "{}",
        warned[1]
    );

    // The lock: the parameter sets, which measurements used a mask, which read LNA as DNA,
    // and the flags of each.
    let entry = thermo(&out);
    let lna = &entry["parameters"]["lna"];
    assert_eq!(
        lna["sets"],
        serde_json::json!(Spec::dna().lna_set_ids()),
        "{lna:#}"
    );
    assert_eq!(lna["on_reference_set"], Spec::dna().lna_on_reference_set());
    assert_eq!(lna["measures"]["part_dg"], serde_json::json!(["probe"]));
    assert!(lna["measures"].get("tail_dg").is_none());
    assert!(lna["measures"].get("hp").is_none());
    assert_eq!(
        entry["parameters"]["lna_scored_as_dna"],
        serde_json::json!({"hp": "hairpin", "rna_dg": "rna_target"})
    );
    let has = |m: &str, f: &str| flags(&out, m).iter().any(|x| x == f);
    assert!(has("part_dg", "lna_salt_standin") && has("part_dg", "lna_base_set_differs"));
    assert!(has("on", "lna_hairpin_as_dna"));
    assert!(has("rna_dg", "lna_hybrid_standin") && !has("rna_dg", "lna_salt_standin"));
    for m in ["tail_dg", "site_dg", "hp"] {
        assert!(!flags(&out, m).iter().any(|f| f.starts_with("lna_")), "{m}");
    }
}

/// Positions along the oligo, `each` and literal lists reach the parts they fall in, and
/// the mask of the whole oligo is the `modifications` column.
#[test]
fn rules_along_the_oligo_are_moved_into_the_measured_part() {
    let modify = "modify probe(internal: [nucleotide(\"LNA\", at: [3, 22, 25, 41])])";
    let measures = "measure head = duplex_dg(binding, target: dna, at: hyb)
         measure rest = duplex_dg(tail, target: dna, at: hyb)
         measure whole = duplex_dg(probe, target: dna, at: hyb)";
    let (out, messages) = go(&protocol(modify, measures, ""));
    assert!(
        !messages.iter().any(|m| m.starts_with("W00")),
        "{messages:#?}"
    );
    let dna = Model::new(Spec::dna());
    let eng = dna.at(hyb()).unwrap();
    let at = |n: usize, positions: &[usize]| -> Vec<bool> {
        (1..=n).map(|i| positions.contains(&i)).collect()
    };
    let perfect = |s: &[u8], m: &[bool]| {
        eng.evaluate_dg_lna(&Alignment::perfect(s).unwrap(), &LnaColumns::perfect(m))
            .unwrap()
            .dg
    };
    for row in rows(&out) {
        let (binding, probe) = (row["binding"].as_bytes(), row["probe"].as_bytes());
        assert!(close(num(&row, "head"), perfect(binding, &at(20, &[3]))));
        // Bases 22, 25 and 41 of the oligo are bases 2, 5 and 21 of the tail.
        assert!(close(
            num(&row, "rest"),
            perfect(TAIL.as_bytes(), &at(22, &[2, 5, 21]))
        ));
        assert!(close(
            num(&row, "whole"),
            perfect(probe, &at(42, &[3, 22, 25, 41]))
        ));
        // The column of the table states the same bases.
        let written: serde_json::Value = serde_json::from_str(&row["probe.modifications"]).unwrap();
        let bases: Vec<u64> = written
            .as_array()
            .unwrap()
            .iter()
            .map(|r| r["at_base"].as_u64().unwrap())
            .collect();
        assert_eq!(bases, [3, 22, 25, 41]);
    }

    // `each`: the letters of the row's own sequence.
    let modify = "modify probe(internal: [nucleotide(\"LNA\", at: each(\"T\"), of: binding)])";
    let (out, _) = go(&protocol(
        modify,
        "measure t = duplex_dg(binding, target: dna, at: hyb)",
        "",
    ));
    for row in rows(&out) {
        let binding = row["binding"].as_bytes();
        let mask: Vec<bool> = binding.iter().map(|b| *b == b'T').collect();
        assert!(close(num(&row, "t"), perfect(binding, &mask)));
    }
}

/// A part that two oligos concatenate with different LNA has no determined positions: the
/// measurement is scored as DNA and says so; the oligos themselves are not ambiguous.
#[test]
fn a_part_with_different_lna_on_two_oligos_is_reported_and_scored_as_dna() {
    let src = format!(
        "protocol lna
         targets {{ sequence one = \"{ONE}\" }}
         conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
         site = windows(literal(), length: 20 nt, step: 3 nt)
         part binding = rc(site)
         oligo probe = binding + \"{TAIL}\"
         oligo helper = \"ACGT\" + binding
         modify probe(internal: [nucleotide(\"LNA\", at: every(3, start: 6), of: binding)])
         measure shared = duplex_dg(binding, target: dna, at: hyb)
         measure own = duplex_dg(probe[1 .. 20], target: dna, at: hyb)
         emit probe, helper"
    );
    let (out, messages) = go(&src);
    let warned: Vec<&String> = messages.iter().filter(|m| m.starts_with("W00")).collect();
    assert_eq!(warned.len(), 1, "{warned:#?}");
    assert!(
        warned[0].starts_with("W0040: `duplex_dg` measures `binding` as unmodified DNA")
            && warned[0].contains("is a piece of `probe` and `helper`")
            && warned[0].contains("does not carry the same LNA in each"),
        "{}",
        warned[0]
    );
    let dna = Model::new(Spec::dna());
    let eng = dna.at(hyb()).unwrap();
    let mask = binding_mask();
    for row in rows(&out) {
        let binding = row["binding"].as_bytes();
        let plain = eng
            .evaluate_dg(&Alignment::perfect(binding).unwrap())
            .unwrap()
            .dg;
        assert_eq!(num(&row, "shared"), plain);
        // The slice of the oligo that is meant is not ambiguous.
        let lna = eng
            .evaluate_dg_lna(
                &Alignment::perfect(binding).unwrap(),
                &LnaColumns::perfect(&mask),
            )
            .unwrap()
            .dg;
        assert!(close(num(&row, "own"), lna));
    }
    let entry = thermo(&out);
    assert_eq!(
        entry["parameters"]["lna_scored_as_dna"],
        serde_json::json!({"shared": "not_placed"})
    );
    assert!(entry["parameters"]["lna"]["measures"]
        .get("shared")
        .is_none());

    // The same LNA in both: one answer, no warning.
    let both = src.replace(
        "measure shared",
        "modify helper(internal: [nucleotide(\"LNA\", at: every(3, start: 6), of: binding)])
         measure shared",
    );
    let (out, messages) = go(&both);
    assert!(
        !messages.iter().any(|m| m.starts_with("W00")),
        "{messages:#?}"
    );
    for row in rows(&out) {
        assert!(close(num(&row, "shared"), num(&row, "own")));
    }
}

/// Positions that count from before the part over a part of variable length cannot be moved
/// into it: reported, scored as DNA.
#[test]
fn positions_behind_a_variable_part_are_not_placed() {
    let src = format!(
        "protocol lna
         targets {{ sequence one = \"{ONE}\" }}
         conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
         site = windows(literal(), length: 18 nt .. 20 nt, step: 7 nt)
         part binding = rc(site)
         part tail = \"{TAIL}\"
         oligo probe = binding + tail
         modify probe(internal: [nucleotide(\"LNA\", at: every(4))])
         measure first = duplex_dg(binding, target: dna, at: hyb)
         measure second = duplex_dg(tail, target: dna, at: hyb)
         emit probe"
    );
    let (out, messages) = go(&src);
    let warned: Vec<&String> = messages.iter().filter(|m| m.starts_with("W00")).collect();
    assert_eq!(warned.len(), 1, "{warned:#?}");
    assert!(
        warned[0].starts_with("W0040: `duplex_dg` measures `tail` as unmodified DNA")
            && warned[0].contains("count from before `tail`"),
        "{}",
        warned[0]
    );
    let dna = Model::new(Spec::dna());
    let eng = dna.at(hyb()).unwrap();
    for row in rows(&out) {
        let binding = row["binding"].as_bytes();
        let mask: Vec<bool> = (0..binding.len()).map(|i| i % 4 == 0).collect();
        let lna = eng
            .evaluate_dg_lna(
                &Alignment::perfect(binding).unwrap(),
                &LnaColumns::perfect(&mask),
            )
            .unwrap()
            .dg;
        assert!(close(num(&row, "first"), lna));
        let plain = eng
            .evaluate_dg(&Alignment::perfect(TAIL.as_bytes()).unwrap())
            .unwrap()
            .dg;
        assert_eq!(num(&row, "second"), plain);
    }
}

/// `dimer_limit` scores the emitted oligos with their LNA: the pairs it removes are those
/// over the bound with the masks, and the lock names the step.
#[test]
fn dimer_limit_reads_the_lna_of_the_emitted_oligos() {
    let measures = "measure worst = dimer_dg(probe, at: hyb)";
    let select = "dimer_limit(oligos: [probe], max_bound: 0.01, at: hyb)";
    let (lna, messages) = go(&protocol(MODIFY, measures, select));
    assert!(
        !messages.iter().any(|m| m.starts_with("W00")),
        "{messages:#?}"
    );
    let (plain, _) = go(&protocol("", measures, select));
    let entry = thermo(&lna);
    assert_eq!(
        entry["parameters"]["lna"]["measures"]["dimer_limit"],
        serde_json::json!(["probe"])
    );
    assert!(thermo(&plain)["parameters"].get("lna").is_none());
    // No pair of the kept probes is over the bound when scored with the masks.
    let dna = Model::new(Spec::dna());
    let eng = dna.at(hyb()).unwrap();
    let mask = [binding_mask(), vec![false; TAIL.len()]].concat();
    let kept = rows(&lna);
    assert!(!kept.is_empty());
    for a in &kept {
        for b in &kept {
            let d = eng
                .best_duplex_lna(a["probe"].as_bytes(), b["probe"].as_bytes(), &mask, &mask)
                .unwrap();
            let theta = d.map_or(0.0, |d| {
                upl_thermo::bound_fraction(d.energy.dg, 0.0, 37.0, 2.6e-9)
            });
            assert!(theta < 0.01, "{} {}: {theta}", a["probe"], b["probe"]);
        }
    }
    // The LNA makes self-dimers stronger: the selection is not the one of the plain oligos.
    assert_ne!(
        kept.iter().map(|r| r["probe"].clone()).collect::<Vec<_>>(),
        rows(&plain)
            .iter()
            .map(|r| r["probe"].clone())
            .collect::<Vec<_>>()
    );
}

/// A protocol without LNA: the plan has no mask and serialises as it did; another modified
/// nucleotide and a spacer keep `W0026`.
#[test]
fn without_lna_nothing_is_added() {
    let measures = "measure dg = duplex_dg(binding, target: dna, at: hyb)";
    let (plain, _) = analyze(&protocol("", measures, ""));
    let json = serde_json::to_string(&plain).unwrap();
    assert!(
        !json.contains("\"lna\":") && !json.contains("lna_as_dna"),
        "{json}"
    );
    let other = "modify probe(internal: [nucleotide(\"2'-O-methyl\", at: every(3), of: binding)])";
    let (plan, messages) = analyze(&protocol(other, measures, ""));
    assert!(!serde_json::to_string(&plan).unwrap().contains("\"lna\":"));
    assert!(
        messages.iter().any(|m| m
            .starts_with("W0026: `duplex_dg` measures `binding` as unmodified DNA")
            && m.ends_with("no correction is applied")),
        "{messages:#?}"
    );
    let (with, _) = analyze(&protocol(MODIFY, measures, ""));
    assert!(serde_json::to_string(&with).unwrap().contains("\"lna\":"));
}
