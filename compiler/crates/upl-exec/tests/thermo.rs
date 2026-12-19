//! The thermodynamic measurements and `dimer_limit` (`compiler/spec/thermo.md` 11) on literal
//! targets: every value equals a direct call of `upl-thermo`, the `experiment` block gives the
//! conditions, the wash rule holds, `dimer_limit` leaves no pair over its bound, and the lock
//! records the model.

use std::collections::HashMap;
use upl_exec::{run, Options, Outcome};
use upl_thermo::{Alignment, Conditions, Model, Spec};

const ONE: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGGCTTAACGGATCCATGCAAGCTTGGCATGCAT";
const TWO: &str =
    "GGGCCCAAATTTGGGCCCAAATTTCATGCGCATGCAAGCTTGCATGCGCATGAATTCGAATTCTTGGCCAAGGCCTTAGCTAGCTAGCTAACG";
const TAIL: &str = "TTCCACTAACCATACAACTATT";

fn protocol(experiment: &str, measures: &str, select: &str) -> String {
    format!(
        "protocol thermo
         targets {{ sequence one = \"{ONE}\" sequence two = \"{TWO}\" }}
         conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
         conditions hyb_wash(temperature: 42 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %)
         {experiment}
         site = windows(literal(), length: 20 nt, step: 3 nt)
         part binding = rc(site)
         oligo probe = binding + \"{TAIL}\"
         {measures}
         select {{ {select} }}
         emit probe"
    )
}

fn go(src: &str) -> Outcome {
    let analysis = upl_check::analyze(src);
    let messages: Vec<String> = analysis
        .diagnostics
        .iter()
        .map(|d| format!("{}: {}", d.code, d.message))
        .collect();
    let protocol = analysis.protocol.unwrap_or_else(|| panic!("{messages:?}"));
    let plan = upl_plan::compile(&protocol, None).unwrap();
    let options = Options {
        threads: 2,
        ..Options::default()
    };
    run(&plan, &options).unwrap_or_else(|d| {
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

fn wash() -> Conditions {
    Conditions {
        temperature_c: 42.0,
        monovalent_m: 0.03,
        ..hyb()
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * (1.0 + b.abs())
}

const MEASURES: &str = "measure dg = duplex_dg(binding)
         measure dg_dna = duplex_dg(binding, target: dna)
         measure hp = hairpin_dg(probe)
         measure on = bound_fraction(binding)
         measure on_hyb = bound_fraction(binding, at: hyb)
         measure dimer = dimer_dg(probe)
         measure hetero = dimer_dg(binding, with: probe)";

/// Each value is the one `upl-thermo` gives for the same sequence and conditions.
#[test]
fn measurements_equal_direct_upl_thermo_calls() {
    let src = protocol(
        "experiment { target rna hybridize probe at hyb wash at hyb_wash }",
        MEASURES,
        "",
    );
    let out = go(&src);
    let all = rows(&out);
    assert!(all.len() > 40, "{}", all.len());
    let rna = Model::new(Spec::rna());
    let dna = Model::new(Spec::dna());
    let (rh, dh, dw, rw) = (
        rna.at(hyb()).unwrap(),
        dna.at(hyb()).unwrap(),
        dna.at(wash()).unwrap(),
        rna.at(wash()).unwrap(),
    );
    let theta =
        |rna_eng: &upl_thermo::Engine, dna_eng: &upl_thermo::Engine, s: &[u8], c: &Conditions| {
            let dg = rna_eng
                .evaluate_dg(&Alignment::perfect(s).unwrap())
                .unwrap()
                .dg;
            let fold = dna_eng.hairpin(s).unwrap().energy.dg.min(0.0);
            upl_thermo::bound_fraction(dg, fold, c.temperature_c, c.strand_m)
        };
    let mut differ = 0;
    for row in &all {
        let binding = row["binding"].as_bytes();
        let probe = row["probe"].as_bytes();
        let dg = rh
            .evaluate_dg(&Alignment::perfect(binding).unwrap())
            .unwrap()
            .dg;
        assert!(close(num(row, "dg"), dg), "dg {row:?}");
        let dg_dna = dh
            .evaluate_dg(&Alignment::perfect(binding).unwrap())
            .unwrap()
            .dg;
        assert!(close(num(row, "dg_dna"), dg_dna), "dg_dna {row:?}");
        differ += usize::from(dg_dna != dg);
        let hp = dh.hairpin(probe).unwrap().energy.dg.min(0.0);
        assert!(close(num(row, "hp"), hp), "hp {row:?}");
        // Wash rule: bound at the hybridisation and still at the wash.
        let at_hyb = theta(&rh, &dh, binding, &hyb());
        let at_wash = theta(&rw, &dw, binding, &wash());
        assert!(close(num(row, "on"), at_hyb.min(at_wash)), "on {row:?}");
        // A call that names its own `at:` gets no wash from the block.
        assert!(close(num(row, "on_hyb"), at_hyb), "on_hyb {row:?}");
        let self_dimer = dh
            .best_duplex(probe, probe)
            .unwrap()
            .map_or(0.0, |d| d.energy.dg.min(0.0));
        assert!(close(num(row, "dimer"), self_dimer), "dimer {row:?}");
        let hetero = dh
            .best_duplex(probe, binding)
            .unwrap()
            .map_or(0.0, |d| d.energy.dg.min(0.0));
        assert!(close(num(row, "hetero"), hetero), "hetero {row:?}");
    }
    // The target type chooses the parameter set (sums of two-decimal tables may coincide).
    assert!(differ * 10 > all.len() * 9, "{differ} of {}", all.len());
    // The wash lowers some fractions.
    assert!(all.iter().any(|r| num(r, "on") < num(r, "on_hyb") - 1e-6));
    // The lock records the model, the parameter sets and the approximations used.
    let entry = out.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo")
        .unwrap_or_else(|| panic!("{:#}", out.lock["backends"]));
    assert_eq!(entry["program"], "upl-thermo");
    let measures: Vec<&str> = entry["measures"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m.as_str().unwrap())
        .collect();
    assert_eq!(
        measures,
        ["dg", "dg_dna", "hp", "on", "on_hyb", "dimer", "hetero"]
    );
    let params = &entry["parameters"];
    assert_eq!(
        params["rna"]["sets"],
        serde_json::to_value(Spec::rna().set_ids()).unwrap()
    );
    assert_eq!(
        params["dna"]["sets"],
        serde_json::to_value(
            Spec {
                salt: upl_thermo::SaltModel::SantaLucia1998,
                ..Spec::dna()
            }
            .set_ids()
        )
        .unwrap()
    );
    assert!(params["wash"].as_str().unwrap().contains("min"));
    let used = &entry["flags_used"];
    assert_eq!(used["dg"]["function"], "duplex_dg");
    assert_eq!(used["dg"]["targets"], serde_json::json!(["rna"]));
    assert_eq!(used["hp"]["targets"], serde_json::json!(["dna"]));
    // Formamide is a linear stand-in on every duplex here.
    assert!(used["dg"]["flags"].as_array().unwrap().iter().any(|f| f
        .as_str()
        .unwrap()
        .to_lowercase()
        .contains("formamide")));
}

/// `dimer_limit` leaves no pair of kept probes (each with itself included) bound above
/// `max_bound` at both conditions, and removed some; its report has the shape of
/// `cross_hybridization`'s with the pairs evaluated.
#[test]
fn dimer_limit_leaves_no_pair_over_the_bound() {
    let src = protocol(
        "experiment { target rna hybridize probe at hyb wash at hyb_wash }",
        "measure hp = hairpin_dg(probe)",
        "dimer_limit(max_bound: 0.5 %)",
    );
    let out = go(&src);
    let report = &out.summary["optimizer"]["dimer_limit"];
    let input = report["input_units"].as_u64().unwrap();
    let output = report["output_units"].as_u64().unwrap();
    assert!(output < input, "{report:#}");
    assert_eq!(report["removed_units"].as_u64().unwrap(), input - output);
    assert_eq!(report["conflicts_after"], 0);
    assert!(report["conflicts_before"].as_u64().unwrap() > 0);
    let n = input as usize;
    assert_eq!(
        report["pairs_evaluated"].as_u64().unwrap() as usize,
        n * (n + 1) / 2,
        "{report:#}"
    );
    assert!(report["seconds"].as_f64().is_some());
    let dna = Model::new(Spec::dna());
    let (h, w) = (dna.at(hyb()).unwrap(), dna.at(wash()).unwrap());
    let bound = |eng: &upl_thermo::Engine, c: &Conditions, a: &[u8], b: &[u8]| {
        eng.best_duplex(a, b).unwrap().map_or(0.0, |d| {
            upl_thermo::bound_fraction(d.energy.dg, 0.0, c.temperature_c, c.strand_m)
        })
    };
    let kept: Vec<String> = rows(&out).iter().map(|r| r["probe"].clone()).collect();
    assert_eq!(kept.len() as u64, output);
    for (i, a) in kept.iter().enumerate() {
        for b in &kept[i..] {
            let (a, b) = (a.as_bytes(), b.as_bytes());
            let conflict = bound(&h, &hyb(), a, b) >= 0.005 && bound(&w, &wash(), a, b) >= 0.005;
            assert!(!conflict, "{} / {}", a.escape_ascii(), b.escape_ascii());
        }
    }
    let lock = out.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo")
        .unwrap();
    assert_eq!(lock["steps"], serde_json::json!(["dimer_limit"]));
}

/// Without the block, the call's own arguments; the block's values never override them.
#[test]
fn arguments_written_in_the_call_win() {
    let src = protocol(
        "",
        "measure dg = duplex_dg(binding, at: hyb_wash, target: dna)",
        "",
    );
    let out = go(&src);
    let model = Model::new(Spec::dna());
    let dna = model.at(wash()).unwrap();
    for row in rows(&out) {
        let s = row["binding"].as_bytes();
        let dg = dna.evaluate_dg(&Alignment::perfect(s).unwrap()).unwrap().dg;
        assert!(close(num(&row, "dg"), dg));
    }
    // A protocol with no thermodynamic call has no `thermo` entry in its lock.
    let plain = go(&protocol("", "measure g = gc(site)", ""));
    assert!(!plain.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .any(|b| b["backend"] == "thermo"));
}

/// The target type is inferred from the source and shown by `explain` as coming from it.
#[test]
fn experiment_defaults_are_resolved_by_the_checker() {
    let src = protocol(
        "experiment { target rna hybridize probe at hyb wash at hyb_wash }",
        "measure on = bound_fraction(binding)",
        "dimer_limit()",
    );
    let explicit = upl_check::format_explicit(&src).unwrap();
    assert!(
        explicit.contains("bound_fraction(binding, at: hyb, target: rna, wash: hyb_wash)"),
        "{explicit}"
    );
    assert!(
        explicit.contains("oligos: [probe]") && explicit.contains("max_bound: 1 %"),
        "{explicit}"
    );
    // A genome source gives `dna`; with `literal()` and no `target` the call is `E0531`.
    let genome = "protocol g reference r targets { region \"chr1:1-900\" }
        conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM)
        experiment { hybridize probe at hyb }
        site = windows(genome(), length: 30 nt)
        oligo probe = rc(site)
        measure on = bound_fraction(probe)
        emit probe";
    let explicit = upl_check::format_explicit(genome).unwrap();
    assert!(
        explicit.contains("bound_fraction(probe, at: hyb, target: dna)"),
        "{explicit}"
    );
    let literal = protocol(
        "experiment { hybridize probe at hyb }",
        "measure on = bound_fraction(binding)",
        "",
    );
    let a = upl_check::analyze(&literal);
    assert!(a.diagnostics.iter().any(|d| d.code == "E0531"));
    // Conditions without `probe` cannot give a bound fraction.
    let no_probe = literal
        .replace(
            "experiment { hybridize probe at hyb }",
            "experiment { target rna hybridize probe at hyb }",
        )
        .replace(
            "probe: 2.6 nM, formamide: 10 %)\n         conditions hyb_wash",
            "formamide: 10 %)\n         conditions hyb_wash",
        );
    let a = upl_check::analyze(&no_probe);
    assert!(
        a.diagnostics.iter().any(|d| d.code == "E0501"),
        "{:?}",
        a.diagnostics
    );
    // The block prints back in canonical form.
    let formatted = upl_check::format_explicit(&src).unwrap();
    assert!(
        formatted.contains(
            "experiment {\n  target rna\n  hybridize probe at hyb\n  wash at hyb_wash\n}"
        ),
        "{formatted}"
    );
}

#[test]
fn magnesium_salt_is_per_duplex_and_buffer() {
    let src = protocol(
        "experiment { target rna hybridize probe at hyb wash at hyb_wash }",
        &format!("{MEASURES}\nmeasure dna_on = bound_fraction(binding, target: dna)"),
        "",
    )
    .replace("sodium: 390 mM", "sodium: 50 mM, magnesium: 2 mM");
    let auto = go(&src);
    let legacy = go(&src.replace("target rna", "target rna salt_model santalucia"));
    let stages = &auto.summary["thermo"]["salt_by_stage"]["thermo"];
    assert_eq!(stages["dna_on"]["at"], "Owczarzy");
    assert_eq!(stages["dna_on"]["wash"], "SantaLucia1998");
    assert_eq!(stages["dimer"]["at"], "Owczarzy");
    assert_eq!(stages["hp"]["at"], "SantaLucia1998");
    assert_eq!(stages["dg"]["at"], "SantaLucia1998");
    assert_eq!(
        legacy.summary["thermo"]["salt_by_stage"]["thermo"]["dimer"]["at"],
        "SantaLucia1998"
    );
    let a = &rows(&auto)[0];
    let l = &rows(&legacy)[0];
    for key in ["dg", "hp", "on"] {
        assert_eq!(a[key], l[key]);
    }
    for key in ["dg_dna", "dimer"] {
        assert_ne!(a[key], l[key]);
    }
    let invalid = upl_check::analyze(&src.replace("target rna", "target rna salt_model nope"));
    assert!(invalid.diagnostics.iter().any(|d| d.code == "E0536"));
}
