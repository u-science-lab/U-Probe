//! Copies of a strand, a concentration per strand and later steps on the command line
//! (`compiler/spec/upl.md` 23.5, `compiler/spec/thermo.md` 17): the example checks, is
//! canonical and runs; the occupancy is the root of the mass balance, computed here a second
//! time from the two-strand measurements of the same run; it reduces to the excess value,
//! falls with dilution and rises with the partner; `then:` returns the lowest step; the lock
//! holds the approximations and verifies; `explain`, `plan`, `audit` and `conditions` handle
//! the new forms; and the complex example that was there before gives what it gave.

use serde_json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn examples() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples")
}

fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "uprobe-upl-complex-sites-{}-{test}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn json(p: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// The rows of a tab-separated table, by column name.
fn table(p: &Path) -> Vec<HashMap<String, String>> {
    let content = std::fs::read_to_string(p).unwrap();
    let mut lines = content.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            header
                .iter()
                .zip(l.split('\t'))
                .map(|(h, v)| (h.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

fn number(row: &HashMap<String, String>, column: &str) -> f64 {
    row[column]
        .parse()
        .unwrap_or_else(|_| panic!("{column}: `{}`", row[column]))
}

fn close(a: f64, b: f64, relative: f64) -> bool {
    (a - b).abs() <= relative * a.abs().max(b.abs())
}

/// The bound sites by bisection on the mass balance: no code shared with the compiler.
fn occupancy(sites: f64, partner: f64, kd: f64) -> f64 {
    let f = |b: f64| (sites - b) * (partner - b) - kd * b;
    let (mut lo, mut hi) = (0.0, sites.min(partner));
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi) / sites
}

const SITES_COLUMNS: [&str; 4] = ["amp_made", "amp_occupancy", "amp_intact", "washed_out"];

#[test]
fn the_example_checks_is_canonical_and_runs() {
    let demo = path(&examples().join("amplifier_complex.upl"));
    let out = run(&["check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(text(&out.stdout).contains("amplifier_complex.upl: ok, 8 warning(s)\n"));
    // Two warnings per complex measurement, and nothing else.
    let err = text(&out.stderr);
    assert_eq!(err.matches("warning[").count(), 8, "{err}");
    assert_eq!(err.matches("warning[W0035]").count(), 4, "{err}");
    assert_eq!(err.matches("warning[W0038]").count(), 4, "{err}");
    assert!(
        err.contains("is the equilibrium of 4 identical independent sites"),
        "{err}"
    );
    let out = run(&["fmt", "--check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));

    let dir = scratch("example");
    let out = run(&["run", &demo, "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(
        text(&out.stderr).contains("ok: 6 probes designed for all 2 target(s)."),
        "{}",
        text(&out.stderr)
    );
    // The complex is one of design-level oligos: its values are in the second table, on the
    // row of the first strand.
    let oligos = table(&dir.join("amplifier_complex_design_oligos.tsv"));
    let primary = oligos.iter().find(|r| r["oligo"] == "primary").unwrap();
    let made = number(primary, "amp_made");
    let theta = number(primary, "amp_occupancy");
    let intact = number(primary, "amp_intact");
    let washed = number(primary, "washed_out");
    for v in [made, theta, intact, washed] {
        assert!((0.0..=1.0).contains(&v), "{v}");
    }
    // All four sites: the occupancy of one to the fourth power.
    assert!(close(intact, theta.powi(4), 1e-12), "{intact} {theta}");
    // The lowest step decides, so nothing is higher after the later steps than as mixed;
    // and at a dilution that leaves nothing, the equilibrium is the complex fallen apart.
    assert!(intact < made, "{intact} {made}");
    assert!(washed < 1e-3, "{washed}");
    assert!(made > 0.99, "{made}");
    let secondary = oligos.iter().find(|r| r["oligo"] == "secondary").unwrap();
    for column in SITES_COLUMNS {
        assert_eq!(secondary[column], "", "{column}");
    }
}

/// One site, the amplifier with four, and everything the checks below compare, as
/// design-level oligos: every value is in one row.
const MODEL: &str = r#"protocol sites_model
targets { sequence t = "CTTGTCGCGGCTGATGAATTTGAAGCAGTGGCCGGGAGTGTGTGCTCAGGAGTTCGTCCCATGACACGATAG" }
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
conditions assembly(temperature: 22 C, sodium: 975 mM, strands: {primary: 1 uM, secondary: 4 uM})
conditions amp_step(temperature: 22 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
conditions wash_step(temperature: 37 C, sodium: 300 mM, probe: 50 nM, formamide: 20 %)
conditions amp_diluted(temperature: 22 C, sodium: 975 mM, formamide: 20 %, strands: {primary: 50 nM, secondary: 200 nM})
conditions wash_diluted(temperature: 37 C, sodium: 300 mM, formamide: 20 %, strands: {primary: 50 nM, secondary: 200 nM})
conditions warm(temperature: 45 C, sodium: 300 mM, formamide: 20 %, strands: {primary: 1 uM, secondary: 4 uM})
conditions warm_short(temperature: 45 C, sodium: 300 mM, formamide: 20 %, strands: {primary: 1 uM, secondary: 2 uM})
conditions warm_more(temperature: 45 C, sodium: 300 mM, formamide: 20 %, strands: {primary: 1 uM, secondary: 8 uM})
conditions scarce(temperature: 45 C, sodium: 300 mM, formamide: 20 %, strands: {carrier: 0.000001 nM, binder: 50 nM})
conditions excess(temperature: 45 C, sodium: 300 mM, formamide: 20 %, probe: 50 nM)
conditions equal(temperature: 45 C, sodium: 300 mM, formamide: 20 %, probe: 50 nM, strands: {carrier: 50 nM})
experiment {
  target rna
  hybridize probes at hyb
}
site = windows(literal(), length: 30 nt)
part arm = "CTCAACCTTCAACCTACA"
oligo probe = rc(site)
oligo primary per design = "GGTCAGTCATTGACCTGA" + "TT" + arm + "TT" + arm + "TT" + arm + "TT" + arm
oligo secondary per design = rc(arm) + "TT" + "CCTAATCGCATTGGACTT"
oligo carrier per design = "GGTCAGTCATTGACCTGA" + "TT" + arm
oligo binder per design = rc(arm) + "TT" + "CCTAATCGCATTGGACTT"
complex amplifier(strands: [primary, secondary * 4], helices: [pair(arm, rc(arm))],
  junction: 0 kcal/mol from "independent sites")
complex one(strands: [carrier, binder], helices: [pair(arm, rc(arm))],
  junction: 0 kcal/mol from "no junction")
measure dg_warm = duplex_dg(arm, at: warm, target: dna)
measure fold_warm = hairpin_dg(secondary, at: warm)
measure theta_warm = complex_occupancy(amplifier, at: warm)
measure whole_warm = complex_fraction(amplifier, at: warm)
measure theta_short = complex_occupancy(amplifier, at: warm_short)
measure theta_more = complex_occupancy(amplifier, at: warm_more)
measure theta_made = complex_occupancy(amplifier, at: assembly)
measure theta_amp = complex_occupancy(amplifier, at: amp_diluted)
measure theta_wash = complex_occupancy(amplifier, at: wash_diluted)
measure theta_then = complex_occupancy(amplifier, at: assembly, then: [amp_step, wash_step], dilution: 20)
measure whole_then = complex_fraction(amplifier, at: assembly, then: [amp_step, wash_step], dilution: 20)
measure theta_same = complex_occupancy(amplifier, at: warm, then: [warm])
measure d1 = complex_occupancy(amplifier, at: warm, then: [warm], dilution: 1)
measure d20 = complex_occupancy(amplifier, at: warm, then: [warm], dilution: 20)
measure d400 = complex_occupancy(amplifier, at: warm, then: [warm], dilution: 400)
measure d8000 = complex_occupancy(amplifier, at: warm, then: [warm], dilution: 8000)
measure one_scarce = complex_occupancy(one, at: scarce)
measure one_scarce_whole = complex_fraction(one, at: scarce)
measure one_excess = complex_fraction(one, at: excess)
measure one_equal = complex_fraction(one, at: equal)
emit probe
"#;

/// The row of a design-level oligo of `MODEL`, with the columns of the first probe (the
/// measurement of a part is a column of the probes).
fn model_row(test: &str, oligo: &str) -> HashMap<String, String> {
    let dir = scratch(test);
    let file = dir.join("sites_model.upl");
    std::fs::write(&file, MODEL).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir.join("out"))]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let oligos = table(&dir.join("out/sites_model_design_oligos.tsv"));
    let mut row = oligos.iter().find(|r| r["oligo"] == oligo).unwrap().clone();
    let secondary = oligos.iter().find(|r| r["oligo"] == "secondary").unwrap();
    row.insert("fold_warm".into(), secondary["fold_warm"].clone());
    let probes = table(&dir.join("out/sites_model_probes.tsv"));
    row.insert("dg_warm".into(), probes[0]["dg_warm"].clone());
    row
}

#[test]
fn the_occupancy_is_the_root_of_the_mass_balance() {
    let row = model_row("root", "primary");
    // The constant of one site from the two-strand measurements of the same run.
    let (dg, fold) = (number(&row, "dg_warm"), number(&row, "fold_warm"));
    let rt = upl_thermo::R * (45.0 + upl_thermo::KELVIN);
    let kd = ((dg - fold.min(0.0)) / rt).exp();
    let expected = occupancy(4.0 * 1e-6, 4e-6, kd);
    let theta = number(&row, "theta_warm");
    // Not at either end, so that the comparison says something.
    assert!(theta > 0.05 && theta < 0.95, "{theta}");
    assert!(close(theta, expected, 1e-9), "{theta} {expected}");
    assert!(close(number(&row, "whole_warm"), theta.powi(4), 1e-12));

    // Mass is conserved: 2 uM of secondary cannot fill more than half of 4 uM of sites.
    let short = number(&row, "theta_short");
    assert!(short <= 0.5, "{short}");
    assert!(close(short, occupancy(4e-6, 2e-6, kd), 1e-9), "{short}");
    // More of the partner fills more.
    let more = number(&row, "theta_more");
    assert!(short < theta && theta < more, "{short} {theta} {more}");
    assert!(close(more, occupancy(4e-6, 8e-6, kd), 1e-9), "{more}");
}

#[test]
fn then_returns_the_lowest_step_at_the_diluted_totals() {
    let row = model_row("then", "primary");
    // The steps one by one, the dilution written out as concentrations.
    let steps = [
        number(&row, "theta_made"),
        number(&row, "theta_amp"),
        number(&row, "theta_wash"),
    ];
    let lowest = steps.iter().copied().fold(f64::INFINITY, f64::min);
    let then = number(&row, "theta_then");
    assert!(close(then, lowest, 1e-12), "{then} {steps:?}");
    // The lowest is a later step here, not the assembly.
    assert!(lowest < steps[0], "{steps:?}");
    assert!(close(number(&row, "whole_then"), then.powi(4), 1e-12));

    // A later step at the conditions of the assembly, undiluted, changes nothing.
    assert_eq!(row["theta_same"], row["theta_warm"]);
    assert_eq!(row["d1"], row["theta_warm"]);
    // The further the dilution, the lower the occupancy.
    let by_dilution = [
        number(&row, "d1"),
        number(&row, "d20"),
        number(&row, "d400"),
        number(&row, "d8000"),
    ];
    assert!(
        by_dilution.windows(2).all(|w| w[1] < w[0]),
        "{by_dilution:?}"
    );
}

#[test]
fn with_the_partner_in_excess_it_is_the_value_of_one_concentration() {
    let row = model_row("excess", "carrier");
    // Sites at 1 fM against 50 nM of the partner: nothing is depleted, and the occupancy is
    // K c / (1 + K c), which is what the same complex gives at `probe: 50 nM` alone.
    let scarce = number(&row, "one_scarce");
    let excess = number(&row, "one_excess");
    assert!(excess > 0.01 && excess < 0.99, "{excess}");
    assert!(close(scarce, excess, 1e-6), "{scarce} {excess}");
    // One site: all sites occupied is that site occupied.
    assert_eq!(row["one_scarce_whole"], row["one_scarce"]);
    // Both at 50 nM: the partner is depleted, and less is bound.
    let equal = number(&row, "one_equal");
    assert!(equal < excess, "{equal} {excess}");
}

#[test]
fn the_lock_holds_the_approximations_and_verifies() {
    let demo = path(&examples().join("amplifier_complex.upl"));
    let dir = scratch("lock");
    assert!(run(&["run", &demo, "-o", &path(&dir)]).status.success());
    let lock = json(&dir.join("amplifier_complex.lock.json"));
    let thermo = lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["parameters"].get("complex_sites").is_some())
        .expect("a back end with the model of identical sites");
    let model = thermo["parameters"]["complex_sites"].as_str().unwrap();
    assert!(
        model.starts_with("identical independent sites, both strands finite"),
        "{model}"
    );
    assert!(model.contains("equilibrium only"), "{model}");
    assert!(model.ends_with("uncalibrated"), "{model}");
    // The states model is not what was used: the lock does not state it.
    assert!(thermo["parameters"].get("complex").is_none());
    let flags = |measure: &str| -> Vec<String> {
        thermo["flags_used"][measure]["flags"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f.as_str().unwrap().to_string())
            .collect()
    };
    for measure in SITES_COLUMNS {
        let found = flags(measure);
        for flag in [
            "complex_declared_helices",
            "complex_helix_ends_blunt",
            "complex_independent_sites",
            "complex_bridging_not_modelled",
        ] {
            assert!(found.iter().any(|f| f == flag), "{measure}: {found:?}");
        }
        // Both strands are finite: not the one concentration of the states model.
        assert!(!found.iter().any(|f| f == "complex_one_concentration"));
        assert_eq!(
            found.iter().any(|f| f == "complex_equilibrium_steps"),
            measure != "amp_made",
            "{measure}: {found:?}"
        );
    }
    assert_eq!(
        thermo["flags_used"]["amp_occupancy"]["function"],
        "complex_occupancy"
    );

    let out = run(&["lock", "verify", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let before = std::fs::read_to_string(dir.join("amplifier_complex_design_oligos.tsv")).unwrap();
    let out = run(&["run", &demo, "-o", &path(&dir), "--locked"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert_eq!(
        std::fs::read_to_string(dir.join("amplifier_complex_design_oligos.tsv")).unwrap(),
        before
    );

    // Another dilution, another concentration or another number of copies is another plan:
    // a locked run refuses each.
    let source = std::fs::read_to_string(examples().join("amplifier_complex.upl")).unwrap();
    for (from, to) in [
        ("dilution: 20\n", "dilution: 40\n"),
        ("secondary: 4 uM", "secondary: 3 uM"),
        ("then: [amp_step, probe_wash]", "then: [probe_wash]"),
    ] {
        assert!(source.contains(from), "{from}");
        let file = dir.join("amplifier_complex.upl");
        std::fs::write(&file, source.replacen(from, to, 1)).unwrap();
        let out = run(&["run", &path(&file), "-o", &path(&dir), "--locked"]);
        assert!(!out.status.success(), "{from} -> {to}");
    }
}

#[test]
fn explain_and_plan_show_the_copies_the_strands_and_the_steps() {
    let demo = path(&examples().join("amplifier_complex.upl"));
    let out = run(&["explain", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let explained = text(&out.stdout);
    for line in [
        "complex amplifier    [2 strands; 1 helices; 0 junction(s) derived]",
        "    strands: primary, secondary * 4    [written; anchor primary]",
        "    sites: 4 on primary    [derived: the paired part stands at pieces 3, 5, 7, 9 of the strand; identical and independent, one secondary on each]",
        "    junction: none    [derived: the sites are independent; the junction energy is not used]",
    ] {
        assert!(explained.contains(line), "{line}\nnot in:\n{explained}");
    }
    assert!(
        explained.contains("{primary: 1 uM, secondary: 4 uM}"),
        "{explained}"
    );
    let out = run(&["explain", &demo, "--json"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let explained: Value = serde_json::from_str(&text(&out.stdout)).unwrap();
    let complex = &explained["complexes"][0];
    assert_eq!(complex["copies"][1]["strand"], "secondary");
    assert_eq!(complex["copies"][1]["copies"], 4);
    assert_eq!(complex["sites"]["count"], 4);
    assert_eq!(complex["sites"]["adjacent"], false);

    let out = run(&["plan", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan = text(&out.stdout);
    for line in [
        // The header of a complex of identical sites: no assembly states, no junction energy.
        "complexes (identical independent sites of one helix; no junction energy, uncalibrated)",
        "    strands  primary, secondary * 4 (anchor primary)",
        "    sites    4 identical, independent, on primary",
        "    junction none: the sites are independent",
        "then: [amp_step, probe_wash], dilution: 20",
        "model: sites",
        "thermo/complex",
    ] {
        assert!(plan.contains(line), "{line}\nnot in:\n{plan}");
    }
    assert!(!plan.contains("declared assembly states"), "{plan}");
    let out = run(&["plan", &demo, "--json"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan: Value = serde_json::from_str(&text(&out.stdout)).unwrap();
    assert_eq!(plan["complexes"][0]["copies"], serde_json::json!([1, 4]));
    let serialised = plan.to_string();
    assert!(
        serialised.contains(r#"{"strand":"secondary"}"#),
        "{serialised}"
    );
}

/// A complex of a candidate's own probe, with a part that depends on the index: measured per
/// row after selection, and recomputed by `audit`.
const PER_CANDIDATE: &str = r#"protocol per_candidate
targets { sequence t = "CTTGTCGCGGCTGATGAATTTGAAGCAGTGGCCGGGAGTGTGTGCTCAGGAGTTCGTCCCATGACACGATAGAGAGAGAACATCCTGTTGGGCTTAATGATATAGAATTCCCTCGC" with tags A }
table tags(t: seq[3]) {
  A = [["CTCAACCTTCAACCTACA", "GGTCAGTCATTGACCTGA", "CCTAATCGCATTGGACTT"]]
}
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
conditions readout(temperature: 37 C, sodium: 300 mM, formamide: 30 %, strands: {probe: 2 nM, reader: 10 nM})
conditions rinse(temperature: 37 C, sodium: 300 mM, formamide: 30 %)
experiment {
  target rna
  hybridize probes at hyb
}
site = windows(literal(), length: 16 nt)
part tag = cycle(tags.t, index)
oligo probe = tag + "T" + rc(site) + "T" + tag
oligo reader = rc(tag)
complex read(strands: [probe, reader * 2], helices: [pair(tag, rc(tag))],
  junction: 0 kcal/mol from "sites 18 nt apart")
measure lit = complex_occupancy(read, at: readout)
measure both = complex_fraction(read, at: readout, then: [rinse], dilution: 3)
select {
  spacing(2 nt)
  take_evenly(6)
}
emit probe, reader
"#;

#[test]
fn a_complex_of_the_candidate_is_measured_per_row_and_audited() {
    let dir = scratch("candidate");
    let file = dir.join("per_candidate.upl");
    std::fs::write(&file, PER_CANDIDATE).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir.join("out"))]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let probes = dir.join("out/per_candidate_probes.tsv");
    let rows = table(&probes);
    assert_eq!(rows.len(), 6);
    // The tag changes with the index: so does the value, and the same tag gives the same.
    let lit: Vec<&str> = rows.iter().map(|r| r["lit"].as_str()).collect();
    assert_eq!(lit[0], lit[3]);
    assert_eq!(lit[1], lit[4]);
    assert_ne!(lit[0], lit[1]);
    for r in &rows {
        let (lit, both) = (number(r, "lit"), number(r, "both"));
        assert!(lit > 0.0 && lit <= 1.0, "{lit}");
        assert!(both <= lit * lit * (1.0 + 1e-12), "{both} {lit}");
    }
    // The optimiser changes no value.
    let out = run(&[
        "run",
        &path(&file),
        "-o",
        &path(&dir.join("plain")),
        "--no-opt",
    ]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert_eq!(
        std::fs::read_to_string(dir.join("plain/per_candidate_probes.tsv")).unwrap(),
        std::fs::read_to_string(&probes).unwrap()
    );

    let out = run(&[
        "audit",
        &path(&probes),
        "-p",
        &path(&file),
        "-o",
        &path(&dir.join("aud")),
    ]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let audited = table(&dir.join("aud/per_candidate_audit_probes.tsv"));
    assert_eq!(rows.len(), audited.len());
    for (a, b) in rows.iter().zip(&audited) {
        for column in ["lit", "both"] {
            assert_eq!(a[column], b[column], "{column}");
        }
    }

    // `conditions` sweeps neither the complexes nor the concentrations per strand, and
    // says both.
    let out = run(&[
        "conditions",
        &path(&probes),
        "--protocol",
        &path(&file),
        "-o",
        &path(&dir.join("cond")),
    ]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let err = text(&out.stderr) + &text(&out.stdout);
    assert!(
        err.contains(
            "warning[W0037]: `conditions` does not sweep the complex measurements of the \
             protocol (lit, both)"
        ),
        "{err}"
    );
    assert!(
        err.contains("warning[W0039]: `conditions` ignores `strands:` of the conditions readout"),
        "{err}"
    );
    // A protocol without `strands:` draws no such note.
    let plain = path(&examples().join("three_way_junction.upl"));
    let out = run(&[
        "conditions",
        &path(&probes),
        "--protocol",
        &plain,
        "-o",
        &path(&dir.join("c2")),
    ]);
    assert!(!(text(&out.stderr) + &text(&out.stdout)).contains("W0039"));
}

/// The complex example that was there before this feature: its plan and every value of its
/// complex measurements, as the compiler gave them before copies, `strands:` and `then:`
/// existed (taken from a build of the commit before).
#[test]
fn the_earlier_complex_example_gives_what_it_gave() {
    let demo = path(&examples().join("three_way_junction.upl"));
    let out = run(&["plan", &demo, "--json"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan: Value = serde_json::from_str(&text(&out.stdout)).unwrap();
    assert_eq!(
        plan["sha256"],
        "7f4b219cb4bd630b7a88ef3d743981f62fd0f73c768e8e9fe38d6a1229a9b881"
    );
    let dir = scratch("earlier");
    let out = run(&["run", &demo, "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let columns = [
        "closed",
        "pair_alone",
        "assembled",
        "leak",
        "leak_strained",
        "docked_dg",
    ];
    let expected = [
        [
            "0.9999999999998801",
            "0.01772759733783904",
            "0.9999957102919783",
            "0.9999869064718977",
            "0.9978248788015609",
            "-94.28247780211706",
        ],
        [
            "0.9999999999999916",
            "0.023975145574549966",
            "0.9999957102919783",
            "0.9999900014141174",
            "0.9983381670707937",
            "-88.49884085225409",
        ],
        [
            "0.9999999996391342",
            "0.0048708835393653825",
            "0.9999957102919783",
            "0.9998571800601604",
            "0.9767720510769653",
            "-79.90396740392262",
        ],
        [
            "0.9999999999999971",
            "0.006204715984540557",
            "0.9999957102919783",
            "0.9997035967852308",
            "0.9529614682083026",
            "-89.63255034765956",
        ],
        [
            "0.9999999999796314",
            "0.0004665406702206813",
            "0.9999957102919783",
            "0.9767474367752537",
            "0.20147945927654673",
            "-84.01891178567341",
        ],
        [
            "0.9999999999995699",
            "0.0025512975648984844",
            "0.9999957102919783",
            "0.9992348146977614",
            "0.8869282041519618",
            "-85.75247618999389",
        ],
    ];
    let rows = table(&dir.join("three_way_junction_probes.tsv"));
    assert_eq!(rows.len(), expected.len());
    for (row, values) in rows.iter().zip(expected) {
        for (column, value) in columns.iter().zip(values) {
            assert_eq!(row[*column], value, "{column}");
        }
    }
    // Its lock states the states model and none of the flags of identical sites.
    let lock = std::fs::read_to_string(dir.join("three_way_junction.lock.json")).unwrap();
    assert!(lock.contains("partition function over the declared assembly states"));
    for absent in [
        "complex_sites",
        "complex_independent_sites",
        "complex_equilibrium_steps",
        "complex_bridging_not_modelled",
    ] {
        assert!(!lock.contains(absent), "{absent}");
    }
}
