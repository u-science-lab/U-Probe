//! Runs that do not need the Python reference: exact decimals at the kernels, external
//! measurements and steps through the demo plugin, what cannot run yet, output files.

use std::path::PathBuf;
use upl_exec::{run, Options, Status};
use upl_plan::{Plan, Value};
use upl_plugin::Registry;

fn plan(src: &str, optimise: bool) -> Plan {
    let analysis = upl_check::analyze(src);
    let protocol = analysis.protocol.unwrap_or_else(|| {
        panic!(
            "the protocol does not check: {:?}",
            analysis
                .diagnostics
                .iter()
                .map(|d| format!("{} {}", d.code, d.message))
                .collect::<Vec<_>>()
        )
    });
    let passes: Option<&[&str]> = if optimise { None } else { Some(&[]) };
    upl_plan::compile(&protocol, passes).unwrap()
}

const TARGET: &str =
    "ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGGTTCACGGATTCAGGCATCAAGCTT";

fn protocol(conditions: &str) -> String {
    format!(
        "protocol decimals reference none
         targets {{ sequence t = \"{TARGET}\" }}
         conditions hyb({conditions})
         site = windows(literal(), length: 30 nt)
         oligo probe = rc(site)
         measure t = tm(probe, at: hyb)
         emit probe"
    )
}

fn kernel_conditions(conditions: &str) -> upl_seq::Conditions {
    let plan = plan(&protocol(conditions), true);
    let measure = plan
        .measures()
        .into_iter()
        .find(|m| m.function == "tm")
        .unwrap();
    upl_exec::eval::kernel_conditions(measure.conditions()).unwrap()
}

#[test]
fn decimals_reach_the_kernels_exactly() {
    // A base value cannot carry these by multiplication: 0.07 * 100 is one unit in the
    // last place above 7.
    assert_ne!(0.07_f64 * 100.0, 7.0);
    let c = kernel_conditions("sodium: 390 mM, probe: 2.6 nM, formamide: 7 %");
    assert_eq!(c.formamide_pct, 7.0);
    assert_eq!(c.probe_nm, 2.6);
    assert_eq!(c.sodium_mm, 390.0);
    assert_eq!((c.magnesium_mm, c.dntp_mm), (0.0, 0.0));
    // The same conditions written in other units, and the fraction written as a number.
    let c = kernel_conditions(
        "sodium: 0.39 M, probe: 0.0026 uM, formamide: 0.07, magnesium: 1500 uM, dntp: 0.6 mM",
    );
    assert_eq!(c.formamide_pct, 7.0);
    assert_eq!(c.probe_nm, 2.6);
    assert_eq!(c.sodium_mm, 390.0);
    assert_eq!(c.magnesium_mm, 1.5);
    assert_eq!(c.dntp_mm, 0.6);
    for (written, pct) in [
        ("0.3", 30.0),
        ("0.55", 55.0),
        ("29 %", 29.0),
        ("57.5 %", 57.5),
    ] {
        let c = kernel_conditions(&format!(
            "sodium: 300 mM, probe: 5 nM, formamide: {written}"
        ));
        assert_eq!(c.formamide_pct, pct, "formamide: {written}");
    }
    // The plan carries the decimal as written next to the base value.
    let plan = plan(
        &protocol("sodium: 390 mM, probe: 2.6 nM, formamide: 7 %"),
        true,
    );
    let measure = plan
        .measures()
        .into_iter()
        .find(|m| m.function == "tm")
        .unwrap();
    let Some(Value::Record { fields, .. }) = measure.conditions() else {
        panic!("no conditions")
    };
    let field = |name: &str| &fields.iter().find(|(n, _)| n == name).unwrap().1;
    assert_eq!(
        field("formamide"),
        &Value::Float {
            value: 0.07,
            exact: Some(upl_plan::Exact::new("7", Some("%")))
        }
    );
    assert_eq!(field("probe").number_in(Some("nM")), Some(2.6));
    assert_eq!(field("probe").number_in(Some("uM")), Some(0.0026));
    assert_eq!(field("probe").number(), Some(2.6e-9));
    // And the Tm is the one of the kernel at exactly those conditions.
    let outcome = run(&plan, &Options::default()).unwrap();
    let table = outcome.tsv.unwrap();
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let row: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let cell = |name: &str| row[header.iter().position(|h| *h == name).unwrap()];
    let expected = upl_seq::tm(
        cell("probe").as_bytes(),
        upl_seq::TmMethod::from_name("primer3").unwrap(),
        &upl_seq::Conditions {
            sodium_mm: 390.0,
            magnesium_mm: 0.0,
            dntp_mm: 0.0,
            probe_nm: 2.6,
            formamide_pct: 7.0,
        },
    );
    assert_eq!(cell("t").parse::<f64>().unwrap(), expected);
}

#[test]
fn what_cannot_run_is_reported_before_any_work() {
    // One diagnostic per unsupported node, each naming the node and what is missing.
    let src = std::fs::read_to_string(
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/smfish_stellaris.upl"),
    )
    .unwrap();
    let diagnostics = run(&plan(&src, true), &Options::default()).unwrap_err();
    let codes: Vec<&str> = diagnostics.iter().map(|d| d.code).collect();
    // Reference-backed sources and the aligner-based measurements of the example run
    // (`tests/reference.rs`, `tests/align.rs`); without a registry the binding stops first.
    assert_eq!(codes, ["E0600"], "{codes:?}");
    // The plan as lowered repeats every measurement in `finalize`: still one diagnostic.
    let lowered = run(&plan(&src, false), &Options::default()).unwrap_err();
    assert_eq!(lowered.len(), diagnostics.len());

    let literal = format!(
        "protocol p reference none targets {{ sequence t = \"{TARGET}\" }}
         conditions hyb(temperature: 37 C, sodium: 300 mM, probe: 5 nM)
         site = windows(literal(), length: 25 nt)
         oligo probe = rc(site)
         measure f = fold(probe, at: hyb)
         measure k = kmer_count(site, k: 15 nt)
         require f <= 5 kcal/mol
         require k <= 3
         emit probe"
    );
    let diagnostics = run(&plan(&literal, true), &Options::default()).unwrap_err();
    let text: Vec<String> = diagnostics
        .iter()
        .map(|d| format!("{} {}", d.code, d.message))
        .collect();
    // `fold` runs through RNAfold (bound later, `E0750` when missing); an alignment
    // measurement without a reference cannot run at all.
    assert_eq!(diagnostics.len(), 1, "{text:?}");
    assert!(
        text[0].starts_with("E0741") && text[0].contains("`k` (`kmer_count`)"),
        "{text:?}"
    );
}

#[test]
fn statuses_exit_codes_and_files() {
    let base = |window: usize, floor: &str| {
        format!(
            "protocol edge_case reference none
             targets {{ sequence a = \"{TARGET}\" sequence b = \"ACGTACGTACGT\" }}
             site = windows(literal(), length: {window} nt)
             oligo probe = rc(site)
             measure g = gc(site)
             require g >= {floor}
             select {{ spacing(0 nt) take_evenly(5) }}
             emit probe"
        )
    };
    let dir = std::env::temp_dir().join(format!("upl-exec-files-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    // Probes for `a`, none for the short target `b`: partial, exit 0.
    let Ok(src) = std::panic::catch_unwind(|| plan(&base(30, "0.3"), true)) else {
        panic!("the protocol does not compile")
    };
    let outcome = run(&src, &Options::default()).unwrap();
    assert_eq!(outcome.status, Status::Partial);
    assert_eq!(outcome.status.exit_code(), 0);
    assert_eq!(outcome.tsv_name(), "edge_case_probes.tsv");
    let written = outcome.write(&dir).unwrap();
    assert_eq!(written.len(), 3);
    assert!(dir.join("edge_case_probes.tsv").exists());
    assert!(dir.join("edge_case.lock.json").exists());
    let summary = &outcome.summary;
    assert_eq!(summary["schema_version"], 1);
    assert_eq!(summary["status"], "partial");
    assert_eq!(summary["targets"]["b"]["candidate_windows"], 0);
    assert_eq!(summary["targets"]["a"]["requested_probes"], 5);
    let codes: Vec<&str> = summary["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|w| w["code"].as_str().unwrap())
        .collect();
    assert_eq!(
        codes,
        [
            "no_candidate_windows",
            "targets_without_probes",
            "fewer_probes_than_requested"
        ]
    );
    let stages: Vec<&str> = summary["stages"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s["stage"].as_str().unwrap())
        .collect();
    assert_eq!(stages, ["Filters", "Remove overlap", "Equal spacing"]);
    // The same output twice: no time stamps, no machine paths.
    let again = run(&src, &Options::default()).unwrap();
    assert_eq!(again.tsv, outcome.tsv);
    assert_eq!(again.summary_text(), outcome.summary_text());
    // No candidate survives: exit 3, no table, and the table of the earlier run is removed.
    let outcome = run(&plan(&base(30, "0.99"), true), &Options::default()).unwrap();
    assert_eq!(outcome.status, Status::NoProbes);
    assert_eq!(outcome.status.exit_code(), 3);
    assert!(outcome.tsv.is_none());
    outcome.write(&dir).unwrap();
    assert!(!dir.join("edge_case_probes.tsv").exists());
    assert!(dir.join("summary.json").exists());
    // No window at all: the 0.7.0 status of that case.
    let outcome = run(&plan(&base(200, "0.3"), true), &Options::default()).unwrap();
    assert_eq!(outcome.summary["status"], "no_target_sequences");
    assert_eq!(outcome.status.exit_code(), 3);
    let _ = std::fs::remove_dir_all(&dir);
}

fn python3() -> bool {
    let found = std::env::var_os("PATH")
        .is_some_and(|path| std::env::split_paths(&path).any(|dir| dir.join("python3").is_file()));
    if !found {
        println!("skipped: python3 not found");
    }
    found
}

/// `compiler/examples/extern_demo.upl` on literal targets. The first target ends in a run
/// without G or C, where `gc_skew` fails.
fn extern_demo(on_error: &str) -> String {
    format!(
        "protocol extern_demo \"Single oligos scored and thinned by the demo plugin\"
extern demo {{
  measure gc_skew(s: seq) -> float
  measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C
  measure pair_score(a: seq, b: seq, window: nt = 2 nt) -> int heavy
  step    thin(by: measure, keep_every: int, seed: int)
}}
reference none
targets {{
  sequence first = \"{TARGET}{TARGET}ATATTATAATTATATATTAATATATTATAATATATATTATAATTATATATTAAT\" with panel abundant
  sequence second = \"GGATCCAAGGTTCACGGATTCAGGCATCAAGCTTATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCGATCGGCTAGCTAGGCTTAGGCAT\" with panel rare
}}
table panel(count: int, min_tm: C, binding: int) {{
  abundant = [6, 80, 30]
  rare = [4, 95.5, 36]
}}
conditions hyb(temperature: 37 C, sodium: 0.39 M, probe: 2.6 nM, formamide: 10 %)
site = windows(literal(), length: 40 nt, parts: [left 20 nt, right 20 nt])
part binding = rc(site)[1 .. panel.binding]
oligo probe = binding + \"TTTT\"
measure skew = demo.gc_skew(site{on_error})
measure tm_est = demo.toy_tm(binding, at: hyb, model: salt)
measure hairpin = demo.pair_score(site.left, site.right, window: 3 nt, on_error: fail)
require skew in -0.3 .. 0.3
require tm_est >= panel.min_tm
require hairpin <= 12
select {{
  spacing(2 nt)
  demo.thin(by: tm_est, keep_every: 2, seed: 7)
  take_evenly(panel.count)
}}
emit probe"
    )
}

struct Config(PathBuf);

impl Config {
    fn new(test: &str) -> Config {
        let dir = std::env::temp_dir().join(format!("upl-exec-{}-{test}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Config(dir)
    }
    fn registry(&self) -> Registry {
        let script = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../python/examples/demo_plugin.py")
            .canonicalize()
            .unwrap();
        let mut registry = Registry::load_from(&self.0).unwrap();
        registry
            .add("demo", "python3", &[script.display().to_string()], None)
            .unwrap();
        registry.save().unwrap();
        Registry::load_from(&self.0).unwrap()
    }
}

impl Drop for Config {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn external_measurements_and_step_run_through_the_demo_plugin() {
    if !python3() {
        return;
    }
    let config = Config::new("demo");
    let registry = config.registry();
    let src = extern_demo("");
    let go = |optimise: bool, batch_size: usize| {
        let options = Options {
            registry: Some(&registry),
            batch_size,
            ..Options::default()
        };
        run(&plan(&src, optimise), &options).unwrap_or_else(|d| {
            panic!(
                "{:?}",
                d.iter().map(|d| d.message.clone()).collect::<Vec<_>>()
            )
        })
    };
    let optimised = go(true, 0);
    assert!(
        matches!(optimised.status, Status::Ok | Status::Partial),
        "{:#}",
        optimised.summary
    );
    // Optimised and unoptimised plans, and small batches, give the same table.
    let literal = go(false, 0);
    let small = go(true, 7);
    assert_eq!(optimised.tsv, literal.tsv);
    assert_eq!(optimised.tsv, small.tsv);

    let table = optimised.tsv.clone().unwrap();
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    let col = |name: &str| header.iter().position(|h| *h == name).unwrap();
    assert!(!rows.is_empty());
    for row in &rows {
        // Units: the plugin received `sodium_mM: 390` (written `0.39 M`) and answered in C.
        let binding = row[col("binding")];
        let gc = binding.bytes().filter(|b| matches!(b, b'G' | b'C')).count() as f64;
        let at = binding.len() as f64 - gc;
        let expected = 2.0 * at + 4.0 * gc + 16.6 * (390.0_f64 / 1000.0).log10();
        let tm: f64 = row[col("tm_est")].parse().unwrap();
        assert!((tm - expected).abs() < 1e-9, "{tm} {expected}");
        // The per-target parameters: binding length and Tm floor of the target's row.
        let (length, floor) = if row[col("target")] == "first" {
            (30, 80.0)
        } else {
            (36, 95.5)
        };
        assert_eq!(binding.len(), length);
        assert!(tm >= floor);
        assert_eq!(row[col("probe")], format!("{binding}TTTT"));
        let skew: f64 = row[col("skew")].parse().unwrap();
        assert!((-0.3..=0.3).contains(&skew));
        assert!(row[col("hairpin")].parse::<i64>().unwrap() <= 12);
    }
    // The external step ran and removed candidates.
    let steps = optimised.summary["stages"].as_array().unwrap();
    let thin = steps.iter().find(|s| s["stage"] == "demo.thin").unwrap();
    assert!(thin["removed"].as_u64().unwrap() > 0, "{thin}");
    // `on_error: drop` (the default): the AT-only windows of `first` have no skew and are
    // removed at the measurement, with one note.
    let note = optimised
        .notes
        .iter()
        .find(|d| d.code == upl_exec::NOTE_DROPPED)
        .expect("a note for the dropped candidates");
    assert!(
        note.message.contains("no G or C in sequence"),
        "{}",
        note.message
    );
    let execution = optimised.summary["execution"]["steps"].as_array().unwrap();
    let dropped = execution
        .iter()
        .find(|s| s["step"] == "measure" && s["detail"][0] == "skew")
        .unwrap();
    assert!(dropped["removed"].as_u64().unwrap() >= 10, "{dropped}");

    // `on_error: fail`: the same failure stops the run; summary.json says where.
    let failing = extern_demo(", on_error: fail");
    let options = Options {
        registry: Some(&registry),
        ..Options::default()
    };
    let outcome = run(&plan(&failing, true), &options).unwrap();
    assert_eq!(outcome.status, Status::Error);
    assert_eq!(outcome.status.exit_code(), 1);
    assert!(outcome.tsv.is_none());
    let error = outcome.summary["error"].as_str().unwrap();
    assert!(
        error.starts_with("E0745") && error.contains("no G or C"),
        "{error}"
    );
    assert_eq!(outcome.summary["stopped_at"], "measure `skew`");
}

#[test]
fn an_unregistered_plugin_is_a_binding_error_before_any_work() {
    let config = Config::new("empty");
    let registry = Registry::load_from(&config.0).unwrap();
    let options = Options {
        registry: Some(&registry),
        ..Options::default()
    };
    let diagnostics = run(&plan(&extern_demo(""), true), &options).unwrap_err();
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0].code, "E0720");
    assert!(diagnostics[0]
        .message
        .contains("uprobe-upl plugin add demo"));
}

/// A 30-mer twice in the target: `spacing` keeps it once and the table lists both sites;
/// `spacing(overlap: o)` keeps windows that share up to `o` nt.
#[test]
fn multi_site_units_and_overlapping_spacing() {
    let unit = "GATTACAGGCTTCAGGATCCAAGTTCAGGC";
    let target = format!("{unit}TTGACCTAGGAATCGGATCATGCAT{unit}CCATGACGTTGCAAGTC");
    let src = |step: &str| {
        format!(
            "protocol rep reference none
             targets {{ sequence t = \"{target}\" }}
             site = windows(literal(), length: 30 nt)
             oligo probe = rc(site)
             select {{ {step} }}
             emit probe"
        )
    };
    let table = run(&plan(&src("spacing(0 nt)"), true), &Options::default())
        .unwrap()
        .tsv
        .unwrap();
    let header: Vec<&str> = table.lines().next().unwrap().split('\t').collect();
    assert_eq!(header[header.len() - 2..], ["n_sites", "sites"]);
    assert!(table.contains("\t2\t1-30;56-85\n"), "{table}");
    assert!(table
        .lines()
        .skip(1)
        .all(|l| l.split('\t').count() == header.len()));

    let starts = |table: &str| -> Vec<i64> {
        let header: Vec<&str> = table.lines().next().unwrap().split('\t').collect();
        let at = header.iter().position(|h| *h == "start").unwrap();
        table
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(at).unwrap().parse().unwrap())
            .collect()
    };
    // An overlap of 10 nt: the second window starts 20 nt after the first.
    let overlapped = run(
        &plan(&src("spacing(overlap: 10 nt)"), true),
        &Options::default(),
    )
    .unwrap()
    .tsv
    .unwrap();
    let kept = starts(&overlapped);
    assert!(kept.len() > starts(&table).len(), "{overlapped}");
    assert_eq!(kept[0..2], [1, 21]);
}
