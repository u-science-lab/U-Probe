//! The condition sweep (`compiler/spec/conditions.md`):
//!
//! - at a grid point, the sweep's values equal the executor's measurements (`bound_fraction`,
//!   `offtarget_load`, `hairpin_dg`) of a design run at the same conditions, with and without
//!   a wash, on the synthetic off-target reference `tests/refs/offt/`;
//! - the one recall of the sweep covers the recall of every grid point: every site the
//!   per-condition recall finds is matched by a site of the sweep at that condition (same
//!   record and strand, overlapping span) at least as stable, on random references with
//!   planted sites, seeds from the envelope (no floor) and with a floor, RNA and DNA targets;
//! - the formamide term does not change the most stable duplex (the sweep's shortcut);
//! - the result does not depend on the number of threads;
//! - with a sample, the weighted load of one probe times the target's abundance equals
//!   `offtarget_load(expression:)` (gene- and transcript-level);
//! - the copies of a target are reported and split out, counted unless asked;
//! - the wash sweep equals the design's measurements with that wash.

use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use upl_align::gtf::GeneTable;
use upl_align::index::{self, Kind};
use upl_align::native::Native;
use upl_align::tools::Tools;
use upl_exec::align::Expression;
use upl_exec::conditions::{
    self, Abundance, Criteria, Dimers, Grid, OffTargets, Settings, Stage, SweepProbe,
};
use upl_exec::offtarget::{dg_threshold, recall, Seeds};
use upl_exec::{run, Options};
use upl_thermo::{Conditions, Model, Spec, Target};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests")
}

fn genomes() -> &'static Path {
    static SETUP: OnceLock<PathBuf> = OnceLock::new();
    SETUP.get_or_init(|| {
        let dir = std::env::temp_dir().join(format!("upl-conditions-test-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("idx")).unwrap();
        let reference = root().join("refs/offt");
        let genomes = dir.join("genomes.yaml");
        std::fs::write(
            &genomes,
            format!(
                "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n  align_index: []\n",
                reference.join("offt.fa").display(),
                reference.join("offt.gtf").display(),
                dir.join("idx").display(),
            ),
        )
        .unwrap();
        let entry = reference_of(&genomes);
        index::build(&entry, Kind::NativeTranscript, &Tools::from_env(), 2).unwrap();
        genomes
    })
}

fn reference_of(genomes: &Path) -> index::Reference {
    let registry = upl_ref::Registry::load(genomes).unwrap();
    index::Reference::from_entry(registry.resolve("offt").unwrap()).unwrap()
}

const PROTOCOL: &str = r#"protocol offt
reference offt
targets { gene PARA1 gene UNIQ1 }
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM, formamide: 20 %)
conditions hyb_wash(temperature: 47 C, sodium: 75 mM, probe: 2 nM, formamide: 20 %)
sample genes(file: "refs/offt/expr_genes.tsv", ids: ["gene_id"], value: "TPM", min_value: 0)
sample tx(file: "refs/offt/expr_tx.tsv", ids: ["Name"], value: "TPM", min_value: 0, level: transcripts)
experiment { target rna hybridize probe at hyb WASH }
site = windows(mrna(transcripts: all), length: 30 nt, step: 37 nt)
oligo probe = rc(site)
measure on = bound_fraction(probe)
measure ol = offtarget_load(probe)
measure olg = offtarget_load(probe, expression: genes)
measure olt = offtarget_load(probe, expression: tx)
measure hp = hairpin_dg(probe)
emit probe
"#;

fn hyb() -> Conditions {
    Conditions {
        temperature_c: 37.0,
        monovalent_m: 0.39,
        formamide_pct: 20.0,
        strand_m: 2e-9,
        ..Default::default()
    }
}

fn wash() -> Conditions {
    Conditions {
        temperature_c: 47.0,
        monovalent_m: 0.075,
        ..hyb()
    }
}

type Row = HashMap<String, String>;

fn design(with_wash: bool) -> Vec<Row> {
    let src = PROTOCOL.replace("WASH", if with_wash { "wash at hyb_wash" } else { "" });
    let analysis = upl_check::analyze(&src);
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
    let plan = upl_plan::compile(&protocol, None).unwrap();
    let base = root();
    let options = Options {
        genomes: Some(genomes()),
        base_dir: Some(&base),
        threads: 2,
        ..Options::default()
    };
    let outcome = run(&plan, &options).unwrap_or_else(|d| panic!("{:?}", d[0].message));
    let tsv = outcome.tsv.unwrap();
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

fn grid() -> Grid {
    Grid {
        temperature: vec![32.0, 37.0, 42.0],
        formamide: vec![10.0, 20.0],
        sodium: vec![390.0],
        probe: vec![2.0],
        magnesium_m: 0.0,
        dntp_m: 0.0,
    }
}

fn settings(wash: Option<Conditions>, threads: usize) -> Settings {
    Settings {
        dna_salt: upl_thermo::SaltModel::Auto,
        target: Target::Rna,
        stage: Stage::Hybridisation,
        fixed: wash,
        min_bound: 0.01,
        seeds: Seeds::exact(12),
        criteria: Criteria::default(),
        dimers: Dimers::Whole,
        copies: None,
        // With a wash, every grid point is recalled at its own threshold.
        exact_recall: wash.is_some(),
        threads,
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6 * (1.0 + b.abs())
}

fn sweep_of(rows: &[Row], wash: Option<Conditions>, threads: usize) -> conditions::Sweep {
    let reference = reference_of(genomes());
    let native = Native::open(&reference.path(Kind::NativeTranscript)).unwrap();
    let index = native.index();
    let genes = GeneTable::read(reference.gtf.as_ref().unwrap()).unwrap();
    let gene_of = |r: u32| genes.gene_of(&index.record_name(r)).to_string();
    let own_keys = |t: &str| -> BTreeSet<String> { genes.target_keys(t) };
    let off = OffTargets {
        index,
        genome: false,
        gene_of: &gene_of,
        own_keys: &own_keys,
        exempt: &|_| false,
        abundance: None,
    };
    let probes: Vec<SweepProbe> = rows
        .iter()
        .map(|r| SweepProbe {
            name: format!("{}_{}", r["target"], r["index"]),
            target: r["target"].clone(),
            binding: r["probe"].as_bytes().to_vec(),
            oligo: r["probe"].as_bytes().to_vec(),
        })
        .collect();
    conditions::sweep(
        &probes,
        &grid(),
        Some(hyb()),
        &settings(wash, threads),
        Some(&off),
    )
    .unwrap()
}

fn compare(with_wash: bool) {
    let rows = design(with_wash);
    assert!(rows.len() > 20, "{}", rows.len());
    let wash_c = with_wash.then(wash);
    let sweep = sweep_of(&rows, wash_c, 3);
    let g = grid();
    // The grid point of the design's conditions: 37 C, 20 %.
    let at = (0..g.len())
        .find(|i| {
            let c = g.conditions(*i);
            c.temperature_c == 37.0 && c.formamide_pct == 20.0
        })
        .unwrap();
    let mut with_load = 0;
    for (point, what) in [
        (&sweep.points[at], "grid"),
        (sweep.declared.as_ref().unwrap(), "declared"),
    ] {
        for (row, p) in rows.iter().zip(&point.probes) {
            let on: f64 = row["on"].parse().unwrap();
            let ol: f64 = row["ol"].parse().unwrap();
            let hp: f64 = row["hp"].parse().unwrap();
            assert!(close(p.on, on), "{what} on {} vs {on}", p.on);
            assert!(
                close(p.off_load, ol),
                "{what} load {} vs {ol}: {}",
                p.off_load,
                row["probe"]
            );
            assert!(
                close(p.hairpin_dg, hp),
                "{what} hairpin {} vs {hp}",
                p.hairpin_dg
            );
            with_load += usize::from(ol > 0.0);
        }
    }
    assert!(with_load > 0, "no probe with an off-target load");
    // Colder hybridisation binds at least as much on target (no wash).
    if !with_wash {
        for p in 0..rows.len() {
            let on = |t: usize| sweep.points[g.point([t, 1, 0, 0])].probes[p].on;
            assert!(on(0) >= on(1) && on(1) >= on(2));
        }
    }
    // Threads do not change anything.
    let one = sweep_of(&rows, wash_c, 1);
    assert_eq!(format!("{:?}", one.points), format!("{:?}", sweep.points));
    assert_eq!(
        format!("{:?}", one.recommended),
        format!("{:?}", sweep.recommended)
    );
}

#[test]
fn sweep_equals_the_measurements() {
    compare(false);
}

#[test]
fn sweep_equals_the_measurements_with_a_wash() {
    compare(true);
}

fn probes_of(rows: &[Row]) -> Vec<SweepProbe> {
    rows.iter()
        .map(|r| SweepProbe {
            name: format!("{}_{}", r["target"], r["index"]),
            target: r["target"].clone(),
            binding: r["probe"].as_bytes().to_vec(),
            oligo: r["probe"].as_bytes().to_vec(),
        })
        .collect()
}

/// A sweep on `offt` with any grid, settings and sample (the CLI's weights: a record's
/// transcript or gene value; a target's summed over its gene keys or their transcripts).
fn sweep_with(
    probes: &[SweepProbe],
    grid: &Grid,
    declared: Option<Conditions>,
    settings: &Settings,
    sample: Option<&Expression>,
) -> Result<conditions::Sweep, conditions::SweepError> {
    let reference = reference_of(genomes());
    let native = Native::open(&reference.path(Kind::NativeTranscript)).unwrap();
    let index = native.index();
    let genes = GeneTable::read(reference.gtf.as_ref().unwrap()).unwrap();
    let gene_of = |r: u32| genes.gene_of(&index.record_name(r)).to_string();
    let own_keys = |t: &str| -> BTreeSet<String> { genes.target_keys(t) };
    let name = |key: &str| genes.names.get(key).cloned().flatten();
    let record = |r: u32| {
        let e = sample?;
        e.transcript_value(&genes.transcript_id(&index.record_name(r)))
    };
    let gene = |key: &str| sample?.value(key, name(key).as_deref());
    let target = |t: &str| -> Option<f64> {
        let e = sample?;
        let keys: Vec<String> = genes
            .target_keys(t)
            .into_iter()
            .filter(|k| genes.names.contains_key(k))
            .collect();
        let values: Vec<f64> = if e.per_transcript() {
            keys.iter()
                .flat_map(|k| genes.gene_transcripts(k))
                .filter_map(|id| e.transcript_value(id))
                .collect()
        } else {
            keys.iter().filter_map(|k| gene(k)).collect()
        };
        (!values.is_empty()).then(|| values.iter().sum())
    };
    let off = OffTargets {
        index,
        genome: false,
        gene_of: &gene_of,
        own_keys: &own_keys,
        exempt: &|_| false,
        abundance: sample.map(|e| Abundance {
            transcripts: e.per_transcript(),
            record: &record,
            gene: &gene,
            target: &target,
        }),
    };
    conditions::sweep(probes, grid, declared, settings, Some(&off))
}

fn sample(file: &str, id: &str, transcripts: bool) -> Expression {
    use upl_plan::Value;
    let mut fields = vec![
        ("file".to_string(), Value::Str(format!("refs/offt/{file}"))),
        ("ids".to_string(), Value::List(vec![Value::Str(id.into())])),
        ("value".to_string(), Value::Str("TPM".into())),
    ];
    if transcripts {
        fields.push(("level".into(), Value::Word("transcripts".into())));
    }
    Expression::load(&fields, Some(&root())).unwrap()
}

fn one_point() -> Grid {
    Grid {
        temperature: vec![37.0],
        formamide: vec![20.0],
        sodium: vec![390.0],
        probe: vec![2.0],
        magnesium_m: 0.0,
        dntp_m: 0.0,
    }
}

/// One probe per sweep: the target's weighted load times the target's abundance is the
/// probe's `offtarget_load(expression:)`, per gene and per transcript; without a sample it is
/// `offtarget_load`.
#[test]
fn expression_weights_are_the_samples_of_offtarget_load() {
    let rows = design(false);
    let genes_sample = sample("expr_genes.tsv", "gene_id", false);
    let tx_sample = sample("expr_tx.tsv", "Name", true);
    let s = settings(None, 1);
    let mut weighted = 0;
    for row in &rows {
        let probes = probes_of(std::slice::from_ref(row));
        for (e, column) in [
            (None, "ol"),
            (Some(&genes_sample), "olg"),
            (Some(&tx_sample), "olt"),
        ] {
            let sweep = sweep_with(&probes, &one_point(), None, &s, e).unwrap();
            let want: f64 = row[column].parse().unwrap();
            let t = &sweep.points[0].targets[0];
            let x = match e {
                None => 1.0,
                Some(_) => {
                    assert!(
                        sweep.notes.iter().all(|n| n.0 != "W0848"),
                        "{:?}",
                        sweep.notes
                    );
                    sweep.abundance[0].1.unwrap()
                }
            };
            assert!(
                close(t.off_load * x, want),
                "{column} {}: {} x {x} vs {want}",
                row["probe"],
                t.off_load
            );
            weighted += usize::from(e.is_some() && want > 0.0);
        }
    }
    assert!(weighted > 0, "no weighted load");
}

/// Copies are detected without `--copies` and counted; the ratios with and without them are
/// both reported, and `copies` only changes which one the criterion takes.
#[test]
fn copies_are_reported_and_counted_unless_asked() {
    let rows = design(false);
    let probes = probes_of(&rows);
    let counted = sweep_with(&probes, &grid(), Some(hyb()), &settings(None, 2), None).unwrap();
    let para: Vec<&String> = counted
        .copies
        .iter()
        .filter(|(t, _)| t == "PARA1")
        .flat_map(|(_, g)| g)
        .collect();
    assert!(!para.is_empty(), "{:?}", counted.copies);
    let mut s = settings(None, 2);
    s.copies = Some(conditions::COPY_SHARE);
    let left_out = sweep_with(&probes, &grid(), Some(hyb()), &s, None).unwrap();
    assert_eq!(counted.copies, left_out.copies);
    let mut split = 0;
    for (a, b) in counted.points.iter().zip(&left_out.points) {
        for (x, y) in a.targets.iter().zip(&b.targets) {
            assert!(close(x.off_ratio, x.off_ratio_copies));
            assert!(close(y.off_ratio, y.off_ratio_no_copies));
            assert!(close(x.off_ratio_copies, y.off_ratio_copies));
            assert!(close(x.off_ratio_no_copies, y.off_ratio_no_copies));
            assert!(x.off_ratio_no_copies <= x.off_ratio_copies + 1e-12);
            split += usize::from(x.off_ratio_no_copies < x.off_ratio_copies);
            if x.target == "UNIQ1" {
                assert!(!x.off_worst_copy);
            }
        }
        assert_eq!(a.feasible_no_copies, b.feasible);
    }
    assert!(split > 0, "the copies never decide the worst gene");
}

/// The wash sweep: the hybridisation fixed, the wash varied; at the design's wash its values
/// are the design's (one recall at the hybridisation, scored at each wash).
#[test]
fn wash_sweep_equals_the_measurements_with_that_wash() {
    let rows = design(true);
    let probes = probes_of(&rows);
    let g = Grid {
        temperature: vec![42.0, 47.0, 52.0],
        formamide: vec![10.0, 20.0],
        sodium: vec![75.0],
        probe: vec![2.0],
        magnesium_m: 0.0,
        dntp_m: 0.0,
    };
    let mut s = settings(Some(hyb()), 2);
    s.stage = Stage::Wash;
    s.exact_recall = false;
    let sweep = sweep_with(&probes, &g, Some(wash()), &s, None).unwrap();
    let at = g.point([1, 1, 0, 0]);
    let mut with_load = 0;
    for point in [&sweep.points[at], sweep.declared.as_ref().unwrap()] {
        for (row, p) in rows.iter().zip(&point.probes) {
            let on: f64 = row["on"].parse().unwrap();
            let ol: f64 = row["ol"].parse().unwrap();
            assert!(close(p.on, on), "on {} vs {on}", p.on);
            assert!(close(p.off_load, ol), "load {} vs {ol}", p.off_load);
            with_load += usize::from(ol > 0.0);
        }
    }
    assert!(with_load > 0);
    // A stricter wash strips at least as much.
    for p in 0..rows.len() {
        let on = |t: usize| sweep.points[g.point([t, 0, 0, 0])].probes[p].on;
        assert!(on(0) >= on(1) - 1e-12 && on(1) >= on(2) - 1e-12);
    }
    // Without the fixed hybridisation, or with several probe concentrations: refused.
    s.fixed = None;
    let e = sweep_with(&probes, &g, None, &s, None).unwrap_err();
    assert_eq!(e.code, conditions::BAD_MODE);
}

// ---------------------------------------------------------------------------------------------
// One recall covers every grid point.

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + (self.next() % (hi - lo + 1) as u64) as usize
    }
    fn bases(&mut self, n: usize, gc: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                let strong = self.next() % 100 < gc;
                let pick = self.next().is_multiple_of(2);
                match (strong, pick) {
                    (true, true) => b'G',
                    (true, false) => b'C',
                    (false, true) => b'A',
                    (false, false) => b'T',
                }
            })
            .collect()
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

fn mutate(rng: &mut Rng, site: &[u8]) -> Vec<u8> {
    let mut s = site.to_vec();
    if rng.next().is_multiple_of(3) {
        let len = rng.range(8.min(s.len()), s.len());
        let from = rng.range(0, s.len() - len);
        s = s[from..from + len].to_vec();
    }
    for _ in 0..rng.range(0, 4) {
        let at = rng.range(0, s.len() - 1);
        match rng.next() % 4 {
            0 | 1 => s[at] = b"ACGT"[rng.range(0, 3)],
            2 => s.insert(at, b"ACGT"[rng.range(0, 3)]),
            _ => {
                s.remove(at);
            }
        }
    }
    s
}

#[test]
fn one_recall_covers_every_grid_point() {
    let dir = std::env::temp_dir().join(format!("upl-conditions-cover-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut rng = Rng(1717);
    // The grid: temperature and sodium (energy keys), formamide and probe concentration.
    let mut conds: Vec<Conditions> = Vec::new();
    for t in [30.0, 50.0] {
        for na in [0.075, 0.39] {
            for fa in [0.0, 30.0] {
                for p in [1e-9, 2e-8] {
                    conds.push(Conditions {
                        temperature_c: t,
                        monovalent_m: na,
                        formamide_pct: fa,
                        strand_m: p,
                        ..Default::default()
                    });
                }
            }
        }
    }
    let (mut checked, mut matched_sites, mut merged) = (0usize, 0usize, 0usize);
    for case in 0..2 {
        let probes: Vec<Vec<u8>> = (0..3)
            .map(|_| {
                let n = rng.range(20, 30);
                rng.bases(n, 55)
            })
            .collect();
        let mut text = String::new();
        for i in 0..40 {
            let len = rng.range(40, 150);
            let mut r = rng.bases(len, 50);
            for _ in 0..rng.range(0, 3) {
                let p = &probes[rng.range(0, probes.len() - 1)];
                let mut site = mutate(&mut rng, &revcomp(p));
                if rng.next().is_multiple_of(3) {
                    site = revcomp(&site);
                }
                let at = rng.range(0, r.len());
                r.splice(at..at, site);
            }
            text.push_str(&format!(">r{i}\n{}\n", String::from_utf8_lossy(&r)));
        }
        let fasta = dir.join(format!("ref{case}.fa"));
        std::fs::write(&fasta, text).unwrap();
        let path = dir.join(format!("ref{case}.uplidx"));
        upl_index::build(&fasta, &path, &upl_index::BuildOptions::default()).unwrap();
        let index = upl_index::Index::open(&path).unwrap();
        for (spec, both) in [(Spec::rna(), false), (Spec::dna(), true)] {
            let model = Model::new(Spec {
                max_loop: 6,
                ..spec
            });
            // Energy keys at 0 % formamide and the loosest threshold of each.
            let mut keys: Vec<Conditions> = Vec::new();
            for c in &conds {
                let k = Conditions {
                    formamide_pct: 0.0,
                    strand_m: 1e-6,
                    ..*c
                };
                if !keys.contains(&k) {
                    keys.push(k);
                }
            }
            let engines: Vec<_> = keys.iter().map(|k| model.at(*k).unwrap()).collect();
            let key_of = |c: &Conditions| {
                keys.iter()
                    .position(|k| {
                        k.temperature_c == c.temperature_c && k.monovalent_m == c.monovalent_m
                    })
                    .unwrap()
            };
            let fa = |c: &Conditions| model.at(*c).unwrap().formamide_dg();
            for floor in [0, 10] {
                let seeds = Seeds::exact(floor);
                // One set per key at its loosest threshold, then one per condition at its
                // own threshold.
                let mut limits = vec![f64::NEG_INFINITY; keys.len()];
                for c in &conds {
                    let k = key_of(c);
                    limits[k] = limits[k].max(dg_threshold(&engines[k], 0.01, c.strand_m) - fa(c));
                }
                let mut sets: Vec<(usize, f64)> = limits.iter().copied().enumerate().collect();
                for c in &conds {
                    let k = key_of(c);
                    sets.push((k, dg_threshold(&engines[k], 0.01, c.strand_m) - fa(c)));
                }
                for probe in &probes {
                    let (swept, _) =
                        conditions::recall_grid(&index, &engines, None, &sets, probe, both, seeds);
                    for (j, c) in conds.iter().enumerate() {
                        let eng = model.at(*c).unwrap();
                        let dg_max = dg_threshold(&eng, 0.01, c.strand_m);
                        let env = eng.envelope(probe, dg_max, None).unwrap();
                        let (own, _) = recall(&index, &[&eng], probe, &env, both, seeds);
                        // The set at the condition's own threshold is that recall, site for
                        // site.
                        let exact = &swept[keys.len() + j];
                        assert_eq!(own.len(), exact.len(), "case {case} floor {floor} {c:?}");
                        for (s, x) in own.iter().zip(exact) {
                            assert_eq!((s.record, s.forward, s.start), (x.0, x.1, x.2));
                            assert!((s.dg[0] - (x.3 + fa(c))).abs() < 1e-9);
                        }
                        // The key's loosest set covers it: on every record and strand with a
                        // site, a site at least as stable.
                        let k = key_of(c);
                        for s in &own {
                            checked += 1;
                            let found = swept[k].iter().any(|&(r, fwd, _, dg0, _, _, _)| {
                                r == s.record && fwd == s.forward && dg0 + fa(c) <= s.dg[0] + 1e-9
                            });
                            assert!(found, "case {case} floor {floor} {c:?}: {s:?} not covered");
                            matched_sites += 1;
                            let same = swept[k].iter().any(|&(r, fwd, start, dg0, _, _, _)| {
                                r == s.record
                                    && fwd == s.forward
                                    && start == s.start
                                    && (dg0 + fa(c) - s.dg[0]).abs() < 1e-9
                            });
                            merged += usize::from(!same);
                        }
                    }
                }
            }
        }
    }
    eprintln!("{checked} sites, {merged} held by a more stable site of a wider window");
    assert!(checked > 200, "{checked}");
    assert_eq!(checked, matched_sites);
}

#[test]
fn formamide_does_not_change_the_best_duplex() {
    let mut rng = Rng(99);
    for spec in [Spec::rna(), Spec::dna()] {
        let model = Model::new(spec);
        for _ in 0..60 {
            let n = rng.range(18, 32);
            let probe = rng.bases(n, 50);
            let target = mutate(&mut rng, &revcomp(&probe));
            let mut flank = rng.bases(10, 50);
            flank.extend(target);
            flank.extend(rng.bases(10, 50));
            for t in [30.0, 50.0] {
                let base = Conditions {
                    temperature_c: t,
                    monovalent_m: 0.3,
                    ..Default::default()
                };
                let zero = model.at(base).unwrap().best_duplex(&flank, &probe).unwrap();
                for fa in [10.0, 35.0] {
                    let eng = model
                        .at(Conditions {
                            formamide_pct: fa,
                            ..base
                        })
                        .unwrap();
                    let with = eng.best_duplex(&flank, &probe).unwrap();
                    match (&zero, &with) {
                        (Some(a), Some(b)) => {
                            assert_eq!(a.target_span, b.target_span);
                            assert_eq!(a.probe_span, b.probe_span);
                            assert!((a.energy.dg + eng.formamide_dg() - b.energy.dg).abs() < 1e-9);
                        }
                        (None, None) => {}
                        _ => panic!("a duplex at one formamide only"),
                    }
                }
            }
        }
    }
}
