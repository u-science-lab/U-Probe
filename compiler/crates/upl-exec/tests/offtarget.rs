//! The thermodynamic off-target measurements and `offtarget_pool` (`compiler/spec/thermo.md`
//! 12) on the synthetic off-target reference `tests/refs/offt/` (paralogs by construction):
//! every value equals a direct computation with `upl-thermo` and `offtarget::recall` on the
//! same native index, `offtarget_pool` keeps no transcript over its limit and drops only what
//! it must, the lock records the recall and `summary.json` its statistics.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use upl_align::gtf::GeneTable;
use upl_align::index::{self, Kind};
use upl_align::native::Native;
use upl_align::tools::Tools;
use upl_exec::offtarget::{dg_threshold, recall, Seeds, Strands};
use upl_exec::{run, Options, Outcome};
use upl_thermo::{Conditions, Model, Spec};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// The registry of the reference and its native indexes, built once per test binary.
fn genomes() -> &'static Path {
    static SETUP: OnceLock<PathBuf> = OnceLock::new();
    SETUP.get_or_init(|| {
        let dir = std::env::temp_dir().join(format!("upl-offtarget-test-{}", std::process::id()));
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
        for kind in [Kind::NativeTranscript, Kind::NativeGenome] {
            index::build(&entry, kind, &Tools::from_env(), 2).unwrap();
        }
        genomes
    })
}

fn reference_of(genomes: &Path) -> index::Reference {
    let registry = upl_ref::Registry::load(genomes).unwrap();
    index::Reference::from_entry(registry.resolve("offt").unwrap()).unwrap()
}

const HEAD: &str = r#"protocol offt
reference offt
targets { gene PARA1 gene UNIQ1 }
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM, formamide: 20 %)
conditions hyb_wash(temperature: 47 C, sodium: 75 mM, probe: 2 nM, formamide: 20 %)
sample genes(file: "refs/offt/expr_genes.tsv", ids: ["gene_id"], value: "TPM", min_value: 0)
sample tx(file: "refs/offt/expr_tx.tsv", ids: ["Name"], value: "TPM", min_value: 0, level: transcripts)
"#;

fn analyze(src: &str) -> upl_plan::Plan {
    let analysis = upl_check::analyze(src);
    let messages: Vec<String> = analysis
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| format!("{}: {}", d.code, d.message))
        .collect();
    let protocol = analysis
        .protocol
        .unwrap_or_else(|| panic!("{messages:?}\n{src}"));
    upl_plan::compile(&protocol, None).unwrap()
}

fn go_with(src: &str, verify: Option<&upl_exec::VerifyHook>) -> Result<Outcome, String> {
    let plan = analyze(src);
    let base = root();
    let options = Options {
        genomes: Some(genomes()),
        base_dir: Some(&base),
        threads: 3,
        verify,
        ..Options::default()
    };
    run(&plan, &options).map_err(|d| {
        d.iter()
            .map(|d| format!("{}: {}", d.code, d.message))
            .collect::<Vec<_>>()
            .join("; ")
    })
}

fn go(src: &str) -> Outcome {
    go_with(src, None).unwrap_or_else(|e| panic!("{e}"))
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
        .unwrap_or_else(|_| panic!("{column}: {:?}", row.get(column)))
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6 * (1.0 + b.abs())
}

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

/// A two-column TSV (id, value) as a map.
fn table(path: &str, id: usize, value: usize) -> HashMap<String, f64> {
    std::fs::read_to_string(root().join(path))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let cells: Vec<&str> = l.split('\t').collect();
            (cells[id].to_string(), cells[value].parse().unwrap())
        })
        .collect()
}

/// One kept site, computed directly: (record name, 0-based start, dG at hyb, theta, perfect).
type Direct = (String, u64, f64, f64, bool);

/// The sites of `probe` bound at `min_bound` or more, straight from `upl-thermo` and the
/// recall (`thermo.md` 12), on the transcriptome or the genome.
fn direct_sites(probe: &[u8], genome: bool, with_wash: bool, min_bound: f64) -> Vec<Direct> {
    direct_sites_with(probe, genome, with_wash, min_bound, Seeds::exact(12))
}

/// [`direct_sites`] with the given seeds.
fn direct_sites_with(
    probe: &[u8],
    genome: bool,
    with_wash: bool,
    min_bound: f64,
    seeds: Seeds,
) -> Vec<Direct> {
    let strands = if genome {
        Strands::Both
    } else {
        Strands::Forward
    };
    direct_sites_on(probe, genome, strands, with_wash, min_bound, seeds)
}

/// The sites on the given strands of the records; the model is DNA/DNA for the genome and
/// for the reverse strands of the transcripts (first-strand cDNA), RNA/DNA otherwise.
fn direct_sites_on(
    probe: &[u8],
    genome: bool,
    strands: Strands,
    with_wash: bool,
    min_bound: f64,
    seeds: Seeds,
) -> Vec<Direct> {
    let reference = reference_of(genomes());
    let kind = if genome {
        Kind::NativeGenome
    } else {
        Kind::NativeTranscript
    };
    let native = Native::open(&reference.path(kind)).unwrap();
    let index = native.index();
    let base = if genome || strands == Strands::Reverse {
        Spec::dna()
    } else {
        Spec::rna()
    };
    let model = Model::new(Spec {
        max_loop: 6,
        ..base
    });
    let dna = Model::new(Spec::dna());
    let eng = model.at(hyb()).unwrap();
    let eng_w = model.at(wash()).unwrap();
    let dg_max = dg_threshold(&eng, min_bound, hyb().strand_m);
    let env = eng.envelope(probe, dg_max, None).unwrap();
    let engines = if with_wash {
        vec![&eng, &eng_w]
    } else {
        vec![&eng]
    };
    let (sites, _) = recall(index, &engines, probe, &env, strands, seeds);
    if strands == Strands::Reverse {
        assert!(
            sites.iter().all(|s| !s.forward),
            "cDNA sites are reverse strands"
        );
    }
    let hp = |c: Conditions| {
        dna.at(c)
            .unwrap()
            .hairpin(probe)
            .unwrap()
            .energy
            .dg
            .min(0.0)
    };
    let (hp_h, hp_w) = (hp(hyb()), hp(wash()));
    sites
        .into_iter()
        .filter_map(|s| {
            let h = hyb();
            let mut theta = upl_thermo::bound_fraction(s.dg[0], hp_h, h.temperature_c, h.strand_m);
            if with_wash {
                let w = wash();
                theta = theta.min(upl_thermo::bound_fraction(
                    s.dg[1],
                    hp_w,
                    w.temperature_c,
                    w.strand_m,
                ));
            }
            let name = if genome {
                format!(
                    "{}:{}",
                    index.record_name(s.record),
                    if s.forward { '+' } else { '-' }
                )
            } else {
                index.record_name(s.record).to_string()
            };
            (theta >= min_bound).then_some((name, s.start, s.dg[0], theta, s.perfect))
        })
        .collect()
}

/// `sum over genes of w * max over transcripts of the gene (sum theta)`, or with transcript
/// weights `sum over transcripts of w * sum theta`.
fn direct_load(
    sites: &[&Direct],
    genes: &GeneTable,
    gene_w: Option<&HashMap<String, f64>>,
    tx_w: Option<&HashMap<String, f64>>,
) -> f64 {
    let mut per_record: BTreeMap<&str, f64> = BTreeMap::new();
    for s in sites {
        *per_record.entry(&s.0).or_default() += s.3;
    }
    if let Some(w) = tx_w {
        return per_record
            .iter()
            .map(|(r, sum)| w.get(&genes.transcript_id(r)).copied().unwrap_or(0.0) * sum)
            .sum();
    }
    let mut per_gene: BTreeMap<String, f64> = BTreeMap::new();
    for (r, sum) in &per_record {
        let best = per_gene.entry(genes.gene_of(r).to_string()).or_default();
        *best = best.max(*sum);
    }
    per_gene
        .iter()
        .map(|(g, best)| gene_w.map_or(1.0, |w| w.get(g).copied().unwrap_or(0.0)) * best)
        .sum()
}

const TRANSCRIPTOME: &str = r#"experiment { target rna hybridize probes at hyb }
site = windows(mrna(transcripts: all), length: 30 nt, step: 37 nt)
oligo probe = rc(site)
measure od = offtarget_dg(probe)
measure od_all = offtarget_dg(probe, exclude: none)
measure ol = offtarget_load(probe)
measure ol_genes = offtarget_load(probe, expression: genes)
measure ol_tx = offtarget_load(probe, expression: tx)
measure sp = specificity(probe, expression: genes)
measure od_wash = offtarget_dg(probe, wash: hyb_wash)
emit probe
"#;

#[test]
fn transcriptome_values_equal_a_direct_computation() {
    let outcome = go(&format!("{HEAD}{TRANSCRIPTOME}"));
    let rows = rows(&outcome);
    assert!(rows.len() > 20, "{}", rows.len());
    let reference = reference_of(genomes());
    let genes = GeneTable::read(reference.gtf.as_ref().unwrap()).unwrap();
    let gene_w = table("refs/offt/expr_genes.tsv", 0, 2);
    let tx_w = table("refs/offt/expr_tx.tsv", 0, 2);
    let (mut with_off, mut checked) = (0, 0);
    let mut seen = BTreeSet::new();
    for row in &rows {
        let probe = row["probe"].as_bytes().to_vec();
        let target = row["target"].clone();
        if !seen.insert((probe.clone(), target.clone())) {
            continue;
        }
        let sites = direct_sites(&probe, false, false, 0.01);
        let own_keys = genes.target_keys(&target);
        let (own, off): (Vec<&Direct>, Vec<&Direct>) = sites
            .iter()
            .partition(|s| own_keys.contains(genes.gene_of(&s.0)));
        let dg = off.iter().map(|s| s.2).fold(0.0, f64::min);
        let dg_all = sites.iter().map(|s| s.2).fold(0.0, f64::min);
        assert!(close(num(row, "od"), dg), "{row:?}: {dg}");
        assert!(close(num(row, "od_all"), dg_all), "{row:?}: {dg_all}");
        let load = direct_load(&off, &genes, None, None);
        assert!(close(num(row, "ol"), load), "{row:?}: {load}");
        let load_g = direct_load(&off, &genes, Some(&gene_w), None);
        assert!(close(num(row, "ol_genes"), load_g), "{row:?}: {load_g}");
        let load_t = direct_load(&off, &genes, None, Some(&tx_w));
        assert!(close(num(row, "ol_tx"), load_t), "{row:?}: {load_t}");
        let on = direct_load(&own, &genes, Some(&gene_w), None);
        let sp = if on + load_g > 0.0 {
            on / (on + load_g)
        } else {
            0.0
        };
        assert!(close(num(row, "sp"), sp), "{row:?}: {sp}");
        // The detail: the most stable off-target sites, most stable first.
        let listed = &row["od.sites"];
        if off.is_empty() {
            assert_eq!(listed, "");
        } else {
            with_off += 1;
            let first = listed.split(", ").next().unwrap();
            let best = off.iter().min_by(|a, b| a.2.total_cmp(&b.2)).unwrap();
            assert!(
                first.ends_with(&format!(":{}:{:.2}", best.1 + 1, best.2)),
                "{first} vs {best:?}"
            );
            assert!(listed.split(", ").count() <= 5.min(off.len()));
        }
        // With the wash: no off-target site is more stable than without it.
        let washed = direct_sites(&probe, false, true, 0.01);
        let dg_w = washed
            .iter()
            .filter(|s| !own_keys.contains(genes.gene_of(&s.0)))
            .map(|s| s.2)
            .fold(0.0, f64::min);
        assert!(close(num(row, "od_wash"), dg_w), "{row:?}: {dg_w}");
        checked += 1;
    }
    assert!(checked >= 20 && with_off >= 3, "{checked} {with_off}");

    // summary.json: the recall's statistics per measurement; the lock: one recall entry.
    let stats = &outcome.summary["off_targets"]["attributes"]["ol"];
    assert_eq!(stats["method"], "thermo_recall", "{stats}");
    assert_eq!(stats["scope"], "transcriptome");
    assert_eq!(stats["seed_floor"], 12);
    assert!(stats["sequences"].as_u64().unwrap() > 0);
    assert!(stats["seed_length"]["min"].as_u64().unwrap() >= 12);
    let backends = outcome.lock["backends"].as_array().unwrap();
    let recall: Vec<_> = backends
        .iter()
        .filter(|b| b["backend"] == "thermo/recall")
        .collect();
    assert_eq!(recall.len(), 1, "{backends:?}");
    assert_eq!(recall[0]["program"], "upl-thermo");
    assert_eq!(recall[0]["max_loop"], 6);
    assert_eq!(recall[0]["seed_floor"], 12);
    assert!(
        recall[0]["index"]["transcriptome"].is_object(),
        "{}",
        recall[0]
    );
    assert_eq!(recall[0]["measures"].as_array().unwrap().len(), 7);
}

/// `target cdna`: the probe is the sense sequence, the sites are the reverse strands of the
/// transcripts (their first-strand cDNA), the model is DNA/DNA. Every value equals a direct
/// computation, and the sites are where the antisense probe finds the RNA.
#[test]
fn cdna_values_equal_a_direct_computation_on_the_reverse_strands() {
    let src = format!(
        "{HEAD}{}",
        r#"experiment { target cdna hybridize probe at hyb }
site = windows(mrna(transcripts: all), length: 30 nt, step: 37 nt)
oligo probe = site
measure od = offtarget_dg(probe)
measure od_all = offtarget_dg(probe, exclude: none)
measure ol = offtarget_load(probe)
measure ol_genes = offtarget_load(probe, expression: genes)
measure sp = specificity(probe, expression: genes)
measure od_wash = offtarget_dg(probe, wash: hyb_wash)
measure od_genome = offtarget_dg(probe, scope: genome)
measure od_dna = offtarget_dg(probe, target: dna, scope: genome)
emit probe
"#
    );
    let outcome = go(&src);
    let rows = rows(&outcome);
    assert!(rows.len() > 20, "{}", rows.len());
    let reference = reference_of(genomes());
    let genes = GeneTable::read(reference.gtf.as_ref().unwrap()).unwrap();
    let gene_w = table("refs/offt/expr_genes.tsv", 0, 2);
    let cdna = |probe: &[u8], wash: bool| {
        direct_sites_on(probe, false, Strands::Reverse, wash, 0.01, Seeds::exact(12))
    };
    let (mut with_off, mut checked, mut own_sites) = (0, 0, 0);
    let mut seen = BTreeSet::new();
    for row in &rows {
        let probe = row["probe"].as_bytes().to_vec();
        assert_eq!(row["probe"], row["site"]);
        let target = row["target"].clone();
        if !seen.insert((probe.clone(), target.clone())) {
            continue;
        }
        let sites = cdna(&probe, false);
        let own_keys = genes.target_keys(&target);
        let (own, off): (Vec<&Direct>, Vec<&Direct>) = sites
            .iter()
            .partition(|s| own_keys.contains(genes.gene_of(&s.0)));
        own_sites += own.len();
        let dg = off.iter().map(|s| s.2).fold(0.0, f64::min);
        let dg_all = sites.iter().map(|s| s.2).fold(0.0, f64::min);
        assert!(close(num(row, "od"), dg), "{row:?}: {dg}");
        assert!(close(num(row, "od_all"), dg_all), "{row:?}: {dg_all}");
        let load = direct_load(&off, &genes, None, None);
        assert!(close(num(row, "ol"), load), "{row:?}: {load}");
        let load_g = direct_load(&off, &genes, Some(&gene_w), None);
        assert!(close(num(row, "ol_genes"), load_g), "{row:?}: {load_g}");
        let on = direct_load(&own, &genes, Some(&gene_w), None);
        let sp = if on + load_g > 0.0 {
            on / (on + load_g)
        } else {
            0.0
        };
        assert!(close(num(row, "sp"), sp), "{row:?}: {sp}");
        with_off += usize::from(!off.is_empty());
        let washed = cdna(&probe, true);
        let dg_w = washed
            .iter()
            .filter(|s| !own_keys.contains(genes.gene_of(&s.0)))
            .map(|s| s.2)
            .fold(0.0, f64::min);
        assert!(close(num(row, "od_wash"), dg_w), "{row:?}: {dg_w}");
        // The designed site: on the reverse strand of the target's own transcript, at the
        // window in forward transcript coordinates (the paired span may leave an end base
        // of the window out).
        let start: u64 = row["start"].parse().unwrap();
        assert!(
            own.iter()
                .any(|s| (s.1 + 1).abs_diff(start) <= 2 && s.0.ends_with(&row["transcripts"])),
            "{row:?}: {own:?}"
        );
        // On the genome a cDNA target is searched as DNA: both strands.
        assert_eq!(row["od_genome"], row["od_dna"]);
        checked += 1;
    }
    assert!(
        checked >= 20 && with_off >= 3 && own_sites >= checked,
        "{checked} {with_off} {own_sites}"
    );
    let stats = &outcome.summary["off_targets"]["attributes"]["ol"];
    assert_eq!(stats["scope"], "transcriptome", "{stats}");
    assert_eq!(
        outcome.summary["off_targets"]["attributes"]["od_genome"]["scope"],
        "genome"
    );
    let backends = outcome.lock["backends"].as_array().unwrap();
    let recall = backends
        .iter()
        .find(|b| b["backend"] == "thermo/recall")
        .unwrap();
    assert!(recall["parameters"]["cdna"].is_string(), "{recall}");
    // The RNA protocol's entry has no such key: its lock is as it was.
    let rna = go(&format!("{HEAD}{TRANSCRIPTOME}"));
    let entry = rna.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo/recall")
        .unwrap()
        .clone();
    assert!(entry["parameters"].get("cdna").is_none(), "{entry}");
}

/// `seed: one_mismatch` and `seed_floor`: the values are those of the recall with those
/// seeds, never above the exact seeds' (more sites), and the summary says which seeds ran.
#[test]
fn one_mismatch_seeds_as_the_recall_with_them() {
    let src = format!(
        "{HEAD}experiment {{ target rna hybridize probes at hyb }}
site = windows(mrna(transcripts: all), length: 30 nt, step: 41 nt)
oligo probe = rc(site)
measure od = offtarget_dg(probe, exclude: none)
measure od_mm = offtarget_dg(probe, exclude: none, seed: one_mismatch)
measure od_mm16 = offtarget_dg(probe, exclude: none, seed: one_mismatch, seed_floor: 16 nt)
emit probe
"
    );
    let outcome = go(&src);
    let (mut checked, mut lower) = (0, 0);
    for row in rows(&outcome).iter().take(16) {
        let probe = row["probe"].as_bytes().to_vec();
        let lowest = |seeds: Seeds| {
            direct_sites_with(&probe, false, false, 0.01, seeds)
                .iter()
                .map(|s| s.2)
                .fold(0.0, f64::min)
        };
        let (exact, mm, mm16) = (num(row, "od"), num(row, "od_mm"), num(row, "od_mm16"));
        assert!(close(exact, lowest(Seeds::exact(12))), "{row:?}");
        assert!(close(mm, lowest(Seeds::one_mismatch(12))), "{row:?}");
        assert!(close(mm16, lowest(Seeds::one_mismatch(16))), "{row:?}");
        assert!(mm <= exact + 1e-9, "{row:?}");
        lower += usize::from(mm < exact - 1e-9);
        checked += 1;
    }
    assert!(checked >= 10, "{checked}");
    eprintln!("one-mismatch seeds: {checked} probes, {lower} with a more stable site");
    let stats = &outcome.summary["off_targets"]["attributes"];
    assert_eq!(stats["od"]["seed"], "exact", "{stats}");
    assert_eq!(stats["od_mm"]["seed"], "one_mismatch");
    assert_eq!(stats["od_mm"]["seed_floor"], 12);
    assert_eq!(stats["od_mm16"]["seed_floor"], 16);
    assert!(stats["od_mm16"]["seed_length"]["min"].as_u64().unwrap() >= 16);
}

#[test]
fn genome_scope_counts_further_perfect_copies_as_off_target() {
    let src = format!(
        "{HEAD}experiment {{ target dna hybridize probes at hyb }}
site = windows(mrna(transcripts: all), length: 30 nt, step: 53 nt)
oligo probe = rc(site)
measure od = offtarget_dg(probe)
measure ol = offtarget_load(probe)
measure sp = specificity(probe, scope: genome, expression: genes)
emit probe
"
    );
    // `expression` with `scope: genome` is refused by the checker (E0533).
    let analysis = upl_check::analyze(&src);
    assert!(analysis.diagnostics.iter().any(|d| d.code == "E0533"));
    let src = src.replace(
        ", scope: genome, expression: genes",
        ", expression: genes, scope: transcriptome",
    );
    let outcome = go(&src);
    let mut checked = 0;
    for row in rows(&outcome).iter().take(12) {
        let probe = row["probe"].as_bytes().to_vec();
        let sites = direct_sites(&probe, true, false, 0.01);
        let first = sites.iter().position(|s| s.4);
        let off: Vec<&Direct> = sites
            .iter()
            .enumerate()
            .filter(|(i, _)| Some(*i) != first)
            .map(|(_, s)| s)
            .collect();
        let dg = off.iter().map(|s| s.2).fold(0.0, f64::min);
        let load: f64 = off.iter().map(|s| s.3).sum();
        assert!(close(num(row, "od"), dg), "{row:?}: {dg}");
        assert!(close(num(row, "ol"), load), "{row:?}: {load}");
        if let Some(best) = off.iter().min_by(|a, b| a.2.total_cmp(&b.2)) {
            let (record, strand) = best.0.split_once(':').unwrap();
            let first = row["od.sites"].split(", ").next().unwrap().to_string();
            assert_eq!(
                first,
                format!("{record}:{}:{strand}:{:.2}", best.1 + 1, best.2)
            );
        }
        checked += 1;
    }
    assert!(checked > 5);
    let mg = go(&src.replace("sodium: 390 mM", "sodium: 390 mM, magnesium: 2 mM"));
    assert_eq!(mg.tsv, outcome.tsv);
    for name in ["od", "ol", "sp"] {
        assert_eq!(
            mg.summary["thermo"]["salt_by_stage"]["thermo/recall"][name]["at"],
            "SantaLucia1998"
        );
    }
    let stats = &outcome.summary["off_targets"]["attributes"]["od"];
    assert_eq!(stats["scope"], "genome");
    let recall = outcome.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo/recall")
        .unwrap()
        .clone();
    assert!(recall["index"]["genome"].is_object() && recall["index"]["transcriptome"].is_object());
}

/// The rows of an `offtarget_pool` run and the rows before it, by probe.
fn pool_case(pool: &str) -> (Vec<Row>, Vec<Row>, Outcome) {
    let body = |select: &str| {
        format!(
            "{HEAD}experiment {{ target rna hybridize probes at hyb }}
site = windows(mrna(transcripts: all), length: 30 nt, step: 11 nt)
oligo probe = rc(site)
measure ol = offtarget_load(probe, expression: tx)
measure od = offtarget_dg(probe)
select {{ {select} }}
emit probe
"
        )
    };
    let all = go(&body("order(od ascending)"));
    let pooled = go(&body(pool));
    (rows(&all), rows(&pooled), pooled)
}

/// Per off-target transcript, the summed theta of the given rows (all transcripts, or those
/// whose transcript weight is at least `min`).
fn transcript_loads(rows: &[&Row], min: Option<f64>) -> BTreeMap<String, f64> {
    let reference = reference_of(genomes());
    let genes = GeneTable::read(reference.gtf.as_ref().unwrap()).unwrap();
    let tx_w = table("refs/offt/expr_tx.tsv", 0, 2);
    let mut n: BTreeMap<String, f64> = BTreeMap::new();
    for row in rows {
        let own_keys = genes.target_keys(&row["target"]);
        for s in direct_sites(row["probe"].as_bytes(), false, false, 0.01) {
            if own_keys.contains(genes.gene_of(&s.0)) {
                continue;
            }
            let w = tx_w.get(&genes.transcript_id(&s.0)).copied().unwrap_or(0.0);
            if min.is_some_and(|m| w < m) {
                continue;
            }
            *n.entry(s.0.clone()).or_default() += s.3;
        }
    }
    n
}

#[test]
fn offtarget_pool_keeps_every_transcript_within_its_limit() {
    let (all, kept, outcome) = pool_case("order(od ascending) offtarget_pool(ol, max_probes: 1.5)");
    assert!(
        !kept.is_empty() && kept.len() < all.len(),
        "{} {}",
        kept.len(),
        all.len()
    );
    let kept_refs: Vec<&Row> = kept.iter().collect();
    let loads = transcript_loads(&kept_refs, None);
    assert!(loads.values().all(|n| *n <= 1.5 + 1e-9), "{loads:?}");
    // Greedy: every dropped unit, added to the units kept before it in the visiting order
    // (`od` ascending, the table's order), pushes some transcript over the limit.
    let kept_probes: BTreeSet<(&str, &str)> = kept
        .iter()
        .map(|r| (r["target"].as_str(), r["probe"].as_str()))
        .collect();
    let mut before: Vec<&Row> = Vec::new();
    for row in &all {
        if kept_probes.contains(&(row["target"].as_str(), row["probe"].as_str())) {
            before.push(row);
            continue;
        }
        let mut with = before.clone();
        with.push(row);
        let loads = transcript_loads(&with, None);
        assert!(
            loads.values().any(|n| *n > 1.5),
            "{row:?} was dropped without cause"
        );
    }
    let report = &outcome.summary["optimizer"]["offtarget_pool"];
    assert_eq!(report["input_units"].as_u64().unwrap() as usize, all.len());
    assert_eq!(
        report["output_units"].as_u64().unwrap() as usize,
        kept.len()
    );
    assert_eq!(report["max_probes"], 1.5);
    let top = report["top_transcripts"].as_array().unwrap();
    assert!(!top.is_empty() && top.len() <= 10, "{report}");
    assert!(top[0]["n"].as_f64().unwrap() <= 1.5);

    // `min_value`: only transcripts expressed at that level count, so at least as many units stay.
    let (_, kept_min, _) =
        pool_case("order(od ascending) offtarget_pool(ol, max_probes: 1.5, min_value: 10)");
    assert!(kept_min.len() >= kept.len());
    let refs: Vec<&Row> = kept_min.iter().collect();
    let loads = transcript_loads(&refs, Some(10.0));
    assert!(loads.values().all(|n| *n <= 1.5 + 1e-9), "{loads:?}");
}

#[test]
fn locked_runs_compare_the_recall_entry() {
    let src = format!("{HEAD}{TRANSCRIPTOME}");
    let first = go(&src);
    let lock = first.lock.clone();
    let verify =
        |stage: &str, current: &serde_json::Value| -> Result<(), Vec<upl_syntax::Diagnostic>> {
            if stage == "backends" && current["backends"] != lock["backends"] {
                return Err(vec![upl_syntax::Diagnostic::error(
                    "E0760",
                    upl_syntax::Span::default(),
                    format!("{} vs {}", current["backends"], lock["backends"]),
                )]);
            }
            Ok(())
        };
    let again = go_with(&src, Some(&verify)).unwrap();
    assert_eq!(again.tsv, first.tsv);
}

#[test]
fn explain_names_the_native_index() {
    let analysis = upl_check::analyze(&format!("{HEAD}{TRANSCRIPTOME}"));
    let p = analysis.protocol.unwrap();
    let facts = upl_check::explain::after_binding(&p);
    assert!(
        facts.iter().any(|f| f
            .text
            .contains("a native transcriptome index (`offtarget_dg`")),
        "{facts:?}"
    );
    let plan = upl_plan::compile(&p, None).unwrap();
    let backends: BTreeSet<&str> = plan.measures().iter().map(|m| m.backend.as_str()).collect();
    assert!(
        backends.contains("thermo/recall/transcriptome"),
        "{backends:?}"
    );
}
