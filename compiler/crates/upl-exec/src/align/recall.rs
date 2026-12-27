//! The thermodynamic off-target measurements `offtarget_dg`, `offtarget_load`,
//! `specificity` and the select step `offtarget_pool` (`compiler/spec/thermo.md` 12): every
//! site of the transcriptome or genome that a probe binds at or above `min_bound`, found by
//! [`crate::offtarget::recall`] on the native FM-index of the scope.
//!
//! **Sites.** For one probe sequence `s` at the hybridisation conditions `at` (and the wash
//! conditions `wash` when given), on the nearest-neighbour model of the target type with
//! loops of at most [`OFFTARGET_MAX_LOOP`] unpaired bases:
//!
//! - `dg_max = dg_threshold(hyb, min_bound, probe)`: the free energy at which a site with no
//!   probe hairpin is bound to `min_bound`; a probe hairpin only lowers the bound fraction,
//!   so no site bound at `min_bound` or more lies above it;
//! - the envelope of `s` at `dg_max` and the recall with seeds of at least `seed_floor`
//!   bases (default [`SEED_FLOOR`]), exact (`seed: exact`, the default) or with at most one
//!   substitution (`seed: one_mismatch`), on both strands of the genome for `scope: genome`,
//!   the forward strands of the transcripts otherwise; with `target: cdna` on the
//!   transcriptome, the reverse strands of the transcripts (their first-strand cDNA) with the
//!   DNA/DNA model;
//! - per site `theta = bound_fraction(dG_hyb, min(hairpin_hyb, 0), T_hyb, P_hyb)`, the probe's
//!   DNA hairpin as competitor; with a wash, `min(theta, bound_fraction(dG_wash, ...))` at
//!   the wash conditions;
//! - the sites with `theta >= min_bound` are kept.
//!
//! The sites are computed once per distinct sequence and parameters (conditions, wash,
//! target type, scope, `min_bound`), over the run's threads, and kept for later measurements
//! and `offtarget_pool`.
//!
//! **Own and off-target sites** (per row, from its target): on the transcriptome, a site is
//! the row's own when the gene of its transcript is one of the target's gene keys; on the
//! genome, the first perfect full-length site (record, strand, start order) is the designed
//! locus, further perfect copies are off-target. `exclude: none` makes every site off-target.
//!
//! **Load** of a set of sites: on the transcriptome without a sample or with a gene-level
//! one, `sum over genes g of w_g * max over transcripts t of g of (sum of theta on t)`; with a
//! transcript-level sample `sum over transcripts t of w_t * (sum of theta on t)`. `w` is the
//! sample's value (0 for an identifier the sample does not list), 1 without a sample. On the
//! genome, the sum of theta.
//!
//! - `offtarget_dg`: the lowest `dG_hyb` of the off-target sites kept; 0 when there is none.
//!   Detail `.sites`: the five most stable off-target sites, `GENE:transcript:start:dG`
//!   (transcriptome) or `record:start:+|-:dG` (genome), start 1-based, dG with two decimals.
//! - `offtarget_load`: the load of the off-target sites.
//! - `specificity`: `on / (on + off)`, the loads of the own and the off-target sites; 0 when
//!   both are 0.
//!
//! A sequence with a letter outside `ACGT` has no value (NaN: fails every requirement).

use super::{arg, word, Context, Expression, Used};
use crate::eval;
use crate::offtarget::{dg_threshold, recall as recall_sites, Seeds, Strands, Work};
use crate::select::Kept;
use crate::table::{Cells, Seq, Table};
use crate::thermo::{conditions, par_map, PROGRAM};
use crate::{RunError, BACKEND_FAILED, RUNTIME, STEP_FAILED};
use serde_json::{json, Map, Value as Json};
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;
use std::time::Instant;
use upl_align::gtf::GeneTable;
use upl_align::index::Kind;
use upl_index::Index;
use upl_plan::{Measure, Plan, Step, Value};
use upl_thermo::{Conditions, Engine, Model, Spec, Target};

/// The functions of this module that are measurements.
pub const FUNCTIONS: &[&str] = &["offtarget_dg", "offtarget_load", "specificity"];

/// The most unpaired bases of a bulge or internal loop in the duplexes of the recall.
pub const OFFTARGET_MAX_LOOP: usize = 6;

/// The shortest exact seed the recall locates (`crate::offtarget`, "Seed floor").
pub const SEED_FLOOR: usize = 12;

/// The five most stable off-target sites in `.sites`.
const LISTED_SITES: usize = 5;

/// The transcripts with the highest final load in the `offtarget_pool` report.
const REPORTED_TRANSCRIPTS: usize = 10;

/// Whether an off-target measurement searches the genome: `scope: genome`, or without a
/// `scope` a DNA target.
pub fn genome_scope(m: &Measure) -> bool {
    match word(&m.args, "scope") {
        Some(scope) => scope == "genome",
        None => word(&m.args, "target") == Some("dna"),
    }
}

/// Whether an off-target measurement searches first-strand cDNA: `target: cdna` on the
/// transcriptome.
pub fn cdna_scope(m: &Measure) -> bool {
    word(&m.args, "target") == Some("cdna") && !genome_scope(m)
}

/// One kept site of a sequence.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Hit {
    record: u32,
    forward: bool,
    /// 0-based start of the paired target span on the forward record.
    start: u64,
    /// Free energy at the hybridisation conditions, kcal/mol.
    dg: f64,
    /// The bound fraction (the minimum over hybridisation and wash).
    theta: f64,
    perfect: bool,
}

/// The kept sites of one sequence and what the recall did.
#[derive(Debug, Clone)]
pub(super) struct Recalled {
    /// `false`: a letter outside `ACGT`, no value.
    defined: bool,
    hits: Vec<Hit>,
    work: Work,
}

/// The parameters that decide the sites of a sequence.
#[derive(Debug, Clone)]
struct Params {
    /// The cache key: everything below, as text.
    key: String,
    genome: bool,
    /// The strands of the records that are targets: both of a genome, the transcripts as
    /// written, or their reverse complements (first-strand cDNA).
    strands: Strands,
    target: Target,
    at: Conditions,
    wash: Option<Conditions>,
    min_bound: f64,
    seeds: Seeds,
}

fn params(m: &Measure, what: &str) -> Result<Params, RunError> {
    let at = conditions(arg(&m.args, "at"), what)?;
    let wash = match arg(&m.args, "wash") {
        Some(v) => Some(conditions(Some(v), what)?),
        None => None,
    };
    let cdna = cdna_scope(m);
    let target = match word(&m.args, "target") {
        Some("dna" | "cdna") => Target::Dna,
        _ => Target::Rna,
    };
    let genome = genome_scope(m);
    let strands = match (genome, cdna) {
        (true, _) => Strands::Both,
        (_, true) => Strands::Reverse,
        _ => Strands::Forward,
    };
    let min_bound = arg(&m.args, "min_bound")
        .and_then(Value::number)
        .unwrap_or(0.01);
    let floor = arg(&m.args, "seed_floor")
        .and_then(Value::number)
        .map_or(SEED_FLOOR, |v| v as usize);
    let seeds = match word(&m.args, "seed") {
        Some("one_mismatch") => Seeds::one_mismatch(floor),
        _ => Seeds::exact(floor),
    };
    Ok(Params {
        key: format!(
            "{at:?}|{wash:?}|{target:?}|{genome}|{min_bound}|{}|{}{}",
            seeds.floor,
            seeds.mismatches,
            if strands == Strands::Reverse {
                "|cdna"
            } else {
                ""
            }
        ),
        genome,
        strands,
        target,
        at,
        wash,
        min_bound,
        seeds,
    })
}

/// The statistics of one measurement, over its evaluations.
#[derive(Debug, Clone, Default)]
struct Stats {
    genome: bool,
    seeds_used: Option<Seeds>,
    sequences: usize,
    seconds: f64,
    truncated: usize,
    seeds: Vec<usize>,
    diagonals: usize,
    windows: usize,
    sites_kept: usize,
}

/// The recall state of a run's [`Context`].
#[derive(Default)]
pub(super) struct State {
    pub salt: crate::thermo::SaltUsage,
    /// The native indexes the recall reads, by kind: for the lock file.
    pub used: BTreeMap<Kind, Used>,
    /// Kept sites by parameters, then by sequence.
    cache: HashMap<String, HashMap<Seq, Rc<Recalled>>>,
    /// By measurement name.
    stats: BTreeMap<String, Stats>,
    /// The `offtarget_pool` report of `summary.json` (`optimizer.offtarget_pool`).
    pub report: Option<Json>,
    /// A measurement of the plan searches first-strand cDNA: the reverse strands of the
    /// transcripts. Known from the plan, before the run.
    pub cdna: bool,
    /// The measurements that read an oligo with LNA: the search, its recall bound and the
    /// energies of the sites are those of unmodified DNA (`thermo.md` 18.6).
    pub lna_as_dna: BTreeMap<String, String>,
    threads: usize,
}

impl State {
    /// The `backends` entry of the lock file: the model, the recall's constants and the
    /// native indexes. Nothing in it depends on the run, so `--locked` compares all of it
    /// before the run.
    pub fn lock(&self) -> Option<Json> {
        if self.used.is_empty() {
            return None;
        }
        let spec = |s: Spec| {
            json!({
                "sets": s.set_ids(),
                "dna_watson_crick": format!("{:?}", s.dna),
                "rna_dna_watson_crick": format!("{:?}", s.hybrid),
                "rna_dna_mismatches": format!("{:?}", s.hybrid_mismatches),
                "bulge1": format!("{:?}", s.bulge1),
                "salt": format!("{:?}", s.salt),
                "formamide": format!("{:?}", s.formamide),
                "max_loop": s.max_loop,
            })
        };
        let mut measures: Vec<&String> = self.used.values().flat_map(|u| &u.measures).collect();
        measures.sort();
        measures.dedup();
        let mut index = Map::new();
        for (kind, u) in &self.used {
            let scope = if *kind == Kind::NativeGenome {
                "genome"
            } else {
                "transcriptome"
            };
            index.insert(
                scope.into(),
                json!({"program": u.program, "version": u.version, "index": u.index}),
            );
        }
        let mut entry = json!({
            "backend": "thermo/recall",
            "measures": measures,
            "program": PROGRAM,
            "version": env!("CARGO_PKG_VERSION"),
            "index": index,
            "index_verified": self.used.values().all(|u| u.verified),
            "max_loop": OFFTARGET_MAX_LOOP,
            "seed_floor": SEED_FLOOR,
            "parameters": {
                "salt_by_stage": self.salt.stages,
                "dna": spec(model_spec(Target::Dna)),
                "rna": spec(model_spec(Target::Rna)),
                "hairpin": spec(Spec {salt: upl_thermo::SaltModel::SantaLucia1998, ..Spec::dna()}),
                "threshold": "dG_max = -RT ln(min_bound / ((1 - min_bound) [P])), at the hybridisation conditions",
                "bound_fraction": "theta = K[P]/(1+K[P]), K = exp(-(dG_site - min(dG_hairpin, 0))/RT), probe excess at `probe`",
                "wash": "bound = min(theta at hybridisation, theta at wash)",
                "own": "transcriptome: a transcript of the target's gene; genome: the first perfect full-length site",
            },
        });
        if !self.lna_as_dna.is_empty() {
            entry["parameters"]["lna_scored_as_dna"] = json!(self.lna_as_dna);
        }
        if self.cdna {
            entry["parameters"]["cdna"] = json!(
                "target cdna, transcriptome: the reverse strands of the transcripts (first-strand cDNA), DNA/DNA parameters"
            );
        }
        Some(entry)
    }

    /// The statistics of `summary.json` (`off_targets.attributes`), by measurement name.
    pub fn stats(&self) -> Map<String, Json> {
        self.stats
            .iter()
            .map(|(name, s)| {
                let mut seeds = s.seeds.clone();
                seeds.sort_unstable();
                let median = match seeds.len() {
                    0 => Json::Null,
                    n if n % 2 == 1 => json!(seeds[n / 2]),
                    n => json!((seeds[n / 2 - 1] + seeds[n / 2]) as f64 / 2.0),
                };
                (
                    name.clone(),
                    json!({
                        "method": "thermo_recall",
                        "scope": if s.genome { "genome" } else { "transcriptome" },
                        "sequences": s.sequences,
                        "seconds": (s.seconds * 1000.0).round() / 1000.0,
                        "threads": self.threads,
                        "seed_floor": s.seeds_used.map_or(SEED_FLOOR, |x| x.floor),
                        "seed": match s.seeds_used.map_or(0, |x| x.mismatches) {
                            0 => "exact",
                            _ => "one_mismatch",
                        },
                        "truncated": s.truncated,
                        "seed_length": {
                            "min": seeds.first(), "median": median, "max": seeds.last(),
                        },
                        "diagonals": s.diagonals,
                        "windows": s.windows,
                        "sites_kept": s.sites_kept,
                    }),
                )
            })
            .collect()
    }
}

/// The envelope and the window winner must use the same additive score. Even a
/// widened seed bound cannot fix a rank reversal after rescoring (thermo.md 12.3).
/// Shared by measurements and both stages of the conditions sweep.
pub fn model_spec(target: Target) -> Spec {
    let base = match target {
        Target::Dna => Spec::dna(),
        Target::Rna => Spec::rna(),
    };
    Spec {
        salt: upl_thermo::SaltModel::SantaLucia1998,
        max_loop: OFFTARGET_MAX_LOOP,
        ..base
    }
}

fn runtime(message: impl Into<String>) -> RunError {
    RunError::new(RUNTIME, message)
}

/// The engines of one parameter set at one temperature: the duplex model and the DNA
/// hairpin model of the probe.
pub(crate) struct At<'a> {
    pub(crate) duplex: Engine<'a>,
    pub(crate) hairpin: Engine<'a>,
    pub(crate) cond: Conditions,
}

/// The free energy of a probe's own DNA hairpin at the hybridisation and at the wash: the
/// competitor of every site of the probe.
pub(crate) struct Folds {
    hyb: f64,
    wash: Option<f64>,
}

impl Folds {
    pub(crate) fn of(hyb: &At, wash: Option<&At>, s: &[u8]) -> Folds {
        let fold = |a: &At| a.hairpin.hairpin(s).map_or(0.0, |h| h.energy.dg.min(0.0));
        Folds {
            hyb: fold(hyb),
            wash: wash.map(fold),
        }
    }

    /// The bound fraction of a site with the duplex free energies `dg` (hybridisation, then
    /// wash when there is one): `bound_fraction` at the hybridisation and, with a wash, the
    /// smaller of that and the fraction at the wash (module documentation, "Sites"). The one
    /// place the off-target and the subject measurements turn a site's energy into theta.
    pub(crate) fn theta(&self, hyb: &At, wash: Option<&At>, dg: &[f64]) -> f64 {
        let theta = |dg: f64, hp: f64, c: &Conditions| {
            upl_thermo::bound_fraction(dg, hp, c.temperature_c, c.strand_m)
        };
        let mut bound = theta(dg[0], self.hyb, &hyb.cond);
        if let (Some(w), Some(hp)) = (wash, self.wash) {
            bound = bound.min(theta(dg[1], hp, &w.cond));
        }
        bound
    }
}

/// The kept sites of one sequence (module documentation).
fn recall_one(index: &Index, hyb: &At, wash: Option<&At>, s: &[u8], p: &Params) -> Recalled {
    let undefined = Recalled {
        defined: false,
        hits: Vec::new(),
        work: Work::default(),
    };
    if s.is_empty() || upl_thermo::encode(s).is_err() {
        return undefined;
    }
    let dg_max = dg_threshold(&hyb.duplex, p.min_bound, hyb.cond.strand_m);
    let Ok(envelope) = hyb.duplex.envelope(s, dg_max, None) else {
        return undefined;
    };
    let mut engines = vec![&hyb.duplex];
    if let Some(w) = wash {
        engines.push(&w.duplex);
    }
    let (sites, work) = recall_sites(index, &engines, s, &envelope, p.strands, p.seeds);
    let folds = Folds::of(hyb, wash, s);
    let hits = sites
        .into_iter()
        .filter_map(|site| {
            let bound = folds.theta(hyb, wash, &site.dg);
            (bound >= p.min_bound).then_some(Hit {
                record: site.record,
                forward: site.forward,
                start: site.start,
                dg: site.dg[0],
                theta: bound,
                perfect: site.perfect,
            })
        })
        .collect();
    Recalled {
        defined: true,
        hits,
        work,
    }
}

/// Names of the records the sites of a measurement land on, looked up once.
struct Records<'a> {
    index: &'a Index,
    genes: &'a GeneTable,
    /// record -> (gene key, transcript id); genome records have no gene.
    known: HashMap<u32, Rc<(String, String)>>,
}

impl<'a> Records<'a> {
    fn new(index: &'a Index, genes: &'a GeneTable) -> Records<'a> {
        Records {
            index,
            genes,
            known: HashMap::new(),
        }
    }

    fn info(&mut self, record: u32) -> Rc<(String, String)> {
        let (index, genes) = (self.index, self.genes);
        self.known
            .entry(record)
            .or_insert_with(|| {
                let name = index.record_name(record);
                Rc::new((genes.gene_of(&name).to_string(), genes.transcript_id(&name)))
            })
            .clone()
    }
}

/// Splits the hits of a sequence into own and off-target ones for a row of target `own_keys`
/// (module documentation). `everything_off`: `exclude: none`.
fn split<'h>(
    hits: &'h [Hit],
    genome: bool,
    own_keys: &std::collections::BTreeSet<String>,
    records: &mut Records,
    everything_off: bool,
) -> (Vec<&'h Hit>, Vec<&'h Hit>) {
    let (mut own, mut off) = (Vec::new(), Vec::new());
    let mut designed = false;
    for h in hits {
        let mine = if everything_off {
            false
        } else if genome {
            // The first perfect site is the designed locus.
            let first = h.perfect && !designed;
            designed |= first;
            first
        } else {
            own_keys.contains(&records.info(h.record).0)
        };
        if mine {
            own.push(h);
        } else {
            off.push(h);
        }
    }
    (own, off)
}

/// The load of a set of sites (module documentation).
fn load(hits: &[&Hit], genome: bool, records: &mut Records, sample: Option<&Expression>) -> f64 {
    if genome {
        return hits.iter().map(|h| h.theta).sum();
    }
    let mut per_record: BTreeMap<u32, f64> = BTreeMap::new();
    for h in hits {
        *per_record.entry(h.record).or_insert(0.0) += h.theta;
    }
    match sample {
        Some(e) if e.transcripts => per_record
            .iter()
            .map(|(r, sum)| {
                let id = records.info(*r).1.clone();
                e.transcript_value(&id).unwrap_or(0.0) * sum
            })
            .sum(),
        _ => {
            let per_gene = gene_terms(&per_record, |r| records.info(r).0.clone());
            per_gene
                .iter()
                .map(|(gene, best)| {
                    let w = match sample {
                        Some(e) => e
                            .value(
                                gene,
                                records.genes.names.get(gene).and_then(|n| n.as_deref()),
                            )
                            .unwrap_or(0.0),
                        None => 1.0,
                    };
                    w * best
                })
                .sum()
        }
    }
}

/// The terms of the transcriptome load without transcript weights (module documentation):
/// per gene, the largest summed theta of one of its transcripts. `per_record`: the summed
/// theta of the sites on each record; `gene`: the gene key of a record.
pub fn gene_terms(
    per_record: &BTreeMap<u32, f64>,
    mut gene: impl FnMut(u32) -> String,
) -> BTreeMap<String, f64> {
    let mut per_gene: BTreeMap<String, f64> = BTreeMap::new();
    for (r, sum) in per_record {
        let best = per_gene.entry(gene(*r)).or_insert(0.0);
        *best = best.max(*sum);
    }
    per_gene
}

/// `dG` with two decimals, `-0.00` written `0.00`.
fn two(dg: f64) -> String {
    let text = format!("{dg:.2}");
    if text == "-0.00" {
        "0.00".into()
    } else {
        text
    }
}

impl Context {
    /// The native index of a scope, bound by [`Context::open`].
    fn recall_index(&self, genome: bool) -> Result<&Index, RunError> {
        let native = if genome {
            self.native_genome.as_ref()
        } else {
            self.native.as_ref()
        };
        native.map(|n| n.index()).ok_or_else(|| {
            RunError::new(
                BACKEND_FAILED,
                format!(
                    "the native {} index is not bound",
                    if genome { "genome" } else { "transcriptome" }
                ),
            )
        })
    }

    /// Recalls the sites of the sequences not in the cache yet, in parallel. Returns the
    /// distinct sequences of `seqs` and their sites.
    fn ensure(&mut self, p: &Params, seqs: &[Seq]) -> Result<HashMap<Seq, Rc<Recalled>>, RunError> {
        let mut distinct: HashMap<Seq, Option<Rc<Recalled>>> = HashMap::new();
        let known = self.recall.cache.get(&p.key);
        for s in seqs {
            distinct
                .entry(s.clone())
                .or_insert_with(|| known.and_then(|k| k.get(s)).cloned());
        }
        let todo: Vec<Vec<u8>> = distinct
            .iter()
            .filter(|(_, v)| v.is_none())
            .map(|(s, _)| s.to_vec())
            .collect();
        if !todo.is_empty() {
            let index = self.recall_index(p.genome)?;
            let duplex = Model::new(model_spec(p.target));
            let dna = Model::new(Spec::dna());
            let engines = |c: Conditions| -> Result<At, RunError> {
                Ok(At {
                    duplex: duplex.at(c).map_err(|e| runtime(e.to_string()))?,
                    hairpin: dna.at(c).map_err(|e| runtime(e.to_string()))?,
                    cond: c,
                })
            };
            let hyb = engines(p.at)?;
            let wash = p.wash.map(engines).transpose()?;
            let done = par_map(&todo, self.threads, |s| {
                recall_one(index, &hyb, wash.as_ref(), s, p)
            });
            let cache = self.recall.cache.entry(p.key.clone()).or_default();
            for (s, r) in todo.into_iter().zip(done) {
                let s: Seq = Rc::from(s);
                let r = Rc::new(r);
                cache.insert(s.clone(), r.clone());
                distinct.insert(s, Some(r));
            }
        }
        Ok(distinct
            .into_iter()
            .map(|(s, r)| (s, r.expect("recalled")))
            .collect())
    }

    /// Evaluates `offtarget_dg`, `offtarget_load` or `specificity` (module documentation).
    pub(super) fn offtarget(
        &mut self,
        plan: &Plan,
        table: &mut Table,
        m: &Measure,
    ) -> Result<(), RunError> {
        let started = Instant::now();
        let name = plan.columns[m.out].name.clone();
        let function = m.function.as_str();
        let p = params(m, function)?;
        let seqs: Vec<Seq> = Self::seqs(plan, table, arg(&m.args, "s"))?.to_vec();
        let found = self.ensure(&p, &seqs)?;
        let genes = if p.genome {
            Rc::new(GeneTable::default())
        } else {
            self.genes()?
        };
        let sample = if function == "offtarget_dg" || p.genome {
            None
        } else {
            self.sample(m)?
        };
        let everything_off = function != "specificity" && word(&m.args, "exclude") == Some("none");
        let index = self.recall_index(p.genome)?;
        let mut records = Records::new(index, &genes);
        let own_keys: Vec<std::collections::BTreeSet<String>> = plan
            .targets
            .iter()
            .map(|t| {
                if p.genome {
                    Default::default()
                } else {
                    genes.target_keys(t.gene_name())
                }
            })
            .collect();
        let mut values = Vec::with_capacity(seqs.len());
        let mut listed = Vec::new();
        let mut memo: HashMap<(*const u8, usize), (f64, String)> = HashMap::new();
        for (row, s) in seqs.iter().enumerate() {
            let t = table.target[row];
            let r = &found[s];
            let key = (r.as_ref() as *const Recalled as *const u8, t);
            if let Some((v, text)) = memo.get(&key) {
                values.push(*v);
                listed.push(text.clone());
                continue;
            }
            let (value, text) = if !r.defined {
                (f64::NAN, String::new())
            } else {
                let (own, off) = split(
                    &r.hits,
                    p.genome,
                    &own_keys[t],
                    &mut records,
                    everything_off,
                );
                match function {
                    "offtarget_dg" => {
                        let mut sorted = off.clone();
                        sorted.sort_by(|a, b| a.dg.total_cmp(&b.dg));
                        let text = sorted
                            .iter()
                            .take(LISTED_SITES)
                            .map(|h| {
                                if p.genome {
                                    format!(
                                        "{}:{}:{}:{}",
                                        index.record_name(h.record),
                                        h.start + 1,
                                        if h.forward { '+' } else { '-' },
                                        two(h.dg)
                                    )
                                } else {
                                    let info = records.info(h.record);
                                    format!(
                                        "{}:{}:{}:{}",
                                        genes.label(&info.0),
                                        info.1,
                                        h.start + 1,
                                        two(h.dg)
                                    )
                                }
                            })
                            .collect::<Vec<_>>()
                            .join(", ");
                        (sorted.first().map_or(0.0, |h| h.dg), text)
                    }
                    "offtarget_load" => (
                        load(&off, p.genome, &mut records, sample.as_deref()),
                        String::new(),
                    ),
                    _ => {
                        let on = load(&own, p.genome, &mut records, sample.as_deref());
                        let out = load(&off, p.genome, &mut records, sample.as_deref());
                        let v = if on + out > 0.0 { on / (on + out) } else { 0.0 };
                        (v, String::new())
                    }
                }
            };
            memo.insert(key, (value, text.clone()));
            values.push(value);
            listed.push(text);
        }
        table.cols[m.out] = Some(Cells::Num(values));
        if let Some(column) = Self::detail(plan, m, "sites") {
            table.cols[column] = Some(Cells::Text(listed));
        }
        // Statistics over the distinct sequences of this evaluation.
        self.recall.threads = self.threads;
        let stats = self.recall.stats.entry(name).or_default();
        stats.genome = p.genome;
        stats.seeds_used = Some(p.seeds);
        for r in found.values() {
            stats.sequences += 1;
            stats.truncated += usize::from(r.work.truncated);
            if r.work.seed > 0 {
                stats.seeds.push(r.work.seed);
            }
            stats.diagonals += r.work.diagonals;
            stats.windows += r.work.windows;
            stats.sites_kept += r.hits.len();
        }
        stats.seconds += started.elapsed().as_secs_f64();
        Ok(())
    }

    /// `offtarget_pool(m, max_probes:, min_value:, rank:)`: visits the units as `pool_limit`
    /// does and drops a unit when keeping it would make the summed bound fraction of the
    /// kept units on some off-target transcript exceed `max_probes` (each unit's sites are
    /// off-target relative to its own target's gene; on the genome, sites rather than
    /// transcripts). With `min_value`, only transcripts whose value in the sample of `m` is
    /// at least `min_value` count. Returns the kept rows and, for each dropped row, the
    /// transcript that refused it.
    pub(crate) fn offtarget_conflicts(
        &mut self,
        plan: &Plan,
        table: &Table,
        step: &Step,
    ) -> Result<(Kept, Vec<(usize, String)>), RunError> {
        let started = Instant::now();
        let fail = |message: String| RunError::new(STEP_FAILED, message);
        let column = super::measure_columns(step, "m")
            .first()
            .copied()
            .ok_or_else(|| fail("`offtarget_pool` has no measurement".into()))?;
        let m = plan
            .measures()
            .into_iter()
            .find(|m| m.out == column)
            .ok_or_else(|| {
                fail(format!(
                    "`offtarget_pool`: `{}` is not a measurement of the plan",
                    plan.columns[column].name
                ))
            })?;
        let p = params(m, "offtarget_pool")?;
        let max_probes = eval::arg(&step.args, "max_probes")
            .and_then(Value::number)
            .unwrap_or(2.0);
        let min_value = eval::arg(&step.args, "min_value").and_then(Value::number);
        let seqs: Vec<Seq> = Self::seqs(plan, table, arg(&m.args, "s"))?.to_vec();
        let found = self.ensure(&p, &seqs)?;
        let genes = if p.genome {
            Rc::new(GeneTable::default())
        } else {
            self.genes()?
        };
        let sample = if p.genome { None } else { self.sample(m)? };
        if min_value.is_some() && sample.is_none() {
            return Err(fail(format!(
                "`offtarget_pool(min_value:)`: `{}` has no `expression:` sample",
                plan.columns[column].name
            )));
        }
        let index = self.recall_index(p.genome)?;
        let mut records = Records::new(index, &genes);
        // An off-target "transcript": the record on the transcriptome, the site on the genome.
        type Key = (u32, bool, u64);
        let key_of = |h: &Hit| -> Key {
            if p.genome {
                (h.record, h.forward, h.start)
            } else {
                (h.record, true, 0)
            }
        };
        let counts = |h: &Hit, records: &mut Records| -> bool {
            let (Some(min), Some(e)) = (min_value, sample.as_deref()) else {
                return true;
            };
            let info = records.info(h.record);
            let w = if e.transcripts {
                e.transcript_value(&info.1)
            } else {
                e.value(&info.0, genes.names.get(&info.0).and_then(|n| n.as_deref()))
            };
            w.unwrap_or(0.0) >= min
        };
        let visit = super::visit_order(table, step)?;
        let mut load: HashMap<Key, f64> = HashMap::new();
        let mut rows = Vec::new();
        let mut refused = Vec::new();
        let mut key_text: HashMap<Key, String> = HashMap::new();
        for row in visit {
            let r = &found[&seqs[row]];
            let own_keys = if p.genome {
                Default::default()
            } else {
                genes.target_keys(plan.targets[table.target[row]].gene_name())
            };
            let (_, off) = split(&r.hits, p.genome, &own_keys, &mut records, false);
            let mut add: BTreeMap<Key, f64> = BTreeMap::new();
            for h in off {
                if counts(h, &mut records) {
                    *add.entry(key_of(h)).or_insert(0.0) += h.theta;
                    key_text.entry(key_of(h)).or_insert_with(|| {
                        if p.genome {
                            format!(
                                "{}:{}:{}",
                                index.record_name(h.record),
                                h.start + 1,
                                if h.forward { '+' } else { '-' }
                            )
                        } else {
                            let info = records.info(h.record);
                            format!("{} ({})", info.1, genes.label(&info.0))
                        }
                    });
                }
            }
            let over = add
                .iter()
                .find(|(k, v)| load.get(*k).copied().unwrap_or(0.0) + **v > max_probes);
            if let Some((k, _)) = over {
                refused.push((row, key_text[k].clone()));
                continue;
            }
            rows.push(row);
            for (k, v) in add {
                *load.entry(k).or_insert(0.0) += v;
            }
        }
        rows.sort_unstable();
        // The report: the transcripts with the highest final load.
        let mut top: Vec<(Key, f64)> = load.into_iter().collect();
        top.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        let listed: Vec<Json> = top
            .iter()
            .take(REPORTED_TRANSCRIPTS)
            .map(|(k, n)| {
                let n = (n * 1000.0).round() / 1000.0;
                if p.genome {
                    json!({
                        "record": index.record_name(k.0), "start": k.2 + 1,
                        "strand": if k.1 { "+" } else { "-" }, "n": n,
                    })
                } else {
                    let info = records.info(k.0);
                    json!({
                        "record": index.record_name(k.0), "transcript": info.1,
                        "gene": genes.label(&info.0), "n": n,
                    })
                }
            })
            .collect();
        let report = json!({
            "measure": plan.columns[column].name,
            "scope": if p.genome { "genome" } else { "transcriptome" },
            "input_units": table.rows(),
            "output_units": rows.len(),
            "removed_units": table.rows() - rows.len(),
            "max_probes": max_probes,
            "min_value": min_value,
            "top_transcripts": listed,
            "seconds": (started.elapsed().as_secs_f64() * 1000.0).round() / 1000.0,
        });
        self.recall.report = Some(report);
        Ok((
            Kept {
                rows,
                sites: None,
                units: None,
            },
            refused,
        ))
    }

    /// `offtarget_pool` as a select step: the kept rows, in table order.
    pub fn offtarget_pool(
        &mut self,
        plan: &Plan,
        table: &Table,
        step: &Step,
    ) -> Result<Kept, RunError> {
        self.offtarget_conflicts(plan, table, step).map(|(k, _)| k)
    }

    /// The `optimizer.offtarget_pool` report of `summary.json`, once the step ran.
    pub fn offtarget_report(&self) -> Option<&Json> {
        self.recall.report.as_ref()
    }
}
