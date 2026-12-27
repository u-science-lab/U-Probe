//! The thermodynamic measurements `duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg` and
//! the energies behind the select step `dimer_limit` (`compiler/spec/thermo.md` 11), on the
//! nearest-neighbour engine of `upl-thermo`.
//!
//! The conditions arrive resolved: the checker fills `at:`, `target:` and `wash:` from the
//! `experiment` block when a call leaves them out, so nothing here knows the block. Every
//! evaluation is once per distinct sequence (or pair), spread over the run's threads. The
//! parameter sets, model choices and the approximation flags each measurement used go to the
//! lock file (`thermo` entry of `backends`).

use crate::eval::{arg, marks_arg, Marks};
use crate::table::{Cells, Seq, Table};
use crate::{RunError, RUNTIME};
use serde_json::{json, Map, Value as Json};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use upl_plan::{Measure, Plan, Value};
use upl_thermo::{Alignment, Conditions, Flags, LnaColumns, Model, SaltModel, Spec, Target};

/// The measurements answered here.
pub const MEASURES: &[&str] = &[
    "duplex_dg",
    "hairpin_dg",
    "bound_fraction",
    "dimer_dg",
    "cross_dg",
    "cross_bound",
    "complex_fraction",
    "complex_dg",
    "complex_occupancy",
];

/// The measurements of a declared complex (`upl.md` 23).
pub const COMPLEX: &[&str] = &["complex_fraction", "complex_dg", "complex_occupancy"];

/// A complex measurement that the checker marked `model: sites` (`upl.md` 23.5): identical
/// independent sites, both strands finite.
fn sites_model(args: &[(String, Value)]) -> bool {
    matches!(arg(args, "model"), Some(Value::Word(w)) if w == "sites")
}

/// The rule of a value that is followed through steps: the lowest step decides. A probe
/// that is bound at hybridisation and not at the wash is not bound (`wash:`), and a
/// complex that holds where it was assembled and not after dilution does not hold
/// (`then:`).
fn worst_step(first: f64, later: f64) -> f64 {
    first.min(later)
}

/// The total concentration of a strand at the conditions, mol/L: its entry in `strands:`,
/// else `probe`.
fn strand_total(record: Option<&Value>, strand: &str) -> Option<f64> {
    let Some(Value::Record { fields, .. }) = record else {
        return None;
    };
    let own = match arg(fields, "strands") {
        Some(Value::Map(entries)) => entries
            .iter()
            .find(|(k, _)| matches!(k, upl_plan::Key::Strand(s) if s == strand))
            .and_then(|(_, v)| v.number()),
        _ => None,
    };
    own.or_else(|| arg(fields, "probe").and_then(Value::number))
}

/// The detail column of `cross_dg` and `cross_bound`: the instance the value is against.
pub const CROSS_PARTNER: &str = "partner";

/// The program name in the lock file.
pub const PROGRAM: &str = "upl-thermo";

fn runtime(message: impl Into<String>) -> RunError {
    RunError::new(RUNTIME, message)
}

/// What one measurement (or step) used: for the lock file.
#[derive(Debug, Clone, Default)]
struct Usage {
    function: String,
    targets: BTreeSet<&'static str>,
    flags: Flags,
}

/// Resolve each stage before execution so locked runs see the same choices.
#[derive(Default)]
pub(crate) struct SaltUsage {
    pub stages: BTreeMap<String, BTreeMap<&'static str, String>>,
    legacy: bool,
    owczarzy: bool,
    santa: bool,
}

impl SaltUsage {
    pub fn new(plan: &Plan, recall: bool) -> Self {
        let mut usage = Self {
            legacy: plan.legacy_salt,
            ..Self::default()
        };
        let mut record = |name: &str, function: &str, args: &[(String, Value)]| {
            let dna = target_of(args) == Target::Dna && function != "hairpin_dg";
            for stage in ["at", "wash"] {
                if let Some(Value::Record { fields, .. }) = arg(args, stage) {
                    let mg = arg(fields, "magnesium")
                        .and_then(Value::number)
                        .unwrap_or_default();
                    let salt = if recall {
                        crate::align::recall::model_spec(target_of(args)).duplex_salt(mg)
                    } else if dna && !plan.legacy_salt {
                        Spec::dna().duplex_salt(mg)
                    } else {
                        SaltModel::SantaLucia1998
                    };
                    if dna {
                        usage.owczarzy |= salt == SaltModel::Owczarzy;
                        usage.santa |= salt == SaltModel::SantaLucia1998;
                    }
                    usage
                        .stages
                        .entry(name.into())
                        .or_default()
                        .insert(stage, format!("{salt:?}"));
                }
            }
        };
        let functions = if recall {
            crate::align::recall::FUNCTIONS
        } else {
            MEASURES
        };
        for m in plan.measures() {
            if m.external.is_none() && functions.contains(&m.function.as_str()) {
                record(&plan.columns[m.out].name, &m.function, &m.args);
            }
        }
        if !recall {
            for n in &plan.nodes {
                if let upl_plan::Op::Select(s) = &n.op {
                    if s.external.is_none() && s.function == "dimer_limit" {
                        record(&s.function, &s.function, &s.args);
                    }
                }
            }
        }
        usage
    }

    /// Engines resolve Auto at the actual buffer, independently of lock reporting.
    pub fn policy(&self) -> SaltModel {
        if self.legacy {
            SaltModel::SantaLucia1998
        } else {
            SaltModel::Auto
        }
    }

    /// List only the parameter sets needed by this plan in the lock.
    pub fn dna_salt(&self) -> SaltModel {
        match (self.owczarzy, self.santa) {
            (false, _) => SaltModel::SantaLucia1998,
            (true, false) => SaltModel::Owczarzy,
            (true, true) => SaltModel::Auto,
        }
    }
}

/// The two models (DNA/DNA, RNA/DNA) with their defaults, and what each measurement used.
pub struct Thermo {
    salt: SaltUsage,
    dna: Model,
    rna: Model,
    threads: usize,
    /// By measurement column name or step function.
    used: BTreeMap<String, Usage>,
    /// The measurement and step names of the plan, in plan order (the lock entry's label).
    measures: Vec<String>,
    steps: Vec<String>,
    /// The plan has a complex measurement: the lock states its model.
    complex_used: bool,
    /// The plan has a complex measurement evaluated as identical independent sites.
    sites_used: bool,
    /// The measurements and steps evaluated with LNA masks (`upl.md` 7.2), with the oligos
    /// the positions come from.
    lna: BTreeMap<String, Vec<String>>,
    /// The measurements of this back end that read LNA and score it as DNA, with the reason.
    lna_as_dna: BTreeMap<String, String>,
}

/// Conditions of a `conditions` record, in the units of `upl-thermo` (mol/L, C, % v/v).
pub fn conditions(record: Option<&Value>, what: &str) -> Result<Conditions, RunError> {
    let Some(Value::Record { fields, name, .. }) = record else {
        return Err(runtime(format!("`{what}` has no conditions")));
    };
    let name = name.as_deref().unwrap_or("?");
    let get = |field: &str| -> Result<f64, RunError> {
        arg(fields, field).and_then(Value::number).ok_or_else(|| {
            runtime(format!(
                "`{what}`: the conditions `{name}` do not declare `{field}`"
            ))
        })
    };
    Ok(Conditions {
        temperature_c: get("temperature")?,
        monovalent_m: get("sodium")?,
        magnesium_m: get("magnesium").unwrap_or(0.0),
        dntp_m: get("dntp").unwrap_or(0.0),
        formamide_pct: get("formamide").unwrap_or(0.0) * 100.0,
        // `duplex_dg`, `hairpin_dg` and `dimer_dg` do not read the probe concentration; the
        // engine needs a positive value all the same.
        strand_m: get("probe").unwrap_or(1e-6),
    })
}

/// The parameter set of a call: `cdna`, the first-strand cDNA of the source transcript, is
/// DNA and is scored exactly as `dna`.
pub(crate) fn target_of(args: &[(String, Value)]) -> Target {
    match arg(args, "target") {
        Some(Value::Word(w)) if w == "dna" || w == "cdna" => Target::Dna,
        Some(Value::Word(w)) if w == "rna" => Target::Rna,
        // `hairpin_dg`, `dimer_dg` and `dimer_limit`: DNA strands.
        _ => Target::Dna,
    }
}

fn target_name(t: Target) -> &'static str {
    match t {
        Target::Dna => "dna",
        Target::Rna => "rna",
    }
}

/// Whether a call states a first-strand cDNA target (`target: cdna`).
pub(crate) fn is_cdna(args: &[(String, Value)]) -> bool {
    matches!(arg(args, "target"), Some(Value::Word(w)) if w == "cdna")
}

/// `f` over `items`, in order, on up to `threads` threads.
pub fn par_map<K: Sync, T: Send>(
    items: &[K],
    threads: usize,
    f: impl Fn(&K) -> T + Sync,
) -> Vec<T> {
    let threads = threads.clamp(1, items.len().max(1));
    if threads == 1 {
        return items.iter().map(&f).collect();
    }
    let chunk = items.len().div_ceil(threads);
    std::thread::scope(|scope| {
        let handles: Vec<_> = items
            .chunks(chunk)
            .map(|part| {
                let f = &f;
                scope.spawn(move || part.iter().map(f).collect::<Vec<T>>())
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("a thermodynamic worker panicked"))
            .collect()
    })
}

/// One evaluated value with the flags of the energies behind it; NaN when the sequence has a
/// letter outside `ACGT` (undefined: fails every requirement).
pub(crate) type Scored = (f64, Flags);

impl Thermo {
    pub fn new(plan: &Plan, threads: usize) -> Thermo {
        let measures = plan
            .measures()
            .into_iter()
            .filter(|m| m.external.is_none() && MEASURES.contains(&m.function.as_str()))
            .map(|m| plan.columns[m.out].name.clone())
            .collect();
        let steps = plan
            .nodes
            .iter()
            .filter_map(|n| match &n.op {
                upl_plan::Op::Select(s) if s.external.is_none() && s.function == "dimer_limit" => {
                    Some(s.function.clone())
                }
                _ => None,
            })
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let salt = SaltUsage::new(plan, false);
        let mut lna = BTreeMap::new();
        let mut lna_as_dna = BTreeMap::new();
        let oligos = |masks: &mut dyn Iterator<Item = &upl_plan::LnaMask>| {
            let mut out = Vec::new();
            masks.for_each(|m| m.oligos(&mut out));
            out.into_iter().map(String::from).collect::<Vec<_>>()
        };
        for m in plan.measures() {
            if m.external.is_some() || !MEASURES.contains(&m.function.as_str()) {
                continue;
            }
            let name = plan.columns[m.out].name.clone();
            if let Some(reason) = &m.lna_as_dna {
                lna_as_dna.insert(name.clone(), reason.clone());
            }
            if !m.lna.is_empty() {
                lna.insert(name, oligos(&mut m.lna.iter().map(|(_, l)| l)));
            }
        }
        for n in &plan.nodes {
            if let upl_plan::Op::Select(s) = &n.op {
                if !s.lna.is_empty() {
                    lna.insert(
                        s.function.clone(),
                        oligos(&mut s.lna.iter().map(|(_, l)| l)),
                    );
                }
            }
        }
        Thermo {
            lna,
            lna_as_dna,
            dna: Model::new(Spec {
                salt: salt.policy(),
                ..Spec::dna()
            }),
            salt,
            rna: Model::new(Spec::rna()),
            threads: threads.max(1),
            used: BTreeMap::new(),
            measures,
            steps,
            // The states model: every complex measurement but those of identical sites.
            complex_used: plan.measures().into_iter().any(|m| {
                m.external.is_none()
                    && COMPLEX.contains(&m.function.as_str())
                    && !sites_model(&m.args)
            }),
            sites_used: plan.measures().into_iter().any(|m| {
                m.external.is_none()
                    && COMPLEX.contains(&m.function.as_str())
                    && sites_model(&m.args)
            }),
        }
    }

    /// Whether the plan has anything for this module.
    pub fn wanted(plan: &Plan) -> bool {
        plan.measures()
            .into_iter()
            .any(|m| m.external.is_none() && MEASURES.contains(&m.function.as_str()))
            || plan.nodes.iter().any(|n| {
                matches!(&n.op, upl_plan::Op::Select(s)
                    if s.external.is_none() && s.function == "dimer_limit")
            })
    }

    fn model(&self, t: Target) -> &Model {
        match t {
            Target::Dna => &self.dna,
            Target::Rna => &self.rna,
        }
    }

    fn note(&mut self, key: &str, function: &str, target: &'static str, flags: Flags) {
        let u = self.used.entry(key.to_string()).or_default();
        u.function = function.to_string();
        u.targets.insert(target);
        u.flags |= flags;
    }

    /// `cross_dg(x, with: y, at:)` and `cross_bound` (`upl.md` 21.9): for row `i` the most
    /// stable duplex of `x[i]` with `y[j]` over every other row `j`, scored exactly as
    /// `dimer_dg(x, with: y)` scores one pair; `cross_bound` is the bound fraction of that
    /// duplex at the `probe` concentration, as `dimer_limit` computes it. The rows are the
    /// instances of a design level. Undefined with a single row, and when a pair cannot be
    /// scored. The detail column `partner` names the row the value is against.
    fn cross(&mut self, plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
        let name = plan.columns[m.out].name.clone();
        let function = m.function.as_str();
        let column = |key: &str| -> Result<Vec<Seq>, RunError> {
            match arg(&m.args, key) {
                Some(Value::Column(c)) => match table.col(*c) {
                    Some(Cells::Seq(cells)) => Ok(cells.clone()),
                    _ => Err(runtime(format!(
                        "column `{}` is read before it is built",
                        plan.columns[*c].name
                    ))),
                },
                _ => Err(runtime(format!("`{function}` has no sequence `{key}`"))),
            }
        };
        let (own, others) = (column("s")?, column("with")?);
        let own_lna = marks_arg(plan, table, &m.lna, "s")?;
        let others_lna = marks_arg(plan, table, &m.lna, "with")?;
        let at = conditions(arg(&m.args, "at"), function)?;
        let eng = self
            .dna
            .at(at)
            .map_err(|e| runtime(format!("`{name}`: {e}")))?;
        let own: Vec<&[u8]> = own.iter().map(|s| &s[..]).collect();
        let others: Vec<&[u8]> = others.iter().map(|s| &s[..]).collect();
        let rows: Vec<usize> = (0..own.len()).collect();
        let worst: Vec<Option<(f64, usize, Flags)>> = par_map(&rows, self.threads, |&i| {
            let mut worst: Option<(f64, usize)> = None;
            let mut flags = Flags::NONE;
            for (j, other) in others.iter().enumerate() {
                if j == i {
                    continue;
                }
                let (dg, f) = dimer(
                    &eng,
                    own[i],
                    other,
                    marks_at(&own_lna, i),
                    marks_at(&others_lna, j),
                )?;
                flags |= f;
                if worst.is_none_or(|(w, _)| dg < w) {
                    worst = Some((dg, j));
                }
            }
            worst.map(|(dg, j)| (dg, j, flags))
        });
        let mut flags = Flags::NONE;
        let mut values = Vec::with_capacity(worst.len());
        let mut partners = Vec::with_capacity(worst.len());
        for w in &worst {
            match w {
                Some((dg, j, f)) => {
                    flags |= *f;
                    values.push(if function == "cross_bound" {
                        upl_thermo::bound_fraction(*dg, 0.0, at.temperature_c, at.strand_m)
                    } else {
                        *dg
                    });
                    partners.push(plan.targets[table.target[*j]].name.clone());
                }
                None => {
                    values.push(f64::NAN);
                    partners.push(String::new());
                }
            }
        }
        self.note(&name, function, "dna", flags);
        table.cols[m.out] = Some(Cells::Num(values));
        table
            .details
            .retain(|d| !(d.of == m.out && d.name == CROSS_PARTNER));
        table.details.push(crate::table::Detail {
            of: m.out,
            name: CROSS_PARTNER.into(),
            cells: partners,
        });
        Ok(())
    }

    /// `complex_fraction(c, without:, at:)` and `complex_dg` (`upl.md` 23, `thermo.md` 16):
    /// the partition function over the declared assembly states of complex `c`. Each helix
    /// is scored as `duplex_dg` scores its sequence (the RNA/DNA set for a helix on an RNA
    /// target, DNA/DNA otherwise), each strand but the anchor is set against its own DNA
    /// hairpin as in `bound_fraction`, and the junctions carry the declared energy. Helices
    /// and hairpins are evaluated once per distinct sequence; the states are summed per row.
    fn complex(&mut self, plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
        use upl_thermo::complex::{Energies, Topology};
        let name = plan.columns[m.out].name.clone();
        let function = m.function.as_str();
        let Some(Value::Word(complex)) = arg(&m.args, "complex") else {
            return Err(runtime(format!("`{name}`: `{function}` names no complex")));
        };
        let def = plan
            .complexes
            .iter()
            .find(|c| &c.name == complex)
            .ok_or_else(|| runtime(format!("`{name}`: the plan has no complex `{complex}`")))?;
        let columns = |key: &str| -> Result<Vec<&[Seq]>, RunError> {
            let Some(Value::List(items)) = arg(&m.args, key) else {
                return Err(runtime(format!("`{name}`: `{function}` has no `{key}`")));
            };
            items
                .iter()
                .map(|v| match v {
                    Value::Column(c) => match table.col(*c) {
                        Some(Cells::Seq(cells)) => Ok(cells.as_slice()),
                        _ => Err(runtime(format!(
                            "column `{}` is read before it is built",
                            plan.columns[*c].name
                        ))),
                    },
                    _ => Err(runtime(format!("`{name}`: `{key}` holds no sequence"))),
                })
                .collect()
        };
        let (strands, helices) = (columns("strands")?, columns("helices")?);
        if strands.len() != def.strands.len() || helices.len() != def.helices.len() {
            return Err(runtime(format!(
                "`{name}`: the sequences of `{complex}` do not match its declaration"
            )));
        }
        let without = match arg(&m.args, "without") {
            Some(Value::Word(w)) => Some(
                def.strands
                    .iter()
                    .position(|s| s == w)
                    .ok_or_else(|| runtime(format!("`{name}`: `{complex}` has no strand `{w}`")))?,
            ),
            _ => None,
        };
        let at = conditions(arg(&m.args, "at"), function)?;
        if sites_model(&m.args) {
            // Identical independent sites, both strands finite (`thermo.md` 17).
            use upl_thermo::complex::{all_sites, site_kd, site_occupancy};
            if def.strands.len() != 2
                || def.helices.len() != 1
                || def.target.is_some()
                || without.is_some()
                || function == "complex_dg"
            {
                return Err(runtime(format!(
                    "`{name}`: `{complex}` is not one helix between two oligos"
                )));
            }
            let copies = def.sites();
            let total = |strand: &str| {
                strand_total(arg(&m.args, "at"), strand).ok_or_else(|| {
                    runtime(format!(
                        "`{name}`: the conditions give `{strand}` no concentration"
                    ))
                })
            };
            let sites_m = copies as f64 * total(&def.strands[0])?;
            let partner_m = total(&def.strands[1])?;
            let dilution = arg(&m.args, "dilution")
                .and_then(Value::number)
                .unwrap_or(1.0);
            let mut steps = vec![(at, 1.0)];
            if let Some(Value::List(items)) = arg(&m.args, "then") {
                for step in items {
                    steps.push((conditions(Some(step), function)?, dilution));
                }
            }
            let mut flags = Flags::COMPLEX_DECLARED_HELICES
                | Flags::COMPLEX_HELIX_ENDS_BLUNT
                | Flags::COMPLEX_INDEPENDENT_SITES
                | Flags::COMPLEX_BRIDGING_NOT_MODELLED;
            if steps.len() > 1 {
                flags |= Flags::COMPLEX_EQUILIBRIUM_STEPS;
            }
            let (helix_keys, helix_of) = distinct(helices[0]);
            let (fold_keys, fold_of) = distinct(strands[1]);
            let mut theta: Vec<f64> = Vec::new();
            for (cond, diluted) in &steps {
                let eng = self
                    .dna
                    .at(*cond)
                    .map_err(|e| runtime(format!("`{name}`: {e}")))?;
                let dg: Vec<Scored> = par_map(&helix_keys, self.threads, |s| {
                    duplex(&eng, s, None).unwrap_or((f64::NAN, Flags::NONE))
                });
                // The strand that binds a site is set against its own hairpin, as the
                // probe of `bound_fraction` is; the strand that carries the sites is not.
                let fold: Vec<Scored> = par_map(&fold_keys, self.threads, |s| {
                    hairpin(&eng, s).unwrap_or((f64::NAN, Flags::NONE))
                });
                dg.iter().chain(&fold).for_each(|(_, f)| flags |= *f);
                let at_step: Vec<f64> = (0..helix_of.len())
                    .map(|r| {
                        let kd = site_kd(dg[helix_of[r]].0, fold[fold_of[r]].0, cond.temperature_c);
                        site_occupancy(sites_m / diluted, partner_m / diluted, kd)
                    })
                    .collect();
                theta = if theta.is_empty() {
                    at_step
                } else {
                    theta
                        .iter()
                        .zip(&at_step)
                        .map(|(first, later)| {
                            if first.is_nan() || later.is_nan() {
                                f64::NAN
                            } else {
                                worst_step(*first, *later)
                            }
                        })
                        .collect()
                };
            }
            if function == "complex_fraction" {
                theta.iter_mut().for_each(|t| *t = all_sites(*t, copies));
            }
            self.note(&name, function, "dna", flags);
            table.cols[m.out] = Some(Cells::Num(theta));
            return Ok(());
        }
        let hybrid = def.target.as_deref() == Some("rna");
        let has_target = def.target.is_some();
        let dna_at = self
            .dna
            .at(at)
            .map_err(|e| runtime(format!("`{name}`: {e}")))?;
        let rna_at = self
            .rna
            .at(at)
            .map_err(|e| runtime(format!("`{name}`: {e}")))?;
        let initiation = dna_at.initiation_dg().ok_or_else(|| {
            runtime(format!(
                "`{name}`: the DNA/DNA parameter set has no single duplex initiation value"
            ))
        })?;
        let topology = Topology {
            strands: def.strands.len(),
            helices: def.helices.iter().map(|h| (h.a, h.b)).collect(),
            junctions: def.junctions.iter().map(|j| j.helices.clone()).collect(),
        };
        let anchor = topology.anchor(without);
        let rows = strands.first().map_or(0, |c| c.len());
        let mut flags = Flags::COMPLEX_DECLARED_HELICES | Flags::COMPLEX_HELIX_ENDS_BLUNT;
        if function == "complex_fraction" {
            flags |= Flags::COMPLEX_ONE_CONCENTRATION;
        }
        if !def.junctions.is_empty() {
            flags |= Flags::COMPLEX_JUNCTION_DECLARED;
        }
        if def.helices.len() + 1 != def.strands.len() {
            flags |= Flags::COMPLEX_INITIATION_SINGLE;
        }
        let mut helix_dg: Vec<(Vec<f64>, Vec<usize>)> = Vec::new();
        for (h, cells) in def.helices.iter().zip(&helices) {
            let (keys, of) = distinct(cells);
            let eng = if hybrid && h.on_target {
                &rna_at
            } else {
                &dna_at
            };
            let scored: Vec<Scored> = par_map(&keys, self.threads, |s| {
                duplex(eng, s, None).unwrap_or((f64::NAN, Flags::NONE))
            });
            scored.iter().for_each(|(_, f)| flags |= *f);
            helix_dg.push((scored.into_iter().map(|(v, _)| v).collect(), of));
        }
        // The fold of a strand counts only for a strand that is added to the anchor; the
        // target has none here, as in `bound_fraction`.
        let mut folds: Vec<Option<(Vec<f64>, Vec<usize>)>> = Vec::new();
        for (s, cells) in strands.iter().enumerate() {
            let target = has_target && s == 0;
            if function != "complex_fraction" || target || s == anchor || without == Some(s) {
                folds.push(None);
                continue;
            }
            let (keys, of) = distinct(cells);
            let scored: Vec<Scored> = par_map(&keys, self.threads, |s| {
                hairpin(&dna_at, s).unwrap_or((f64::NAN, Flags::NONE))
            });
            scored.iter().for_each(|(_, f)| flags |= *f);
            folds.push(Some((scored.into_iter().map(|(v, _)| v).collect(), of)));
        }
        let mut values = Vec::with_capacity(rows);
        let mut dg = vec![0.0; helices.len()];
        let mut fold = vec![0.0; strands.len()];
        for r in 0..rows {
            for (h, (scored, of)) in helix_dg.iter().enumerate() {
                dg[h] = scored[of[r]];
            }
            for (s, f) in folds.iter().enumerate() {
                fold[s] = f.as_ref().map_or(0.0, |(scored, of)| scored[of[r]]);
            }
            let e = Energies {
                helix_dg: &dg,
                strand_fold: &fold,
                initiation,
                junction: def.junction,
            };
            values.push(if function == "complex_dg" {
                topology.full_dg(&e, without)
            } else {
                topology.fraction(&e, without, at.temperature_c, at.strand_m)
            });
        }
        let measured = match def.target.as_deref() {
            Some("rna") => "rna",
            Some("cdna") => "cdna",
            _ => "dna",
        };
        self.note(&name, function, measured, flags);
        table.cols[m.out] = Some(Cells::Num(values));
        Ok(())
    }

    /// Evaluates one thermodynamic measurement into its column.
    pub fn measure(&mut self, plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
        if matches!(m.function.as_str(), "cross_dg" | "cross_bound") {
            return self.cross(plan, table, m);
        }
        if COMPLEX.contains(&m.function.as_str()) {
            return self.complex(plan, table, m);
        }
        let name = plan.columns[m.out].name.clone();
        let function = m.function.as_str();
        let seq_of = |v: Option<&Value>| -> Result<&[Seq], RunError> {
            match v {
                Some(Value::Column(c)) => match table.col(*c) {
                    Some(Cells::Seq(cells)) => Ok(cells.as_slice()),
                    _ => Err(runtime(format!(
                        "column `{}` is read before it is built",
                        plan.columns[*c].name
                    ))),
                },
                _ => Err(runtime(format!("`{function}` has no sequence argument"))),
            }
        };
        let seqs = seq_of(arg(&m.args, "s"))?;
        let at = conditions(arg(&m.args, "at"), function)?;
        let wash = match arg(&m.args, "wash") {
            Some(v) => Some(conditions(Some(v), function)?),
            None => None,
        };
        let target = target_of(&m.args);
        let partner: Option<&[Seq]> = match arg(&m.args, "with") {
            Some(v) => Some(seq_of(Some(v))?),
            None => None,
        };
        // The LNA of the sequences, where the plan has a mask (`upl.md` 7.2).
        let lna_s = marks_arg(plan, table, &m.lna, "s")?;
        let lna_with = marks_arg(plan, table, &m.lna, "with")?;
        // Distinct keys: the sequence, or (sequence, partner) for `dimer_dg(with:)`, each
        // with its LNA.
        type Key<'a> = (&'a [u8], &'a [u8], Option<&'a Marks>, Option<&'a Marks>);
        let mut index: HashMap<Key, usize> = HashMap::new();
        let mut keys: Vec<Key> = Vec::new();
        let rows: Vec<usize> = (0..seqs.len())
            .map(|r| {
                let key = (
                    &seqs[r][..],
                    partner.map_or(&seqs[r][..], |p| &p[r][..]),
                    marks_at(&lna_s, r),
                    match partner {
                        Some(_) => marks_at(&lna_with, r),
                        None => marks_at(&lna_s, r),
                    },
                );
                *index.entry(key).or_insert_with(|| {
                    keys.push(key);
                    keys.len() - 1
                })
            })
            .collect();
        let dna = self.model(Target::Dna);
        let model = self.model(target);
        let eng_at = model
            .at(at)
            .map_err(|e| runtime(format!("`{name}`: {e}")))?;
        let dna_at = dna.at(at).map_err(|e| runtime(format!("`{name}`: {e}")))?;
        let washed = match wash {
            Some(w) => Some((
                model.at(w).map_err(|e| runtime(format!("`{name}`: {e}")))?,
                dna.at(w).map_err(|e| runtime(format!("`{name}`: {e}")))?,
                w,
            )),
            None => None,
        };
        let scored: Vec<Scored> = par_map(&keys, self.threads, |(s, other, lna, other_lna)| {
            let r = match function {
                "duplex_dg" => duplex(&eng_at, s, *lna),
                "hairpin_dg" => hairpin(&dna_at, s),
                "dimer_dg" => dimer(&dna_at, s, other, *lna, *other_lna),
                _ => {
                    let first = occupancy(&eng_at, &dna_at, s, &at, *lna);
                    match (&washed, first) {
                        (Some((eng_w, dna_w, w)), Some((theta, flags))) => {
                            occupancy(eng_w, dna_w, s, w, *lna)
                                .map(|(t2, f2)| (worst_step(theta, t2), flags | f2))
                        }
                        (_, first) => first,
                    }
                }
            };
            r.unwrap_or((f64::NAN, Flags::NONE))
        });
        let mut flags = Flags::NONE;
        for (_, f) in &scored {
            flags |= *f;
        }
        // The lock records the stated target: `cdna` is scored as DNA and named as itself.
        let measured = if function == "hairpin_dg" || function == "dimer_dg" {
            "dna"
        } else if is_cdna(&m.args) {
            "cdna"
        } else {
            target_name(target)
        };
        self.note(&name, function, measured, flags);
        table.cols[m.out] = Some(Cells::Num(rows.iter().map(|k| scored[*k].0).collect()));
        Ok(())
    }

    /// The pairs of distinct texts whose dimer fraction reaches `max_bound` at `at` (and, when
    /// given, also at `wash`): `(i, j, target span on i, probe span on j)`, `i <= j`, spans
    /// 0-based half-open. Every pair is scored with the best duplex of the two strands; the
    /// pairs are spread over the threads. Returns the pairs and the number evaluated.
    pub fn dimer_pairs(
        &mut self,
        texts: &[Vec<u8>],
        lna: &[Option<Vec<bool>>],
        at: Conditions,
        wash: Option<Conditions>,
        max_bound: f64,
    ) -> Result<(Vec<DimerPair>, usize), RunError> {
        let eng = self
            .dna
            .at(at)
            .map_err(|e| runtime(format!("`dimer_limit`: {e}")))?;
        let eng_w = match wash {
            Some(w) => Some(
                self.dna
                    .at(w)
                    .map_err(|e| runtime(format!("`dimer_limit`: {e}")))?,
            ),
            None => None,
        };
        let n = texts.len();
        // The best duplex of texts `i` and `j`, with their LNA when either carries one.
        let best = |e: &upl_thermo::Engine, i: usize, j: usize| match (&lna[i], &lna[j]) {
            (None, None) => e.best_duplex(&texts[i], &texts[j]),
            (a, b) => {
                let plain = |n: usize| vec![false; n];
                e.best_duplex_lna(
                    &texts[i],
                    &texts[j],
                    a.as_ref().unwrap_or(&plain(texts[i].len())),
                    b.as_ref().unwrap_or(&plain(texts[j].len())),
                )
            }
        };
        // Row i holds the pairs (i, j >= i). Rows are of unequal length: long and short rows
        // alternate (0, n-1, 1, n-2, ...) so that the contiguous chunks of the workers carry
        // about the same number of pairs; the pairs are sorted afterwards.
        let firsts: Vec<usize> = (0..n)
            .map(|k| if k % 2 == 0 { k / 2 } else { n - 1 - k / 2 })
            .collect();
        let per_row: Vec<(Vec<DimerPair>, Flags)> = par_map(&firsts, self.threads, |&i| {
            let mut out = Vec::new();
            let mut flags = Flags::NONE;
            for j in i..n {
                let Ok(Some(d)) = best(&eng, i, j) else {
                    continue;
                };
                let theta = |dg: f64, c: &Conditions| {
                    upl_thermo::bound_fraction(dg, 0.0, c.temperature_c, c.strand_m)
                };
                let mut bound = theta(d.energy.dg, &at);
                let mut f = d.energy.flags;
                if bound >= max_bound {
                    if let (Some(e), Some(w)) = (&eng_w, &wash) {
                        bound = match best(e, i, j) {
                            Ok(Some(dw)) => {
                                f |= dw.energy.flags;
                                bound.min(theta(dw.energy.dg, w))
                            }
                            _ => 0.0,
                        };
                    }
                }
                if bound >= max_bound {
                    flags |= f;
                    out.push(DimerPair {
                        first: i,
                        second: j,
                        first_span: d.target_span,
                        second_span: d.probe_span,
                        dg: d.energy.dg,
                        bound,
                    });
                }
            }
            (out, flags)
        });
        let mut pairs = Vec::new();
        let mut flags = Flags::NONE;
        for (p, f) in per_row {
            pairs.extend(p);
            flags |= f;
        }
        pairs.sort_by_key(|p| (p.first, p.second));
        self.note("dimer_limit", "dimer_limit", "dna", flags);
        Ok((pairs, n * (n + 1) / 2))
    }

    /// The `thermo` entry of the lock file's `backends`: parameter sets and model choices per
    /// target type, and (after the run) the approximation flags each measurement used.
    pub fn lock(&self) -> Json {
        let spec = |s: &Spec| {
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
        let flags: Map<String, Json> = self
            .used
            .iter()
            .map(|(name, u)| {
                (
                    name.clone(),
                    json!({
                        "function": u.function,
                        "targets": u.targets.iter().collect::<Vec<_>>(),
                        "flags": u.flags.names(),
                    }),
                )
            })
            .collect();
        let mut entry = json!({
            "backend": "thermo",
            "measures": self.measures,
            "steps": self.steps,
            "program": PROGRAM,
            "version": env!("CARGO_PKG_VERSION"),
            "index": null,
            "index_verified": null,
            "parameters": {
                "salt_by_stage": self.salt.stages,
                "hairpin_salt": "SantaLucia1998",
                "dna": spec(&Spec { salt: self.salt.dna_salt(), ..self.dna.spec }),
                "rna": spec(&self.rna.spec),
                "duplex": "minimum free energy of one intermolecular helix (two-state)",
                "hairpin": "DNA minimum free energy without multibranch loops; formamide not applied",
                "bound_fraction": "theta = K[P]/(1+K[P]), K = exp(-(dG_duplex - min(dG_hairpin, 0))/RT), probe excess at `probe`",
                "dimer": "theta of the best duplex of the two strands, both at `probe`; no hairpin competitor",
                "wash": "bound = min(theta at hybridisation, theta at wash)",
            },
            "flags_used": flags,
        });
        if !self.lna.is_empty() {
            entry["parameters"]["lna"] = json!({
                "sets": self.dna.spec.lna_set_ids(),
                "on_reference_set": self.dna.spec.lna_on_reference_set(),
                "measures": self.lna,
                "model": "nucleotide(\"LNA\") of the measured sequence scored with the \
                    increments of Owczarzy 2011 on the DNA/DNA stacks: a matched stack with \
                    LNA in one strand opposite DNA, and a single mismatch at the centre of \
                    three consecutive LNAs; every other context is the DNA term and sets an \
                    `lna_*` flag; 1 M Na+ parameters with the salt and formamide terms of \
                    DNA duplexes; +C is 5-methylcytosine LNA",
                "not_scored": "RNA targets (flag lna_hybrid_standin), hairpins and folds \
                    (the competitor of bound_fraction: flag lna_hairpin_as_dna), complexes, \
                    tm, and the off-target and subject searches with their recall bound \
                    are scored as DNA",
            });
        }
        if !self.lna_as_dna.is_empty() {
            entry["parameters"]["lna_scored_as_dna"] = json!(self.lna_as_dna);
        }
        if self.complex_used {
            entry["parameters"]["complex"] = json!(
                "partition function over the declared assembly states: every subset of strands \
                 that holds the anchor and is connected through declared helices, each declared \
                 helix between present strands fully formed and scored as duplex_dg scores its \
                 sequence (RNA/DNA set for a helix on an RNA target); (strands - 1) duplex \
                 initiations per state, the surplus taken out at the DNA/DNA value; the \
                 user-declared junction energy per complete junction; every strand but the \
                 anchor at `probe` and set against its own DNA hairpin; no dangling ends, no \
                 coaxial stacking, no other pairing; uncalibrated"
            );
        }
        if self.sites_used {
            entry["parameters"]["complex_sites"] = json!(
                "identical independent sites, both strands finite: each site binds with the \
                 two-state constant of its helix, Kd = exp((duplex_dg - min(hairpin_dg of the \
                 binding strand, 0)) / RT), DNA/DNA; occupancy = the physical root of the \
                 mass balance with sites = copies x [first strand] and the total of the \
                 binding strand (from `strands:` of the conditions, else `probe`); \
                 complex_fraction = occupancy^copies; then: the same at each later step with \
                 every total divided by `dilution`, the lowest step returned; equilibrium \
                 only (no rates, no lifetimes: with the free strand removed the equilibrium \
                 is full dissociation), no modified nucleotides, no strand bridging two \
                 sites or two carriers; uncalibrated"
            );
        }
        entry
    }
}

/// The built-in measurements among `functions` that read LNA and score it as DNA, by column
/// name, with the reason the plan gives (`upl.md` 7.2): for the lock entry of their back end.
pub(crate) fn lna_as_dna(plan: &Plan, functions: &[&str]) -> BTreeMap<String, String> {
    plan.measures()
        .into_iter()
        .filter(|m| m.external.is_none() && functions.contains(&m.function.as_str()))
        .filter_map(|m| Some((plan.columns[m.out].name.clone(), m.lna_as_dna.clone()?)))
        .collect()
}

/// The LNA marks of one row of an argument; `None` without a mask or without LNA there.
fn marks_at(of: &Option<Vec<Option<Marks>>>, row: usize) -> Option<&Marks> {
    of.as_ref().and_then(|v| v[row].as_ref())
}

/// The distinct sequences of one column, and for every row the index of its sequence.
fn distinct(cells: &[Seq]) -> (Vec<&[u8]>, Vec<usize>) {
    let mut index: HashMap<&[u8], usize> = HashMap::new();
    let mut keys: Vec<&[u8]> = Vec::new();
    let of = cells
        .iter()
        .map(|s| {
            *index.entry(&s[..]).or_insert_with(|| {
                keys.push(&s[..]);
                keys.len() - 1
            })
        })
        .collect();
    (keys, of)
}

/// A pair of texts of `dimer_limit` over the bound.
#[derive(Debug, Clone)]
pub struct DimerPair {
    pub first: usize,
    pub second: usize,
    pub first_span: (usize, usize),
    pub second_span: (usize, usize),
    pub dg: f64,
    pub bound: f64,
}

/// dG of `s` with its perfect complement. With `lna`: the LNAs of `s` on its row and those
/// of the complementary strand on the other (`thermo.md` 18).
fn duplex(eng: &upl_thermo::Engine, s: &[u8], lna: Option<&Marks>) -> Option<Scored> {
    let aln = Alignment::perfect(s).ok()?;
    let e = match lna {
        None => eng.evaluate_dg(&aln).ok()?,
        Some(m) => {
            // `Alignment::perfect` is `antiparallel(rc(s), s)`: the complement 5'->3'.
            let complement: Vec<bool> = m.partner.iter().rev().copied().collect();
            eng.evaluate_dg_lna(&aln, &LnaColumns::antiparallel(&complement, &m.own))
                .ok()?
        }
    };
    Some((e.dg, e.flags))
}

/// The DNA hairpin of `s`: 0 when nothing folds.
pub(crate) fn hairpin(eng: &upl_thermo::Engine, s: &[u8]) -> Option<Scored> {
    let h = eng.hairpin(s).ok()?;
    Some((h.energy.dg.min(0.0), h.energy.flags))
}

/// The most stable duplex of `s` with `other` (itself for a self-dimer): 0 when none is more
/// stable than the free strands.
///
/// Each strand is the molecule written: with LNA, its own (`Marks::own`).
fn dimer(
    eng: &upl_thermo::Engine,
    s: &[u8],
    other: &[u8],
    lna: Option<&Marks>,
    other_lna: Option<&Marks>,
) -> Option<Scored> {
    upl_thermo::encode(s).ok()?;
    upl_thermo::encode(other).ok()?;
    let own = |m: Option<&Marks>, n: usize| m.map_or_else(|| vec![false; n], |m| m.own.clone());
    let best = if lna.is_none() && other_lna.is_none() {
        eng.best_duplex(other, s)
    } else {
        eng.best_duplex_lna(other, s, &own(other_lna, other.len()), &own(lna, s.len()))
    };
    match best.ok()? {
        Some(d) => Some((d.energy.dg.min(0.0), d.energy.flags)),
        None => Some((0.0, Flags::NONE)),
    }
}

/// theta of `s` on its perfect complement at `c`, with the DNA hairpin of `s` as competitor.
pub(crate) fn occupancy(
    eng: &upl_thermo::Engine,
    dna: &upl_thermo::Engine,
    s: &[u8],
    c: &Conditions,
    lna: Option<&Marks>,
) -> Option<Scored> {
    let (dg, f1) = duplex(eng, s, lna)?;
    let (fold, f2) = hairpin(dna, s)?;
    // The competitor is the DNA hairpin also for a strand with LNA: no mask exists for it.
    let unmasked = match lna {
        Some(m) if m.own.contains(&true) && !f1.contains(Flags::LNA_HYBRID_STANDIN) => {
            Flags::LNA_HAIRPIN_AS_DNA
        }
        _ => Flags::NONE,
    };
    Some((
        upl_thermo::bound_fraction(dg, fold, c.temperature_c, c.strand_m),
        f1 | f2 | unmasked,
    ))
}
