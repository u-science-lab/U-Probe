//! What needs a program without an index, and the probe-set optimisers built on them:
//! `fold` (RNAfold, or the same energies in process), `cross_hybridization` (blastn-short of
//! the oligos against each other, or with `search: exhaustive` its exhaustive in-process
//! counterpart, `compiler/spec/cross-hybridization.md`) and
//! `isoform_coverage` (exact binding on every annotated transcript), each as U-Probe
//! 0.7.0 computes it (`attributes/_attributes.py` `cal_target_fold_score`,
//! `process/cross_hybridization.py`, `process/isoform_coverage.py`,
//! `gen/evaluation_transcripts.py`).

// Maps keyed by tuples of units, columns and spans; naming each would not make them clearer.
#![allow(clippy::type_complexity)]

use crate::bind::Bound;
use crate::eval::{arg, seq_at};
use crate::select::Kept;
use crate::table::{Cells, Table};
use crate::{RunError, BACKEND_FAILED, MISSING_PROGRAM, NOTE_EXTERNAL_ONLY, RUNTIME, STEP_FAILED};
use serde_json::{json, Map, Value as Json};
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, HashSet};
use std::path::Path;
use upl_align::blast::{Blastn, Hsp};
use upl_align::fold::{Folder, NativeFold, RnaFold};
use upl_align::tools::Tools;
use upl_align::xhyb::{Filter, NativeCross};
use upl_align::Backend;
use upl_plan::{ColumnId, Measure, Op, Origin, Plan, SeqExpr, Step, Value};
use upl_syntax::{Diagnostic, Span};

fn failed(e: upl_align::AlignError) -> RunError {
    RunError::new(BACKEND_FAILED, e.message)
}

fn step_error(message: impl Into<String>) -> RunError {
    RunError::new(STEP_FAILED, message)
}

/// The programs of a run that search no index, their caches and the optimiser reports.
/// What [`Programs::cross_conflicts`] finds.
pub(crate) struct Conflicts {
    /// The row of each unit.
    pub unit_rows: Vec<usize>,
    /// The unit of every row of the table.
    pub unit_of: Vec<usize>,
    /// Pairs of units `(a, b)`, `a <= b` (`a == b`: a unit that pairs with itself).
    pub edges: BTreeSet<(usize, usize)>,
    /// The number of alignments inside an allowed interaction.
    pub allowed: usize,
}

pub struct Programs {
    threads: usize,
    fold: Option<(Folder, String, Vec<String>)>,
    /// MFE by (bits of the temperature, sequence).
    folded: HashMap<(u64, Vec<u8>), f64>,
    /// `cross_hybridization` with `search: seeded` (the default, under every back end): blastn.
    blastn: Option<Cross>,
    /// `cross_hybridization` with `search: exhaustive`.
    exhaustive: Option<Cross>,
    /// The thermodynamic measurements and `dimer_limit` (`thermo.md` 11).
    pub(crate) thermo: Option<crate::thermo::Thermo>,
    /// The measurements against named subjects (`upl.md` 9.1).
    pub(crate) subjects: Option<crate::subject::State>,
    /// The pairs `dimer_limit` scored in its last search.
    dimer_evaluated: usize,
    /// `summary.json` `optimizer`: one entry per optimiser that ran.
    pub reports: Map<String, Json>,
    /// Notes of [`Programs::open`] (`W0751`).
    pub notes: Vec<Diagnostic>,
}

/// What answers `cross_hybridization`: blastn (`search: seeded`, the default under every
/// back end), or the exhaustive search in process (`search: exhaustive`: it needs neither a
/// program nor an index, `cross-hybridization.md`).
enum Cross {
    Blast(Blastn, String),
    Native(NativeCross),
}

impl Cross {
    /// The opposite-strand HSPs that may pass `filter` (blastn: every HSP; the filter is
    /// applied after either way).
    fn hits(&self, queries: &[&[u8]], filter: Filter) -> Result<Vec<Hsp>, RunError> {
        match self {
            Cross::Blast(b, _) => b.all_against_all(queries).map_err(failed),
            Cross::Native(n) => n.all_against_all(queries, filter).map_err(failed),
        }
    }
    fn clock(&self) -> &upl_align::search::Clock {
        match self {
            Cross::Blast(b, _) => b.clock(),
            Cross::Native(n) => n.clock(),
        }
    }
}

/// The built-in select steps of the plan with this name.
fn has_step(plan: &Plan, name: &str) -> bool {
    !steps(plan, name).is_empty()
}

/// The built-in select steps of the plan with this name.
fn steps<'p>(plan: &'p Plan, name: &str) -> Vec<&'p Step> {
    plan.nodes
        .iter()
        .filter_map(|n| match &n.op {
            Op::Select(s) if s.external.is_none() && s.function == name => Some(s),
            _ => None,
        })
        .collect()
}

/// `cross_hybridization(search: exhaustive)`: the in-process search was asked for.
fn exhaustive(step: &Step) -> bool {
    matches!(arg(&step.args, "search"), Some(Value::Word(w)) if w == "exhaustive")
}

impl Programs {
    /// Finds the programs the plan needs. `Ok(None)`: it needs none. `fold` runs in process
    /// unless `backend` is `external` (`native-fold.md` 5).
    pub fn open(
        plan: &Plan,
        tools_dir: Option<&Path>,
        threads: usize,
        backend: Backend,
    ) -> Result<Option<Programs>, Vec<Diagnostic>> {
        let folds: Vec<String> = plan
            .measures()
            .into_iter()
            .filter(|m| m.external.is_none() && m.function == "fold")
            .map(|m| plan.columns[m.out].name.clone())
            .collect();
        let crosses = steps(plan, "cross_hybridization");
        let wants_blastn = crosses.iter().any(|s| !exhaustive(s));
        let wants_exhaustive = crosses.iter().any(|s| exhaustive(s));
        let thermo = crate::thermo::Thermo::wanted(plan);
        let subjects = crate::subject::wanted(plan);
        if folds.is_empty()
            && crosses.is_empty()
            && !has_step(plan, "isoform_coverage")
            && !thermo
            && !subjects
        {
            return Ok(None);
        }
        let tools = Tools::with_dir(tools_dir);
        let mut errors = Vec::new();
        // At the measurement or the select step that needs the program.
        let mut missing = |e: upl_align::AlignError, at: Span| {
            errors.push(Diagnostic::error(MISSING_PROGRAM, at, e.message))
        };
        let version = |program: &str| tools.version(program).unwrap_or_else(|_| "unknown".into());
        let fold = if folds.is_empty() {
            None
        } else if backend != upl_align::Backend::External {
            Some((
                Folder::Native(NativeFold::default()),
                upl_align::fold::native_version(),
                folds,
            ))
        } else {
            match RnaFold::new(&tools) {
                Ok(f) => Some((
                    Folder::External(f),
                    version(upl_align::fold::PROGRAM),
                    folds,
                )),
                Err(e) => {
                    missing(e, plan.spans.column(&folds[0]));
                    None
                }
            }
        };
        // blastn under every back end unless the step opts into the exhaustive search: the
        // two find different conflicts (`cross-hybridization.md` 5).
        let at = plan.spans.step("cross_hybridization");
        let mut notes = Vec::new();
        let blastn = if !wants_blastn {
            None
        } else {
            match Blastn::new(&tools) {
                Ok(b) => {
                    if backend != Backend::External {
                        notes.push(Diagnostic::warning(
                            NOTE_EXTERNAL_ONLY,
                            at,
                            format!(
                                "`cross_hybridization` runs on blastn although `--backend {}` \
                                 was asked: its identity and length minima are calibrated to \
                                 the alignments blastn's seeded search reports, and the \
                                 in-process `search: exhaustive` finds more conflicts \
                                 (cross-hybridization.md)",
                                backend.as_str()
                            ),
                        ));
                    }
                    Some(Cross::Blast(b, version(upl_align::blast::PROGRAM)))
                }
                Err(mut e) => {
                    e.message.push_str(
                        ". `cross_hybridization(search: exhaustive)` runs in process without \
                         blastn, but its results differ: it finds every conflict blastn finds \
                         and more, so more units are removed (cross-hybridization.md)",
                    );
                    missing(e, at);
                    None
                }
            }
        };
        let exhaustive = wants_exhaustive.then(|| Cross::Native(NativeCross::new(threads)));
        if !errors.is_empty() {
            return Err(errors);
        }
        Ok(Some(Programs {
            threads: threads.max(1),
            fold,
            folded: HashMap::new(),
            blastn,
            exhaustive,
            thermo: thermo.then(|| crate::thermo::Thermo::new(plan, threads)),
            subjects: subjects.then(|| crate::subject::State::new(plan, threads)),
            dimer_evaluated: 0,
            reports: Map::new(),
            notes,
        }))
    }

    /// The `backends` entries of the lock file.
    pub fn lock(&self) -> Vec<Json> {
        let mut out = Vec::new();
        if let Some((folder, version, measures)) = &self.fold {
            // The same `parameters` for both: they name the model, which is the same.
            out.push(json!({
                "backend": "fold", "measures": measures, "program": folder.program(),
                "version": version, "index": null, "index_verified": null,
                "parameters": "--noPS -T <temperature of the conditions>; RNA parameters, dangles 2",
            }));
        }
        for cross in [&self.blastn, &self.exhaustive].into_iter().flatten() {
            out.push(match cross {
            Cross::Blast(_, version) => json!({
                "backend": "cross_hybridization", "search": "seeded", "measures": [],
                "program": upl_align::blast::PROGRAM, "version": version, "index": null,
                "index_verified": null,
                "parameters": "-task blastn-short -word_size 4 -dust no -soft_masking false -evalue 1000000",
            }),
            Cross::Native(_) => json!({
                "backend": "cross_hybridization", "search": "exhaustive", "measures": [],
                "program": upl_align::xhyb::PROGRAM, "version": upl_align::xhyb::version(),
                "index": null, "index_verified": null,
                "parameters": upl_align::xhyb::PARAMETERS,
            }),
            });
        }
        if let Some(t) = &self.thermo {
            out.push(t.lock());
        }
        if let Some(s) = &self.subjects {
            out.push(s.lock());
        }
        out
    }

    /// Gives the subject measurements the subjects the binding resolved.
    pub fn bind_subjects(&mut self, subjects: &crate::subject::Subjects) {
        if let Some(state) = self.subjects.as_mut() {
            state.bind(subjects);
        }
    }

    /// `subject_mismatches`, `subject_dg`, `subject_bound` (`upl.md` 9.1).
    pub fn subject_measure(
        &mut self,
        plan: &Plan,
        table: &mut Table,
        m: &Measure,
    ) -> Result<(), RunError> {
        self.subjects
            .as_mut()
            .ok_or_else(|| RunError::new(BACKEND_FAILED, "the subjects are not bound"))?
            .measure(plan, table, m)
    }

    /// `duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg` (`thermo.md` 11).
    pub fn thermo_measure(
        &mut self,
        plan: &Plan,
        table: &mut Table,
        m: &Measure,
    ) -> Result<(), RunError> {
        self.thermo
            .as_mut()
            .ok_or_else(|| RunError::new(BACKEND_FAILED, "the thermodynamic model is not bound"))?
            .measure(plan, table, m)
    }

    /// `dimer_limit(...)` (`thermo.md` 11.4): the conflicts of [`Programs::cross_conflicts`]
    /// with a pair of units in conflict when their dimer fraction reaches `max_bound` at the
    /// hybridisation conditions and, when given, also at the wash; pruned as
    /// `cross_hybridization` prunes.
    pub fn dimer_limit(
        &mut self,
        plan: &Plan,
        table: &Table,
        step: &Step,
    ) -> Result<Kept, RunError> {
        let started = std::time::Instant::now();
        let conflicts = self.cross_conflicts(plan, table, step)?;
        let seconds = started.elapsed().as_secs_f64();
        let pairs = self.dimer_evaluated;
        let mut extra = Map::new();
        extra.insert("pairs_evaluated".into(), json!(pairs));
        extra.insert("seconds".into(), json!((seconds * 1000.0).round() / 1000.0));
        extra.insert("threads".into(), json!(self.threads));
        Ok(self.prune(plan, table, step, conflicts, "dimer_limit", extra))
    }

    /// Seconds spent inside the programs, and the number of calls (the in-process folder is
    /// not a program).
    pub fn external_seconds(&self) -> (f64, u64) {
        let mut total = (0.0, 0);
        if let Some((Folder::External(f), ..)) = &self.fold {
            total = (total.0 + f.clock().seconds(), total.1 + f.clock().calls());
        }
        for c in [&self.blastn, &self.exhaustive].into_iter().flatten() {
            total = (total.0 + c.clock().seconds(), total.1 + c.clock().calls());
        }
        total
    }

    /// `fold(s, at:)`: minus the minimum free energy at the temperature of the conditions,
    /// two decimals; undefined for the empty sequence. One RNAfold call (or one in-process
    /// batch) for the sequences not folded yet at that temperature.
    pub fn fold(&mut self, plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
        let temperature = match m.conditions() {
            Some(Value::Record { fields, .. }) => arg(fields, "temperature")
                .and_then(|v| v.number_in(Some("C")))
                .ok_or_else(|| {
                    RunError::new(RUNTIME, "the conditions of `fold` declare no `temperature`")
                })?,
            _ => return Err(RunError::new(RUNTIME, "`fold` has no conditions")),
        };
        let cells = match arg(&m.args, "s") {
            Some(Value::Column(c)) => match table.col(*c) {
                Some(Cells::Seq(cells)) => cells,
                _ => {
                    return Err(RunError::new(
                        RUNTIME,
                        format!(
                            "column `{}` is read before it is built",
                            plan.columns[*c].name
                        ),
                    ))
                }
            },
            _ => return Err(RunError::new(RUNTIME, "`fold` has no sequence argument")),
        };
        let bits = temperature.to_bits();
        let mut todo: Vec<&[u8]> = Vec::new();
        let mut seen: HashSet<&[u8]> = HashSet::new();
        for s in cells {
            if !self.folded.contains_key(&(bits, s.to_vec())) && seen.insert(&s[..]) {
                todo.push(s);
            }
        }
        if !todo.is_empty() {
            let (program, ..) = self
                .fold
                .as_ref()
                .ok_or_else(|| RunError::new(BACKEND_FAILED, "the folder is not bound"))?;
            let energies = program
                .mfe(&todo, temperature, self.threads)
                .map_err(failed)?;
            for (s, e) in todo.iter().zip(energies) {
                self.folded.insert((bits, s.to_vec()), e);
            }
        }
        let out: Vec<f64> = cells
            .iter()
            .map(|s| {
                let mfe = self.folded[&(bits, s.to_vec())];
                // 0.7.0: `-mfe`, rounded to 2 decimals (RNAfold prints 2 decimals).
                if mfe == 0.0 {
                    0.0
                } else {
                    -mfe
                }
            })
            .collect();
        table.cols[m.out] = Some(Cells::Num(out));
        Ok(())
    }

    /// `cross_hybridization(...)`, 0.7.0 `process/cross_hybridization.py`.
    ///
    /// A unit is the first row of each (target, oligo tuple). The listed sequences of every
    /// unit, each with its owner oligo and offset, are collected by distinct text and aligned
    /// all against all; an opposite-strand HSP that meets identity, length and coverage is a
    /// conflict between every pair of units holding the two sequences, unless both ends lie
    /// inside an allowed pair of parts or it joins a sequence with itself in one oligo.
    /// Units are then removed greedily (highest degree, or largest target first; ties: the
    /// later unit) until no conflict is left. Kept units stay in their order.
    pub fn cross_hybridization(
        &mut self,
        plan: &Plan,
        table: &Table,
        step: &Step,
    ) -> Result<Kept, RunError> {
        let conflicts = self.cross_conflicts(plan, table, step)?;
        Ok(self.prune(
            plan,
            table,
            step,
            conflicts,
            "cross_hybridization",
            Map::new(),
        ))
    }

    /// Removes units greedily until no conflict is left (0.7.0 `_prune`) and writes the
    /// report `name` of `summary.json` `optimizer`, with the entries of `extra` added.
    fn prune(
        &mut self,
        plan: &Plan,
        table: &Table,
        step: &Step,
        conflicts: Conflicts,
        name: &str,
        extra: Map<String, Json>,
    ) -> Kept {
        let by_region =
            matches!(arg(&step.args, "strategy"), Some(Value::Word(w)) if w == "by_larger_region");
        let Conflicts {
            unit_rows,
            unit_of,
            edges,
            allowed,
        } = conflicts;
        // Pruning (0.7.0 `_prune`).
        let targets: Vec<usize> = unit_rows.iter().map(|r| table.target[*r]).collect();
        let mut removed: HashSet<usize> = edges
            .iter()
            .filter(|(a, b)| a == b)
            .map(|(a, _)| *a)
            .collect();
        let mut counts: HashMap<usize, i64> = HashMap::new();
        for (unit, t) in targets.iter().enumerate() {
            if !removed.contains(&unit) {
                *counts.entry(*t).or_insert(0) += 1;
            }
        }
        let mut neighbours: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        for &(a, b) in &edges {
            if !removed.contains(&a) && !removed.contains(&b) {
                neighbours.entry(a).or_default().insert(b);
                neighbours.entry(b).or_default().insert(a);
            }
        }
        // The smallest (-target size, -degree, -unit) goes first.
        let priority = |unit: usize,
                        counts: &HashMap<usize, i64>,
                        neighbours: &BTreeMap<usize, BTreeSet<usize>>| {
            let size = if by_region { counts[&targets[unit]] } else { 0 };
            (size, neighbours[&unit].len(), unit)
        };
        let mut heap: BinaryHeap<(i64, usize, usize)> = neighbours
            .keys()
            .map(|u| priority(*u, &counts, &neighbours))
            .collect();
        while let Some(entry) = heap.pop() {
            let unit = entry.2;
            if neighbours[&unit].is_empty() {
                continue;
            }
            let current = priority(unit, &counts, &neighbours);
            if entry != current {
                heap.push(current);
                continue;
            }
            removed.insert(unit);
            *counts.get_mut(&targets[unit]).expect("counted") -= 1;
            let others = std::mem::take(neighbours.get_mut(&unit).expect("present"));
            for other in others {
                neighbours.get_mut(&other).expect("present").remove(&unit);
            }
        }
        let keep: Vec<usize> = (0..unit_rows.len())
            .filter(|u| !removed.contains(u))
            .collect();
        let mut per_target = Map::new();
        for t in targets.iter().copied().collect::<BTreeSet<_>>() {
            let count =
                |units: &mut dyn Iterator<Item = usize>| units.filter(|u| targets[*u] == t).count();
            per_target.insert(
                plan.targets[t].name.clone(),
                json!({
                    "input_units": count(&mut (0..unit_rows.len())),
                    "output_units": count(&mut keep.iter().copied()),
                }),
            );
        }
        let mut report = json!({
                "input_units": unit_rows.len(),
                "output_units": keep.len(),
                "conflicts_before": edges.len(),
                "conflicts_after": edges
                    .iter()
                    .filter(|(a, b)| !removed.contains(a) && !removed.contains(b))
                    .count(),
                "allowed_interaction_count": allowed,
                "removed_units": removed.len(),
                "per_target_counts": per_target,
        });
        for (k, v) in extra {
            report[k] = v;
        }
        self.reports.insert(name.into(), report);
        Kept {
            rows: keep.into_iter().map(|u| unit_rows[u]).collect(),
            sites: None,
            units: Some(unit_of),
        }
    }

    /// The conflicts of `cross_hybridization`: the units (one row per distinct unit of a
    /// target) and the pairs of units with an alignment that meets the step's minima outside
    /// an allowed interaction. The step prunes this graph; `audit` reports its edges.
    pub(crate) fn cross_conflicts(
        &mut self,
        plan: &Plan,
        table: &Table,
        step: &Step,
    ) -> Result<Conflicts, RunError> {
        let percent = |name: &str, default: f64| {
            arg(&step.args, name)
                .and_then(|v| v.number_in(Some("%")))
                .unwrap_or(default)
        };
        let dimer = step.function == "dimer_limit";
        let (identity, coverage) = if dimer {
            (0.0, 0.0)
        } else {
            (percent("identity", 80.0), percent("coverage", 0.0))
        };
        let minimum = if dimer {
            0
        } else {
            arg(&step.args, "min_length")
                .and_then(Value::number)
                .unwrap_or(10.0) as i64
        };
        let listed = |name: &str| -> Vec<ColumnId> {
            let mut out = Vec::new();
            if let Some(v) = arg(&step.args, name) {
                v.columns(&mut out);
            }
            out
        };
        let unit_columns: Vec<ColumnId> = listed("unit")
            .into_iter()
            .filter(|c| table.col(*c).is_some())
            .collect();
        let selected = listed("oligos");
        // (first, second, across the pool) by owner pair, both directions.
        let mut rules: HashMap<(ColumnId, ColumnId), Vec<(ColumnId, ColumnId, bool)>> =
            HashMap::new();
        let mut requested: Vec<ColumnId> = selected.clone();
        let exprs = build_exprs(plan);
        let owner_of = |c: ColumnId| -> Result<ColumnId, RunError> {
            if unit_columns.contains(&c) {
                return Ok(c);
            }
            unit_columns
                .iter()
                .copied()
                .find(|o| exprs.get(o).is_some_and(|e| holds(plan, &exprs, e, c)))
                .ok_or_else(|| {
                    step_error(format!(
                        "`cross_hybridization`: `{}` is neither an emitted oligo nor a \
                         concatenation operand of one",
                        plan.columns[c].name
                    ))
                })
        };
        if let Some(Value::List(items)) = arg(&step.args, "allow") {
            for item in items {
                let Value::Record {
                    function, fields, ..
                } = item
                else {
                    continue;
                };
                let mut pair = Vec::new();
                fields.iter().for_each(|(_, v)| v.columns(&mut pair));
                let [first, second] = pair[..] else {
                    return Err(step_error("an allowed interaction names two sequences"));
                };
                let pool = function == "across_pool";
                let (a, b) = (owner_of(first)?, owner_of(second)?);
                rules.entry((a, b)).or_default().push((first, second, pool));
                rules.entry((b, a)).or_default().push((second, first, pool));
                requested.extend([first, second]);
            }
        }
        let mut owners: BTreeMap<ColumnId, ColumnId> = BTreeMap::new();
        for c in &requested {
            owners.insert(*c, owner_of(*c)?);
        }
        let no_index = vec![None; table.rows()];
        let seq_of = |c: ColumnId, row: usize| table.col(c).map_or(&[][..], |cells| cells.seq(row));

        // Units, the spans of every requested name in them, and where each text occurs.
        let mut unit_ids: HashMap<(usize, Vec<&[u8]>), usize> = HashMap::new();
        let mut unit_rows: Vec<usize> = Vec::new();
        let mut unit_of: Vec<usize> = Vec::with_capacity(table.rows());
        let mut spans: Vec<HashMap<ColumnId, Vec<(usize, usize)>>> = Vec::new();
        let mut texts: Vec<Vec<u8>> = Vec::new();
        // `dimer_limit`: the LNA of the emitted oligos (`upl.md` 7.2). The same letters with
        // other LNAs are another molecule, so a text is its letters and its LNAs.
        let mut owner_lna: HashMap<ColumnId, Vec<Option<crate::eval::Marks>>> = HashMap::new();
        if dimer {
            for (column, mask) in &step.lna {
                owner_lna.insert(*column, crate::eval::marks_of(plan, table, mask)?);
            }
        }
        let mut text_lna: Vec<Option<Vec<bool>>> = Vec::new();
        let mut text_ids: HashMap<(Vec<u8>, Option<Vec<bool>>), usize> = HashMap::new();
        let mut copies: Vec<BTreeSet<(usize, ColumnId, usize)>> = Vec::new();
        for row in 0..table.rows() {
            let key = (
                table.target[row],
                unit_columns.iter().map(|c| seq_of(*c, row)).collect(),
            );
            let next = unit_rows.len();
            let unit = *unit_ids.entry(key).or_insert(next);
            unit_of.push(unit);
            if unit != next {
                continue;
            }
            unit_rows.push(row);
            let mut mine: HashMap<ColumnId, Vec<(usize, usize)>> = HashMap::new();
            for owner in owners.values().copied().collect::<BTreeSet<_>>() {
                let text = seq_of(owner, row);
                if text.is_empty() {
                    return Err(step_error(format!(
                        "`cross_hybridization`: the oligo `{}` of unit {next} is empty",
                        plan.columns[owner].name
                    )));
                }
                mine.entry(owner).or_default().push((0, text.len()));
                if owners.iter().any(|(c, o)| *o == owner && *c != owner) {
                    if let Some(e) = exprs.get(&owner) {
                        part_spans(
                            plan, table, &exprs, e, row, &no_index, 0, &owners, &mut mine,
                        )?;
                    }
                }
            }
            for name in &selected {
                let owner = owners[name];
                for &(start, end) in mine.get(name).map_or(&[][..], |v| v) {
                    if start < end {
                        let text = seq_of(owner, row)[start..end].to_vec();
                        let lna = owner_lna
                            .get(&owner)
                            .and_then(|rows| rows[row].as_ref())
                            .map(|m| m.own[start..end].to_vec())
                            .filter(|m| m.contains(&true));
                        let id =
                            *text_ids
                                .entry((text.clone(), lna.clone()))
                                .or_insert_with(|| {
                                    texts.push(text);
                                    text_lna.push(lna);
                                    copies.push(BTreeSet::new());
                                    texts.len() - 1
                                });
                        copies[id].insert((next, owner, start));
                    }
                }
            }
            spans.push(mine);
        }
        let within = |unit: usize, name: ColumnId, start: usize, end: usize| {
            spans[unit]
                .get(&name)
                .is_some_and(|v| v.iter().any(|(a, b)| *a <= start && end <= *b))
        };

        // Conflicts.
        let mut edges: BTreeSet<(usize, usize)> = BTreeSet::new();
        let mut allowed: HashSet<[(usize, ColumnId, usize, usize); 2]> = HashSet::new();
        if !texts.is_empty() {
            let hits = if dimer {
                self.dimer_hits(&texts, &text_lna, step)?
            } else {
                let program = if exhaustive(step) {
                    &self.exhaustive
                } else {
                    &self.blastn
                };
                let program = program.as_ref().ok_or_else(|| {
                    RunError::new(
                        BACKEND_FAILED,
                        "no back end is bound for cross_hybridization",
                    )
                })?;
                let queries: Vec<&[u8]> = texts.iter().map(|t| &t[..]).collect();
                let filter = Filter {
                    identity,
                    min_length: minimum,
                };
                program.hits(&queries, filter)?
            };
            let mut seen: HashSet<[(usize, i64, i64); 2]> = HashSet::new();
            for h in hits {
                if !dimer
                    && (h.identity < identity
                        || h.length < minimum
                        || (h.qend - h.qstart) * (h.send - h.sstart) >= 0)
                {
                    continue;
                }
                let (q0, q1) = (h.qstart.min(h.qend) - 1, h.qstart.max(h.qend));
                let (s0, s1) = (h.sstart.min(h.send) - 1, h.sstart.max(h.send));
                let covered = ((q1 - q0) as f64 / texts[h.query].len() as f64)
                    .max((s1 - s0) as f64 / texts[h.subject].len() as f64);
                if 100.0 * covered < coverage {
                    continue;
                }
                let mut coordinates = [(h.query, q0, q1), (h.subject, s0, s1)];
                coordinates.sort_unstable();
                if !seen.insert(coordinates) {
                    continue;
                }
                let (q0, q1, s0, s1) = (q0 as usize, q1 as usize, s0 as usize, s1 as usize);
                for &(a, left, x) in &copies[h.query] {
                    for &(b, right, y) in &copies[h.subject] {
                        // A text paired with itself at the same place of one unit: two molecules
                        // of one oligo, a homodimer (`dimer_limit` only).
                        let homodimer = dimer && h.query == h.subject && x == y;
                        if a == b && left == right && !homodimer {
                            // Within one oligo: folding, which `fold` measures.
                            continue;
                        }
                        let exempt = rules.get(&(left, right)).is_some_and(|list| {
                            list.iter().any(|&(first, second, pool)| {
                                (pool || a == b)
                                    && within(a, first, x + q0, x + q1)
                                    && within(b, second, y + s0, y + s1)
                            })
                        });
                        if exempt {
                            let mut ends = [(a, left, x + q0, x + q1), (b, right, y + s0, y + s1)];
                            ends.sort_unstable();
                            allowed.insert(ends);
                        } else {
                            edges.insert((a.min(b), a.max(b)));
                        }
                    }
                }
            }
        }

        Ok(Conflicts {
            unit_rows,
            unit_of,
            edges,
            allowed: allowed.len(),
        })
    }

    /// The pairs of texts over `max_bound` as alignments in the form of blastn's HSPs (1-based,
    /// the second strand reversed), for the conflict search of `dimer_limit`.
    fn dimer_hits(
        &mut self,
        texts: &[Vec<u8>],
        lna: &[Option<Vec<bool>>],
        step: &Step,
    ) -> Result<Vec<Hsp>, RunError> {
        let at = crate::thermo::conditions(arg(&step.args, "at"), "dimer_limit")?;
        let wash = match arg(&step.args, "wash") {
            Some(v) => Some(crate::thermo::conditions(Some(v), "dimer_limit")?),
            None => None,
        };
        let max_bound = arg(&step.args, "max_bound")
            .and_then(Value::number)
            .unwrap_or(0.01);
        let thermo = self
            .thermo
            .as_mut()
            .ok_or_else(|| RunError::new(BACKEND_FAILED, "the thermodynamic model is not bound"))?;
        let (pairs, evaluated) = thermo.dimer_pairs(texts, lna, at, wash, max_bound)?;
        self.dimer_evaluated = evaluated;
        Ok(pairs
            .into_iter()
            .map(|p| Hsp {
                query: p.first,
                subject: p.second,
                identity: 100.0,
                length: (p.first_span.1 - p.first_span.0) as i64,
                qstart: p.first_span.0 as i64 + 1,
                qend: p.first_span.1 as i64,
                sstart: p.second_span.1 as i64,
                send: p.second_span.0 as i64 + 1,
            })
            .collect())
    }

    /// `isoform_coverage(min_probes:)`: evaluation of the final selection; removes nothing.
    pub fn isoform_coverage(&mut self, plan: &Plan, table: &Table, step: &Step, bound: &Bound) {
        let report = isoform_report(plan, table, step, bound);
        self.reports
            .insert("isoform_coverage".into(), Json::Object(report));
    }
}

/// The build expression of every built column.
fn build_exprs(plan: &Plan) -> HashMap<ColumnId, &SeqExpr> {
    let mut out = HashMap::new();
    for n in &plan.nodes {
        match &n.op {
            Op::Build(b) => {
                out.insert(b.out, &b.expr);
            }
            Op::Finalize(f) => {
                for b in &f.builds {
                    out.entry(b.out).or_insert(&b.expr);
                }
            }
            _ => {}
        }
    }
    out
}

fn operands(e: &SeqExpr) -> &[SeqExpr] {
    match e {
        SeqExpr::Concat(items) => items,
        other => std::slice::from_ref(other),
    }
}

fn is_named(plan: &Plan, c: ColumnId) -> bool {
    matches!(plan.columns[c].origin, Origin::Part | Origin::Temp)
}

/// Whether `column` is a concatenation operand of `e`, directly or inside a part.
fn holds(plan: &Plan, exprs: &HashMap<ColumnId, &SeqExpr>, e: &SeqExpr, column: ColumnId) -> bool {
    operands(e).iter().any(|o| match o {
        SeqExpr::Column(c) if *c == column => true,
        SeqExpr::Column(c) if is_named(plan, *c) => exprs
            .get(c)
            .is_some_and(|inner| holds(plan, exprs, inner, column)),
        _ => false,
    })
}

/// The half-open spans, within the owner, of every requested column among the concatenation
/// operands of `e` (0.7.0 `_part_spans`).
#[allow(clippy::too_many_arguments)]
fn part_spans(
    plan: &Plan,
    table: &Table,
    exprs: &HashMap<ColumnId, &SeqExpr>,
    e: &SeqExpr,
    row: usize,
    index: &[Option<i64>],
    mut offset: usize,
    requested: &BTreeMap<ColumnId, ColumnId>,
    out: &mut HashMap<ColumnId, Vec<(usize, usize)>>,
) -> Result<(), RunError> {
    for o in operands(e) {
        let len = match o {
            SeqExpr::Column(c) if table.col(*c).is_some() => {
                table.col(*c).expect("built").seq(row).len()
            }
            other => seq_at(plan, table, other, row, index)?.len(),
        };
        if let SeqExpr::Column(c) = o {
            if requested.contains_key(c) {
                out.entry(*c).or_default().push((offset, offset + len));
            }
            if is_named(plan, *c) {
                if let Some(inner) = exprs.get(c) {
                    part_spans(
                        plan, table, exprs, inner, row, index, offset, requested, out,
                    )?;
                }
            }
        }
        offset += len;
    }
    Ok(())
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|b| upl_seq::complement(*b)).collect()
}

fn mentions_site(plan: &Plan, exprs: &HashMap<ColumnId, &SeqExpr>, e: &SeqExpr) -> bool {
    match e {
        SeqExpr::Column(c) => match plan.columns[*c].origin {
            Origin::Site | Origin::SitePart { .. } => true,
            Origin::Temp => exprs
                .get(c)
                .is_some_and(|inner| mentions_site(plan, exprs, inner)),
            _ => false,
        },
        SeqExpr::Concat(items) => items.iter().any(|i| mentions_site(plan, exprs, i)),
        SeqExpr::Rc(inner) | SeqExpr::Reverse(inner) => mentions_site(plan, exprs, inner),
        SeqExpr::Slice { base, .. } => mentions_site(plan, exprs, base),
        SeqExpr::If {
            then, otherwise, ..
        } => mentions_site(plan, exprs, then) || mentions_site(plan, exprs, otherwise),
        _ => false,
    }
}

/// The window or window parts an oligo expression reverse-complements (0.7.0
/// `_probe_sites` / `_expression_sites`): operands `rc(site)` and `rc(site.part)`, through
/// parts; a sense copy binds nothing; any other use of the window is not understood.
fn binding_sites(
    plan: &Plan,
    exprs: &HashMap<ColumnId, &SeqExpr>,
    e: &SeqExpr,
    out: &mut BTreeSet<ColumnId>,
) -> Result<(), String> {
    let direct = |x: &SeqExpr| match x {
        SeqExpr::Column(c)
            if matches!(
                plan.columns[*c].origin,
                Origin::Site | Origin::SitePart { .. }
            ) =>
        {
            Some(*c)
        }
        _ => None,
    };
    let transcript_targets = plan.targets.iter().any(|t| t.kind == "transcript");
    for o in operands(e) {
        match o {
            SeqExpr::Rc(inner) if direct(inner).is_some() => {
                out.insert(direct(inner).expect("checked"));
            }
            // `rc(site.a + site.b)` binds what `rc(site.b) + rc(site.a)` binds. 0.7.0 does
            // not read it, and its result is kept for the protocols it can run: read only
            // in a protocol with a `transcript` target, which it cannot (`upl.md` D58).
            SeqExpr::Rc(inner)
                if transcript_targets
                    && matches!(&**inner, SeqExpr::Concat(items)
                        if !items.is_empty() && items.iter().all(|i| direct(i).is_some())) =>
            {
                out.extend(operands(inner).iter().filter_map(direct));
            }
            SeqExpr::Column(c) if is_named(plan, *c) => {
                if let Some(inner) = exprs.get(c) {
                    binding_sites(plan, exprs, inner, out)?;
                }
            }
            SeqExpr::Concat(_) => binding_sites(plan, exprs, o, out)?,
            // A conditional binds what either branch binds.
            SeqExpr::If {
                then, otherwise, ..
            } => {
                binding_sites(plan, exprs, then, out)?;
                binding_sites(plan, exprs, otherwise, out)?;
            }
            x if direct(x).is_some() => {}
            x if mentions_site(plan, exprs, x) => {
                return Err("unsupported target-dependent probe expression".into())
            }
            _ => {}
        }
    }
    Ok(())
}

/// Whether the pattern (`None`: any base) occurs in the text.
fn occurs(pattern: &[Option<u8>], text: &[u8]) -> bool {
    if pattern.is_empty() {
        return true;
    }
    if pattern.len() > text.len() {
        return false;
    }
    text.windows(pattern.len()).any(|w| {
        pattern
            .iter()
            .zip(w)
            .all(|(p, b)| p.is_none_or(|p| p == *b))
    })
}

/// The binding plan of the protocol for `isoform_coverage`: per emitted oligo, the window
/// or window parts it reverse-complements. `Err`: the reason the step reports as
/// `insufficient_data` for every target that has units, known from the plan alone.
pub fn isoform_binding(plan: &Plan) -> Result<Vec<BTreeSet<ColumnId>>, String> {
    let exprs = build_exprs(plan);
    let emitted = emitted_columns(plan);
    emitted
        .iter()
        .map(|c| {
            let mut sites = BTreeSet::new();
            match exprs.get(c) {
                Some(e) => binding_sites(plan, &exprs, e, &mut sites)?,
                None => {
                    return Err("missing binding expressions for one or more oligos".to_string())
                }
            }
            Ok(sites)
        })
        .collect::<Result<Vec<_>, String>>()
        .and_then(|sites| {
            if sites.is_empty() || sites.iter().any(BTreeSet::is_empty) {
                Err("missing binding expressions for one or more oligos".to_string())
            } else {
                Ok(sites)
            }
        })
}

fn emitted_columns(plan: &Plan) -> Vec<ColumnId> {
    plan.nodes
        .iter()
        .find_map(|n| match &n.op {
            Op::Emit(e) => Some(e.oligos.iter().map(|o| o.column).collect()),
            _ => None,
        })
        .unwrap_or_default()
}

fn isoform_report(plan: &Plan, table: &Table, step: &Step, bound: &Bound) -> Map<String, Json> {
    let threshold = arg(&step.args, "min_probes")
        .and_then(Value::number)
        .unwrap_or(1.0) as usize;
    let Some(Op::Extract(x)) = plan.nodes.first().map(|n| &n.op) else {
        return Map::new();
    };
    let emitted = emitted_columns(plan);
    let binding = isoform_binding(plan);
    let every_row_distinct = emitted.iter().any(|c| plan.columns[*c].index_dependent);
    let insufficient = |reason: &str| json!({"status": "insufficient_data", "reason": reason});
    let mut report = Map::new();
    for (t, target) in plan.targets.iter().enumerate() {
        let name = target.name.clone();
        if !target.annotated() || x.source == "genome" {
            report.insert(
                name,
                json!({"status": "not_applicable", "reason": "no transcript definition"}),
            );
            continue;
        }
        if bound.invalid.get(t).copied().unwrap_or(false) {
            continue;
        }
        let transcripts = match bound.isoforms.get(t).and_then(Option::as_ref) {
            Some(Ok(list)) if !list.is_empty() => list,
            Some(Err(reason)) => {
                report.insert(name, insufficient(reason));
                continue;
            }
            _ => {
                report.insert(name, insufficient("missing evaluation transcripts"));
                continue;
            }
        };
        let rows: Vec<usize> = (0..table.rows())
            .filter(|r| table.target[*r] == t)
            .collect();
        let sites = match (&binding, rows.is_empty()) {
            (Err(reason), false) => {
                report.insert(name, insufficient(reason));
                continue;
            }
            (Ok(sites), _) => sites.clone(),
            (Err(_), true) => Vec::new(),
        };
        let named: BTreeSet<ColumnId> = sites.iter().flatten().copied().collect();
        let seq_of = |c: ColumnId, row: usize| table.col(c).map_or(&[][..], |cells| cells.seq(row));
        let mut patterns: HashMap<(Vec<&[u8]>, usize), BTreeSet<Vec<Option<u8>>>> = HashMap::new();
        let mut order: Vec<(Vec<&[u8]>, usize)> = Vec::new();
        let mut error = None;
        for &row in &rows {
            let region = seq_of(x.site, row);
            let built: Vec<Option<&[u8]>> = emitted
                .iter()
                .map(|c| table.col(*c).map(|cells| cells.seq(row)))
                .collect();
            if region.is_empty() || built.iter().flatten().any(|s| s.is_empty()) {
                error = Some("missing target region or physical oligo sequence");
                break;
            }
            for (sequence, oligo_sites) in built.iter().zip(&sites) {
                for site in oligo_sites {
                    let segment = seq_of(*site, row);
                    if segment.is_empty()
                        || !segment
                            .iter()
                            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
                    {
                        error = Some("missing or ambiguous binding site sequence");
                        break;
                    }
                    let complement = reverse_complement(segment);
                    // An oligo numbered after selection is not built yet: not checked.
                    if sequence
                        .is_some_and(|s| !s.windows(complement.len()).any(|w| w == &complement[..]))
                    {
                        error =
                            Some("oligo sequence does not substantiate the required binding site");
                        break;
                    }
                }
            }
            if error.is_some() {
                break;
            }
            let pattern: Vec<Option<u8>> = if named.contains(&x.site) {
                region.iter().map(|b| Some(*b)).collect()
            } else {
                // The binding span of the layout: bound parts as they are, the parts
                // between them as spacers of their length.
                let bound_parts: Vec<usize> = (0..x.parts.len())
                    .filter(|i| named.contains(&x.parts[*i].column))
                    .collect();
                let (first, last) = (bound_parts[0], bound_parts[bound_parts.len() - 1]);
                (first..=last)
                    .flat_map(|i| {
                        let column = x.parts[i].column;
                        let keep = named.contains(&column);
                        seq_of(column, row).iter().map(move |b| keep.then_some(*b))
                    })
                    .collect()
            };
            let key = (
                built.iter().flatten().copied().collect::<Vec<_>>(),
                if every_row_distinct { row + 1 } else { 0 },
            );
            if !patterns.contains_key(&key) {
                order.push(key.clone());
            }
            patterns.entry(key).or_default().insert(pattern);
        }
        if let Some(reason) = error {
            report.insert(name, insufficient(reason));
            continue;
        }
        let mut counts = Map::new();
        let mut values = Vec::new();
        for (id, sequence) in transcripts {
            let n = order
                .iter()
                .filter(|unit| patterns[*unit].iter().any(|p| occurs(p, sequence)))
                .count();
            counts.insert(id.clone(), json!(n));
            values.push(n);
        }
        let total = values.len();
        let covered = values.iter().filter(|v| **v > 0).count();
        report.insert(
            name,
            json!({
                "status": "ok",
                "isoform_coverage": covered as f64 / total as f64,
                "effective_isoform_coverage":
                    values.iter().filter(|v| **v >= threshold).count() as f64 / total as f64,
                "mean_probes_per_isoform": values.iter().sum::<usize>() as f64 / total as f64,
                "min_probes_per_isoform": values.iter().min().copied().unwrap_or(0),
                "isoform_probe_counts": counts,
                "total_isoforms": total,
                "covered_isoforms": covered,
            }),
        );
    }
    report
}

#[cfg(test)]
mod tests {
    use super::occurs;

    #[test]
    fn spacers_match_any_base() {
        let p: Vec<Option<u8>> = vec![Some(b'A'), None, Some(b'G')];
        assert!(occurs(&p, b"TTACGT"));
        assert!(!occurs(&p, b"TTACC"));
        assert!(!occurs(&p, b"AC"));
        assert!(occurs(&[], b""));
    }
}
