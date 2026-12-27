//! The select steps that need neither a reference nor an external program, each one the
//! algorithm of U-Probe 0.7.0 (`uprobe/core/process`): same visiting order, same
//! tie-breaking, same row order of the result. A step returns the rows to keep, in the new
//! order of the table.

use crate::eval::arg;
use crate::npy::{linspace_ranks, pairwise_sum, Pcg64};
use crate::table::{Cells, Sites, Table};
use crate::{RunError, STEP_FAILED};
use std::collections::{HashMap, HashSet};
use std::rc::Rc;
use upl_plan::{Extract, Key, Plan, Step, Value};

/// What a step leaves: the kept rows in their new order and, for the steps that treat
/// identical oligos of a target as one, the sites of the kept rows (aligned with `rows`).
pub struct Kept {
    pub rows: Vec<usize>,
    pub sites: Option<Vec<Option<Sites>>>,
    /// For the steps that keep one row per unit (`cross_hybridization`, `dimer_limit`,
    /// `take_uniform`): the unit of every row of the table the step read. Identical units
    /// of a target are merged afterwards ([`collapse_units`]).
    pub units: Option<Vec<usize>>,
}

/// 0.7.0 `_optimizer_units.collapse_units`: the steps that keep the first row of each unit
/// (a target and the sequences of its oligos) merge the unit's other rows into it. When a unit
/// occurs at several sites of its target, the kept row lists them (`n_sites`, `oligo_sites`);
/// with only one site it is annotated only if the table already has the annotation. The
/// transcripts of all its rows are listed on the kept row, whatever their sites.
///
/// `units` is the unit of every row of `table`, `kept` the rows the step keeps. Returns the
/// sites of the kept rows, or `None` when no unit occurs twice (the table is unchanged).
pub fn collapse_units(
    plan: &Plan,
    table: &mut Table,
    units: &[usize],
    kept: &[usize],
) -> Option<Vec<Option<Sites>>> {
    let mut members: HashMap<usize, Vec<usize>> = HashMap::new();
    for (row, unit) in units.iter().enumerate() {
        members.entry(*unit).or_default().push(row);
    }
    if members.values().all(|rows| rows.len() < 2) {
        return None;
    }
    let x = extract_of(plan);
    let (start, end) = (ints(table, x.start), ints(table, x.end));
    let annotated = table.sites.iter().any(Option::is_some);
    // Transcripts: the union over the unit's rows, on every row (only the kept one is seen).
    if let Some((_, crate::table::Cells::Text(cells))) = table
        .provenance
        .iter_mut()
        .find(|(name, _)| name == "transcripts")
    {
        for rows in members.values().filter(|rows| rows.len() > 1) {
            let merged: std::collections::BTreeSet<&str> = rows
                .iter()
                .flat_map(|r| cells[*r].split(';').filter(|s| !s.is_empty()))
                .collect();
            let text = merged.into_iter().collect::<Vec<_>>().join(";");
            for r in rows {
                cells[*r].clone_from(&text);
            }
        }
    }
    Some(
        kept.iter()
            .map(|row| {
                let rows = &members[&units[*row]];
                if rows.len() < 2 {
                    return table.sites[*row].clone();
                }
                let mut sites: Vec<(i64, i64)> = rows
                    .iter()
                    .map(|r| (start[*r], end[*r]))
                    .chain(
                        rows.iter()
                            .flat_map(|r| table.sites[*r].iter().flat_map(|s| s.iter().copied())),
                    )
                    .collect();
                sites.sort_unstable();
                sites.dedup();
                if sites.len() > 1 || (annotated && !sites.is_empty()) {
                    Some(Rc::new(sites))
                } else {
                    table.sites[*row].clone()
                }
            })
            .collect(),
    )
}

fn extract_of(plan: &Plan) -> &Extract {
    match &plan.nodes[0].op {
        upl_plan::Op::Extract(x) => x,
        _ => unreachable!("a verified plan starts with extract"),
    }
}

fn ints(table: &Table, col: usize) -> Vec<i64> {
    match table.col(col) {
        Some(Cells::Int(v)) => v.iter().map(|x| x.unwrap_or(0)).collect(),
        _ => vec![0; table.rows()],
    }
}

/// The number a step argument has for target `t`: a constant, or the target's table cell.
pub(crate) fn number_for(plan: &Plan, v: Option<&Value>, t: usize) -> Option<f64> {
    match v? {
        Value::Param(p) => plan.targets[t].values[*p].number(),
        other => other.number(),
    }
}

/// `count` / `per_target` of `take_evenly` and `take_uniform` (0.7.0 `number_desired`).
pub(crate) fn desired(plan: &Plan, step: &Step, t: usize) -> Option<i64> {
    if let Some(Value::Map(entries)) = arg(&step.args, "per_target") {
        let name = &plan.targets[t].name;
        if let Some((_, v)) = entries
            .iter()
            .find(|(k, _)| matches!(k, Key::Target(n) if n == name))
        {
            return number_for(plan, Some(v), t).map(|x| x as i64);
        }
    }
    number_for(plan, arg(&step.args, "count"), t).map(|x| x as i64)
}

/// The groups a `take_*` step works in (`upl.md` section 10): the rows of one target, or
/// with `per: KEY` the rows of one target that have one value of the key (the rows whose
/// key is undefined are one group). Targets in the order of their first rows, the groups
/// of a target in the order of theirs; each with its target and its rows in table order.
pub(crate) fn groups(table: &Table, step: &Step) -> Result<Vec<(usize, Vec<usize>)>, RunError> {
    let key: Option<Vec<u64>> = match arg(&step.args, "per") {
        Some(Value::Column(c)) => {
            let cells = table.col(*c).ok_or_else(|| {
                RunError::new(
                    STEP_FAILED,
                    format!("the `per` key of `{}` is not measured yet", step.function),
                )
            })?;
            Some(
                (0..table.rows())
                    .map(|r| {
                        let v = cells.num(r);
                        // One group for the undefined, and `-0` is `0`.
                        if v.is_nan() {
                            f64::NAN.to_bits()
                        } else {
                            (v + 0.0).to_bits()
                        }
                    })
                    .collect(),
            )
        }
        _ => None,
    };
    let mut at: HashMap<(usize, u64), usize> = HashMap::new();
    let mut by_target: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut out: Vec<(usize, Vec<usize>)> = Vec::new();
    for r in 0..table.rows() {
        let t = table.target[r];
        let k = key.as_ref().map_or(0, |k| k[r]);
        let g = *at.entry((t, k)).or_insert_with(|| {
            by_target.entry(t).or_default().push(out.len());
            out.push((t, Vec::new()));
            out.len() - 1
        });
        out[g].1.push(r);
    }
    // The groups of a target stand together, targets in the order of their first rows.
    let mut slots: Vec<Option<(usize, Vec<usize>)>> = out.into_iter().map(Some).collect();
    let mut ordered = Vec::with_capacity(slots.len());
    for t in targets_in_order(table) {
        for g in by_target.get(&t).map_or(&[][..], Vec::as_slice) {
            ordered.extend(slots[*g].take());
        }
    }
    Ok(ordered)
}

/// Whether the step works in groups within a target (`per:`).
pub(crate) fn grouped(step: &Step) -> bool {
    arg(&step.args, "per").is_some()
}

/// Targets in the order of their first row.
fn targets_in_order(table: &Table) -> Vec<usize> {
    let mut seen = HashSet::new();
    table
        .target
        .iter()
        .copied()
        .filter(|t| seen.insert(*t))
        .collect()
}

/// One id per row: rows of a target with the same window and layout are one oligo
/// (0.7.0 `oligo_sites.oligo_ids`). Returns the ids and whether any id repeats.
fn oligo_ids(plan: &Plan, table: &Table) -> (Vec<usize>, bool) {
    let x = extract_of(plan);
    let mut ids: HashMap<(usize, &[u8], Vec<usize>), usize> = HashMap::new();
    let mut repeated = false;
    let site = table.col(x.site);
    let out = (0..table.rows())
        .map(|row| {
            let layout: Vec<usize> = x
                .parts
                .iter()
                .map(|p| table.col(p.column).map_or(0, |c| c.seq(row).len()))
                .collect();
            let key = (
                table.target[row],
                site.map_or(&[][..], |c| c.seq(row)),
                layout,
            );
            let next = ids.len();
            let id = *ids.entry(key).or_insert(next);
            repeated |= id != next;
            id
        })
        .collect();
    (out, repeated)
}

/// The distinct sites of every oligo, sorted (`oligo_sites.sites_by_oligo`).
fn sites_by_oligo(
    ids: &[usize],
    rows: &[usize],
    start: &[i64],
    end: &[i64],
) -> HashMap<usize, Sites> {
    let mut sets: HashMap<usize, Vec<(i64, i64)>> = HashMap::new();
    for &row in rows {
        sets.entry(ids[row])
            .or_default()
            .push((start[row], end[row]));
    }
    sets.into_iter()
        .map(|(id, mut v)| {
            v.sort_unstable();
            v.dedup();
            (id, Rc::new(v))
        })
        .collect()
}

/// The gap of `spacing` for target `t`: `gap`, or minus `overlap` (0.7.0 `location_interval`,
/// negative when windows may share bases). A window is kept when it starts more than this
/// after the end of the last kept one.
pub(crate) fn spacing_gap(plan: &Plan, step: &Step, t: usize) -> i64 {
    match number_for(plan, arg(&step.args, "overlap"), t) {
        Some(overlap) => -(overlap as i64),
        None => number_for(plan, arg(&step.args, "gap"), t).unwrap_or(0.0) as i64,
    }
}

/// `spacing(gap, overlap:, prefer:)`, 0.7.0 `remove_overlap` for windows numbered along the target.
///
/// Rows are sorted (stably) by target **name**, start and `prefer`; along each target a row is
/// kept when it starts more than `gap` after the end of the last kept row. When an oligo
/// occurs at several sites of its target (anywhere in the table), every oligo is decided once
/// and occupies all its sites. The result is in visiting order: targets by name.
pub fn spacing(plan: &Plan, table: &Table, step: &Step) -> Result<Kept, RunError> {
    let x = extract_of(plan);
    let (start, end) = (ints(table, x.start), ints(table, x.end));
    let prefer: Option<Vec<f64>> = match arg(&step.args, "prefer") {
        Some(Value::Column(c)) => {
            let cells = table.col(*c).ok_or_else(|| {
                RunError::new(STEP_FAILED, "`prefer` of `spacing` is not measured yet")
            })?;
            Some((0..table.rows()).map(|r| cells.num(r)).collect())
        }
        _ => None,
    };
    let mut targets = targets_in_order(table);
    targets.sort_by(|a, b| plan.targets[*a].name.cmp(&plan.targets[*b].name));
    let (ids, repeated) = oligo_ids(plan, table);
    let all: Vec<usize> = (0..table.rows()).collect();
    let sites_of = repeated.then(|| sites_by_oligo(&ids, &all, &start, &end));
    let mut keep = Vec::new();
    for t in targets {
        let gap = spacing_gap(plan, step, t);
        let mut rows: Vec<usize> = all
            .iter()
            .copied()
            .filter(|r| table.target[*r] == t)
            .collect();
        rows.sort_by(|a, b| {
            start[*a].cmp(&start[*b]).then_with(|| match &prefer {
                // NaN last, as `sort_values(na_position="last")`.
                Some(p) => match (p[*a].is_nan(), p[*b].is_nan()) {
                    (false, false) => p[*a].partial_cmp(&p[*b]).expect("no NaN"),
                    (a_nan, b_nan) => a_nan.cmp(&b_nan),
                },
                None => std::cmp::Ordering::Equal,
            })
        });
        match &sites_of {
            None => {
                let mut current_end: Option<i64> = None;
                for row in rows {
                    if current_end.is_none_or(|e| start[row] > e + gap) {
                        keep.push(row);
                        current_end = Some(end[row]);
                    }
                }
            }
            Some(sites_of) => {
                let (mut starts, mut ends): (Vec<i64>, Vec<i64>) = (Vec::new(), Vec::new());
                let mut decided = HashSet::new();
                for row in rows {
                    if !decided.insert(ids[row]) {
                        continue;
                    }
                    let mut sites: Vec<(i64, i64)> = sites_of[&ids[row]].to_vec();
                    if sites.len() > 1 {
                        // Overlapping sites of one oligo are one site.
                        let mut merged: Vec<(i64, i64)> = Vec::new();
                        for (s, e) in sites {
                            match merged.last_mut() {
                                Some(last) if s <= last.1 => last.1 = last.1.max(e),
                                _ => merged.push((s, e)),
                            }
                        }
                        sites = merged;
                    }
                    let conflict = sites.iter().any(|(s, e)| {
                        let i = starts.partition_point(|v| *v <= e + gap);
                        i > 0 && ends[i - 1] + gap >= *s
                    });
                    if !conflict {
                        keep.push(row);
                        for (s, e) in sites {
                            let i = starts.partition_point(|v| *v <= s);
                            starts.insert(i, s);
                            ends.insert(i, e);
                        }
                    }
                }
            }
        }
    }
    let sites = sites_of.and_then(|sites_of| {
        keep.iter().any(|r| sites_of[&ids[*r]].len() > 1).then(|| {
            keep.iter()
                .map(|r| Some(sites_of[&ids[*r]].clone()))
                .collect()
        })
    });
    // `None`: the rows keep the annotation they have (`Table::take`).
    Ok(Kept {
        rows: keep,
        sites,
        units: None,
    })
}

/// `spacing` for a level of `relax`: the pinned rows (units of earlier levels) are kept; the
/// other rows that lie within the gap of a pinned one, or are the same oligo, are removed
/// and the rest is spaced as usual. Rows come out by target name and start.
pub fn spacing_pinned(
    plan: &Plan,
    table: &Table,
    step: &Step,
    pinned: &[bool],
) -> Result<Kept, RunError> {
    let x = extract_of(plan);
    let (start, end) = (ints(table, x.start), ints(table, x.end));
    let (ids, _) = oligo_ids(plan, table);
    let taken: HashSet<(usize, usize)> = (0..table.rows())
        .filter(|r| pinned[*r])
        .map(|r| (table.target[r], ids[r]))
        .collect();
    let free: Vec<usize> = (0..table.rows())
        .filter(|r| {
            let t = table.target[*r];
            let gap = spacing_gap(plan, step, t);
            !pinned[*r]
                && !taken.contains(&(t, ids[*r]))
                && !(0..table.rows()).any(|p| {
                    pinned[p]
                        && table.target[p] == t
                        && start[*r] <= end[p] + gap
                        && start[p] <= end[*r] + gap
                })
        })
        .collect();
    let mut sub = table.clone();
    sub.take(&free);
    let spaced = spacing(plan, &sub, step)?;
    let mut rows: Vec<usize> = (0..table.rows()).filter(|r| pinned[*r]).collect();
    rows.extend(spaced.rows.iter().map(|r| free[*r]));
    rows.sort_by(|a, b| {
        let name = |r: usize| &plan.targets[table.target[r]].name;
        name(*a).cmp(name(*b)).then(start[*a].cmp(&start[*b]))
    });
    let sites = rows.iter().map(|r| table.sites[*r].clone()).collect();
    Ok(Kept {
        rows,
        sites: Some(sites),
        units: None,
    })
}

/// `take_evenly` for a level of `relax`: a target with more rows than its count keeps the
/// pinned rows and, of the others, as many as are missing at evenly spaced ranks along the
/// target. Rows come out along each target.
pub fn take_evenly_pinned(
    plan: &Plan,
    table: &Table,
    step: &Step,
    pinned: &[bool],
) -> Result<Kept, RunError> {
    let x = extract_of(plan);
    let start = ints(table, x.start);
    let mut keep = Vec::new();
    for (t, mut rows) in groups(table, step)? {
        rows.sort_by_key(|r| start[*r]);
        if let Some(n) = desired(plan, step, t).filter(|n| (rows.len() as i64) > *n) {
            let fixed = rows.iter().filter(|r| pinned[**r]).count();
            let free: Vec<usize> = rows.iter().copied().filter(|r| !pinned[*r]).collect();
            let missing = (n.max(0) as usize).saturating_sub(fixed).min(free.len());
            let chosen: HashSet<usize> = linspace_ranks(free.len(), missing)
                .into_iter()
                .map(|rank| free[rank])
                .collect();
            rows.retain(|r| pinned[*r] || chosen.contains(r));
        }
        keep.extend(rows);
    }
    if grouped(step) {
        // Along each target, as without groups: targets in the order of their first rows.
        let rank: HashMap<usize, usize> = targets_in_order(table)
            .into_iter()
            .enumerate()
            .map(|(i, t)| (t, i))
            .collect();
        keep.sort_by_key(|r| (rank[&table.target[*r]], start[*r], *r));
    }
    let sites = keep.iter().map(|r| table.sites[*r].clone()).collect();
    Ok(Kept {
        rows: keep,
        sites: Some(sites),
        units: None,
    })
}

/// `take_evenly(count, per_target:)`, 0.7.0 `equal_space`: per target (in the order of their
/// first rows) identical oligos are counted once (the first site along the target), then
/// `count` rows at the ranks `linspace(0, n - 1, count)` along the target are kept; a target
/// with at most `count` rows keeps them in table order.
pub fn take_evenly(plan: &Plan, table: &Table, step: &Step) -> Result<Kept, RunError> {
    let x = extract_of(plan);
    let start = ints(table, x.start);
    // 0.7.0 `_site_bounds`: the end is the start plus the window length.
    let end: Vec<i64> = (0..table.rows())
        .map(|r| start[r] + table.col(x.site).map_or(0, |c| c.seq(r).len() as i64) - 1)
        .collect();
    let (ids, _) = oligo_ids(plan, table);
    let mut keep = Vec::new();
    let mut sites: Vec<Option<Sites>> = Vec::new();
    for (t, rows) in groups(table, step)? {
        let mut own: Vec<Option<Sites>> = rows.iter().map(|r| table.sites[*r].clone()).collect();
        let mut kept = rows.clone();
        let distinct: HashSet<usize> = rows.iter().map(|r| ids[*r]).collect();
        if distinct.len() < rows.len() {
            let mut by_start = rows.clone();
            by_start.sort_by_key(|r| start[*r]);
            let mut seen = HashSet::new();
            let first: HashSet<usize> = by_start
                .into_iter()
                .filter(|r| seen.insert(ids[*r]))
                .collect();
            kept.retain(|r| first.contains(r));
            let sites_of = sites_by_oligo(&ids, &rows, &start, &end);
            own = if kept.iter().any(|r| sites_of[&ids[*r]].len() > 1) {
                kept.iter()
                    .map(|r| Some(sites_of[&ids[*r]].clone()))
                    .collect()
            } else {
                kept.iter().map(|r| table.sites[*r].clone()).collect()
            };
        }
        match desired(plan, step, t) {
            Some(n) if (kept.len() as i64) > n => {
                let mut order: Vec<usize> = (0..kept.len()).collect();
                order.sort_by_key(|i| start[kept[*i]]);
                for rank in linspace_ranks(kept.len(), n.max(0) as usize) {
                    keep.push(kept[order[rank]]);
                    sites.push(own[order[rank]].clone());
                }
            }
            _ => {
                keep.extend(&kept);
                sites.extend(own);
            }
        }
    }
    if grouped(step) {
        // The step only removes: the kept rows stay in the order the table had (D162).
        let mut order: Vec<usize> = (0..keep.len()).collect();
        order.sort_by_key(|i| keep[*i]);
        keep = order.iter().map(|i| keep[*i]).collect();
        sites = order.iter().map(|i| sites[*i].clone()).collect();
    }
    // `_fill_single_sites`: next to an oligo with several sites, every row names its site.
    if sites.iter().any(Option::is_some) {
        for (s, row) in sites.iter_mut().zip(&keep) {
            if s.is_none() {
                *s = Some(Rc::new(vec![(start[*row], end[*row])]));
            }
        }
    }
    Ok(Kept {
        rows: keep,
        sites: Some(sites),
        units: None,
    })
}

/// 0.7.0 `homogeneity._normalize` on one column (the columns are independent; NumPy holds
/// the matrix column-major here, so every reduction is a pairwise sum down the column).
fn normalize(v: &[f64], method: &str) -> Vec<f64> {
    if method == "none" {
        return v.to_vec();
    }
    let bound = v.iter().fold(f64::NEG_INFINITY, |m, x| m.max(x.abs()));
    let scaled: Vec<f64> = v
        .iter()
        .map(|x| if bound != 0.0 { x / bound } else { 0.0 })
        .collect();
    let n = v.len() as f64;
    let (center, spread) = if method == "minmax" {
        let lo = scaled.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = scaled.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (lo, hi - lo)
    } else {
        let mean = pairwise_sum(&scaled) / n;
        let sq: Vec<f64> = scaled.iter().map(|x| (x - mean) * (x - mean)).collect();
        (mean, (pairwise_sum(&sq) / n).sqrt())
    };
    scaled
        .iter()
        .map(|x| {
            if spread != 0.0 {
                (x - center) / spread
            } else {
                0.0
            }
        })
        .collect()
}

/// `homogeneity._prefix_moments`: per prefix, the mean relative to the first entry and the
/// centred sum of squares.
fn prefix_moments(block: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut means = Vec::with_capacity(block.len());
    let mut m2 = Vec::with_capacity(block.len());
    let (mut sum, mut acc) = (0.0, 0.0);
    for (i, v) in block.iter().enumerate() {
        let offset = v - block[0];
        if i > 0 {
            let d = offset - means[i - 1];
            let update = d * d * (i as f64 / (i + 1) as f64);
            acc = if i == 1 { update } else { acc + update };
        }
        sum = if i == 0 { offset } else { sum + offset };
        means.push(sum / (i + 1) as f64);
        m2.push(if i == 0 { 0.0 } else { acc });
    }
    (means, m2)
}

/// `homogeneity._best_window`: the `size` values of least variance among the windows of the
/// sorted values; exact for one property.
fn best_window(values: &[f64], size: usize) -> Vec<usize> {
    if size == 1 {
        return vec![0];
    }
    let mut order: Vec<usize> = (0..values.len()).collect();
    order.sort_by(|a, b| values[*a].partial_cmp(&values[*b]).expect("finite"));
    let sorted: Vec<f64> = order.iter().map(|i| values[*i]).collect();
    let (mut best_index, mut best_m2) = (0usize, f64::INFINITY);
    let mut s = 0;
    while s + size <= sorted.len() {
        let block = &sorted[s..s + size];
        let right = &sorted[s + size..(s + 2 * size - 1).min(sorted.len())];
        let reversed: Vec<f64> = block.iter().rev().copied().collect();
        let (suffix_mean, suffix_m2) = prefix_moments(&reversed);
        let mut scores = vec![suffix_m2[size - 1]];
        if !right.is_empty() {
            let (prefix_mean, prefix_m2) = prefix_moments(right);
            for r in 1..=right.len() {
                let left = size - r;
                let gap = (right[0] - block[size - 1]) + prefix_mean[r - 1] - suffix_mean[left - 1];
                scores.push(
                    suffix_m2[left - 1]
                        + prefix_m2[r - 1]
                        + gap * gap * ((left * r) as f64 / size as f64),
                );
            }
        }
        let mut index = 0;
        for (i, v) in scores.iter().enumerate() {
            if *v < scores[index] {
                index = i;
            }
        }
        if scores[index] < best_m2 {
            best_index = s + index;
            best_m2 = scores[index];
        }
        s += size;
    }
    order[best_index..best_index + size].to_vec()
}

/// `homogeneity._loss` of the rows `sel` of a row-major matrix with at least two columns:
/// `np.var(v - v[:1], axis=0).sum()`, the column sums taken row by row.
fn loss(values: &[Vec<f64>], sel: &[usize]) -> f64 {
    if sel.len() < 2 {
        return 0.0;
    }
    let p = values[0].len();
    let k = sel.len() as f64;
    let first = &values[sel[0]];
    let mut var = vec![0.0; p];
    for (j, out) in var.iter_mut().enumerate() {
        let d: Vec<f64> = sel.iter().map(|r| values[*r][j] - first[j]).collect();
        let mut sum = 0.0;
        for x in &d {
            sum += x;
        }
        let mean = sum / k;
        let mut sq = 0.0;
        for x in &d {
            sq += (x - mean) * (x - mean);
        }
        *out = sq / k;
    }
    pairwise_sum(&var)
}

/// `homogeneity._improve`: a random start (`rng.permutation`), then the best single exchange
/// until none lowers the dispersion.
fn improve(values: &[Vec<f64>], size: usize, iterations: i64, rng: &mut Pcg64) -> Vec<usize> {
    let order = rng.permutation(values.len());
    let mut selected = order[..size].to_vec();
    let mut unselected = order[size..].to_vec();
    let p = values[0].len();
    let k = size as f64;
    let c = 1.0 - 1.0 / k;
    let mut current = loss(values, &selected);
    for _ in 0..iterations {
        if current == 0.0 {
            break;
        }
        let mut mean = vec![0.0; p];
        for (j, m) in mean.iter_mut().enumerate() {
            let mut sum = 0.0;
            for r in &selected {
                sum += values[*r][j];
            }
            *m = sum / k;
        }
        let mut best_delta = 0.0;
        let mut best_swap = None;
        let mut terms = vec![0.0; p];
        for (inside, r) in selected.iter().enumerate() {
            let row = &values[*r];
            let lead: Vec<f64> = (0..p).map(|j| 2.0 * (row[j] - mean[j])).collect();
            let (mut arg_min, mut min) = (0usize, f64::INFINITY);
            for (outside, u) in unselected.iter().enumerate() {
                for j in 0..p {
                    let change = values[*u][j] - row[j];
                    terms[j] = change * (lead[j] + c * change);
                }
                let delta = pairwise_sum(&terms) / k;
                if delta < min {
                    min = delta;
                    arg_min = outside;
                }
            }
            if min < best_delta {
                best_delta = min;
                best_swap = Some((inside, arg_min));
            }
        }
        let Some((inside, outside)) = best_swap else {
            break;
        };
        let previous = selected[inside];
        selected[inside] = unselected[outside];
        let proposed = loss(values, &selected);
        if proposed >= current {
            selected[inside] = previous;
            break;
        }
        unselected[outside] = previous;
        current = proposed;
    }
    selected
}

/// 0.7.0 `homogeneity._statistics` of one property: mean and population standard deviation
/// of the values scaled by their largest magnitude, then scaled back; `None` everywhere for
/// no value. `input_pool`: a variance that overflows is `null` instead of an error.
fn property_statistics(values: &[f64], input_pool: bool) -> Result<serde_json::Value, RunError> {
    use serde_json::json;
    if values.is_empty() {
        return Ok(json!({"mean": null, "std": null, "variance": null, "min": null, "max": null}));
    }
    let top = values.iter().fold(f64::NEG_INFINITY, |m, x| m.max(x.abs()));
    let scale = if top == 0.0 { 1.0 } else { top };
    let scaled: Vec<f64> = values.iter().map(|x| x / scale).collect();
    let n = scaled.len() as f64;
    let mean = pairwise_sum(&scaled) / n;
    let squares: Vec<f64> = scaled.iter().map(|x| (x - mean) * (x - mean)).collect();
    let std = (pairwise_sum(&squares) / n).sqrt() * scale;
    let variance = std * std;
    if !variance.is_finite() && !input_pool {
        return Err(RunError::new(
            STEP_FAILED,
            "take_uniform: the variance of the selected values exceeds the representable range",
        ));
    }
    let min = values.iter().copied().fold(f64::INFINITY, f64::min);
    let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Ok(json!({
        "mean": mean * scale,
        "std": std,
        "variance": if variance.is_finite() { json!(variance) } else { json!(null) },
        "min": min,
        "max": max,
    }))
}

/// `homogeneity._loss` with one property: the column reductions of NumPy are pairwise.
fn loss_one(values: &[f64]) -> f64 {
    if values.len() < 2 {
        return 0.0;
    }
    let d: Vec<f64> = values.iter().map(|x| x - values[0]).collect();
    let k = d.len() as f64;
    let mean = pairwise_sum(&d) / k;
    let sq: Vec<f64> = d.iter().map(|x| (x - mean) * (x - mean)).collect();
    pairwise_sum(&sq) / k
}

/// `take_uniform(count, per_target:, by:, normalize:, iterations:, seed:)`, 0.7.0
/// `homogeneity`: units with identical oligos count once; with one weighted property the best
/// window of the sorted values (exact), with several a local search seeded with
/// `numpy.random.default_rng(seed)`, whose stream is reproduced. Kept rows stay in place.
/// The report is 0.7.0's `optimizer.homogeneity` of `summary.json`: per target the units in
/// and out, the normalised weights, the loss and the statistics of every property before and
/// after, under the plan's column names.
pub fn take_uniform(
    plan: &Plan,
    table: &Table,
    step: &Step,
) -> Result<(Kept, serde_json::Map<String, serde_json::Value>), RunError> {
    let fail = |m: String| RunError::new(STEP_FAILED, m);
    let Some(Value::Map(by)) = arg(&step.args, "by") else {
        return Err(fail("`take_uniform` has no `by`".into()));
    };
    let mut columns = Vec::new();
    let mut weights = Vec::new();
    let mut names = Vec::new();
    for (k, v) in by {
        let Key::Column(c) = k else { continue };
        names.push(plan.columns[*c].name.clone());
        let cells = table
            .col(*c)
            .ok_or_else(|| fail(format!("`{}` is not measured yet", plan.columns[*c].name)))?;
        let values: Vec<f64> = (0..table.rows()).map(|r| cells.num(r)).collect();
        if values.iter().any(|x| !x.is_finite()) {
            return Err(fail(format!(
                "take_uniform: `{}` must contain only finite values (0.7.0: attribute {:?} must \
                 contain only finite values)",
                plan.columns[*c].name, plan.columns[*c].name
            )));
        }
        columns.push(values);
        weights.push(v.number().unwrap_or(0.0));
    }
    let top = weights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let scaled: Vec<f64> = weights.iter().map(|w| w / top).collect();
    let total = pairwise_sum(&scaled);
    let weights: Vec<f64> = scaled.iter().map(|w| w / total).collect();
    let active: Vec<usize> = (0..weights.len()).filter(|j| weights[*j] > 0.0).collect();
    let method = match arg(&step.args, "normalize") {
        Some(Value::Word(w)) => w.as_str(),
        _ => "minmax",
    };
    let iterations = number_for(plan, arg(&step.args, "iterations"), 0).unwrap_or(1000.0) as i64;
    let seed = number_for(plan, arg(&step.args, "seed"), 0).unwrap_or(0.0) as u64;
    let mut rng = Pcg64::new(seed);

    // Units: the first row of every (target, emitted oligos) tuple. An oligo that depends on
    // `index` is not built yet; 0.7.0 compares it as built with the candidate's provisional
    // number, which is taken as distinct for every candidate.
    let oligos: Vec<Option<&Cells>> = plan
        .emit()
        .map(|e| e.oligos.iter().map(|o| table.col(o.column)).collect())
        .unwrap_or_default();
    let mut seen: HashMap<(usize, Vec<&[u8]>, i64), usize> = HashMap::new();
    let mut unit_of = Vec::with_capacity(table.rows());
    let units: Vec<usize> = (0..table.rows())
        .filter(|row| {
            let key: Vec<&[u8]> = oligos.iter().flatten().map(|c| c.seq(*row)).collect();
            let provisional = if oligos.iter().any(Option::is_none) {
                table.candidate[*row]
            } else {
                0
            };
            let next = seen.len();
            let unit = *seen
                .entry((table.target[*row], key, provisional))
                .or_insert(next);
            unit_of.push(unit);
            unit == next
        })
        .collect();
    let mut keep = Vec::new();
    let mut report = serde_json::Map::new();
    for t in targets_in_order(table) {
        let pool: Vec<usize> = units
            .iter()
            .copied()
            .filter(|r| table.target[*r] == t)
            .collect();
        let wanted = desired(plan, step, t).unwrap_or(pool.len() as i64);
        let requested = wanted.max(0) as usize;
        let size = requested.min(pool.len());
        let cols: Vec<Vec<f64>> = active
            .iter()
            .map(|j| {
                let raw: Vec<f64> = pool.iter().map(|r| columns[*j][*r]).collect();
                let root = weights[*j].sqrt();
                normalize(&raw, method).iter().map(|x| x * root).collect()
            })
            .collect();
        let rows: Vec<Vec<f64>> = (0..pool.len())
            .map(|i| cols.iter().map(|c| c[i]).collect())
            .collect();
        let selection: Vec<usize> = if size == pool.len() || size == 0 {
            (0..size).collect()
        } else if cols.len() == 1 {
            best_window(&cols[0], size)
        } else {
            improve(&rows, size, iterations, &mut rng)
        };
        let loss = match (size, cols.len()) {
            (0, _) => None,
            (_, 1) => Some(loss_one(
                &selection.iter().map(|i| cols[0][*i]).collect::<Vec<_>>(),
            )),
            _ => Some(loss(&rows, &selection)),
        };
        if loss.is_some_and(|l| !l.is_finite()) {
            return Err(fail(
                "take_uniform: the loss exceeds the representable range".into(),
            ));
        }
        let mut before = serde_json::Map::new();
        let mut after = serde_json::Map::new();
        for (j, name) in names.iter().enumerate() {
            let all: Vec<f64> = pool.iter().map(|r| columns[j][*r]).collect();
            let chosen: Vec<f64> = selection.iter().map(|i| all[*i]).collect();
            before.insert(name.clone(), property_statistics(&all, true)?);
            after.insert(name.clone(), property_statistics(&chosen, false)?);
        }
        report.insert(
            plan.targets[t].name.clone(),
            serde_json::json!({
                "input_units": pool.len(),
                "requested_units": wanted,
                "output_units": size,
                "shortfall": wanted - size as i64,
                "normalization": method,
                "properties": names,
                "weights": names
                    .iter()
                    .zip(&weights)
                    .map(|(n, w)| (n.clone(), serde_json::json!(w)))
                    .collect::<serde_json::Map<String, serde_json::Value>>(),
                "loss": loss,
                "input_attribute_statistics": before,
                "attribute_statistics": after,
            }),
        );
        keep.extend(selection.into_iter().map(|i| pool[i]));
    }
    keep.sort_unstable();
    Ok((
        Kept {
            rows: keep,
            sites: None,
            units: Some(unit_of),
        },
        report,
    ))
}

/// `order(key ascending | descending, ...)`, U-Probe `sort_table` (`DataFrame.sort_values`
/// with `kind="stable"`): a stable sort on the keys in turn, each in its own direction,
/// undefined values last; rows with equal keys keep the incoming order.
pub fn order(table: &Table, step: &Step) -> Result<Kept, RunError> {
    let mut keys: Vec<(Vec<f64>, bool)> = Vec::new();
    for (_, v) in &step.args {
        if let Value::SortKey { column, descending } = v {
            let cells = table
                .col(*column)
                .ok_or_else(|| RunError::new(STEP_FAILED, "a sort key is not measured yet"))?;
            keys.push((
                (0..table.rows()).map(|r| cells.num(r)).collect(),
                *descending,
            ));
        }
    }
    let mut rows: Vec<usize> = (0..table.rows()).collect();
    rows.sort_by(|a, b| {
        for (values, descending) in &keys {
            let (x, y) = (values[*a], values[*b]);
            let o = match (x.is_nan(), y.is_nan()) {
                (false, false) => {
                    let o = x.partial_cmp(&y).expect("no NaN");
                    if *descending {
                        o.reverse()
                    } else {
                        o
                    }
                }
                (x_nan, y_nan) => x_nan.cmp(&y_nan),
            };
            if o != std::cmp::Ordering::Equal {
                return o;
            }
        }
        std::cmp::Ordering::Equal
    });
    Ok(Kept {
        rows,
        sites: None,
        units: None,
    })
}

/// `take_best(count, per_target:, by:)`: per target the `count` best rows by the keys of `by`
/// (each in its own direction, undefined values last); equal keys are decided by the start
/// along the target, then by the candidate number, so the choice does not depend on the
/// incoming order. The step only removes rows: the kept ones stay in the order they had.
/// A target with at most `count` rows keeps them all.
///
/// With `pinned` (a level of `relax`): the pinned rows of a target stay and the best of the
/// others fill what is missing.
pub fn take_best(
    plan: &Plan,
    table: &Table,
    step: &Step,
    pinned: Option<&[bool]>,
) -> Result<Kept, RunError> {
    let start = ints(table, extract_of(plan).start);
    let items: &[Value] = match arg(&step.args, "by") {
        Some(Value::List(items)) => items,
        Some(one) => std::slice::from_ref(one),
        None => &[],
    };
    let mut keys: Vec<(Vec<f64>, bool)> = Vec::new();
    for item in items {
        if let Value::SortKey { column, descending } = item {
            let cells = table.col(*column).ok_or_else(|| {
                RunError::new(STEP_FAILED, "a `by` key of `take_best` is not measured yet")
            })?;
            keys.push((
                (0..table.rows()).map(|r| cells.num(r)).collect(),
                *descending,
            ));
        }
    }
    let better = |a: &usize, b: &usize| {
        for (values, descending) in &keys {
            let (x, y) = (values[*a], values[*b]);
            let o = match (x.is_nan(), y.is_nan()) {
                (false, false) => {
                    let o = x.partial_cmp(&y).expect("no NaN");
                    if *descending {
                        o.reverse()
                    } else {
                        o
                    }
                }
                (x_nan, y_nan) => x_nan.cmp(&y_nan),
            };
            if o != std::cmp::Ordering::Equal {
                return o;
            }
        }
        (start[*a], table.candidate[*a], *a).cmp(&(start[*b], table.candidate[*b], *b))
    };
    let is_pinned = |r: usize| pinned.is_some_and(|p| p[r]);
    let mut keep = vec![true; table.rows()];
    for (t, rows) in groups(table, step)? {
        let Some(n) = desired(plan, step, t).filter(|n| (rows.len() as i64) > *n) else {
            continue;
        };
        let fixed = rows.iter().filter(|r| is_pinned(**r)).count();
        let mut free: Vec<usize> = rows.into_iter().filter(|r| !is_pinned(*r)).collect();
        free.sort_by(better);
        for r in free
            .into_iter()
            .skip((n.max(0) as usize).saturating_sub(fixed))
        {
            keep[r] = false;
        }
    }
    Ok(Kept {
        rows: (0..table.rows()).filter(|r| keep[*r]).collect(),
        sites: None,
        units: None,
    })
}

/// Numbers the units of each target from 1 along the target (by start, ties in table order),
/// as 0.7.0 `_number_final_probes` (`probe_index` + 1).
pub fn assign_index(plan: &Plan, table: &Table) -> Vec<Option<i64>> {
    let start = ints(table, extract_of(plan).start);
    let mut rows: Vec<usize> = (0..table.rows()).collect();
    rows.sort_by_key(|r| (table.target[*r], start[*r]));
    let mut index = vec![None; table.rows()];
    let mut next: HashMap<usize, i64> = HashMap::new();
    for r in rows {
        let n = next.entry(table.target[r]).or_insert(0);
        *n += 1;
        index[r] = Some(*n);
    }
    index
}

/// The transcripts of windows that share a site are listed together on the row that is
/// kept, as 0.7.0 does before `remove_overlap` (rows of one target with the same start and
/// end) and in the collapse of `equal_space` (`by_oligo`: also the same window and layout).
/// Merging on every row is the same thing: only kept rows are seen afterwards.
pub fn merge_transcripts(plan: &Plan, table: &mut Table, by_oligo: bool) {
    let Some(at) = table
        .provenance
        .iter()
        .position(|(name, _)| name == "transcripts")
    else {
        return;
    };
    let x = extract_of(plan);
    let (start, end) = (ints(table, x.start), ints(table, x.end));
    let ids = if by_oligo {
        oligo_ids(plan, table).0
    } else {
        vec![0; table.rows()]
    };
    let crate::table::Cells::Text(cells) = &mut table.provenance[at].1 else {
        return;
    };
    let mut groups: HashMap<(usize, usize, i64, i64), std::collections::BTreeSet<String>> =
        HashMap::new();
    let key = |row: usize| (table.target[row], ids[row], start[row], end[row]);
    for (row, cell) in cells.iter().enumerate() {
        let set = groups.entry(key(row)).or_default();
        set.extend(cell.split(';').filter(|s| !s.is_empty()).map(String::from));
    }
    for (row, cell) in cells.iter_mut().enumerate() {
        let merged = &groups[&key(row)];
        if merged.len() > cell.split(';').filter(|s| !s.is_empty()).count() {
            *cell = merged.iter().cloned().collect::<Vec<_>>().join(";");
        }
    }
}
