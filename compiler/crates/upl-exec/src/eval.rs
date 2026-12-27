//! Row-wise operations: `extract` over the tiles of the bound plan, `build`, native `measure`,
//! `filter`.

use crate::bind::{Bound, Provenance};
use crate::table::{Cells, Seq, Table};
use crate::{RunError, RUNTIME};
use std::collections::HashMap;
use std::rc::Rc;
use upl_plan::{
    Arith, BoolExpr, Build, Cmp, Cond, Extract, Filter, IntExpr, LnaMask, Measure, Operand, Plan,
    SeqExpr, Type, Value,
};
use upl_seq::{Bases, Pattern, Positions, TmMethod};

fn err(message: impl Into<String>) -> RunError {
    RunError::new(RUNTIME, message)
}

/// `E0579`: `distinct(list, index)` past the end of its list. The checker bounds the units
/// of every target (`E0576`, `E0577`); this is the same rule on the units a run kept.
pub const DISTINCT_EXHAUSTED: &str = "E0579";

/// Every layout of the parts that sums to `total`, in the order of 0.7.0 `compile_layout`:
/// lexicographic in the part lengths, the first part shortest first.
fn layouts(parts: &[(u64, u64)], total: u64) -> Vec<Vec<u64>> {
    fn visit(
        parts: &[(u64, u64)],
        i: usize,
        left: u64,
        sizes: &mut Vec<u64>,
        out: &mut Vec<Vec<u64>>,
    ) {
        if i == parts.len() {
            if left == 0 {
                out.push(sizes.clone());
            }
            return;
        }
        let rest_min: u64 = parts[i + 1..].iter().map(|p| p.0).sum();
        let rest_max: u64 = parts[i + 1..].iter().map(|p| p.1).sum();
        let (a, b) = parts[i];
        let first = a.max(left.saturating_sub(rest_max));
        let Some(last) = left.checked_sub(rest_min).map(|v| v.min(b)) else {
            return;
        };
        for size in first..=last {
            sizes.push(size);
            visit(parts, i + 1, left - size, sizes, out);
            sizes.pop();
        }
    }
    let mut out = Vec::new();
    visit(parts, 0, total, &mut Vec::new(), &mut out);
    out
}

/// The window lengths that have a layout, shortest first, each with its layouts.
pub fn window_lengths(x: &Extract) -> Vec<(usize, Vec<Vec<u64>>)> {
    let bounds: Vec<(u64, u64)> = x
        .parts
        .iter()
        .map(|p| (p.declared.min, p.declared.max))
        .collect();
    let mut by_len = Vec::new();
    for len in x.length.min..=x.length.max {
        let l = if bounds.is_empty() {
            vec![Vec::new()]
        } else {
            layouts(&bounds, len)
        };
        if !l.is_empty() {
            by_len.push((len as usize, l));
        }
    }
    by_len
}

/// The candidates, in the order of 0.7.0 (`api.generate_target_seqs`,
/// `sampling.iter_target_windows`, `layout.expand_layout_candidates`): by target, tile
/// (`bind`), start, window length, layout. This is the only place rows are created.
pub fn extract(plan: &Plan, x: &Extract, bound: &Bound) -> Result<Table, RunError> {
    extract_where(plan, x, bound, &mut |_, _, _, _| true)
}

/// [`extract`] keeping only the windows for which `keep(target, tile, start, length)` holds
/// (`start` 0-based on the tile). The rows kept carry the numbers they have in the full
/// extraction (`candidate`, `origin`): `audit` builds the windows of given probes with it.
pub fn extract_where(
    plan: &Plan,
    x: &Extract,
    bound: &Bound,
    keep: &mut dyn FnMut(usize, usize, usize, usize) -> bool,
) -> Result<Table, RunError> {
    let mut t = Table::new(plan.columns.len());
    let by_len = window_lengths(x);
    let mut site: Vec<Seq> = Vec::new();
    let (mut start, mut end): (Vec<Option<i64>>, Vec<Option<i64>>) = (Vec::new(), Vec::new());
    let mut parts: Vec<Vec<Seq>> = vec![Vec::new(); x.parts.len()];
    let mut part_start: Vec<Vec<i64>> = vec![Vec::new(); x.parts.len()];
    // Provenance (`upl.md` 11): text and number columns, empty for a literal target.
    let transcript = bound.provenance == Provenance::Transcript;
    let genomic = bound.provenance != Provenance::None;
    let (mut transcripts, mut segment, mut chrom, mut strand) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut segment_start, mut segment_end, mut genome_start, mut genome_end) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    if let (Some(first), Some(last)) = (by_len.first(), by_len.last()) {
        let (lower, upper) = (first.0, last.0);
        for ti in 0..plan.targets.len() {
            let mut number = 0i64;
            let mut window_number = 0i64;
            for (tile_no, tile) in bound
                .tiles
                .get(ti)
                .map_or(&[][..], Vec::as_slice)
                .iter()
                .enumerate()
            {
                let seq = tile.seq.as_slice();
                let n = seq.len();
                if n < lower {
                    continue;
                }
                for s in (0..=n - lower).step_by(x.step.max(1) as usize) {
                    for (len, combos) in &by_len {
                        if *len > upper.min(n - s) {
                            break;
                        }
                        // 0.7.0 numbers every window, also one the mask then drops.
                        window_number += 1;
                        if tile.masked.as_ref().is_some_and(|m| m[s + len] != m[s]) {
                            continue;
                        }
                        if !keep(ti, tile_no, s, *len) {
                            number += combos.len() as i64;
                            continue;
                        }
                        let window: Seq = Rc::from(&seq[s..s + len]);
                        let place = if genomic { tile.place(s, *len) } else { None };
                        for (layout, combo) in combos.iter().enumerate() {
                            number += 1;
                            t.target.push(ti);
                            t.candidate.push(number);
                            t.origin.push((
                                window_number,
                                if x.parts.is_empty() {
                                    0
                                } else {
                                    layout as i64 + 1
                                },
                            ));
                            site.push(window.clone());
                            start.push(Some(tile.offset + s as i64 + 1));
                            end.push(Some(tile.offset + (s + len) as i64));
                            let mut offset = 0usize;
                            for (p, size) in combo.iter().enumerate() {
                                let size = *size as usize;
                                parts[p].push(Rc::from(&window[offset..offset + size]));
                                part_start[p].push(tile.offset + (s + offset) as i64 + 1);
                                offset += size;
                            }
                            if genomic {
                                let text = |on: bool, v: &str| {
                                    if on {
                                        v.to_string()
                                    } else {
                                        String::new()
                                    }
                                };
                                let on = place.is_some();
                                chrom.push(text(on, &tile.chrom));
                                strand.push(text(on, &(tile.strand as char).to_string()));
                                genome_start.push(place.as_ref().map(|p| p.genome_start));
                                genome_end.push(place.as_ref().map(|p| p.genome_end));
                                if transcript {
                                    transcripts.push(text(on, &tile.transcripts));
                                    segment.push(
                                        place.as_ref().map_or(String::new(), |p| p.segment.clone()),
                                    );
                                    segment_start.push(place.as_ref().map(|p| p.segment_start));
                                    segment_end.push(place.as_ref().map(|p| p.segment_end));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    t.sites = vec![None; t.target.len()];
    t.junctions = bound.junctions.clone();
    t.cols[x.site] = Some(Cells::Seq(site));
    t.cols[x.start] = Some(Cells::Int(start));
    t.cols[x.end] = Some(Cells::Int(end));
    for ((p, cells), starts) in x.parts.iter().zip(parts).zip(part_start) {
        t.cols[p.column] = Some(Cells::Seq(cells));
        t.part_start.push((p.column, starts));
    }
    if transcript {
        t.provenance
            .push(("transcripts".into(), Cells::Text(transcripts)));
        t.provenance.push(("segment".into(), Cells::Text(segment)));
        t.provenance
            .push(("segment_start".into(), Cells::Int(segment_start)));
        t.provenance
            .push(("segment_end".into(), Cells::Int(segment_end)));
    }
    if genomic {
        t.provenance.push(("chrom".into(), Cells::Text(chrom)));
        t.provenance.push(("strand".into(), Cells::Text(strand)));
        t.provenance
            .push(("genome_start".into(), Cells::Int(genome_start)));
        t.provenance
            .push(("genome_end".into(), Cells::Int(genome_end)));
    }
    Ok(t)
}

struct Ctx<'a> {
    plan: &'a Plan,
    table: &'a Table,
    index: Option<&'a [Option<i64>]>,
    /// Reverse-complement as 0.7.0 does on raw text: the case of each letter is kept.
    keep_case: bool,
    /// Per target of the plan: the rows of the targets before it (`distinct`, design-wide).
    before: std::cell::OnceCell<Vec<i64>>,
}

impl Ctx<'_> {
    fn param(&self, row: usize, p: usize) -> &upl_plan::ParamValue {
        &self.plan.targets[self.table.target[row]].values[p]
    }
    fn int(&self, e: &IntExpr, row: usize) -> Result<i64, RunError> {
        Ok(match e {
            IntExpr::Const(v) => *v,
            IntExpr::Param(p) => self
                .param(row, *p)
                .int()
                .ok_or_else(|| err("a per-target parameter is not an integer"))?,
            IntExpr::Candidate => self.table.candidate[row],
            IntExpr::Index => self
                .index
                .and_then(|i| i[row])
                .ok_or_else(|| err("`index` is read before the units are numbered"))?,
            IntExpr::Add(a, b) => self.int(a, row)? + self.int(b, row)?,
            IntExpr::Neg(a) => -self.int(a, row)?,
            IntExpr::Element { list, index } => self
                .param(row, *list)
                .list()
                .get(index.wrapping_sub(1))
                .and_then(upl_plan::ParamValue::int)
                .ok_or_else(|| err("a list index is outside its list"))?,
            IntExpr::Cycle { list, k } => {
                let items = self.param(row, *list).list();
                let k = self.int(k, row)?;
                upl_plan::cycle_position(k, items.len())
                    .and_then(|i| items[i].int())
                    .ok_or_else(|| err("`cycle` over an empty list"))?
            }
            IntExpr::Mod { value, modulus } => self
                .int(value, row)?
                .checked_rem_euclid(*modulus)
                .ok_or_else(|| err("`mod` by zero"))?,
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => {
                if self.bool(cond, row)? {
                    self.int(then, row)?
                } else {
                    self.int(otherwise, row)?
                }
            }
        })
    }
    /// The condition of a conditional expression for one row. Only the branch taken is
    /// evaluated. A comparison on an undefined measurement is false, as in a filter.
    fn bool(&self, c: &BoolExpr, row: usize) -> Result<bool, RunError> {
        Ok(match c {
            BoolExpr::Const(b) => *b,
            BoolExpr::And(items) => {
                for i in items {
                    if !self.bool(i, row)? {
                        return Ok(false);
                    }
                }
                true
            }
            BoolExpr::Or(items) => {
                for i in items {
                    if self.bool(i, row)? {
                        return Ok(true);
                    }
                }
                false
            }
            BoolExpr::Not(a) => !self.bool(a, row)?,
            BoolExpr::Int { lhs, op, rhs } => {
                let (a, b) = (self.int(lhs, row)?, self.int(rhs, row)?);
                match op {
                    Cmp::Lt => a < b,
                    Cmp::Le => a <= b,
                    Cmp::Gt => a > b,
                    Cmp::Ge => a >= b,
                    Cmp::Eq => a == b,
                }
            }
            BoolExpr::Columns(cond) => {
                if let Some(c) = cond
                    .columns()
                    .into_iter()
                    .find(|c| self.table.col(*c).is_none())
                {
                    return Err(err(format!(
                        "column `{}` is read before it is measured",
                        self.plan.columns[c].name
                    )));
                }
                holds(self.plan, self.table, cond, row)
            }
        })
    }
    fn seq(&self, e: &SeqExpr, row: usize) -> Result<Seq, RunError> {
        let text = |v: Option<&str>| -> Result<Seq, RunError> {
            v.map(|s| Rc::from(s.as_bytes()))
                .ok_or_else(|| err("a per-target parameter is not a sequence"))
        };
        Ok(match e {
            SeqExpr::Lit(s) => Rc::from(s.as_bytes()),
            SeqExpr::Column(c) => match self.table.col(*c) {
                Some(Cells::Seq(v)) => v[row].clone(),
                _ => {
                    return Err(err(format!(
                        "column `{}` is read before it is built",
                        self.plan.columns[*c].name
                    )))
                }
            },
            SeqExpr::Param(p) => text(self.param(row, *p).seq())?,
            SeqExpr::Element { list, index } => text(
                self.param(row, *list)
                    .list()
                    .get(index.wrapping_sub(1))
                    .and_then(upl_plan::ParamValue::seq),
            )?,
            SeqExpr::Cycle { list, k } => {
                let items = self.param(row, *list).list();
                let k = self.int(k, row)?;
                text(upl_plan::cycle_position(k, items.len()).and_then(|i| items[i].seq()))?
            }
            SeqExpr::Distinct { list, design_wide } => {
                let items = self.param(row, *list).list();
                let index = self
                    .index
                    .and_then(|i| i[row])
                    .ok_or_else(|| err("`index` is read before the units are numbered"))?;
                let target = self.table.target[row];
                // Design-wide: the units are counted through the targets in plan order.
                let k = if *design_wide {
                    let before = self.before.get_or_init(|| {
                        let mut counts = vec![0i64; self.plan.targets.len() + 1];
                        for t in &self.table.target {
                            counts[*t + 1] += 1;
                        }
                        for t in 1..counts.len() {
                            counts[t] += counts[t - 1];
                        }
                        counts
                    });
                    before[target] + index
                } else {
                    index
                };
                // The raw pass numbers every candidate: it wraps, as `cycle` does.
                let at = if self.table.provisional_index {
                    upl_plan::cycle_position(k, items.len())
                } else {
                    usize::try_from(k - 1).ok().filter(|i| *i < items.len())
                };
                let Some(at) = at else {
                    let name = &self.plan.params[*list].name;
                    let whose = if *design_wide {
                        format!(
                            "unit {index} of target `{}` is unit {k} of the design",
                            self.plan.targets[target].name
                        )
                    } else {
                        format!("target `{}` has a unit {k}", self.plan.targets[target].name)
                    };
                    return Err(RunError::new(
                        DISTINCT_EXHAUSTED,
                        format!(
                            "`distinct({name}, index)` is past the end of its list: {whose}, \
                             and `{name}` holds {} sequence(s); `distinct` never wraps: \
                             lengthen the list or keep fewer units",
                            items.len()
                        ),
                    ));
                };
                text(items[at].seq())?
            }
            SeqExpr::Concat(items) => {
                let mut out = Vec::new();
                for i in items {
                    out.extend_from_slice(&self.seq(i, row)?);
                }
                Rc::from(out)
            }
            SeqExpr::Rc(a) => {
                let s = self.seq(a, row)?;
                if self.keep_case {
                    Rc::from(upl_seq::reverse_complement_text(&s))
                } else {
                    Rc::from(
                        s.iter()
                            .rev()
                            .map(|b| upl_seq::complement(*b))
                            .collect::<Vec<u8>>(),
                    )
                }
            }
            SeqExpr::Reverse(a) => {
                let s = self.seq(a, row)?;
                Rc::from(s.iter().rev().copied().collect::<Vec<u8>>())
            }
            SeqExpr::Slice { base, from, to } => {
                let s = self.seq(base, row)?;
                let n = s.len() as i64;
                let (a, b) = (self.int(from, row)?, self.int(to, row)?);
                let resolve = |p: i64| if p < 0 { n + p + 1 } else { p };
                let (ra, rb) = (resolve(a), resolve(b));
                if a == 0 || b == 0 || ra < 1 || rb > n || ra > rb {
                    return Err(err(format!(
                        "the slice `[{a} .. {b}]` does not lie inside a sequence of {n} nt \
                         (target `{}`)",
                        self.plan.targets[self.table.target[row]].name
                    )));
                }
                Rc::from(&s[(ra - 1) as usize..rb as usize])
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => {
                if self.bool(cond, row)? {
                    self.seq(then, row)?
                } else {
                    self.seq(otherwise, row)?
                }
            }
        })
    }
}

/// The LNA nucleotides of one measured sequence (`upl.md` 7.2), 5'->3' along it: `own` marks
/// its own nucleotides, `partner` the nucleotides opposite them on the complementary strand
/// (`rc(x)` of a piece `x` with LNA is unmodified DNA whose complement carries them).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Default)]
pub struct Marks {
    pub own: Vec<bool>,
    pub partner: Vec<bool>,
}

impl Marks {
    pub fn any(&self) -> bool {
        self.own.iter().chain(&self.partner).any(|l| *l)
    }
}

impl Ctx<'_> {
    fn marks(&self, m: &LnaMask, row: usize) -> Result<Marks, RunError> {
        Ok(match m {
            LnaMask::Plain(s) => {
                let n = self.seq(s, row)?.len();
                Marks {
                    own: vec![false; n],
                    partner: vec![false; n],
                }
            }
            LnaMask::Piece {
                oligo,
                seq,
                operands,
                items,
            } => {
                let s = self.seq(seq, row)?;
                let mut starts = vec![0];
                for operand in operands {
                    let n = self.seq(operand, row)?.len();
                    starts.push(starts.last().copied().unwrap_or(0) + n);
                }
                if !operands.is_empty() && starts.last() != Some(&s.len()) {
                    return Err(err(format!(
                        "the parts of a piece of `{oligo}` do not add up to its length; its \
                         LNA positions cannot be placed"
                    )));
                }
                let mut own = vec![false; s.len()];
                for item in items {
                    for site in crate::modify::lna_sites(item, &s, &starts) {
                        own[site - 1] = true;
                    }
                }
                Marks {
                    partner: vec![false; own.len()],
                    own,
                }
            }
            LnaMask::Concat(items) => {
                let mut out = Marks::default();
                for i in items {
                    let m = self.marks(i, row)?;
                    out.own.extend(m.own);
                    out.partner.extend(m.partner);
                }
                out
            }
            LnaMask::Rc(a) => {
                let m = self.marks(a, row)?;
                Marks {
                    own: m.partner.into_iter().rev().collect(),
                    partner: m.own.into_iter().rev().collect(),
                }
            }
            LnaMask::Slice { base, from, to } => {
                let m = self.marks(base, row)?;
                let n = m.own.len() as i64;
                let (a, b) = (self.int(from, row)?, self.int(to, row)?);
                let resolve = |p: i64| if p < 0 { n + p + 1 } else { p };
                let (ra, rb) = (resolve(a), resolve(b));
                if a == 0 || b == 0 || ra < 1 || rb > n || ra > rb {
                    return Err(err(format!(
                        "the slice `[{a} .. {b}]` does not lie inside a sequence of {n} nt"
                    )));
                }
                let range = (ra - 1) as usize..rb as usize;
                Marks {
                    own: m.own[range.clone()].to_vec(),
                    partner: m.partner[range].to_vec(),
                }
            }
            LnaMask::If {
                cond,
                then,
                otherwise,
            } => {
                if self.bool(cond, row)? {
                    self.marks(then, row)?
                } else {
                    self.marks(otherwise, row)?
                }
            }
        })
    }
}

/// The LNA marks of a mask for every row; `None` for a row without LNA.
pub fn marks_of(plan: &Plan, table: &Table, m: &LnaMask) -> Result<Vec<Option<Marks>>, RunError> {
    let ctx = Ctx {
        plan,
        table,
        index: index_of(plan, table),
        keep_case: false,
        before: Default::default(),
    };
    (0..table.rows())
        .map(|row| Ok(Some(ctx.marks(m, row)?).filter(Marks::any)))
        .collect()
}

/// [`marks_of`] for the argument `name` of a measurement; `None` when it has no mask.
pub fn marks_arg(
    plan: &Plan,
    table: &Table,
    lna: &[(String, LnaMask)],
    name: &str,
) -> Result<Option<Vec<Option<Marks>>>, RunError> {
    match lna.iter().find(|(n, _)| n == name) {
        Some((_, m)) => marks_of(plan, table, m).map(Some),
        None => Ok(None),
    }
}

fn index_of<'a>(plan: &Plan, table: &'a Table) -> Option<&'a [Option<i64>]> {
    let id = plan.finalize()?.index;
    match table.col(id) {
        Some(Cells::Int(v)) => Some(v),
        _ => None,
    }
}

pub fn build(plan: &Plan, table: &mut Table, b: &Build) -> Result<(), RunError> {
    let ctx = Ctx {
        plan,
        table,
        index: index_of(plan, table),
        keep_case: false,
        before: Default::default(),
    };
    let cells = (0..table.rows())
        .map(|row| ctx.seq(&b.expr, row))
        .collect::<Result<Vec<Seq>, RunError>>()?;
    table.cols[b.out] = Some(Cells::Seq(cells));
    Ok(())
}

/// Builds a column again from columns that hold sequences in the letter case of the input
/// (the `uprobe` output profile: 0.7.0 keeps the case through `rc`, slices and templates).
/// A column whose inputs are gone is left as it is.
pub fn rebuild_keeping_case(plan: &Plan, table: &mut Table, b: &Build) {
    let ctx = Ctx {
        plan,
        table,
        index: index_of(plan, table),
        keep_case: true,
        before: Default::default(),
    };
    let cells = (0..table.rows())
        .map(|row| ctx.seq(&b.expr, row))
        .collect::<Result<Vec<Seq>, RunError>>();
    if let Ok(cells) = cells {
        table.cols[b.out] = Some(Cells::Seq(cells));
    }
}

/// The value of a sequence expression for one row of the table as it stands.
pub fn seq_now(plan: &Plan, table: &Table, e: &SeqExpr, row: usize) -> Result<Seq, RunError> {
    Ctx {
        plan,
        table,
        index: index_of(plan, table),
        keep_case: false,
        before: Default::default(),
    }
    .seq(e, row)
}

/// The value of a sequence expression for one row at a given unit number.
pub fn seq_at(
    plan: &Plan,
    table: &Table,
    e: &SeqExpr,
    row: usize,
    index: &[Option<i64>],
) -> Result<Seq, RunError> {
    Ctx {
        plan,
        table,
        index: Some(index),
        keep_case: false,
        before: Default::default(),
    }
    .seq(e, row)
}

pub fn arg<'a>(args: &'a [(String, Value)], name: &str) -> Option<&'a Value> {
    args.iter().find(|(n, _)| n == name).map(|(_, v)| v)
}

/// The 1-based positions of the first and the last base of `site` or of a site part along
/// the target, per row (an empty part ends one before it starts).
fn span_of(plan: &Plan, table: &Table, s: Option<&Value>) -> Result<Vec<(i64, i64)>, RunError> {
    let wrong = || err("a position measurement takes the site or a site part");
    let Some(Value::Column(c)) = s else {
        return Err(wrong());
    };
    let x = match plan.nodes.first().map(|n| &n.op) {
        Some(upl_plan::Op::Extract(x)) => x,
        _ => return Err(err("the plan has no extract node")),
    };
    if *c == x.site {
        match (table.col(x.start), table.col(x.end)) {
            (Some(Cells::Int(a)), Some(Cells::Int(b))) => Ok(a
                .iter()
                .zip(b)
                .map(|(a, b)| (a.unwrap_or(0), b.unwrap_or(0)))
                .collect()),
            _ => Err(err("the positions are not available")),
        }
    } else {
        let starts = table
            .part_start
            .iter()
            .find(|(id, _)| id == c)
            .map(|(_, v)| v)
            .ok_or_else(wrong)?;
        Ok(starts
            .iter()
            .zip(seq_col(plan, table, s)?)
            .map(|(st, q)| (*st, st + q.len() as i64 - 1))
            .collect())
    }
}

fn seq_col<'a>(plan: &Plan, table: &'a Table, v: Option<&Value>) -> Result<&'a [Seq], RunError> {
    match v {
        Some(Value::Column(c)) => match table.col(*c) {
            Some(Cells::Seq(cells)) => Ok(cells),
            _ => Err(err(format!(
                "column `{}` is read before it is built",
                plan.columns[*c].name
            ))),
        },
        _ => Err(err("a measurement has no sequence argument")),
    }
}

/// The conditions record in the units of the kernels (mmol/l, nmol/l, % v/v), each field
/// converted from the decimal as written (`7 %` is exactly 7.0, `2.6 nM` exactly 2.6).
pub fn kernel_conditions(record: Option<&Value>) -> Result<upl_seq::Conditions, RunError> {
    let Some(Value::Record { fields, .. }) = record else {
        return Err(err("`tm` has no conditions"));
    };
    let get = |name: &str, unit: &str| -> Result<f64, RunError> {
        arg(fields, name)
            .and_then(|v| v.number_in(Some(unit)))
            .ok_or_else(|| err(format!("the conditions do not declare `{name}`")))
    };
    Ok(upl_seq::Conditions {
        sodium_mm: get("sodium", "mM")?,
        magnesium_mm: get("magnesium", "mM")?,
        dntp_mm: get("dntp", "mM")?,
        probe_nm: get("probe", "nM")?,
        formamide_pct: get("formamide", "%")?,
    })
}

fn positions(v: Option<&Value>) -> Result<Option<Positions>, RunError> {
    match v {
        None => Ok(None),
        Some(Value::Range(a, b)) => match (&**a, &**b) {
            (Value::Int(a), Value::Int(b)) => Positions::new(*a, *b)
                .map(Some)
                .ok_or_else(|| err(format!("invalid positions `{a} .. {b}`"))),
            _ => Err(err("`positions` is not a range of integers")),
        },
        Some(_) => Err(err("`positions` is not a range")),
    }
}

fn bases(v: Option<&Value>) -> Result<Bases, RunError> {
    match v {
        Some(Value::Str(s)) => Bases::parse(s).map_err(|_| err(format!("invalid bases `{s}`"))),
        None => Ok(Bases::ALL),
        _ => Err(err("`bases` is not a string")),
    }
}

/// One evaluation per distinct sequence: rows that share the key share the result.
fn per_distinct<T: Clone>(seqs: &[Seq], mut f: impl FnMut(&[u8]) -> T) -> Vec<T> {
    let mut seen: HashMap<&[u8], T> = HashMap::new();
    seqs.iter()
        .map(|s| seen.entry(&s[..]).or_insert_with(|| f(s)).clone())
        .collect()
}

/// Evaluates a native measurement. Results follow U-Probe 0.7.0 (`spec/kernels.md`); a value
/// 0.7.0 has no number for (a `primer3` Tm of a sequence with a letter other than ACGT, or of
/// fewer than 2 nt) is undefined.
pub fn measure(plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
    let s = arg(&m.args, "s");
    let out = match m.function.as_str() {
        "gc" => Cells::Num(per_distinct(seq_col(plan, table, s)?, upl_seq::gc)),
        "length" => Cells::Int(
            seq_col(plan, table, s)?
                .iter()
                .map(|q| Some(q.len() as i64))
                .collect(),
        ),
        "base_fraction" => {
            let (b, p) = (
                bases(arg(&m.args, "bases"))?,
                positions(arg(&m.args, "positions"))?,
            );
            Cells::Num(per_distinct(seq_col(plan, table, s)?, |q| {
                upl_seq::base_fraction(q, b, p)
            }))
        }
        "max_homopolymer" => {
            let (b, p) = (
                bases(arg(&m.args, "bases"))?,
                positions(arg(&m.args, "positions"))?,
            );
            Cells::Int(per_distinct(seq_col(plan, table, s)?, |q| {
                Some(upl_seq::max_homopolymer(q, b, p) as i64)
            }))
        }
        // `upl.md` section 9: whole copies of a unit of `unit` nt, one after another.
        "max_tandem_repeat" => {
            let length = |v: &Value| v.number().map(|n| n as usize);
            let (lo, hi) = match arg(&m.args, "unit") {
                Some(Value::Range(a, b)) => (length(a), length(b)),
                Some(one) => (length(one), length(one)),
                None => (None, None),
            };
            let (Some(lo), Some(hi)) = (lo, hi) else {
                return Err(err("`max_tandem_repeat` has no unit length"));
            };
            Cells::Int(per_distinct(seq_col(plan, table, s)?, |q| {
                Some(upl_seq::max_tandem_repeat(q, lo, hi) as i64)
            }))
        }
        "max_window_count" => {
            let (b, p) = (
                bases(arg(&m.args, "bases"))?,
                positions(arg(&m.args, "positions"))?,
            );
            let window = arg(&m.args, "window")
                .and_then(Value::number)
                .ok_or_else(|| err("`max_window_count` has no window"))?
                as usize;
            Cells::Int(per_distinct(seq_col(plan, table, s)?, |q| {
                Some(upl_seq::max_window_count(q, b, window, p) as i64)
            }))
        }
        "tm" => {
            let conditions = kernel_conditions(m.conditions())?;
            let method = match arg(&m.args, "method") {
                Some(Value::Word(w)) => {
                    TmMethod::from_name(w).ok_or_else(|| err(format!("unknown Tm method `{w}`")))?
                }
                _ => TmMethod::from_name("primer3").expect("primer3 is a method"),
            };
            Cells::Num(per_distinct(
                seq_col(plan, table, s)?,
                |q| match upl_seq::tm(q, method, &conditions) {
                    v if v == upl_seq::tm::PRIMER3_ERROR_TM => f64::NAN,
                    v => v,
                },
            ))
        }
        "rna_dna_dg37" => Cells::Num(per_distinct(
            seq_col(plan, table, s)?,
            upl_seq::rna_dna_dg37,
        )),
        "self_match" => Cells::Int(per_distinct(seq_col(plan, table, s)?, |q| {
            Some(upl_seq::self_match(q) as i64)
        })),
        "matches" => {
            let Some(Value::Str(text)) = arg(&m.args, "pattern") else {
                return Err(err("`matches` has no pattern"));
            };
            let pattern =
                Pattern::parse(text).map_err(|e| err(format!("invalid pattern `{text}`: {e}")))?;
            Cells::Bool(per_distinct(seq_col(plan, table, s)?, |q| {
                Some(pattern.occurs_in(q))
            }))
        }
        "spread" => {
            let cols: Vec<&Cells> = m
                .reads()
                .iter()
                .map(|c| {
                    table.col(*c).ok_or_else(|| {
                        err(format!(
                            "`{}` is read before it is measured",
                            plan.columns[*c].name
                        ))
                    })
                })
                .collect::<Result<_, _>>()?;
            if cols.iter().all(|c| matches!(c, Cells::Int(_))) {
                Cells::Int(
                    (0..table.rows())
                        .map(|row| {
                            let values: Option<Vec<i64>> = cols
                                .iter()
                                .map(|c| match c {
                                    Cells::Int(v) => v[row],
                                    _ => None,
                                })
                                .collect();
                            values.and_then(|v| upl_seq::spread_int(&v))
                        })
                        .collect(),
                )
            } else {
                Cells::Num(
                    (0..table.rows())
                        .map(|row| {
                            let values: Vec<f64> = cols.iter().map(|c| c.num(row)).collect();
                            upl_seq::spread(&values)
                        })
                        .collect(),
                )
            }
        }
        // `upl.md` 22.3: the value of the key that equals the sequence.
        "lookup" => {
            let Some(Value::Map(entries)) = arg(&m.args, "values") else {
                return Err(err("`lookup` has no table"));
            };
            let table_of: HashMap<&[u8], f64> = entries
                .iter()
                .filter_map(|(k, v)| match k {
                    upl_plan::Key::Seq(k) => Some((k.as_bytes(), v.number()?)),
                    _ => None,
                })
                .collect();
            let otherwise = arg(&m.args, "otherwise")
                .and_then(Value::number)
                .ok_or_else(|| err("`lookup` has no `otherwise`"))?;
            Cells::Num(per_distinct(seq_col(plan, table, s)?, |q| {
                table_of
                    .get(q.to_ascii_uppercase().as_slice())
                    .copied()
                    .unwrap_or(otherwise)
            }))
        }
        // `upl.md` section 22: arithmetic over measurement columns, row by row.
        "arith" => {
            let Some(a) = m.arith() else {
                return Err(err("a derived measurement has no expression"));
            };
            for c in m.reads() {
                if table.col(c).is_none() {
                    return Err(err(format!(
                        "`{}` is read before it is measured",
                        plan.columns[c].name
                    )));
                }
            }
            let values = (0..table.rows()).map(|row| arith(plan, table, a, row));
            if plan.columns[m.out].ty == Type::Int {
                Cells::Int(values.map(|v| v.is_finite().then_some(v as i64)).collect())
            } else {
                Cells::Num(values.collect())
            }
        }
        "start" | "end" => {
            let last = m.function == "end";
            Cells::Int(
                span_of(plan, table, s)?
                    .into_iter()
                    .map(|(first, end)| Some(if last { end } else { first }))
                    .collect(),
            )
        }
        // `upl.md` 9.1. A junction lies between the bases `after` and `after + 1`.
        "junction_distance" | "junction_overhang" | "nearest_junction" => {
            let filter = crate::bind::junction_filter(&m.args);
            let set = table
                .junctions
                .iter()
                .find(|j| j.filter == filter)
                .ok_or_else(|| err("the junctions of the targets are not bound"))?;
            let distance = m.function == "junction_distance";
            Cells::Int(
                span_of(plan, table, s)?
                    .into_iter()
                    .zip(&table.target)
                    .map(|((first, last), target)| {
                        let junctions = set.per_target.get(*target).map_or(&[][..], Vec::as_slice);
                        if m.function == "nearest_junction" {
                            // Where the nearest junction that counts lies; of two at
                            // one distance the one further 5'. Undefined without one.
                            junctions
                                .iter()
                                .min_by_key(|j| ((j.after - last).abs(), j.after))
                                .map(|j| j.after)
                        } else if distance {
                            // From the boundary after the last base; undefined without a
                            // junction.
                            junctions.iter().map(|j| (j.after - last).abs()).min()
                        } else {
                            // The shorter side of the junction that leaves the most on both;
                            // 0 when no junction lies inside.
                            Some(
                                junctions
                                    .iter()
                                    .filter(|j| first <= j.after && j.after < last)
                                    .map(|j| (j.after - first + 1).min(last - j.after))
                                    .max()
                                    .unwrap_or(0),
                            )
                        }
                    })
                    .collect(),
            )
        }
        other => {
            return Err(err(format!(
                "the measurement `{other}` is not available in this executor"
            )))
        }
    };
    table.cols[m.out] = Some(out);
    Ok(())
}

pub(crate) fn operand(plan: &Plan, table: &Table, o: &Operand, row: usize) -> f64 {
    operand_at(plan, table, o, row, None)
}

/// An operand for one row; `element` is the element a reduction is at, which a list
/// parameter is read at (`upl.md` 22.6).
fn operand_at(plan: &Plan, table: &Table, o: &Operand, row: usize, element: Option<usize>) -> f64 {
    match o {
        Operand::Column(c) => table.col(*c).map_or(f64::NAN, |cells| cells.num(row)),
        Operand::Param(p) => match (&plan.targets[table.target[row]].values[*p], element) {
            (upl_plan::ParamValue::List(items), Some(i)) => items.get(i).and_then(|v| v.number()),
            (value, _) => value.number(),
        }
        .unwrap_or(f64::NAN),
        Operand::Number { value, .. } => *value,
    }
}

/// The value of a derived measurement for one row (`upl.md` section 22): undefined (NaN)
/// when an operand is undefined, when a divisor is zero, and whenever the result is not a
/// finite number.
pub fn arith(plan: &Plan, table: &Table, a: &Arith, row: usize) -> f64 {
    arith_at(plan, table, a, row, None)
}

/// [`arith`] with the element a reduction is at. `min` and `max` are undefined when a
/// value they compare is; a reduction is `otherwise` (undefined without it) for a target
/// whose list has no element.
fn arith_at(plan: &Plan, table: &Table, a: &Arith, row: usize, element: Option<usize>) -> f64 {
    let v = match a {
        Arith::Operand(o) => operand_at(plan, table, o, row, element),
        Arith::Neg(inner) => -arith_at(plan, table, inner, row, element),
        Arith::Binary { op, lhs, rhs } => op.apply(
            arith_at(plan, table, lhs, row, element),
            arith_at(plan, table, rhs, row, element),
        ),
        Arith::Count(conds) => conds.iter().filter(|c| holds(plan, table, c, row)).count() as f64,
        Arith::Abs(inner) => arith_at(plan, table, inner, row, element).abs(),
        Arith::Extreme { op, args } => args
            .iter()
            .map(|x| arith_at(plan, table, x, row, element))
            .reduce(|acc, v| op.apply(acc, v))
            .unwrap_or(f64::NAN),
        Arith::Reduce {
            op,
            body,
            otherwise,
        } => {
            let values = &plan.targets[table.target[row]].values;
            let elements =
                body.list_params(&plan.params)
                    .first()
                    .map_or(0, |p| match &values[*p] {
                        upl_plan::ParamValue::List(items) => items.len(),
                        _ => 0,
                    });
            (0..elements)
                .map(|i| arith_at(plan, table, body, row, Some(i)))
                .reduce(|acc, v| op.apply(acc, v))
                .unwrap_or_else(|| {
                    otherwise
                        .as_ref()
                        .map_or(f64::NAN, |o| operand_at(plan, table, o, row, None))
                })
        }
    };
    if v == 0.0 {
        // No negative zero in a table.
        0.0
    } else if v.is_finite() {
        v
    } else {
        f64::NAN
    }
}

pub fn holds(plan: &Plan, table: &Table, c: &Cond, row: usize) -> bool {
    match c {
        Cond::Const(b) => *b,
        Cond::And(items) => items.iter().all(|i| holds(plan, table, i, row)),
        Cond::Or(items) => items.iter().any(|i| holds(plan, table, i, row)),
        Cond::Not(inner) => !holds(plan, table, inner, row),
        Cond::Compare { lhs, op, rhs } => op.holds(
            operand(plan, table, lhs, row),
            operand(plan, table, rhs, row),
        ),
        Cond::In { value, low, high } => {
            let v = operand(plan, table, value, row);
            Cmp::Le.holds(operand(plan, table, low, row), v)
                && Cmp::Le.holds(v, operand(plan, table, high, row))
        }
        Cond::Test(col) => matches!(table.col(*col), Some(Cells::Bool(v)) if v[row] == Some(true)),
    }
}

/// Removes the rows that fail the condition; a comparison on an undefined value is false.
pub fn filter(plan: &Plan, table: &mut Table, f: &Filter) {
    let keep: Vec<bool> = (0..table.rows())
        .map(|row| holds(plan, table, &f.cond, row))
        .collect();
    table.retain(&keep);
}

/// The storage type of a column of the given plan type when an external function fills it.
pub fn is_int(ty: Type) -> bool {
    ty == Type::Int
}
