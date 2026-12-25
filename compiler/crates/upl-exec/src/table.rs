//! The candidate table: one row per candidate, typed columns addressed by the plan's column
//! ids. Rows are removed and reordered only through [`Table::take`].

use std::rc::Rc;
use upl_plan::ColumnId;

/// A sequence cell: shared, so that `site` and a column that copies it cost one allocation.
pub type Seq = Rc<[u8]>;

/// The sites of an oligo that occurs more than once in its target: sorted distinct
/// `(start, end)` (0.7.0 `n_sites` / `oligo_sites`).
pub type Sites = Rc<Vec<(i64, i64)>>;

/// One column. Undefined values are `None` (`Int`, `Bool`) or NaN (`Num`).
#[derive(Debug, Clone, PartialEq)]
pub enum Cells {
    Seq(Vec<Seq>),
    Int(Vec<Option<i64>>),
    Num(Vec<f64>),
    Bool(Vec<Option<bool>>),
    Text(Vec<String>),
    /// Text that is written when it is read (the off-target lists of `mapped_genes`: most
    /// rows are removed before anything reads theirs). [`Table::settle`] makes it `Text`.
    Later(Later),
}

/// Where the text of a [`Cells::Later`] column comes from.
pub trait TextSource {
    /// The text behind a handle; the same text at every call.
    fn text(&self, handle: u32) -> String;
}

/// A column of handles into a [`TextSource`], one per row.
#[derive(Clone)]
pub struct Later {
    pub handles: Vec<u32>,
    pub source: Rc<dyn TextSource>,
}

impl Later {
    pub fn text(&self, row: usize) -> String {
        self.source.text(self.handles[row])
    }
}

impl std::fmt::Debug for Later {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Later")
            .field("handles", &self.handles)
            .finish_non_exhaustive()
    }
}

impl PartialEq for Later {
    fn eq(&self, other: &Later) -> bool {
        self.handles.len() == other.handles.len()
            && (0..self.handles.len()).all(|row| self.text(row) == other.text(row))
    }
}

fn pick<T: Clone>(v: &[T], order: &[usize]) -> Vec<T> {
    order.iter().map(|&i| v[i].clone()).collect()
}

/// A float as written to `probes.tsv`: the shortest decimal that parses back to the same
/// `f64` (`63.0`, `0.4666666666666667`, `1e-7`); an undefined value is the empty string.
pub fn float_text(v: f64) -> String {
    if v.is_finite() {
        format!("{v:?}")
    } else {
        String::new()
    }
}

impl Cells {
    pub fn len(&self) -> usize {
        match self {
            Cells::Seq(v) => v.len(),
            Cells::Int(v) => v.len(),
            Cells::Num(v) => v.len(),
            Cells::Bool(v) => v.len(),
            Cells::Text(v) => v.len(),
            Cells::Later(l) => l.handles.len(),
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub fn take(&self, order: &[usize]) -> Cells {
        match self {
            Cells::Seq(v) => Cells::Seq(pick(v, order)),
            Cells::Int(v) => Cells::Int(pick(v, order)),
            Cells::Num(v) => Cells::Num(pick(v, order)),
            Cells::Bool(v) => Cells::Bool(pick(v, order)),
            Cells::Text(v) => Cells::Text(pick(v, order)),
            Cells::Later(l) => Cells::Later(Later {
                handles: pick(&l.handles, order),
                source: l.source.clone(),
            }),
        }
    }
    /// The value as a number; NaN when undefined or not numeric.
    pub fn num(&self, row: usize) -> f64 {
        match self {
            Cells::Int(v) => v[row].map_or(f64::NAN, |x| x as f64),
            Cells::Num(v) => v[row],
            Cells::Bool(v) => v[row].map_or(f64::NAN, |b| f64::from(u8::from(b))),
            _ => f64::NAN,
        }
    }
    pub fn seq(&self, row: usize) -> &[u8] {
        match self {
            Cells::Seq(v) => &v[row],
            _ => &[],
        }
    }
    /// The cell as written to `probes.tsv`.
    pub fn text(&self, row: usize) -> String {
        match self {
            Cells::Seq(v) => String::from_utf8_lossy(&v[row]).into_owned(),
            Cells::Int(v) => v[row].map_or(String::new(), |x| x.to_string()),
            Cells::Num(v) => float_text(v[row]),
            Cells::Bool(v) => v[row].map_or(String::new(), |b| b.to_string()),
            Cells::Text(v) => v[row].replace(['\t', '\r', '\n'], " "),
            Cells::Later(l) => l.text(row).replace(['\t', '\r', '\n'], " "),
        }
    }
    pub fn json(&self, row: usize) -> serde_json::Value {
        match self {
            Cells::Seq(_) | Cells::Text(_) | Cells::Later(_) => self.text(row).into(),
            Cells::Int(v) => v[row].into(),
            Cells::Num(v) => serde_json::Number::from_f64(v[row])
                .map_or(serde_json::Value::Null, serde_json::Value::Number),
            Cells::Bool(v) => v[row].into(),
        }
    }
}

/// A detail column a plugin named at run time: written after its measurement.
#[derive(Debug, Clone, PartialEq)]
pub struct Detail {
    pub of: ColumnId,
    pub name: String,
    pub cells: Vec<String>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Table {
    /// Index into `Plan::targets` of each row.
    pub target: Vec<usize>,
    /// 1-based number of the candidate within its target, in extraction order (0.7.0's
    /// provisional `probe_index` + 1).
    pub candidate: Vec<i64>,
    /// Per row: the 1-based number of its window within its target in extraction order and
    /// the 1-based number of its layout among the layouts of that window length (0 without
    /// a layout); 0.7.0 `probe_id` is `<target>_<window>[__layout<n>]`.
    pub origin: Vec<(i64, i64)>,
    /// Integer columns (by plan column id) that held an undefined value in a row that was
    /// then removed: pandas keeps such a column as floats, so the `uprobe` profile writes
    /// its integers as `5.0`.
    pub undefined_seen: Vec<ColumnId>,
    /// Columns by plan column id; `None` when not computed or already freed.
    pub cols: Vec<Option<Cells>>,
    /// 1-based start of each site part along the target, by the part's column id
    /// (an empty part ends at `start - 1`).
    pub part_start: Vec<(ColumnId, Vec<i64>)>,
    /// Set by `spacing` / `take_evenly` on kept oligos when one of them has several sites.
    pub sites: Vec<Option<Sites>>,
    /// The annotation was started by a step that keeps one row per unit
    /// ([`crate::select::collapse_units`]): rows without sites have none (0.7.0 leaves their
    /// `n_sites` / `oligo_sites` cells empty and writes the counts as floats) until
    /// `take_evenly` or `spacing` names the site of every row.
    pub sites_unfilled: bool,
    pub details: Vec<Detail>,
    /// Provenance columns of reference-backed windows, in output order (`upl.md` 11):
    /// `transcripts`, `segment`, `segment_start`, `segment_end`, `chrom`, `strand`,
    /// `genome_start`, `genome_end`. Empty for literal protocols.
    pub provenance: Vec<(String, Cells)>,
    /// Protocols with `relax`: the level that admitted each row (0: none). Empty otherwise.
    pub relaxed: Vec<i64>,
    /// `audit`: the number of the given probe each row stands for. Empty in a design run.
    pub tag: Vec<usize>,
    /// The junctions of the targets, per `absent_from` setting (`bind::Bound::junctions`):
    /// what `junction_distance` and `junction_overhang` compare a row's position with.
    pub junctions: std::sync::Arc<Vec<crate::bind::JunctionSet>>,
    /// The raw pass (`Options::raw`): `index` holds the number of every candidate, not of
    /// the units kept. `distinct` wraps there like `cycle` instead of stopping the run.
    pub provisional_index: bool,
}

impl Table {
    pub fn new(columns: usize) -> Table {
        Table {
            cols: vec![None; columns],
            ..Table::default()
        }
    }
    pub fn rows(&self) -> usize {
        self.target.len()
    }
    /// Writes the text of every [`Cells::Later`] column: afterwards the table holds none.
    pub fn settle(&mut self) {
        for cells in self.cols.iter_mut().flatten() {
            if let Cells::Later(later) = cells {
                let texts = (0..later.handles.len())
                    .map(|row| later.text(row))
                    .collect();
                *cells = Cells::Text(texts);
            }
        }
    }

    pub fn col(&self, id: ColumnId) -> Option<&Cells> {
        self.cols.get(id).and_then(Option::as_ref)
    }
    /// Keeps the rows `order`, in that order.
    pub fn take(&mut self, order: &[usize]) {
        if order.len() < self.target.len() {
            for (id, c) in self.cols.iter().enumerate() {
                if let Some(Cells::Int(v)) = c {
                    if v.iter().any(Option::is_none) && !self.undefined_seen.contains(&id) {
                        self.undefined_seen.push(id);
                    }
                }
            }
        }
        self.target = pick(&self.target, order);
        self.candidate = pick(&self.candidate, order);
        if !self.origin.is_empty() {
            self.origin = pick(&self.origin, order);
        }
        self.sites = pick(&self.sites, order);
        if !self.relaxed.is_empty() {
            self.relaxed = pick(&self.relaxed, order);
        }
        if !self.tag.is_empty() {
            self.tag = pick(&self.tag, order);
        }
        for c in self.cols.iter_mut().flatten() {
            *c = c.take(order);
        }
        for (_, v) in &mut self.part_start {
            *v = pick(v, order);
        }
        for d in &mut self.details {
            d.cells = pick(&d.cells, order);
        }
        for (_, c) in &mut self.provenance {
            *c = c.take(order);
        }
    }
    /// Keeps the rows where `keep` holds; returns whether a row was removed.
    pub fn retain(&mut self, keep: &[bool]) -> bool {
        if keep.iter().all(|k| *k) {
            return false;
        }
        let order: Vec<usize> = (0..keep.len()).filter(|i| keep[*i]).collect();
        self.take(&order);
        true
    }
    /// Rows per target, for `targets` targets.
    pub fn per_target(&self, targets: usize) -> Vec<usize> {
        let mut out = vec![0; targets];
        for t in &self.target {
            out[*t] += 1;
        }
        out
    }
}
