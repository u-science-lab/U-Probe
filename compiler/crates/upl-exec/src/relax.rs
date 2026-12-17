//! Staged re-evaluation for `relax` (`compiler/spec/plan.md` 10): the memo of measurement
//! columns shared by the levels, and the merge of a level's rows into the kept table.

use crate::table::{Cells, Detail, Later, Table, TextSource};
use std::collections::{HashMap, HashSet};
use std::rc::Rc;
use upl_plan::ColumnId;

/// A candidate: target and candidate number, the same at every level.
pub type Key = (usize, i64);

pub fn keys(table: &Table) -> Vec<Key> {
    table
        .target
        .iter()
        .copied()
        .zip(table.candidate.iter().copied())
        .collect()
}

/// What one measurement step computed for a set of rows.
struct Chunk {
    cols: Vec<(ColumnId, Cells)>,
    details: Vec<(String, Vec<String>)>,
}

/// Everything one measurement step has computed so far, over all levels.
#[derive(Default)]
struct Slot {
    chunks: Vec<Chunk>,
    index: HashMap<Key, (usize, usize)>,
    /// Candidates the measurement removed (`on_error: drop`).
    dropped: HashSet<Key>,
}

/// The state of a run with `relax`.
#[derive(Default)]
pub struct State {
    slots: HashMap<ColumnId, Slot>,
    /// 0 while the plan itself runs, `k` while level `k` runs.
    pub level: usize,
    /// Level walks: the targets evaluated again.
    pub short: Vec<bool>,
    /// Level walks: the units kept so far, with the level that admitted each.
    pub pinned: HashMap<Key, i64>,
    /// The steps that run once more on the merged table (`order`, `isoform_coverage`).
    pub replay: bool,
    /// Measurement values taken from the memo instead of computed, and computed.
    pub reused: usize,
    pub computed: usize,
}

/// A measurement step in progress: the table set aside while only the rows without a value
/// are measured.
pub struct Held {
    full: Option<Table>,
    present: Vec<bool>,
    asked: Vec<Key>,
}

impl Held {
    /// Whether rows with a known value were set aside.
    pub fn partial(&self) -> bool {
        self.full.is_some()
    }
}

struct Picked(Vec<(Rc<dyn TextSource>, u32)>);

impl TextSource for Picked {
    fn text(&self, handle: u32) -> String {
        let (source, inner) = &self.0[handle as usize];
        source.text(*inner)
    }
}

/// The cells of `at` (chunk, row), all from the same column of the chunks.
fn gather(chunks: &[&Cells], at: &[(usize, usize)]) -> Option<Cells> {
    macro_rules! pick {
        ($variant:ident) => {{
            let mut out = Vec::with_capacity(at.len());
            for (c, r) in at {
                match chunks[*c] {
                    Cells::$variant(v) => out.push(v[*r].clone()),
                    _ => return None,
                }
            }
            Some(Cells::$variant(out))
        }};
    }
    match chunks.first()? {
        Cells::Seq(_) => pick!(Seq),
        Cells::Int(_) => pick!(Int),
        Cells::Num(_) => pick!(Num),
        Cells::Bool(_) => pick!(Bool),
        Cells::Text(_) => pick!(Text),
        Cells::Later(_) => {
            let mut items = Vec::with_capacity(at.len());
            for (c, r) in at {
                match chunks[*c] {
                    Cells::Later(l) => items.push((l.source.clone(), l.handles[*r])),
                    _ => return None,
                }
            }
            Some(Cells::Later(Later {
                handles: (0..items.len() as u32).collect(),
                source: Rc::new(Picked(items)),
            }))
        }
    }
}

impl State {
    /// Before a measurement defining `out` runs on `table`: when some rows already have its
    /// value, sets the table aside and leaves only the rows that do not.
    pub fn before(&mut self, table: &mut Table, out: ColumnId) -> Held {
        let all = keys(table);
        let slot = self.slots.entry(out).or_default();
        let unknown: Vec<usize> = (0..all.len())
            .filter(|r| !slot.index.contains_key(&all[*r]) && !slot.dropped.contains(&all[*r]))
            .collect();
        let present = table.cols.iter().map(Option::is_some).collect();
        let asked = unknown.iter().map(|r| all[*r]).collect();
        self.reused += all.len() - unknown.len();
        self.computed += unknown.len();
        let full = (unknown.len() < all.len()).then(|| {
            let mut sub = table.clone();
            sub.take(&unknown);
            std::mem::replace(table, sub)
        });
        Held {
            full,
            present,
            asked,
        }
    }

    /// After the measurement: remembers what it computed and, when the table was set aside,
    /// puts it back with the columns of every row filled in from the memo.
    pub fn after(&mut self, table: &mut Table, out: ColumnId, held: Held) {
        let slot = self.slots.entry(out).or_default();
        let now = keys(table);
        let survived: HashSet<Key> = now.iter().copied().collect();
        slot.dropped
            .extend(held.asked.iter().filter(|k| !survived.contains(k)));
        let cols: Vec<(ColumnId, Cells)> = table
            .cols
            .iter()
            .enumerate()
            .filter(|(c, _)| !held.present[*c])
            .filter_map(|(c, cells)| Some((c, cells.clone()?)))
            .collect();
        let details = table
            .details
            .iter()
            .filter(|d| d.of == out)
            .map(|d| (d.name.clone(), d.cells.clone()))
            .collect();
        let chunk = slot.chunks.len();
        for (row, key) in now.iter().enumerate() {
            slot.index.insert(*key, (chunk, row));
        }
        slot.chunks.push(Chunk { cols, details });
        let Some(mut full) = held.full else {
            return;
        };
        let keep: Vec<bool> = keys(&full)
            .iter()
            .map(|k| !slot.dropped.contains(k))
            .collect();
        full.retain(&keep);
        let at: Vec<(usize, usize)> = keys(&full).iter().map(|k| slot.index[k]).collect();
        let mut columns: Vec<ColumnId> = slot
            .chunks
            .iter()
            .flat_map(|c| c.cols.iter().map(|(id, _)| *id))
            .collect();
        columns.sort_unstable();
        columns.dedup();
        for id in columns {
            let empty = Cells::Text(Vec::new());
            let per_chunk: Vec<&Cells> = slot
                .chunks
                .iter()
                .map(|c| {
                    c.cols
                        .iter()
                        .find(|(i, _)| *i == id)
                        .map_or(&empty, |(_, cells)| cells)
                })
                .collect();
            let first = per_chunk.iter().find(|c| !c.is_empty()).copied();
            let ordered: Vec<&Cells> = first.into_iter().chain(per_chunk.iter().copied()).collect();
            // `gather` reads the variant off its first chunk: give it a filled one.
            let shifted: Vec<(usize, usize)> = at.iter().map(|(c, r)| (c + 1, *r)).collect();
            if first.is_some() {
                full.cols[id] = gather(&ordered, &shifted);
            }
        }
        let mut names: Vec<String> = Vec::new();
        for c in &slot.chunks {
            for (name, _) in &c.details {
                if !names.contains(name) {
                    names.push(name.clone());
                }
            }
        }
        full.details.retain(|d| d.of != out);
        for name in names {
            let cells = at
                .iter()
                .map(|(c, r)| {
                    slot.chunks[*c]
                        .details
                        .iter()
                        .find(|(n, _)| *n == name)
                        .map_or(String::new(), |(_, v)| v[*r].clone())
                })
                .collect();
            full.details.push(Detail {
                of: out,
                name,
                cells,
            });
        }
        *table = full;
    }
}

fn append(a: Option<Cells>, b: Option<Cells>) -> Option<Cells> {
    Some(match (a?, b?) {
        (Cells::Seq(mut x), Cells::Seq(y)) => {
            x.extend(y);
            Cells::Seq(x)
        }
        (Cells::Int(mut x), Cells::Int(y)) => {
            x.extend(y);
            Cells::Int(x)
        }
        (Cells::Num(mut x), Cells::Num(y)) => {
            x.extend(y);
            Cells::Num(x)
        }
        (Cells::Bool(mut x), Cells::Bool(y)) => {
            x.extend(y);
            Cells::Bool(x)
        }
        (Cells::Text(mut x), Cells::Text(y)) => {
            x.extend(y);
            Cells::Text(x)
        }
        _ => return None,
    })
}

/// The rows of `a` followed by those of `b`; both tables hold the same columns.
pub(crate) fn concat(mut a: Table, mut b: Table) -> Table {
    a.settle();
    b.settle();
    let (rows_a, rows_b) = (a.rows(), b.rows());
    for id in b.undefined_seen {
        if !a.undefined_seen.contains(&id) {
            a.undefined_seen.push(id);
        }
    }
    a.target.extend(b.target);
    a.candidate.extend(b.candidate);
    a.relaxed.extend(b.relaxed);
    a.tag.extend(b.tag);
    if a.origin.is_empty() && rows_a > 0 || b.origin.is_empty() && rows_b > 0 {
        a.origin.clear();
    } else {
        a.origin.extend(b.origin);
    }
    a.sites.extend(b.sites);
    a.sites_unfilled |= b.sites_unfilled;
    a.cols = a
        .cols
        .into_iter()
        .zip(b.cols)
        .map(|(x, y)| {
            if rows_a == 0 {
                y
            } else if rows_b == 0 {
                x
            } else {
                append(x, y)
            }
        })
        .collect();
    if rows_a == 0 {
        a.part_start = b.part_start;
        a.provenance = b.provenance;
        a.details = b.details;
        return a;
    }
    if rows_b == 0 {
        return a;
    }
    for (id, v) in &mut a.part_start {
        if let Some((_, w)) = b.part_start.iter().find(|(i, _)| i == id) {
            v.extend(w);
        }
    }
    let mut provenance = Vec::new();
    for (name, cells) in a.provenance {
        let other = b
            .provenance
            .iter()
            .position(|(n, _)| *n == name)
            .map(|i| b.provenance.swap_remove(i).1);
        if let Some(c) = append(Some(cells), other) {
            provenance.push((name, c));
        }
    }
    a.provenance = provenance;
    for d in &mut a.details {
        match b
            .details
            .iter()
            .position(|o| o.of == d.of && o.name == d.name)
        {
            Some(i) => d.cells.extend(b.details.swap_remove(i).cells),
            None => d.cells.extend(vec![String::new(); rows_b]),
        }
    }
    for mut d in b.details {
        let mut cells = vec![String::new(); rows_a];
        cells.append(&mut d.cells);
        a.details.push(Detail { cells, ..d });
    }
    a
}
