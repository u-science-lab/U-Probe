//! The in-process search behind the probe-set optimiser `cross_hybridization`: an exhaustive,
//! deterministic replacement for `blastn -task blastn-short` of a set of oligos against itself
//! (`blast.rs`), used with `--backend native` and `auto` (`compiler/spec/cross-hybridization.md`).
//!
//! The optimiser keeps an HSP when it pairs two oligos on opposite strands with at least
//! `identity` percent identical columns over at least `min_length` columns (gap columns
//! included), and then asks only where the pair is (coverage, allowed pairs of parts), and a
//! larger span is never less of a conflict than one inside it. So this search answers: for
//! every pair of sequences `i <= j`, which are the largest spans of alignments between `i` and
//! the reverse complement of `j` that
//!
//! * score with blastn-short's scores: match 1, mismatch -3, a gap of `k` columns -(5 + 2k);
//!   a column with a letter other than `ACGT` scores -1 (BLAST gives `N` -2 and the two-fold
//!   codes -1: never more), and is identical when the two letters are equal (as BLAST counts);
//! * begin and end with an identical `ACGT` column, and are what an extension to the maximum
//!   would give from some point inside (the anchor): it splits them into two non-empty
//!   halves, each of which, read outward from the anchor, ends where its running score is
//!   higher than at every earlier point, the anchor included (strictly: of equal maxima BLAST
//!   keeps the nearer one). Equivalently: the running score of each half read from its outer
//!   end inward is positive throughout. Every HSP BLAST reports is such an alignment (its
//!   anchor is the start of its gapped extension), whatever the seed, X-drop or e-value; so is
//!   every alignment an extension could give from any point at all, which BLAST misses when
//!   its seeds or X-drop miss them;
//! * pass the filter: `round(100 * identical / columns, 3) >= identity` and
//!   `columns >= min_length`.
//!
//! Such an alignment scores at least 2 (each half at least 1); the e-value cutoff of 0.7.0
//! (`-evalue 1000000`) asks for no more than a positive score of oligo sets up to some 10^3
//! oligos, and no cutoff is applied here (spec 3).
//!
//! The search is a dynamic programme over the cells of each pair: the left halves arriving at
//! every cell (from every start, running score positive throughout), the right halves leaving
//! it (the same on the reversed sequences), joined at every cell. A half that another one
//! arriving at the same cell in the same gap state bounds from every side (span, running
//! score, identity margin, columns) is dropped: whatever follows it, the other gives a
//! qualifying alignment over a span at least as large. A half that cannot reach the identity
//! even if everything after it were identical is dropped too. Nothing else is pruned.

use crate::blast::Hsp;
use crate::search::Clock;
use crate::AlignError;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

/// The name the lock file gives this back end.
pub const PROGRAM: &str = "upl-align";

/// What the lock file records as the version.
pub fn version() -> String {
    format!(
        "{} (exhaustive blastn-short scoring)",
        env!("CARGO_PKG_VERSION")
    )
}

/// The parameters of the lock file entry.
pub const PARAMETERS: &str = "exhaustive: every extension-maximal local alignment between an \
     oligo and the reverse complement of another (match 1, mismatch -3, gap -(5 + 2k)), \
     largest spans passing identity and min_length";

/// The longest sequence searched (coordinates and column counts are 16-bit).
pub const MAX_LENGTH: usize = 32_767;

const MATCH: i32 = 1;
const MISMATCH: i32 = -3;
/// A column with a letter other than `ACGT`: at least BLAST's score for it.
const AMBIGUOUS: i32 = -1;
const GAP_FIRST: i32 = -7;
const GAP_NEXT: i32 = -2;

/// The filter of the optimiser.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Filter {
    /// Percent identity, as `cross_hybridization(identity:)`.
    pub identity: f64,
    /// Columns, gap columns included.
    pub min_length: i64,
}

/// The filter in integers: `t = 1_000_000 * identical - threshold * columns >= 0` iff the
/// identity printed to three decimals is at least `identity` (at most lenient by 1e-4).
#[derive(Debug, Clone, Copy)]
struct Rule {
    threshold: i64,
    min_length: i64,
}

impl Rule {
    fn new(f: Filter) -> Rule {
        // round(p, 3) >= I  =>  p >= I - 0.0005 >= (floor(I * 1e4) - 5) / 1e4.
        let threshold = if f.identity.is_finite() {
            (f.identity * 1e4).floor() as i64 - 5
        } else {
            i64::MAX / 4
        };
        Rule {
            threshold: threshold.clamp(-5, 2_000_000),
            min_length: f.min_length,
        }
    }
    fn margin(&self, identical: i64, columns: i64) -> i64 {
        1_000_000 * identical - self.threshold * columns
    }
    fn passes(&self, identical: i64, columns: i64) -> bool {
        columns >= self.min_length && columns > 0 && self.margin(identical, columns) >= 0
    }
}

fn acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

/// Score and identity of a column of two letters.
fn column(a: u8, b: u8) -> (i32, bool) {
    if acgt(a) && acgt(b) {
        (if a == b { MATCH } else { MISMATCH }, a == b)
    } else {
        (AMBIGUOUS, a == b)
    }
}

/// The complement (IUPAC codes too, as BLAST complements the subject; anything else as it is).
fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    }
}

/// One half of an alignment at a cell: where it starts (its outer end), identical columns,
/// columns, running score, and how it arrived (0 by a diagonal column, 1 by a gap in the
/// second sequence, 2 by a gap in the first).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Half {
    i: u16,
    j: u16,
    identical: u16,
    columns: u16,
    score: i32,
    state: u8,
}

/// The halves arriving at every cell of a `(m + 1) x (n + 1)` matrix.
#[derive(Default)]
struct Halves {
    arena: Vec<Half>,
    /// `arena[offsets[c]..offsets[c + 1]]`: the halves arriving at cell `c`.
    offsets: Vec<u32>,
    scratch: [Vec<Half>; 3],
}

/// `a` bounds `b` from every side: whatever follows `b`, it follows `a` as well (both
/// arrived in the same state).
fn bounds(rule: &Rule, a: &Half, b: &Half) -> bool {
    a.i <= b.i
        && a.j <= b.j
        && a.columns >= b.columns
        && a.score >= b.score
        && rule.margin(a.identical as i64, a.columns as i64)
            >= rule.margin(b.identical as i64, b.columns as i64)
}

/// Keeps the halves no other bounds (of equal ones, one).
fn frontier(rule: &Rule, v: &mut Vec<Half>) {
    let mut k = 0;
    while k < v.len() {
        let c = v[k];
        let bounded = v
            .iter()
            .enumerate()
            .any(|(o, h)| o != k && bounds(rule, h, &c) && (o < k || !bounds(rule, &c, h)));
        if bounded {
            v.swap_remove(k);
        } else {
            k += 1;
        }
    }
}

impl Halves {
    /// The halves arriving at a cell.
    fn at(&self, cell: usize) -> &[Half] {
        &self.arena[self.offsets[cell] as usize..self.offsets[cell + 1] as usize]
    }

    /// Every left half of an alignment of `q` with `t` arriving at every cell: paths from a
    /// cell, beginning with an identical column, whose running score (a gap's opening
    /// charged at its first column) is positive at every cell after the first.
    fn fill(&mut self, q: &[u8], t: &[u8], rule: &Rule) {
        let (m, n) = (q.len(), t.len());
        let width = n + 1;
        self.arena.clear();
        self.offsets.clear();
        self.offsets.push(0);
        let best = 1_000_000 - rule.threshold;
        for i in 0..=m {
            for j in 0..=n {
                let cell = i * width + j;
                let o = &self.offsets;
                let range = |from: usize| o[from] as usize..o[from + 1] as usize;
                let diagonal = if i > 0 && j > 0 {
                    range(cell - width - 1)
                } else {
                    0..0
                };
                let above = if i > 0 { range(cell - width) } else { 0..0 };
                let left = if j > 0 { range(cell - 1) } else { 0..0 };
                let fresh = i > 0 && j > 0 && column(q[i - 1], t[j - 1]).0 > 0;
                if !fresh && diagonal.is_empty() && above.is_empty() && left.is_empty() {
                    // Nothing arrives (most cells of unrelated sequences).
                    self.offsets.push(self.arena.len() as u32);
                    continue;
                }
                // The most identical columns that can still follow.
                let rest = (m - i).min(n - j) as i64;
                let alive = |h: &Half| {
                    h.score > 0
                        && rule.margin(h.identical as i64, h.columns as i64) + rest * best >= 0
                };
                let [ds, us, ls] = &mut self.scratch;
                if i > 0 && j > 0 {
                    let (score, same) = column(q[i - 1], t[j - 1]);
                    if fresh {
                        ds.push(Half {
                            i: (i - 1) as u16,
                            j: (j - 1) as u16,
                            identical: 1,
                            columns: 1,
                            score,
                            state: 0,
                        });
                    }
                    for h in &self.arena[diagonal] {
                        let next = Half {
                            identical: h.identical + same as u16,
                            columns: h.columns + 1,
                            score: h.score + score,
                            state: 0,
                            ..*h
                        };
                        if alive(&next) {
                            ds.push(next);
                        }
                    }
                }
                for (state, from, out) in [(1u8, above, &mut *us), (2u8, left, &mut *ls)] {
                    for h in &self.arena[from] {
                        let cost = if h.state == state {
                            GAP_NEXT
                        } else {
                            GAP_FIRST
                        };
                        let next = Half {
                            columns: h.columns + 1,
                            score: h.score + cost,
                            state,
                            ..*h
                        };
                        if alive(&next) {
                            out.push(next);
                        }
                    }
                }
                for v in [ds, us, ls] {
                    if v.len() > 1 {
                        frontier(rule, v);
                    }
                    self.arena.extend_from_slice(v);
                    v.clear();
                }
                self.offsets.push(self.arena.len() as u32);
            }
        }
    }
}

/// A qualifying alignment: half-open ranges of the first sequence and of the second as
/// given (the reverse complement of the subject), identical columns, columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Span {
    pub q0: u32,
    pub q1: u32,
    pub t0: u32,
    pub t1: u32,
    pub identical: u32,
    pub columns: u32,
}

impl Span {
    fn within(&self, other: &Span) -> bool {
        other.q0 <= self.q0 && self.q1 <= other.q1 && other.t0 <= self.t0 && self.t1 <= other.t1
    }
}

/// Reusable buffers of one thread.
#[derive(Default)]
pub struct Workspace {
    left: Halves,
    right: Halves,
    rq: Vec<u8>,
    rt: Vec<u8>,
    found: Vec<Span>,
}

/// The largest spans of the qualifying alignments of `q` with `t` (`t` as it pairs: the
/// reverse complement of the subject), each with the columns of one alignment over it; in
/// ascending order. None of them lies within another.
pub fn spans(q: &[u8], t: &[u8], filter: Filter, ws: &mut Workspace) -> Vec<Span> {
    let rule = Rule::new(filter);
    if q.is_empty() || t.is_empty() {
        return Vec::new();
    }
    let (m, n) = (q.len(), t.len());
    assert!(
        m <= MAX_LENGTH && n <= MAX_LENGTH,
        "cross_hybridization: sequences of at most {MAX_LENGTH} nt"
    );
    ws.left.fill(q, t, &rule);
    ws.rq.clear();
    ws.rq.extend(q.iter().rev());
    ws.rt.clear();
    ws.rt.extend(t.iter().rev());
    ws.right.fill(&ws.rq, &ws.rt, &rule);
    ws.found.clear();
    for i in 0..=m {
        for j in 0..=n {
            let lefts = ws.left.at(i * (n + 1) + j);
            if lefts.is_empty() {
                continue;
            }
            // The right halves leaving this cell: left halves of the reversed sequences.
            let rights = ws.right.at((m - i) * (n + 1) + (n - j));
            for a in lefts {
                // Both halves non-empty: the alignment begins and ends with an identical
                // column (the outer column of a half whose running score is positive). One
                // identical column alone is a left half of one column.
                if a.columns == 1 && rule.passes(a.identical as i64, 1) {
                    ws.found.push(Span {
                        q0: a.i as u32,
                        q1: i as u32,
                        t0: a.j as u32,
                        t1: j as u32,
                        identical: a.identical as u32,
                        columns: 1,
                    });
                }
                for b in rights {
                    let identical = (a.identical + b.identical) as i64;
                    let columns = (a.columns + b.columns) as i64;
                    if rule.passes(identical, columns) {
                        ws.found.push(Span {
                            q0: a.i as u32,
                            q1: (m - b.i as usize) as u32,
                            t0: a.j as u32,
                            t1: (n - b.j as usize) as u32,
                            identical: identical as u32,
                            columns: columns as u32,
                        });
                    }
                }
            }
        }
    }
    largest(&mut ws.found)
}

/// The spans no other contains, one alignment each (of equal spans: the most identical,
/// then the fewest columns), ascending.
fn largest(found: &mut [Span]) -> Vec<Span> {
    let size = |s: &Span| (s.q1 - s.q0) + (s.t1 - s.t0);
    found.sort_unstable_by(|a, b| {
        size(b)
            .cmp(&size(a))
            .then((a.q0, a.q1, a.t0, a.t1).cmp(&(b.q0, b.q1, b.t0, b.t1)))
            .then(
                (b.identical as u64 * a.columns as u64)
                    .cmp(&(a.identical as u64 * b.columns as u64)),
            )
            .then(a.columns.cmp(&b.columns))
    });
    let mut kept: Vec<Span> = Vec::new();
    for s in found.iter() {
        if !kept.iter().any(|k| s.within(k)) {
            kept.push(*s);
        }
    }
    kept.sort_unstable();
    kept
}

/// Percent identity as BLAST prints it: three decimals.
pub fn percent(identical: u32, columns: u32) -> f64 {
    let p = 100.0 * identical as f64 / columns as f64;
    format!("{p:.3}").parse().unwrap_or(p)
}

/// The in-process `cross_hybridization` search.
#[derive(Default)]
pub struct NativeCross {
    pub threads: usize,
    clock: Clock,
}

impl NativeCross {
    pub fn new(threads: usize) -> NativeCross {
        NativeCross {
            threads: threads.max(1),
            clock: Clock::default(),
        }
    }

    pub fn clock(&self) -> &Clock {
        &self.clock
    }

    /// For every pair `i <= j`, the largest spans of qualifying alignments of `i` with the
    /// reverse complement of `j`, as opposite-strand HSPs of query `i` and subject `j`
    /// (`sstart > send`), in ascending order of `(i, j)` and span. The same for any thread
    /// count.
    pub fn all_against_all(&self, seqs: &[&[u8]], filter: Filter) -> Result<Vec<Hsp>, AlignError> {
        if let Some(s) = seqs.iter().find(|s| s.len() > MAX_LENGTH) {
            return Err(AlignError::failed(format!(
                "cross_hybridization: a sequence of {} nt; the in-process search takes at most \
                 {MAX_LENGTH} nt (`--backend external` runs blastn)",
                s.len()
            )));
        }
        let started = Instant::now();
        let out = all_against_all(seqs, filter, self.threads);
        self.clock.add(started);
        Ok(out)
    }
}

/// [`NativeCross::all_against_all`] without the clock.
pub fn all_against_all(seqs: &[&[u8]], filter: Filter, threads: usize) -> Vec<Hsp> {
    // Lower case is not masked (`-soft_masking false`): a letter is its upper case.
    let seqs: Vec<Vec<u8>> = seqs.iter().map(|s| s.to_ascii_uppercase()).collect();
    let rcs: Vec<Vec<u8>> = seqs
        .iter()
        .map(|s| s.iter().rev().map(|&b| complement(b)).collect())
        .collect();
    let next = AtomicUsize::new(0);
    let row = |i: usize, ws: &mut Workspace, out: &mut Vec<Hsp>| {
        for (j, t) in rcs.iter().enumerate().skip(i) {
            let n = t.len() as i64;
            for s in spans(&seqs[i], t, filter, ws) {
                out.push(Hsp {
                    query: i,
                    subject: j,
                    identity: percent(s.identical, s.columns),
                    length: s.columns as i64,
                    qstart: s.q0 as i64 + 1,
                    qend: s.q1 as i64,
                    sstart: n - s.t0 as i64,
                    send: n - s.t1 as i64 + 1,
                });
            }
        }
    };
    let threads = threads.max(1).min(seqs.len().max(1));
    let mut parts: Vec<Vec<(usize, Vec<Hsp>)>> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                scope.spawn(|| {
                    let mut ws = Workspace::default();
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= seqs.len() {
                            break;
                        }
                        let mut out = Vec::new();
                        row(i, &mut ws, &mut out);
                        mine.push((i, out));
                    }
                    mine
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("a cross-hybridization thread panicked"))
            .collect()
    });
    let mut rows: Vec<(usize, Vec<Hsp>)> = parts.drain(..).flatten().collect();
    rows.sort_unstable_by_key(|(i, _)| *i);
    rows.into_iter().flat_map(|(_, h)| h).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The definition, by enumeration: every path between every pair of substrings, every
    /// anchor, the conditions on the halves as BLAST's extension gives them (scores of the
    /// halves read from the anchor outward, a gap's opening charged at its column nearest the
    /// anchor).
    fn brute(q: &[u8], t: &[u8], filter: Filter) -> Vec<Span> {
        #[derive(Clone, Copy, PartialEq)]
        enum Col {
            Diag(u8, u8),
            Up,
            Left,
        }
        /// A half read from the anchor outward ends higher than at every earlier point (the
        /// anchor included); a gap's opening is charged at its first column in this order.
        fn rises<'a>(half: impl Iterator<Item = &'a Col>) -> bool {
            let (mut s, mut highest) = (0, 0);
            let mut prev: Option<Col> = None;
            let mut empty = true;
            for &c in half {
                highest = highest.max(s);
                s += match c {
                    Col::Diag(a, b) => column(a, b).0,
                    g if prev == Some(g) => GAP_NEXT,
                    _ => GAP_FIRST,
                };
                prev = Some(c);
                empty = false;
            }
            empty || s > highest
        }
        fn qualifies(cols: &[Col]) -> bool {
            (0..=cols.len()).any(|k| rises(cols[..k].iter().rev()) && rises(cols[k..].iter()))
        }
        let rule = Rule::new(filter);
        let mut found = Vec::new();
        let mut cols = Vec::new();
        #[allow(clippy::too_many_arguments)]
        fn walk(
            q: &[u8],
            t: &[u8],
            start: (usize, usize),
            at: (usize, usize),
            cols: &mut Vec<Col>,
            rule: &Rule,
            found: &mut Vec<Span>,
        ) {
            let identical_end =
                |c: Option<&Col>| matches!(c, Some(&Col::Diag(a, b)) if column(a, b).0 == MATCH);
            if identical_end(cols.first()) && identical_end(cols.last()) && qualifies(cols) {
                let identical = cols
                    .iter()
                    .filter(|c| matches!(c, Col::Diag(a, b) if a == b))
                    .count() as i64;
                if rule.passes(identical, cols.len() as i64) {
                    found.push(Span {
                        q0: start.0 as u32,
                        q1: at.0 as u32,
                        t0: start.1 as u32,
                        t1: at.1 as u32,
                        identical: identical as u32,
                        columns: cols.len() as u32,
                    });
                }
            }
            let (i, j) = at;
            if i < q.len() && j < t.len() {
                cols.push(Col::Diag(q[i], t[j]));
                walk(q, t, start, (i + 1, j + 1), cols, rule, found);
                cols.pop();
            }
            if i < q.len() {
                cols.push(Col::Up);
                walk(q, t, start, (i + 1, j), cols, rule, found);
                cols.pop();
            }
            if j < t.len() {
                cols.push(Col::Left);
                walk(q, t, start, (i, j + 1), cols, rule, found);
                cols.pop();
            }
        }
        for i in 0..=q.len() {
            for j in 0..=t.len() {
                walk(q, t, (i, j), (i, j), &mut cols, &rule, &mut found);
            }
        }
        largest(&mut found)
    }

    fn spans_only(v: &[Span]) -> Vec<(u32, u32, u32, u32)> {
        v.iter().map(|s| (s.q0, s.q1, s.t0, s.t1)).collect()
    }

    #[test]
    fn the_programme_finds_what_enumeration_finds() {
        let mut state = 7u64;
        let mut next = |n: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        let mut compared = 0;
        let mut nonempty = 0;
        for round in 0..400 {
            let alphabet: &[u8] = [&b"AC"[..], b"ACG", b"ACGT", b"ACN"][round % 4];
            let (m, n) = (2 + next(4) as usize, 2 + next(4) as usize);
            let q: Vec<u8> = (0..m)
                .map(|_| alphabet[next(alphabet.len() as u64) as usize])
                .collect();
            let t: Vec<u8> = (0..n)
                .map(|_| alphabet[next(alphabet.len() as u64) as usize])
                .collect();
            let filter = Filter {
                identity: [50.0, 60.0, 70.0, 75.0, 80.0, 100.0][next(6) as usize],
                min_length: 1 + next(5) as i64,
            };
            let mut ws = Workspace::default();
            let got = spans(&q, &t, filter, &mut ws);
            let want = brute(&q, &t, filter);
            assert_eq!(
                spans_only(&got),
                spans_only(&want),
                "{} {} {filter:?}",
                String::from_utf8_lossy(&q),
                String::from_utf8_lossy(&t)
            );
            for s in &got {
                assert!(Rule::new(filter).passes(s.identical as i64, s.columns as i64));
            }
            compared += 1;
            nonempty += !want.is_empty() as usize;
        }
        assert!(compared == 400 && nonempty > 100, "{nonempty}");
    }

    #[test]
    fn halves_must_rise_to_their_ends() {
        let f = Filter {
            identity: 80.0,
            min_length: 10,
        };
        let mut ws = Workspace::default();
        // 9 of 11 identical, but no point splits it into two halves that rise to their ends
        // outward: not an alignment an extension gives.
        assert!(spans(b"CCCAACCCAA", b"CCCTACCCTA", f, &mut ws).is_empty());
        // 12 of 14: the left half (5) is positive throughout, the right half read from its
        // end (7, then -3 -3) too.
        let q = b"GTCAGTGTTCGTGGT";
        let t = b"GTCAGGTTCGTGGT";
        assert!(!spans(&q[..], &t[..], f, &mut ws).is_empty());
        // MMMMMM XX MMMMM (11 of 13): from a seed in either run BLAST stops before the
        // mismatches (of equal maxima it keeps the nearer); from the point between them both
        // halves rise to their ends (3 and 2), so it is found here.
        assert_eq!(
            spans(b"GTCAGTTGTCGTG", b"GTCAGTGTTCGTG", f, &mut ws),
            vec![Span {
                q0: 0,
                q1: 13,
                t0: 0,
                t1: 13,
                identical: 11,
                columns: 13
            }]
        );
        // MMM XXX MMMMMMMMM (12 of 15): no split point gives two halves that rise to their
        // ends, and the run of 9 alone is too short.
        assert_eq!(
            spans(b"GTACCCTAGATTGAT", b"GTAGGGTAGATTGAT", f, &mut ws),
            vec![]
        );
    }

    #[test]
    fn percent_is_printed_to_three_decimals() {
        assert_eq!(percent(2, 3), 66.667);
        assert_eq!(percent(12, 13), 92.308);
        let rule = Rule::new(Filter {
            identity: 92.308,
            min_length: 1,
        });
        assert!(rule.passes(12, 13));
        assert!(!rule.passes(11, 12) || percent(11, 12) >= 92.308);
    }

    #[test]
    fn thread_count_does_not_change_the_result() {
        let mut state = 3u64;
        let mut next = |n: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        let seqs: Vec<Vec<u8>> = (0..40)
            .map(|_| {
                (0..20 + next(30))
                    .map(|_| b"ACGT"[next(4) as usize])
                    .collect()
            })
            .collect();
        let refs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let f = Filter {
            identity: 80.0,
            min_length: 10,
        };
        let one = all_against_all(&refs, f, 1);
        assert!(!one.is_empty());
        assert_eq!(one, all_against_all(&refs, f, 5));
        for h in &one {
            assert!(h.query <= h.subject && h.sstart > h.send && h.qstart < h.qend);
        }
    }
}
