//! Exhaustive local alignment with the scoring of Bowtie 2: the native answer to
//! `bowtie2 --very-sensitive-local -k 100` (`compiler/spec/native-local.md`).
//!
//! **Scoring** (Bowtie 2 2.5.5 in local mode, every read base of quality `~`): a match `+2`,
//! a mismatch `-6`, a column with `N` in the read or the reference `-1`, a gap of `k` bases
//! in the read or in the reference `-(5 + 3k)`; an alignment is free to leave out (clip)
//! bases at both ends of the read. A local alignment *qualifies* when its score is at least
//! `floor(20 + 8 ln L)` for a read of `L` bases ([`min_score`]); a read with more than
//! `floor(0.15 L)` `N` has none ([`n_ceiling`]).
//!
//! **What is found.** For each strand and record, the *anchors* are the diagonals on which
//! the read and the record share an exact run of at least `s` bases ([`seed_length`]), and
//! the placements of the whole read with at most one mismatch. The alignments searched are
//! those whose every cell lies within `G` diagonals of an anchor ([`band`]: no qualifying
//! alignment shifts its diagonal by more). Among them, per strand and record, loci are taken
//! greedily: the best-scoring alignment (ties: the smallest reference end, then read end),
//! then the best one whose reference span does not overlap a span taken, and so on while
//! the best qualifies. Each locus is one hit.
//!
//! **Guarantee.** Every qualifying alignment that contains an exact run of `s` bases has a
//! hit on the same strand and record whose reference span overlaps it, with a score at least
//! as high (the greedy step takes it or an overlapping better one). `s` is 16 unless
//! [`guaranteed_run`] proves that every qualifying alignment without `N` holds a run of 13 to
//! 15 bases, which makes the result complete for those reads (up to 31 bases); see the spec
//! for the proof and for why no seed scheme can be complete for long reads at genome scale.
//!
//! **Search.** Every window of `s` bases of the read (and of its reverse complement) without
//! `N` is matched exactly in the FM-index. An occurrence preceded by the read base before the
//! window is skipped: it extends an occurrence of the previous window on the same diagonal,
//! which is located instead (so an exact repeat costs one locate per copy, not one per
//! window). The diagonals located are checked for an exact run of `s` inside one fragment and
//! become anchors; the 1-mismatch placements come from the mismatch search. Anchors of a
//! record within `2G + 1` diagonals form one band, aligned by banded Smith-Waterman with
//! affine gaps (Gotoh) against the reference read from the index, gaps of the FASTA as `N`.
//! The loci of all bands are taken lazily in one queue ([`LocalOptions::max_loci`] stops it).
//!
//! **Order.** Loci are reported by score (high first), then record, forward strand first,
//! reference end, read end. Queries are independent: the result does not depend on the
//! thread count.

use crate::file::Index;
use crate::search::{encode, Strands, N};
use crate::Error;
use std::sync::atomic::{AtomicUsize, Ordering};

/// The match bonus (`--ma`).
pub const MATCH: i32 = 2;
/// The mismatch penalty at the quality `~` (`--mp 6,2`: the maximum).
pub const MISMATCH: i32 = 6;
/// The penalty of a column with `N` (`--np`).
pub const AMBIGUOUS: i32 = 1;
/// Gap open and extension penalties, read and reference alike (`--rdg 5,3 --rfg 5,3`): a gap
/// of `k` bases costs `GAP_OPEN + k * GAP_EXTEND`.
pub const GAP_OPEN: i32 = 5;
pub const GAP_EXTEND: i32 = 3;

/// The seed length used when no shorter one is proven complete.
pub const SEED_FLOOR: usize = 16;
/// The shortest seed the search uses to be complete ([`seed_length`]).
pub const COMPLETE_FROM: usize = 13;

const NEG: i32 = i32::MIN / 4;
/// The lowest score of a qualifying alignment of a read of `length` bases: Bowtie 2's
/// `--score-min G,20,8` truncated to an integer (checked against the program: at 26 bases
/// a score of 46 qualifies, 20 + 8 ln 26 = 46.06).
pub fn min_score(length: usize) -> i32 {
    if length == 0 {
        return i32::MAX;
    }
    (20.0 + 8.0 * (length as f64).ln()).floor() as i32
}

/// The most `N` a read of `length` bases may hold (`--n-ceil L,0,0.15`, truncated: 15 at 100
/// bases, 7 at 47).
pub fn n_ceiling(length: usize) -> usize {
    (0.15 * length as f64).floor() as usize
}

/// The largest `k` such that every qualifying alignment of a read of `length` bases without
/// an `N` column holds an exact run of `k` matches; `None` when no alignment can qualify
/// (`2 L` below the minimum score).
///
/// An alignment with `M` matches whose runs are separated by `b` breaks (maximal stretches
/// of other columns) holds a run of at least `ceil(M / (b + 1))`. The cheapest break that
/// uses `u` read bases costs 8 for `u = 0` (a one-base gap in the read), 6 for `u = 1` (a
/// mismatch) and at least 11 for `u >= 2`, which a one-base read gap beats on both counts.
/// With `a` mismatch breaks and `b - a` gap breaks the score is at most `2M - 6a - 8(b - a)`,
/// so `M >= ceil((T + 8b - 2a) / 2)`, and `M + a <= L`. The minimum of `ceil(M / (b + 1))`
/// over the feasible `(b, a)` is the bound.
pub fn guaranteed_run(length: usize) -> Option<usize> {
    let t = i64::from(min_score(length));
    let l = length as i64;
    if 2 * l < t {
        return None;
    }
    let mut best = usize::MAX;
    for b in 0..=l {
        for a in 0..=b {
            let m = (t + 8 * b - 2 * a + 1).div_euclid(2).max(0);
            if m + a <= l {
                best = best.min(((m + b) / (b + 1)) as usize);
            }
        }
    }
    Some(best)
}

/// How the anchors are chosen ([`seed_length`]); the defaults are U-Probe's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LocalOptions {
    /// The seed length when no shorter one is proven complete.
    pub seed_floor: usize,
    /// The shortest proven-complete run used as the seed length.
    pub complete_from: usize,
    /// Whole-read placements with at most one mismatch are anchors too.
    pub one_mismatch: bool,
    /// Report at most this many loci per read: the first ones in the order of the search
    /// (`None`: all). The search stops there, which is what makes reads of repeats cheap.
    pub max_loci: Option<usize>,
}

impl Default for LocalOptions {
    fn default() -> LocalOptions {
        LocalOptions {
            seed_floor: SEED_FLOOR,
            complete_from: COMPLETE_FROM,
            one_mismatch: true,
            max_loci: None,
        }
    }
}

/// The seed length `s` for a read of `length` bases: [`guaranteed_run`] when it lies in
/// `complete_from .. seed_floor` (the result is then complete), else `seed_floor`.
pub fn seed_length(length: usize, options: &LocalOptions) -> usize {
    match guaranteed_run(length) {
        Some(k) if k >= options.complete_from && k < options.seed_floor => k,
        _ => options.seed_floor,
    }
}

/// The most bases of gap a qualifying alignment of a read of `length` bases holds, which
/// bounds how far its diagonal moves: `(2L - T - 5) / 3`.
pub fn band(length: usize) -> i64 {
    let slack = 2 * length as i64 - i64::from(min_score(length)) - i64::from(GAP_OPEN);
    if slack <= 0 {
        0
    } else {
        slack / i64::from(GAP_EXTEND)
    }
}

/// One locus of a read.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LocalHit {
    /// The record, in the order of the FASTA file.
    pub record: u32,
    /// 0-based first and exclusive last reference offset of the alignment.
    pub start: u64,
    pub end: u64,
    /// The read itself is aligned, not its reverse complement.
    pub forward: bool,
    pub score: i32,
    /// The bases of the read aligned, `[read_start, read_end)`, counted on the strand aligned
    /// (the reverse complement for a reverse hit).
    pub read_start: u32,
    pub read_end: u32,
    /// The alignment as SAM writes it: `S`, `M`, `I`, `D`, in reference order.
    pub cigar: String,
}

/// An alignment found in a band.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Aln {
    pub score: i32,
    /// Reference columns `[start, end)` and read rows `[read_start, read_end)`.
    pub start: i64,
    pub end: i64,
    pub read_start: usize,
    pub read_end: usize,
    /// (op, length) in order: `M`, `I`, `D`.
    pub ops: Vec<(u8, u32)>,
}

/// The anchors of one record merged into one band of diagonals `[lo, hi]`, with the
/// reference columns `[c0, c0 + reference.len())` it can reach (codes 0-3, 4 for a gap).
pub(crate) struct Component {
    pub lo: i64,
    pub hi: i64,
    pub c0: i64,
    pub reference: Vec<u8>,
}

#[inline]
fn substitution(a: u8, b: u8) -> i32 {
    if a == N || b == N {
        -AMBIGUOUS
    } else if a == b {
        MATCH
    } else {
        -MISMATCH
    }
}

const FROM_DIAG: u8 = 1;
const FROM_E: u8 = 2;
const FROM_F: u8 = 3;
const E_EXTENDS: u8 = 4;
const F_EXTENDS: u8 = 8;
const STARTS: u8 = 16;

/// The rows of the band DP kept between calls.
#[derive(Default)]
pub(crate) struct Scratch {
    h_prev: Vec<i32>,
    f_prev: Vec<i32>,
    h_cur: Vec<i32>,
    f_cur: Vec<i32>,
    trace: Vec<u8>,
}

/// The best cell of `read` in a band, using reference columns `[w_lo, w_hi)` only:
/// Smith-Waterman with affine gaps restricted to the diagonals `[c.lo, c.hi]`. Ties: the
/// smallest reference column, then read row. Returns (score, row, band index); with
/// `TRACE`, the trace of every cell is left in `scratch.trace`.
fn band_dp<const TRACE: bool>(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    scratch: &mut Scratch,
) -> Option<(i32, usize, usize)> {
    let rows = read.len();
    let width = (c.hi - c.lo + 1) as usize;
    let w_lo = w_lo.max(c.c0);
    let w_hi = w_hi.min(c.c0 + c.reference.len() as i64);
    if rows == 0 || w_hi <= w_lo {
        return None;
    }
    let Scratch {
        h_prev,
        f_prev,
        h_cur,
        f_cur,
        trace,
    } = scratch;
    if TRACE {
        trace.clear();
        trace.resize(rows * width, 0);
    }
    // H and F of the previous row, by band index; one more slot for k + 1. A cell not
    // computed holds H = 0 (an alignment may start after it) and F = NEG.
    for v in [&mut *h_prev, &mut *h_cur] {
        v.clear();
        v.resize(width + 1, 0);
    }
    for v in [&mut *f_prev, &mut *f_cur] {
        v.clear();
        v.resize(width + 1, NEG);
    }
    let (mut best, mut best_i, mut best_k) = (0i32, 0usize, 0usize);
    let mut best_j = i64::MAX;
    // The band indexes computed by the row before and by the one before it: the buffer of
    // the latter is reused, and is cleared there first.
    let (mut previous, mut before) = ((1i64, 0i64), (1i64, 0i64));
    for (i, &a) in read.iter().enumerate() {
        let first = (w_lo - i as i64 - c.lo).max(0);
        let last = (w_hi - 1 - i as i64 - c.lo).min(width as i64 - 1);
        if before.0 <= before.1 {
            h_cur[before.0 as usize..=before.1 as usize].fill(0);
            f_cur[before.0 as usize..=before.1 as usize].fill(NEG);
        }
        (before, previous) = (previous, (first, last));
        if first <= last {
            let (first, last) = (first as usize, last as usize);
            let profile: [i32; 5] = std::array::from_fn(|b| substitution(a, b as u8));
            let at = (i as i64 + c.lo + first as i64 - c.c0) as usize;
            let reference = &c.reference[at..at + (last - first + 1)];
            let above = &h_prev[first..=last + 1];
            let f_above = &f_prev[first..=last + 1];
            let (h_row, f_row) = (&mut h_cur[first..=last], &mut f_cur[first..=last]);
            let mut e = NEG;
            let mut h_left = NEG;
            for t in 0..reference.len() {
                let up_left = above[t];
                let diag = up_left + profile[reference[t] as usize];
                let e_open = h_left - GAP_OPEN - GAP_EXTEND;
                let e_extend = e - GAP_EXTEND;
                e = e_open.max(e_extend);
                let f_open = above[t + 1] - GAP_OPEN - GAP_EXTEND;
                let f_extend = f_above[t + 1] - GAP_EXTEND;
                let f = f_open.max(f_extend);
                let h = diag.max(e).max(f).max(0);
                if TRACE {
                    let mut bits = 0u8;
                    if e_extend > e_open {
                        bits |= E_EXTENDS;
                    }
                    if f_extend > f_open {
                        bits |= F_EXTENDS;
                    }
                    // A match column before a gap in the read before one in the reference.
                    if h > 0 {
                        if diag == h {
                            bits |= FROM_DIAG;
                            if up_left == 0 {
                                bits |= STARTS;
                            }
                        } else if e == h {
                            bits |= FROM_E;
                        } else {
                            bits |= FROM_F;
                        }
                    }
                    trace[i * width + first + t] = bits;
                }
                h_row[t] = h;
                f_row[t] = f;
                h_left = h;
                if h >= best && h > 0 {
                    let j = i as i64 + c.lo + (first + t) as i64;
                    if h > best || j < best_j {
                        (best, best_i, best_k, best_j) = (h, i, first + t, j);
                    }
                }
            }
        }
        std::mem::swap(h_prev, h_cur);
        std::mem::swap(f_prev, f_cur);
    }
    (best > 0).then_some((best, best_i, best_k))
}

/// [`band_dp`] without a trace, the same result, arranged for speed: per row, the columns
/// that do not depend on their left neighbour (the diagonal and the gap in the reference)
/// are computed in a loop the compiler vectorizes; the gap in the read, which runs along the
/// row, is added in a second pass that only walks where it can be positive (it opens from a
/// cell above 8 and loses 3 per base).
pub(crate) fn band_score(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    scratch: &mut Scratch,
) -> Option<(i32, usize, usize)> {
    let rows = read.len();
    let width = (c.hi - c.lo + 1) as usize;
    let w_lo = w_lo.max(c.c0);
    let w_hi = w_hi.min(c.c0 + c.reference.len() as i64);
    if rows == 0 || w_hi <= w_lo {
        return None;
    }
    let Scratch {
        h_prev,
        f_prev,
        h_cur,
        f_cur,
        ..
    } = scratch;
    for v in [&mut *h_prev, &mut *h_cur] {
        v.clear();
        v.resize(width + 1, 0);
    }
    for v in [&mut *f_prev, &mut *f_cur] {
        v.clear();
        v.resize(width + 1, NEG);
    }
    let (mut best, mut best_i, mut best_k) = (0i32, 0usize, 0usize);
    let mut best_j = i64::MAX;
    let (mut previous, mut before) = ((1i64, 0i64), (1i64, 0i64));
    let open = GAP_OPEN + GAP_EXTEND;
    for (i, &a) in read.iter().enumerate() {
        let first = (w_lo - i as i64 - c.lo).max(0);
        let last = (w_hi - 1 - i as i64 - c.lo).min(width as i64 - 1);
        if before.0 <= before.1 {
            h_cur[before.0 as usize..=before.1 as usize].fill(0);
            f_cur[before.0 as usize..=before.1 as usize].fill(NEG);
        }
        (before, previous) = (previous, (first, last));
        if first <= last {
            let (first, last) = (first as usize, last as usize);
            let n = last - first + 1;
            let at = (i as i64 + c.lo + first as i64 - c.c0) as usize;
            let reference = &c.reference[at..at + n];
            let (matched, other) = if a == N {
                (-AMBIGUOUS, -AMBIGUOUS)
            } else {
                (MATCH, -MISMATCH)
            };
            let above = &h_prev[first..first + n];
            let above_next = &h_prev[first + 1..first + n + 1];
            let f_above_next = &f_prev[first + 1..first + n + 1];
            let h_row = &mut h_cur[first..first + n];
            let f_row = &mut f_cur[first..first + n];
            let mut row_max = 0i32;
            for t in 0..n {
                let b = reference[t];
                let s = if b == a {
                    matched
                } else if b == N {
                    -AMBIGUOUS
                } else {
                    other
                };
                let diag = above[t] + s;
                let f = (above_next[t] - open).max(f_above_next[t] - GAP_EXTEND);
                f_row[t] = f;
                let h = diag.max(f).max(0);
                h_row[t] = h;
                row_max = row_max.max(h);
            }
            // The gap in the read: e(t + 1) = max(H(t) - 8, e(t) - 3), H = max(H, e).
            if row_max > open {
                let mut e = NEG;
                for h in h_row.iter_mut() {
                    if e > *h {
                        *h = e;
                    }
                    e = (*h - open).max(e - GAP_EXTEND);
                }
                row_max = h_row.iter().copied().max().unwrap_or(0);
            }
            if row_max > 0 && row_max >= best {
                let t = h_row
                    .iter()
                    .position(|h| *h == row_max)
                    .expect("the maximum");
                let j = i as i64 + c.lo + (first + t) as i64;
                if row_max > best || j < best_j {
                    (best, best_i, best_k, best_j) = (row_max, i, first + t, j);
                }
            }
        }
        std::mem::swap(h_prev, h_cur);
        std::mem::swap(f_prev, f_cur);
    }
    (best > 0).then_some((best, best_i, best_k))
}

/// The best alignment in a band (see [`band_dp`]): on the path, a match column before a gap
/// in the read before a gap in the reference, a gap opened before one extended, and the
/// shortest alignment (it starts after the last cell of score 0).
pub(crate) fn best_in(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    scratch: &mut Scratch,
) -> Option<Aln> {
    let (best, best_i, best_k) = band_dp::<true>(read, c, w_lo, w_hi, scratch)?;
    let width = (c.hi - c.lo + 1) as usize;
    let trace = &scratch.trace;
    // Trace back: state 0 = H, 1 = E, 2 = F.
    let (mut i, mut k, mut state) = (best_i as i64, best_k as i64, 0u8);
    let mut ops: Vec<(u8, u32)> = Vec::new();
    let mut push = |op: u8| match ops.last_mut() {
        Some((o, n)) if *o == op => *n += 1,
        _ => ops.push((op, 1)),
    };
    loop {
        let bits = trace[i as usize * width + k as usize];
        match state {
            0 => match bits & 3 {
                FROM_DIAG => {
                    push(b'M');
                    if bits & STARTS != 0 {
                        break;
                    }
                    i -= 1;
                }
                FROM_E => state = 1,
                FROM_F => state = 2,
                _ => unreachable!("a cell of positive score has a source"),
            },
            1 => {
                push(b'D');
                if bits & E_EXTENDS == 0 {
                    state = 0;
                }
                k -= 1;
            }
            _ => {
                push(b'I');
                if bits & F_EXTENDS == 0 {
                    state = 0;
                }
                i -= 1;
                k += 1;
            }
        }
    }
    ops.reverse();
    Some(Aln {
        score: best,
        start: i + c.lo + k,
        end: best_i as i64 + c.lo + best_k as i64 + 1,
        read_start: i as usize,
        read_end: best_i + 1,
        ops,
    })
}

/// The bands of one strand of one record.
pub(crate) struct Group {
    pub record: u32,
    pub forward: bool,
    pub components: Vec<Component>,
}

/// The order in which loci are taken (and reported): the higher score first, then the
/// record, the forward strand, the smaller reference end, the smaller read end.
type Key = (std::cmp::Reverse<i32>, u32, bool, i64, usize);

/// The loci of a read (module documentation), in the order of [`Key`], at most `cap`:
/// (group, alignment). `patterns` are the read (forward groups) and its reverse complement.
///
/// The greedy step is taken lazily over all groups at once: every segment (a band, or a
/// part of one between spans already taken) is queued with the key of its best cell,
/// computed without a trace; the segment at the front is traced when no span taken since
/// overlaps it, else it is cut by those spans and its parts queued again. A queued key is
/// never above the segment's true key (taking spans only removes alignments), so the
/// segment traced is the best of all, the loci come out in key order, and the search stops
/// after `cap` of them. Groups do not interact: per group the loci are those of the greedy
/// definition.
pub(crate) fn loci(
    patterns: [&[u8]; 2],
    groups: &[Group],
    min: i32,
    cap: usize,
    scratch: &mut Scratch,
) -> Vec<(usize, Aln)> {
    use std::cmp::Reverse;
    use std::collections::BinaryHeap;
    struct Segment {
        group: usize,
        component: usize,
        lo: i64,
        hi: i64,
        /// Spans of the group taken when the segment was queued.
        seen: usize,
    }
    let mut segments: Vec<Segment> = Vec::new();
    let mut queue: BinaryHeap<Reverse<(Key, usize)>> = BinaryHeap::new();
    let mut taken: Vec<Vec<(i64, i64)>> = vec![Vec::new(); groups.len()];
    let mut out = Vec::new();
    let add = |segments: &mut Vec<Segment>,
               queue: &mut BinaryHeap<Reverse<(Key, usize)>>,
               scratch: &mut Scratch,
               s: Segment| {
        let g = &groups[s.group];
        let c = &g.components[s.component];
        let read = patterns[usize::from(!g.forward)];
        if let Some((score, i, k)) = band_score(read, c, s.lo, s.hi, scratch) {
            if score >= min {
                let end = i as i64 + c.lo + k as i64 + 1;
                let key = (Reverse(score), g.record, !g.forward, end, i + 1);
                queue.push(Reverse((key, segments.len())));
                segments.push(s);
            }
        }
    };
    for (n, g) in groups.iter().enumerate() {
        for (m, c) in g.components.iter().enumerate() {
            let s = Segment {
                group: n,
                component: m,
                lo: c.c0,
                hi: c.c0 + c.reference.len() as i64,
                seen: 0,
            };
            add(&mut segments, &mut queue, scratch, s);
        }
    }
    while out.len() < cap {
        let Some(Reverse((_, at))) = queue.pop() else {
            break;
        };
        let (group, component, lo, hi, seen) = {
            let s = &segments[at];
            (s.group, s.component, s.lo, s.hi, s.seen)
        };
        let spans = &taken[group];
        let now = spans.len();
        // Spans taken since the segment was queued that overlap it: cut it.
        let mut cuts: Vec<(i64, i64)> = spans[seen..]
            .iter()
            .copied()
            .filter(|(a, b)| lo < *b && *a < hi)
            .collect();
        if !cuts.is_empty() {
            cuts.sort_unstable();
            let mut from = lo;
            for (a, b) in cuts.into_iter().chain([(hi, hi)]) {
                if a > from {
                    let s = Segment {
                        group,
                        component,
                        lo: from,
                        hi: a.min(hi),
                        seen: now,
                    };
                    add(&mut segments, &mut queue, scratch, s);
                }
                from = from.max(b);
            }
            continue;
        }
        let g = &groups[group];
        let read = patterns[usize::from(!g.forward)];
        let aln = best_in(read, &g.components[component], lo, hi, scratch)
            .expect("a queued segment has an alignment");
        let (a, b) = (aln.start, aln.end);
        taken[group].push((a, b));
        let now = taken[group].len();
        for (x, y) in [(lo, a), (b, hi)] {
            if y > x {
                let s = Segment {
                    group,
                    component,
                    lo: x,
                    hi: y,
                    seen: now,
                };
                add(&mut segments, &mut queue, scratch, s);
            }
        }
        out.push((group, aln));
    }
    out
}

/// Merges sorted, distinct diagonals into bands `[d - g, d + g]` (touching bands join).
pub(crate) fn bands(diagonals: &[i64], g: i64) -> Vec<(i64, i64)> {
    let mut out: Vec<(i64, i64)> = Vec::new();
    for &d in diagonals {
        match out.last_mut() {
            Some((_, hi)) if d - g <= *hi + 1 => *hi = d + g,
            _ => out.push((d - g, d + g)),
        }
    }
    out
}

/// The CIGAR of an alignment with its clipped ends.
pub(crate) fn cigar(aln: &Aln, length: usize) -> String {
    let mut s = String::new();
    if aln.read_start > 0 {
        s.push_str(&format!("{}S", aln.read_start));
    }
    for (op, n) in &aln.ops {
        s.push_str(&format!("{n}{}", *op as char));
    }
    if aln.read_end < length {
        s.push_str(&format!("{}S", length - aln.read_end));
    }
    s
}

impl Index {
    /// The loci of every query (module documentation), per query in the order given, each
    /// list sorted by score (highest first), then record, start, end, strand (forward
    /// first). An empty query has none.
    pub fn local_search(
        &self,
        queries: &[&[u8]],
        strands: Strands,
        threads: usize,
    ) -> Result<Vec<Vec<LocalHit>>, Error> {
        self.local_search_with(queries, strands, threads, &LocalOptions::default())
    }

    /// [`Index::local_search`] with other anchors (tests).
    pub fn local_search_with(
        &self,
        queries: &[&[u8]],
        strands: Strands,
        threads: usize,
        options: &LocalOptions,
    ) -> Result<Vec<Vec<LocalHit>>, Error> {
        let reads: Vec<Vec<u8>> = queries.iter().map(|q| encode(q)).collect();
        let next = AtomicUsize::new(0);
        let threads = threads.clamp(1, queries.len().max(1));
        // One read at a time: the cost of a read varies by orders of magnitude (repeats).
        const BATCH: usize = 1;
        let work = || {
            let mut done: Vec<(usize, Vec<LocalHit>)> = Vec::new();
            loop {
                let start = next.fetch_add(BATCH, Ordering::Relaxed);
                if start >= reads.len() {
                    return done;
                }
                for (i, read) in reads.iter().enumerate().skip(start).take(BATCH) {
                    done.push((i, self.local_one(read, strands, options)));
                }
            }
        };
        let mut hits: Vec<Vec<LocalHit>> = vec![Vec::new(); queries.len()];
        let parts: Vec<Vec<(usize, Vec<LocalHit>)>> = if threads == 1 {
            vec![work()]
        } else {
            std::thread::scope(|scope| {
                let handles: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
                handles
                    .into_iter()
                    .map(|h| h.join().expect("search thread"))
                    .collect()
            })
        };
        for (i, found) in parts.into_iter().flatten() {
            hits[i] = found;
        }
        Ok(hits)
    }

    /// The anchors of `pattern` (the read or its reverse complement) from its exact runs of
    /// `s` bases: (record, diagonal), the diagonal being the record offset of read base 0.
    fn run_anchors(&self, pattern: &[u8], s: usize, out: &mut Vec<(u32, i64)>) {
        let length = pattern.len();
        if s == 0 || s > length {
            return;
        }
        let fm = self.forward();
        let rows = self.info().bases + 1;
        let primary = fm.primary;
        // Rows to locate, with the first read base of their window.
        let mut todo: Vec<(u64, usize)> = Vec::new();
        for j in 0..=length - s {
            let window = &pattern[j..j + s];
            if window.contains(&N) {
                continue;
            }
            let (mut lo, mut size) = (0u64, rows);
            for &c in window.iter().rev() {
                let c = c as usize;
                let (from, to) = (fm.occ(lo)[c], fm.occ(lo + size)[c]);
                lo = fm.first[c] + from;
                size = to - from;
                if size == 0 {
                    break;
                }
            }
            // An occurrence preceded by the read base before the window extends to the left:
            // the previous window occurs there, one base earlier on the same diagonal, and is
            // located (or, recursively, one before it). Only the occurrences that start an
            // exact run are located.
            let before = if j > 0 {
                pattern[j - 1] as usize
            } else {
                N as usize
            };
            for row in lo..lo + size {
                if row == primary || fm.symbol(row) != before {
                    todo.push((row, j));
                }
            }
        }
        let mut positions: Vec<u64> = todo.iter().map(|t| t.0).collect();
        self.locate_many(&fm, &mut positions);
        // The text diagonal of each occurrence, once.
        let mut diagonals: Vec<i64> = positions
            .iter()
            .zip(&todo)
            .map(|(p, (_, j))| *p as i64 - *j as i64)
            .collect();
        diagonals.sort_unstable();
        diagonals.dedup();
        let count = self.fragment_count();
        let bases = self.info().bases as i64;
        for d in diagonals {
            // Every fragment the read overlaps on this diagonal: the exact runs of `s` bases
            // in one fragment are the anchors.
            let (from, to) = (d.max(0), (d + length as i64).min(bases));
            if from >= to {
                continue;
            }
            let mut f = self.fragment_at(from as u64);
            while f < count {
                let (start, len, record, offset) = self.fragment(f);
                if start as i64 >= to {
                    break;
                }
                let diagonal = offset as i64 + d - start as i64;
                if self.exact_run(pattern, (start, len, offset), diagonal) >= s {
                    out.push((record, diagonal));
                }
                f += 1;
            }
        }
    }

    /// Every diagonal on which `query` (5'->3', `ACGT`; `U` reads as `T`, other letters break
    /// a run) agrees with the forward strand of one record on an exact run of at least `s`
    /// bases within one fragment: (record, diagonal), the diagonal being the record offset
    /// of query base 0 (negative when the run starts before the query does). Sorted and
    /// distinct. Found on the FM-index from the query's `s`-base windows, as the anchors of
    /// the local search (`native-local.md` 3); the thermodynamic recall seeds with it.
    pub fn exact_runs(&self, query: &[u8], s: usize) -> Vec<(u32, i64)> {
        let pattern: Vec<u8> = query
            .iter()
            .map(|b| match b.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' | b'U' => 3,
                _ => N,
            })
            .collect();
        let mut out = Vec::new();
        self.run_anchors(&pattern, s, &mut out);
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The longest exact run of `pattern` on a diagonal within one fragment.
    fn exact_run(&self, pattern: &[u8], fragment: (u64, u64, u64), diagonal: i64) -> usize {
        let (start, len, offset) = fragment;
        let from = (offset as i64 - diagonal).max(0) as usize;
        let to = ((offset + len) as i64 - diagonal).clamp(0, pattern.len() as i64) as usize;
        let (mut run, mut longest) = (0usize, 0usize);
        for (i, &a) in pattern.iter().enumerate().take(to).skip(from) {
            let at = start as i64 + (diagonal + i as i64 - offset as i64);
            if a == self.base(at as u64) {
                run += 1;
                longest = longest.max(run);
            } else {
                run = 0;
            }
        }
        longest
    }

    fn local_one(&self, read: &[u8], strands: Strands, options: &LocalOptions) -> Vec<LocalHit> {
        self.local_with(read, strands, options, Anchors::Index)
    }

    /// [`Index::local_search`] without the FM-index: the anchors are found by comparing the
    /// read with every diagonal of every record (`complete: false`), or every diagonal is
    /// an anchor (`complete: true`: plain Smith-Waterman over whole records). For tests on
    /// small references.
    #[doc(hidden)]
    pub fn local_search_scan(
        &self,
        queries: &[&[u8]],
        strands: Strands,
        options: &LocalOptions,
        complete: bool,
    ) -> Vec<Vec<LocalHit>> {
        let how = if complete {
            Anchors::Everywhere
        } else {
            Anchors::Scan
        };
        queries
            .iter()
            .map(|q| self.local_with(&encode(q), strands, options, how))
            .collect()
    }

    fn local_with(
        &self,
        read: &[u8],
        strands: Strands,
        options: &LocalOptions,
        how: Anchors,
    ) -> Vec<LocalHit> {
        let length = read.len();
        let min = min_score(length);
        if length == 0
            || guaranteed_run(length).is_none()
            || read.iter().filter(|c| **c == N).count() > n_ceiling(length)
        {
            return Vec::new();
        }
        let s = seed_length(length, options);
        let g = band(length);
        let complement: Vec<u8> = read
            .iter()
            .rev()
            .map(|c| if *c == N { N } else { 3 - c })
            .collect();
        let one_mismatch = if how == Anchors::Index && options.one_mismatch && length >= 2 {
            self.search_one(read, 1, strands)
        } else {
            Vec::new()
        };
        let records: Vec<Vec<u8>> = if how == Anchors::Index {
            Vec::new()
        } else {
            (0..self.info().records as u32)
                .map(|r| {
                    let mut codes = Vec::new();
                    self.window(r, 0, u64::MAX, &mut codes);
                    codes
                })
                .collect()
        };
        let mut groups: Vec<Group> = Vec::new();
        for (pattern, forward) in [(read, true), (&complement[..], false)] {
            let wanted = match strands {
                Strands::Both => true,
                Strands::Forward => forward,
                Strands::Reverse => !forward,
            };
            if !wanted {
                continue;
            }
            // Per record: its bands of diagonals.
            let mut by_record: Vec<(u32, Vec<(i64, i64)>)> = Vec::new();
            match how {
                Anchors::Index => {
                    let mut anchors: Vec<(u32, i64)> = Vec::new();
                    self.run_anchors(pattern, s, &mut anchors);
                    anchors.extend(
                        one_mismatch
                            .iter()
                            .filter(|h| h.forward == forward)
                            .map(|h| (h.record, h.start as i64)),
                    );
                    anchors.sort_unstable();
                    anchors.dedup();
                    for chunk in anchors.chunk_by(|a, b| a.0 == b.0) {
                        let diagonals: Vec<i64> = chunk.iter().map(|a| a.1).collect();
                        by_record.push((chunk[0].0, bands(&diagonals, g)));
                    }
                }
                Anchors::Scan => {
                    for (r, codes) in records.iter().enumerate() {
                        let diagonals = scan_anchors(pattern, codes, s, options.one_mismatch);
                        if !diagonals.is_empty() {
                            by_record.push((r as u32, bands(&diagonals, g)));
                        }
                    }
                }
                Anchors::Everywhere => {
                    for (r, codes) in records.iter().enumerate() {
                        if !codes.is_empty() {
                            by_record
                                .push((r as u32, vec![(-(length as i64), codes.len() as i64)]));
                        }
                    }
                }
            }
            for (record, ranges) in by_record {
                let mut components = Vec::new();
                for (lo, hi) in ranges {
                    let from = lo.max(0);
                    if hi + length as i64 <= from {
                        continue;
                    }
                    let mut reference = Vec::new();
                    let to = if how == Anchors::Index {
                        self.window(
                            record,
                            from as u64,
                            (hi + length as i64) as u64,
                            &mut reference,
                        )
                    } else {
                        let codes = &records[record as usize];
                        let to = ((hi + length as i64) as usize).min(codes.len());
                        if to as i64 > from {
                            reference.extend_from_slice(&codes[from as usize..to]);
                        }
                        to as u64
                    };
                    if (to as i64) > from {
                        components.push(Component {
                            lo,
                            hi,
                            c0: from,
                            reference,
                        });
                    }
                }
                groups.push(Group {
                    record,
                    forward,
                    components,
                });
            }
        }
        let cap = options.max_loci.unwrap_or(usize::MAX);
        let mut scratch = Scratch::default();
        loci([read, &complement], &groups, min, cap, &mut scratch)
            .into_iter()
            .map(|(n, aln)| LocalHit {
                record: groups[n].record,
                start: aln.start as u64,
                end: aln.end as u64,
                forward: groups[n].forward,
                score: aln.score,
                read_start: aln.read_start as u32,
                read_end: aln.read_end as u32,
                cigar: cigar(&aln, length),
            })
            .collect()
    }
}

/// Where the anchors come from.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Anchors {
    /// Seeds in the FM-index (the search).
    Index,
    /// A comparison of every diagonal (tests).
    Scan,
    /// Every diagonal (tests: plain Smith-Waterman).
    Everywhere,
}

/// The anchors of `pattern` on one record by direct comparison: the diagonals with an exact
/// run of `s` bases (a gap, 4, matches nothing), and, with `one_mismatch`, those where the
/// whole read lies on bases with at most one difference.
fn scan_anchors(pattern: &[u8], codes: &[u8], s: usize, one_mismatch: bool) -> Vec<i64> {
    let length = pattern.len() as i64;
    let mut out = Vec::new();
    for d in -length..codes.len() as i64 {
        let (mut run, mut longest, mut differ, mut whole) = (0usize, 0usize, 0usize, true);
        for (i, &a) in pattern.iter().enumerate() {
            let j = d + i as i64;
            if j < 0 || j >= codes.len() as i64 {
                whole = false;
                run = 0;
                continue;
            }
            let b = codes[j as usize];
            if b == N {
                whole = false;
            }
            if a == b && a != N {
                run += 1;
                longest = longest.max(run);
            } else {
                run = 0;
                differ += 1;
            }
        }
        if longest >= s || (one_mismatch && whole && differ <= 1) {
            out.push(d);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn minimum_scores_and_ceilings_as_bowtie2() {
        assert_eq!(min_score(26), 46);
        assert_eq!(min_score(30), 47);
        assert_eq!(min_score(100), 56);
        assert_eq!(min_score(120), 58);
        assert_eq!(n_ceiling(100), 15);
        assert_eq!(n_ceiling(47), 7);
        assert_eq!(n_ceiling(60), 9);
        assert_eq!(n_ceiling(30), 4);
        // A 21-mer cannot reach floor(20 + 8 ln 21) = 44; an exact 22-mer reaches 44.
        assert_eq!(guaranteed_run(21), None);
        assert_eq!(guaranteed_run(22), Some(22));
        assert_eq!(guaranteed_run(23), Some(23));
        assert_eq!(guaranteed_run(26), Some(23));
        assert_eq!(guaranteed_run(27), Some(13));
        assert_eq!(guaranteed_run(30), Some(14));
        assert_eq!(guaranteed_run(32), Some(10));
        assert_eq!(guaranteed_run(120), Some(5));
        let o = LocalOptions::default();
        assert_eq!(seed_length(25, &o), 16);
        assert_eq!(seed_length(27, &o), 13);
        assert_eq!(seed_length(31, &o), 14);
        assert_eq!(seed_length(32, &o), 16);
        assert_eq!(band(30), 2);
        assert_eq!(band(120), 59);
    }

    /// The bound of `guaranteed_run` is correct and tight: over every alignment shape of up
    /// to four breaks (each a mismatch, a gap or two-column variants of them) and every
    /// number of matches, the qualifying ones hold a run of that length, and one holds no
    /// longer run.
    #[test]
    fn guaranteed_runs_are_exact() {
        // (cost, read bases used)
        const BREAKS: [(i32, usize); 7] = [
            (6, 1),  // X
            (8, 0),  // 1D
            (8, 1),  // 1I
            (12, 2), // XX
            (11, 0), // 2D
            (11, 2), // 2I
            (14, 1), // X then 1D
        ];
        fn walk(
            chosen: &mut Vec<usize>,
            from: usize,
            length: usize,
            want: usize,
            tight: &mut usize,
        ) {
            let b = chosen.len();
            let cost: i32 = chosen.iter().map(|&k| BREAKS[k].0).sum();
            let used: usize = chosen.iter().map(|&k| BREAKS[k].1).sum();
            if used < length {
                for m in (b + 1)..=(length - used) {
                    if 2 * m as i32 - cost >= min_score(length) {
                        let longest = m.div_ceil(b + 1);
                        assert!(longest >= want, "{length}: {chosen:?} with {m} matches");
                        *tight = (*tight).min(longest);
                    }
                }
            }
            if b < 4 {
                for k in from..BREAKS.len() {
                    chosen.push(k);
                    walk(chosen, k, length, want, tight);
                    chosen.pop();
                }
            }
        }
        for length in 23..=40usize {
            let want = guaranteed_run(length).unwrap();
            let mut tight = usize::MAX;
            walk(&mut Vec::new(), 0, length, want, &mut tight);
            if want >= 9 {
                // Below 9 the bound needs more than four breaks.
                assert_eq!(tight, want, "length {length}");
            }
        }
    }

    fn component(reference: &[u8], lo: i64, hi: i64) -> Component {
        Component {
            lo,
            hi,
            c0: 0,
            reference: reference.to_vec(),
        }
    }

    fn codes(s: &[u8]) -> Vec<u8> {
        encode(s)
    }

    /// The best score of a full (unbanded) Smith-Waterman with affine gaps, written
    /// independently of `best_in`.
    fn plain_best(read: &[u8], reference: &[u8]) -> i32 {
        let (m, n) = (read.len(), reference.len());
        let mut h = vec![vec![0i32; n + 1]; m + 1];
        let mut e = vec![vec![NEG; n + 1]; m + 1];
        let mut f = vec![vec![NEG; n + 1]; m + 1];
        let mut best = 0;
        for i in 1..=m {
            for j in 1..=n {
                e[i][j] = (h[i][j - 1] - 8).max(e[i][j - 1] - 3);
                f[i][j] = (h[i - 1][j] - 8).max(f[i - 1][j] - 3);
                h[i][j] = 0
                    .max(h[i - 1][j - 1] + substitution(read[i - 1], reference[j - 1]))
                    .max(e[i][j])
                    .max(f[i][j]);
                best = best.max(h[i][j]);
            }
        }
        best
    }

    /// The score of an alignment from its columns, independently of the DP.
    fn rescore(read: &[u8], reference: &[u8], aln: &Aln) -> i32 {
        let (mut i, mut j) = (aln.read_start, aln.start as usize);
        let mut s = 0;
        for &(op, n) in &aln.ops {
            match op {
                b'M' => {
                    for _ in 0..n {
                        s += substitution(read[i], reference[j]);
                        i += 1;
                        j += 1;
                    }
                }
                b'I' => {
                    s -= GAP_OPEN + GAP_EXTEND * n as i32;
                    i += n as usize;
                }
                _ => {
                    s -= GAP_OPEN + GAP_EXTEND * n as i32;
                    j += n as usize;
                }
            }
        }
        assert_eq!((i, j as i64), (aln.read_end, aln.end));
        s
    }

    #[test]
    fn banded_alignment_scores_as_plain_smith_waterman() {
        let mut state = 0x1234_5678u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as usize
        };
        for case in 0..400 {
            let n = 20 + next() % 60;
            let reference: Vec<u8> = (0..n)
                .map(|_| {
                    if next() % 30 == 0 {
                        N
                    } else {
                        (next() % 4) as u8
                    }
                })
                .collect();
            let m = 5 + next() % 30;
            let mut read: Vec<u8> = if case % 2 == 0 {
                let at = next() % (n - 5);
                reference[at..(at + m).min(n)].to_vec()
            } else {
                (0..m).map(|_| (next() % 4) as u8).collect()
            };
            for _ in 0..next() % 4 {
                let at = next() % read.len();
                match next() % 3 {
                    0 => read[at] = (next() % 5) as u8,
                    1 => {
                        read.remove(at);
                    }
                    _ => read.insert(at, (next() % 4) as u8),
                }
                if read.is_empty() {
                    read.push(0);
                }
            }
            // The widest band: every cell.
            let c = component(&reference, -(read.len() as i64), n as i64);
            let got = best_in(&read, &c, 0, n as i64, &mut Scratch::default());
            let want = plain_best(&read, &reference);
            match got {
                None => assert_eq!(want, 0, "case {case}"),
                Some(aln) => {
                    assert_eq!(aln.score, want, "case {case}");
                    assert_eq!(rescore(&read, &reference, &aln), want, "case {case}");
                }
            }
        }
    }

    #[test]
    fn the_fast_score_equals_the_traced_one() {
        let mut state = 0x9e37_79b9u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as usize
        };
        let mut scratch = Scratch::default();
        for case in 0..3000 {
            let n = 10 + next() % 150;
            let reference: Vec<u8> = (0..n)
                .map(|_| {
                    if next() % 25 == 0 {
                        N
                    } else {
                        (next() % 4) as u8
                    }
                })
                .collect();
            let m = 3 + next() % 60;
            let read: Vec<u8> = if case % 3 == 0 {
                (0..m).map(|_| (next() % 5) as u8).collect()
            } else {
                let at = next() % n;
                let mut r: Vec<u8> = reference[at..(at + m).min(n)].to_vec();
                for _ in 0..next() % 5 {
                    let at = next() % (r.len() + 1);
                    match next() % 3 {
                        0 if at < r.len() => r[at] = (next() % 4) as u8,
                        1 if at < r.len() => {
                            r.remove(at);
                        }
                        _ => r.insert(at, (next() % 4) as u8),
                    }
                }
                if r.is_empty() {
                    r.push(1);
                }
                r
            };
            let lo = next() as i64 % 40 - 30;
            let hi = lo + (next() % 50) as i64;
            let c0 = lo.max(0).min(n as i64 - 1);
            let c = Component {
                lo,
                hi,
                c0,
                reference: reference[c0 as usize..].to_vec(),
            };
            let w_lo = c0 + (next() % 10) as i64;
            let w_hi = w_lo + (next() % 120) as i64;
            let fast = band_score(&read, &c, w_lo, w_hi, &mut scratch);
            let slow = band_dp::<true>(&read, &c, w_lo, w_hi, &mut scratch);
            assert_eq!(fast, slow, "case {case}");
        }
    }

    #[test]
    fn alignments_clip_and_gap_as_bowtie2() {
        // Bowtie 2: `10S32M8S` with AS 64 for a 32-base exact core with random flanks.
        let core = codes(b"ACGTTGCAAGCTTGCATGCCTGACTGATCGGA");
        let mut reference = codes(b"TTTTTTTTTT");
        reference.extend(&core);
        reference.extend(codes(b"AAAAAAAAAA"));
        let mut read = codes(b"GGGGGGGGGG");
        read.extend(&core);
        read.extend(codes(b"CCCCCCCC"));
        let c = component(&reference, -60, 60);
        let aln = best_in(
            &read,
            &c,
            0,
            reference.len() as i64,
            &mut Scratch::default(),
        )
        .unwrap();
        assert_eq!(aln.score, 64);
        assert_eq!(cigar(&aln, read.len()), "10S32M8S");
        assert_eq!((aln.start, aln.end), (10, 42));
        // One N in the reference costs 1 (Bowtie 2: 60M, AS 117 for 60 bases).
        let read: Vec<u8> = (0..60).map(|i| ((i * 7 + i / 5) % 4) as u8).collect();
        let mut reference = read.clone();
        reference[30] = N;
        let c = component(&reference, -5, 5);
        let aln = best_in(&read, &c, 0, 60, &mut Scratch::default()).unwrap();
        assert_eq!((aln.score, cigar(&aln, 60)), (117, "60M".into()));
        // A deletion of 2 in the middle of 60 bases: 58 * 2 - (5 + 6).
        let mut reference = read.clone();
        reference.insert(30, 1);
        reference.insert(30, 1);
        let c = component(&reference, -5, 5);
        let aln = best_in(
            &read,
            &c,
            0,
            reference.len() as i64,
            &mut Scratch::default(),
        )
        .unwrap();
        assert_eq!(aln.score, 120 - 11);
        assert_eq!(cigar(&aln, 60), "30M2D30M");
    }

    #[test]
    fn loci_do_not_overlap_and_take_the_best_first() {
        let unit = codes(b"ACGGTCATTGCAGTCCATGACTTGAACGTA");
        let mut reference = unit.clone();
        let mut worse = unit.clone();
        worse[15] = (worse[15] + 1) % 4;
        reference.extend(&worse);
        reference.extend(&unit);
        let c = component(&reference, -10, 80);
        let group = Group {
            record: 0,
            forward: true,
            components: vec![c],
        };
        let found = loci(
            [&unit, &unit],
            &[group],
            min_score(30),
            10,
            &mut Scratch::default(),
        );
        let spans: Vec<(i64, i64, i32)> = found
            .iter()
            .map(|(_, a)| (a.start, a.end, a.score))
            .collect();
        assert_eq!(spans, [(0, 30, 60), (60, 90, 60), (30, 60, 52)]);
    }
}
