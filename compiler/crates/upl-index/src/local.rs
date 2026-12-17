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
//! window; and an occurrence one step of `LF` from another one located takes its position
//! from it, so a run of `A` is walked once). The diagonals located are checked for an exact
//! run of `s` inside one fragment and become anchors; the 1-mismatch placements come from the
//! mismatch search. Anchors of a record within `2G + 1` diagonals form one band, aligned by
//! banded Smith-Waterman with affine gaps (Gotoh) against the reference read from the index,
//! gaps of the FASTA as `N`.
//! The loci of all bands are taken lazily in one queue ([`LocalOptions::max_loci`] stops it):
//! a band is queued under a cheap upper bound of its score ([`band_bound`]), scored when it
//! comes first, and traced when it comes first again.
//!
//! **Order.** Loci are reported by score (high first), then record, forward strand first,
//! reference end, read end. Queries are independent: the result does not depend on the
//! thread count.
//!
//! **The cap.** With a cap of `k` loci, a read whose seeds occur more than
//! [`CAPPED_OCCURRENCES`]` * k` times (a read of repeats) is first searched with longer
//! seeds, the shortest whose occurrences fit a budget that grows by [`CAPPED_GROWTH`]; the
//! first of those searches that finds `k` loci gives its first `k`, else the full search
//! does, unless the seeds occur more than the last budget ([`CAPPED_ROUNDS`] growths): then
//! the search with the longest seed within it does. Below the first budget the cap keeps the
//! first `k` loci of the full search.

use crate::file::Index;
use crate::fm::Fm;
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
/// With a cap of `k` loci, a read whose seeds occur more than `CAPPED_OCCURRENCES * k`
/// times is first searched with a longer seed ([`Index::local_search`], "The cap").
pub const CAPPED_OCCURRENCES: u64 = 4;
/// The factor between the budgets of occurrences of the searches of a read with a cap.
pub const CAPPED_GROWTH: u64 = 8;
/// With a cap of `k` loci, the full search runs only for a read whose seeds occur at most
/// `CAPPED_OCCURRENCES * k * CAPPED_GROWTH^CAPPED_ROUNDS` times (25,600 for `k = 100`);
/// above, the search with the longest seed within that budget stands for it.
pub const CAPPED_ROUNDS: u32 = 2;

const NEG: i32 = i32::MIN / 4;

/// Asks the processor to load the memory of `p` into the cache (a hint: no effect on the
/// result, and no fault whatever the address).
#[inline(always)]
pub(crate) fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: a prefetch does not access memory architecturally and never faults.
    unsafe {
        std::arch::x86_64::_mm_prefetch(p.cast::<i8>(), std::arch::x86_64::_MM_HINT_T0)
    }
    #[cfg(target_arch = "aarch64")]
    // SAFETY: as above (`prfm` is a hint).
    unsafe {
        std::arch::asm!("prfm pldl1keep, [{0}]", in(reg) p, options(nostack, preserves_flags, readonly))
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let _ = p;
}

/// Prefetches what the next step of a walk from `row` reads: its rank block, or its sample.
#[inline(always)]
fn touch(fm: &Fm, samples: &[u32], rate: u64, row: u64) {
    if row.is_multiple_of(rate) {
        prefetch(samples.as_ptr().wrapping_add((row / rate) as usize));
    } else {
        prefetch(
            fm.blocks
                .as_ptr()
                .wrapping_add((row / crate::fm::BLOCK_ROWS) as usize * crate::fm::BLOCK_WORDS),
        );
    }
}

/// The occurrences of a window from which [`Index::locate_linked`] looks for links.
const LINKED_ROWS: u64 = 32;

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
    // Quadratic in the length and asked for every read: kept for the usual lengths.
    const KEPT: usize = 256;
    static TABLE: std::sync::OnceLock<Vec<Option<usize>>> = std::sync::OnceLock::new();
    if length < KEPT {
        return TABLE.get_or_init(|| (0..KEPT).map(run_bound).collect())[length];
    }
    run_bound(length)
}

/// [`guaranteed_run`], computed.
fn run_bound(length: usize) -> Option<usize> {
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
    /// Report at most this many loci per read (`None`: all): the first ones in the order of
    /// the search, of the search with longer seeds for a read of repeats (module
    /// documentation, "The cap"). The search stops there, which is what makes reads of
    /// repeats cheap.
    pub max_loci: Option<usize>,
    /// Exhaustive (the anchors above) or budgeted ([`LocalSearch::Budgeted`]).
    pub search: LocalSearch,
}

impl Default for LocalOptions {
    fn default() -> LocalOptions {
        LocalOptions {
            seed_floor: SEED_FLOOR,
            complete_from: COMPLETE_FROM,
            one_mismatch: true,
            max_loci: None,
            search: LocalSearch::Exhaustive,
        }
    }
}

/// How many anchors a search takes (`spec/native-local.md`, section 6).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LocalSearch {
    /// Every anchor of section 3: every exact run of `s` bases, every whole-read placement
    /// with one mismatch.
    Exhaustive,
    /// The effort per read is bounded. Per read offset `p` multiple of `interval`, the
    /// *seed* is the shortest window `[p, e)` of at least `s` and at most `longest` bases
    /// that occurs at most `per_seed` times; all its occurrences are anchors. When fewer than
    /// the cap of bands qualify, offsets whose windows occur more often (repeats) add at most
    /// `sampled` occurrences of their longest window that occurs more than `per_seed` times,
    /// the longest windows first, the rows of the suffix array in order. Bands are scored by
    /// their best ungapped alignment, high first, until the cap qualify or
    /// [`BUDGET_FAILURES`] in a row do not. No whole-read placements with one mismatch. What
    /// is certain to be found: the spec, section 6.
    Budgeted {
        per_seed: u64,
        longest: usize,
        sampled: u64,
        interval: usize,
    },
}

impl LocalSearch {
    /// U-Probe's `search: budgeted`.
    pub const BUDGETED: LocalSearch = LocalSearch::Budgeted {
        per_seed: BUDGET_PER_SEED,
        longest: BUDGET_LONGEST,
        sampled: BUDGET_SAMPLED,
        interval: BUDGET_INTERVAL,
    };
}

/// `search: budgeted`: the most occurrences of a seed whose occurrences are all anchors.
pub const BUDGET_PER_SEED: u64 = 128;
/// `search: budgeted`: the longest seed.
pub const BUDGET_LONGEST: usize = 32;
/// `search: budgeted`: the most occurrences of windows of repeats taken per read.
pub const BUDGET_SAMPLED: u64 = 200;
/// `search: budgeted`: the read offsets of seeds are its multiples.
pub const BUDGET_INTERVAL: usize = 4;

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
/// reference columns `[c0, end)` it can reach (codes 0-3, 4 for a gap). `reference` holds
/// them and [`PAD`] gaps after them, which [`band_bound`] reads past a row's last cell.
pub(crate) struct Component {
    pub lo: i64,
    pub hi: i64,
    pub c0: i64,
    pub reference: Vec<u8>,
    /// Bands of a budgeted search: the best ungapped score on one of its anchors' diagonals.
    pub promise: i32,
}

/// The gaps after the reference of a [`Component`]: at least the lanes of [`chain_bound`]
/// plus two.
pub(crate) const PAD: usize = LANES + 2;

impl Component {
    pub(crate) fn new(lo: i64, hi: i64, c0: i64, mut reference: Vec<u8>) -> Component {
        reference.resize(reference.len() + PAD, N);
        Component {
            lo,
            hi,
            c0,
            reference,
            promise: 0,
        }
    }

    /// The end of the reference columns (`c0` for a band of a budgeted search whose
    /// reference was not read: it was not scored).
    pub(crate) fn end(&self) -> i64 {
        self.c0 + self.reference.len().saturating_sub(PAD) as i64
    }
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
    bound8: Chains<u8>,
    bound16: Chains<u16>,
    h16_prev: Vec<i16>,
    f16_prev: Vec<i16>,
    h16_cur: Vec<i16>,
    f16_cur: Vec<i16>,
    e16: Vec<i16>,
}

/// The best cell of `read` in a band, using reference columns `[w_lo, w_hi)` only:
/// Smith-Waterman with affine gaps restricted to the diagonals `diagonals` (those of the band
/// `[c.lo, c.hi]`, or some of them). Ties: the
/// smallest reference column, then read row. Returns (score, row, band index); with
/// `TRACE`, the trace of every cell is left in `scratch.trace`.
fn band_dp<const TRACE: bool>(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    diagonals: (i64, i64),
    scratch: &mut Scratch,
) -> Option<(i32, usize, usize)> {
    let (lo, hi) = diagonals;
    let rows = read.len();
    let width = (hi - lo + 1) as usize;
    let w_lo = w_lo.max(c.c0);
    let w_hi = w_hi.min(c.end());
    if rows == 0 || w_hi <= w_lo {
        return None;
    }
    let Scratch {
        h_prev,
        f_prev,
        h_cur,
        f_cur,
        trace,
        ..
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
        let first = (w_lo - i as i64 - lo).max(0);
        let last = (w_hi - 1 - i as i64 - lo).min(width as i64 - 1);
        if before.0 <= before.1 {
            h_cur[before.0 as usize..=before.1 as usize].fill(0);
            f_cur[before.0 as usize..=before.1 as usize].fill(NEG);
        }
        (before, previous) = (previous, (first, last));
        if first <= last {
            let (first, last) = (first as usize, last as usize);
            let profile: [i32; 5] = std::array::from_fn(|b| substitution(a, b as u8));
            let at = (i as i64 + lo + first as i64 - c.c0) as usize;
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
                    let j = i as i64 + lo + (first + t) as i64;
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

/// [`band_dp`] without a trace, the same result, arranged for speed (16-bit values, reads
/// of at most [`FAST_ROWS`] bases): per row, the columns that do not depend on their left
/// neighbour (the diagonal and the gap in the reference) are computed in a loop the compiler
/// vectorizes; the gap in the read, which runs along the row, is added in a second pass when
/// the row holds a cell above 8. That pass needs no update of `H` inside the row: with `H0`
/// the row before it, `e(t + 1) = max(H(t) - 8, e(t) - 3)` equals
/// `max(H0(t) - 8, e(t) - 3)` (where `H(t) = e(t)`, `e(t) - 3` is the larger), so
/// `e(t) = max over u < t of (H0(u) + 3u) - 3t - 5`, a running maximum.
pub(crate) fn band_score(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    scratch: &mut Scratch,
) -> Option<(i32, usize, usize)> {
    if read.len() > FAST_ROWS {
        return band_dp::<false>(read, c, w_lo, w_hi, (c.lo, c.hi), scratch);
    }
    band_fast::<false>(read, c, w_lo, w_hi, (c.lo, c.hi), scratch)
}

/// [`band_score`] over the diagonals `diagonals`; with `TRACE`, also the trace of
/// [`band_dp`] (the same bits for every cell a trace can visit), from the values of a row
/// once they are all known: `H`, `F` and `E`, the last kept from the running maximum.
fn band_fast<const TRACE: bool>(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    diagonals: (i64, i64),
    scratch: &mut Scratch,
) -> Option<(i32, usize, usize)> {
    let rows = read.len();
    let (lo, hi) = diagonals;
    let width = (hi - lo + 1) as usize;
    let w_lo = w_lo.max(c.c0);
    let w_hi = w_hi.min(c.end());
    if rows == 0 || w_hi <= w_lo {
        return None;
    }
    const NEG16: i16 = -16384;
    let Scratch {
        h16_prev: h_prev,
        f16_prev: f_prev,
        h16_cur: h_cur,
        f16_cur: f_cur,
        e16: e_row,
        trace,
        ..
    } = scratch;
    if TRACE {
        trace.clear();
        trace.resize(rows * width, 0);
    }
    for v in [&mut *h_prev, &mut *h_cur] {
        v.clear();
        v.resize(width + 1, 0);
    }
    for v in [&mut *f_prev, &mut *f_cur] {
        v.clear();
        v.resize(width + 1, NEG16);
    }
    let (mut best, mut best_i, mut best_k) = (0i16, 0usize, 0usize);
    let mut best_j = i64::MAX;
    let (mut previous, mut before) = ((1i64, 0i64), (1i64, 0i64));
    let open = (GAP_OPEN + GAP_EXTEND) as i16;
    let extend = GAP_EXTEND as i16;
    for (i, &a) in read.iter().enumerate() {
        let first = (w_lo - i as i64 - lo).max(0);
        let last = (w_hi - 1 - i as i64 - lo).min(width as i64 - 1);
        if before.0 <= before.1 {
            h_cur[before.0 as usize..=before.1 as usize].fill(0);
            f_cur[before.0 as usize..=before.1 as usize].fill(NEG16);
        }
        (before, previous) = (previous, (first, last));
        if first <= last {
            let (first, last) = (first as usize, last as usize);
            let n = last - first + 1;
            let at = (i as i64 + lo + first as i64 - c.c0) as usize;
            let reference = &c.reference[at..at + n];
            let (matched, other) = if a == N {
                (-AMBIGUOUS as i16, -AMBIGUOUS as i16)
            } else {
                (MATCH as i16, -MISMATCH as i16)
            };
            let above = &h_prev[first..first + n];
            let above_next = &h_prev[first + 1..first + n + 1];
            let f_above_next = &f_prev[first + 1..first + n + 1];
            let h_row = &mut h_cur[first..first + n];
            let f_row = &mut f_cur[first..first + n];
            let mut row_max = 0i16;
            for t in 0..n {
                let b = reference[t];
                let s = if b == a {
                    matched
                } else if b == N {
                    -AMBIGUOUS as i16
                } else {
                    other
                };
                let diag = above[t] + s;
                let f = (above_next[t] - open).max(f_above_next[t] - extend);
                f_row[t] = f;
                let h = diag.max(f).max(0);
                h_row[t] = h;
                row_max = row_max.max(h);
            }
            if TRACE {
                e_row.clear();
                e_row.resize(n, NEG16);
            }
            // The gap in the read, from the running maximum of H0(u) + 3u.
            let gapped = row_max > open;
            if gapped {
                // e(t) = max over u < t of (H0(u) + 3u) - 3t - 5.
                let mut running = i32::MIN / 2;
                for (t, h) in h_row.iter_mut().enumerate() {
                    let u = t as i32 * GAP_EXTEND;
                    let e = running - u - GAP_OPEN;
                    let h0 = i32::from(*h);
                    running = running.max(h0 + u);
                    if e > h0 {
                        *h = e as i16;
                    }
                    if TRACE {
                        e_row[t] = e.max(i32::from(NEG16)) as i16;
                    }
                }
                row_max = h_row.iter().copied().max().unwrap_or(0);
            }
            // The bits of `band_dp`, without branches. Without a cell above 8 (no `E` pass) no
            // gap in the read reaches a positive score: `E` is below every `H`.
            if TRACE {
                let out = &mut trace[i * width + first..i * width + first + n];
                for t in 0..n {
                    let b = reference[t];
                    let s = if b == a {
                        matched
                    } else if b == N {
                        -AMBIGUOUS as i16
                    } else {
                        other
                    };
                    let (up_left, h) = (above[t], h_row[t]);
                    let positive = u8::from(h > 0);
                    let diag = u8::from(up_left + s == h);
                    let gap = u8::from(e_row[t] == h);
                    // A match column, else a gap in the read (FROM_E = FROM_F - 1), else one in
                    // the reference.
                    let from = diag * FROM_DIAG + (1 - diag) * (FROM_F - gap);
                    let starts = diag * u8::from(up_left == 0) * STARTS;
                    let f_extends =
                        u8::from(f_above_next[t] - extend > above_next[t] - open) * F_EXTENDS;
                    out[t] = (positive * (from | starts)) | f_extends;
                }
                // At the first cell of a row, as `band_dp`: E extends (both unset).
                out[0] |= E_EXTENDS;
                if gapped {
                    for t in 1..n {
                        out[t] |= u8::from(e_row[t - 1] - extend > h_row[t - 1] - open) * E_EXTENDS;
                    }
                }
            }
            if row_max > 0 && row_max >= best {
                let t = h_row
                    .iter()
                    .position(|h| *h == row_max)
                    .expect("the maximum");
                let j = i as i64 + lo + (first + t) as i64;
                if row_max > best || j < best_j {
                    (best, best_i, best_k, best_j) = (row_max, i, first + t, j);
                }
            }
        }
        std::mem::swap(h_prev, h_cur);
        std::mem::swap(f_prev, f_cur);
    }
    (best > 0).then_some((i32::from(best), best_i, best_k))
}

/// The longest read [`band_score`] scores in 16 bits.
const FAST_ROWS: usize = 8000;

/// An upper bound of [`band_score`] that costs a fraction of it: the best chain of ungapped
/// pieces on the diagonals of the band, rows increasing, where moving to a diagonal `1`,
/// `2` or more away costs `8`, `11` or `14` (the least gap of that shift) whatever the rows
/// skipped. With `s(d, i)` the score of the cell, `D(d, i)` the best chain on diagonal `d`
/// ending by row `i` and `V(i)` the best of all diagonals:
///
/// `C(d, i) = s(d, i) + max(0, C(d, i - 1), D(d ± 1, i - 1) - 8, D(d ± 2, i - 1) - 11,
/// V(i - 1) - 14)`.
///
/// An alignment of the band is such a chain (its ungapped pieces on their diagonals; a gap
/// of `k` bases, in the read or the reference, shifts the diagonal by `k` and costs
/// `5 + 3k`), so its score is at most `V` of the last row. No cell depends on its left
/// neighbour, so the rows vectorize: in 8 bits for reads of at most [`BYTE_ROWS`] bases,
/// else in 16 (up to [`FAST_ROWS`]; above, no bound).
pub(crate) fn band_bound(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    scratch: &mut Scratch,
) -> i32 {
    if read.len() <= BYTE_ROWS {
        chain_bound::<u8>(read, c, w_lo, w_hi, &mut scratch.bound8)
    } else if read.len() <= FAST_ROWS {
        chain_bound::<u16>(read, c, w_lo, w_hi, &mut scratch.bound16)
    } else {
        i32::MAX
    }
}

/// The lanes of a row of [`chain_bound`].
const LANES: usize = 16;

/// `0, 1, ..., LANES - 1`.
const LANE_INDEX: [u8; LANES] = {
    let mut index = [0u8; LANES];
    let mut u = 0;
    while u < LANES {
        index[u] = u as u8;
        u += 1;
    }
    index
};

/// The longest read [`band_bound`] computes in 8 bits: values up to `2L + 8` fit.
const BYTE_ROWS: usize = 120;

/// The unsigned lanes of [`chain_bound`]: a value `v` holds `v - 8` (so that the least,
/// `-6`, is positive); arithmetic saturates at 0, below every value that matters.
trait Lane: Copy + Ord + Default {
    fn of(v: i32) -> Self;
    fn up(self, by: Self) -> Self;
    fn down(self, by: Self) -> Self;
    fn value(self) -> i32;
}

impl Lane for u8 {
    #[inline(always)]
    fn of(v: i32) -> u8 {
        v as u8
    }
    #[inline(always)]
    fn up(self, by: u8) -> u8 {
        self.saturating_add(by)
    }
    #[inline(always)]
    fn down(self, by: u8) -> u8 {
        self.saturating_sub(by)
    }
    #[inline(always)]
    fn value(self) -> i32 {
        i32::from(self)
    }
}

impl Lane for u16 {
    #[inline(always)]
    fn of(v: i32) -> u16 {
        v as u16
    }
    #[inline(always)]
    fn up(self, by: u16) -> u16 {
        self.saturating_add(by)
    }
    #[inline(always)]
    fn down(self, by: u16) -> u16 {
        self.saturating_sub(by)
    }
    #[inline(always)]
    fn value(self) -> i32 {
        i32::from(self)
    }
}

/// The buffers of [`chain_bound`].
#[derive(Default)]
pub(crate) struct Chains<T> {
    chain: Vec<T>,
    previous: Vec<T>,
    current: Vec<T>,
    /// Per reference column, what a mismatch with it costs: `MISMATCH`, `AMBIGUOUS` at `N`.
    penalty: Vec<T>,
}

/// [`band_bound`] in lanes of `T`. `D` is kept for the row before (`previous`) and written
/// for this row (`current`), with two slots of padding on each side; the rows' cells move
/// to lower band indexes as the rows go down, so the two cells above a row's last one are
/// carried over, and the cells below its first one were never computed.
fn chain_bound<T: Lane>(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    buffers: &mut Chains<T>,
) -> i32 {
    const OFFSET: i32 = 8;
    let rows = read.len();
    let width = (c.hi - c.lo + 1) as usize;
    let w_lo = w_lo.max(c.c0);
    let w_hi = w_hi.min(c.end());
    if rows == 0 || w_hi <= w_lo {
        return 0;
    }
    let one = T::of(GAP_OPEN + GAP_EXTEND);
    let two = T::of(GAP_OPEN + 2 * GAP_EXTEND);
    let three = T::of(GAP_OPEN + 3 * GAP_EXTEND);
    let zero = T::of(OFFSET);
    let Chains {
        chain,
        previous,
        current,
        penalty,
    } = buffers;
    // The columns the rows read: `[w_lo, w_hi)` and the lanes past it.
    let base = (w_lo - c.c0) as usize;
    let span = ((w_hi - w_lo) as usize + PAD).min(c.reference.len() - base);
    penalty.clear();
    penalty.extend(
        c.reference[base..base + span]
            .iter()
            .map(|&b| T::of(if b == N { AMBIGUOUS } else { MISMATCH })),
    );
    chain.clear();
    chain.resize(width + PAD, zero);
    for v in [&mut *previous, &mut *current] {
        v.clear();
        v.resize(width + 4 + PAD, T::default());
    }
    let mut best = zero;
    for (i, &a) in read.iter().enumerate() {
        let first = (w_lo - i as i64 - c.lo).max(0);
        let last = (w_hi - 1 - i as i64 - c.lo).min(width as i64 - 1);
        if first > last {
            continue;
        }
        let (first, last) = (first as usize, last as usize);
        let n = last - first + 1;
        let at = (i as i64 + c.lo + first as i64 - c.c0) as usize;
        let far = best.down(three).max(zero);
        // Whole lanes: the cells past `last` hold values of no cell; the two after it are
        // then set to score 0 (stored, below everything) and to carry `D` over unchanged,
        // and the others are never read. The buffers and the reference are padded for them.
        let m = (n + 2).div_ceil(LANES) * LANES;
        let reference = &c.reference[at..at + m];
        let penalty = &penalty[at - base..at - base + m];
        let d = &previous[first..first + m + 4];
        let out = &mut current[first + 2..first + m + 2];
        let cells = &mut chain[first..first + m];
        // A cell: +2 for a match, -6 for a mismatch, -1 with an `N`.
        let (gain, ambiguous) = (T::of(MATCH), T::of(AMBIGUOUS));
        // Lanes at `n` and above score 0, so that their `D` is carried over.
        let mut lanes = [T::default(); LANES];
        for chunk in 0..m / LANES {
            let l = chunk * LANES;
            let w: &[T; LANES + 4] = d[l..l + LANES + 4].try_into().expect("lanes");
            let bases: &[u8; LANES] = reference[l..l + LANES].try_into().expect("lanes");
            let cost: &[T; LANES] = penalty[l..l + LANES].try_into().expect("lanes");
            let cell: &mut [T; LANES] = (&mut cells[l..l + LANES]).try_into().expect("lanes");
            let put: &mut [T; LANES] = (&mut out[l..l + LANES]).try_into().expect("lanes");
            let live = n.saturating_sub(l).min(LANES) as u8;
            if a == N {
                for u in 0..LANES {
                    let near = w[u + 1].max(w[u + 3]).down(one);
                    let wide = w[u].max(w[u + 4]).down(two);
                    let x = cell[u].max(near.max(wide).max(far)).down(ambiguous);
                    let x = if LANE_INDEX[u] < live {
                        x
                    } else {
                        T::default()
                    };
                    cell[u] = x;
                    put[u] = w[u + 2].max(x);
                    lanes[u] = lanes[u].max(x);
                }
            } else {
                for u in 0..LANES {
                    let near = w[u + 1].max(w[u + 3]).down(one);
                    let wide = w[u].max(w[u + 4]).down(two);
                    let v = cell[u].max(near.max(wide).max(far));
                    let (plus, minus) = (v.up(gain), v.down(cost[u]));
                    let x = if bases[u] == a { plus } else { minus };
                    let x = if LANE_INDEX[u] < live {
                        x
                    } else {
                        T::default()
                    };
                    cell[u] = x;
                    put[u] = w[u + 2].max(x);
                    lanes[u] = lanes[u].max(x);
                }
            }
        }
        let row_max = lanes.into_iter().max().unwrap_or_default();
        std::mem::swap(previous, current);
        best = best.max(row_max);
    }
    best.value() - OFFSET
}

/// The best alignment in a band (see [`band_dp`]): on the path, a match column before a gap
/// in the read before a gap in the reference, a gap opened before one extended, and the
/// shortest alignment (it starts after the last cell of score 0).
#[cfg(test)]
pub(crate) fn best_in(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    scratch: &mut Scratch,
) -> Option<Aln> {
    best_within(read, c, w_lo, w_hi, (c.lo, c.hi), scratch)
}

/// [`best_in`] over the diagonals `diagonals` of the band only.
fn best_within(
    read: &[u8],
    c: &Component,
    w_lo: i64,
    w_hi: i64,
    diagonals: (i64, i64),
    scratch: &mut Scratch,
) -> Option<Aln> {
    let (best, best_i, best_k) = if read.len() > FAST_ROWS {
        band_dp::<true>(read, c, w_lo, w_hi, diagonals, scratch)?
    } else {
        band_fast::<true>(read, c, w_lo, w_hi, diagonals, scratch)?
    };
    let lo = diagonals.0;
    let width = (diagonals.1 - lo + 1) as usize;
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
        start: i + lo + k,
        end: best_i as i64 + lo + best_k as i64 + 1,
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
/// part of one between spans already taken) is queued under the bound of [`band_bound`]
/// (dropped when below `min`), queued again with the key of its best cell, computed without
/// a trace ([`band_score`]), when it comes first, and traced when it comes first with that
/// key and no span taken since overlaps it; else it is cut by those spans and its parts
/// queued again. A queued key is never above the segment's true key (the bound is at least
/// the score and comes before every key of that score; taking spans only removes
/// alignments), so the segment traced is the best of all, the loci come out in key order,
/// and the search stops after `cap` of them. Groups do not interact: per group the loci are
/// those of the greedy definition.
pub(crate) fn loci(
    patterns: [&[u8]; 2],
    groups: &[Group],
    min: i32,
    cap: usize,
    scratch: &mut Scratch,
    mut known: Option<Vec<Vec<Option<Known>>>>,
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
        /// Queued with its score, not only with the bound of [`band_bound`].
        scored: bool,
        /// Its best alignment, when known already (traced by [`select`]).
        aln: Option<Aln>,
    }
    let mut segments: Vec<Segment> = Vec::new();
    let mut queue: BinaryHeap<Reverse<(Key, usize)>> = BinaryHeap::new();
    let mut taken: Vec<Vec<(i64, i64)>> = vec![Vec::new(); groups.len()];
    let mut out = Vec::new();
    // A segment is queued first under the bound of its score, before every key of that
    // score; it is scored when it comes first.
    let add = |segments: &mut Vec<Segment>,
               queue: &mut BinaryHeap<Reverse<(Key, usize)>>,
               scratch: &mut Scratch,
               s: Segment| {
        let g = &groups[s.group];
        let c = &g.components[s.component];
        let read = patterns[usize::from(!g.forward)];
        let bound = band_bound(read, c, s.lo, s.hi, scratch);
        if bound >= min {
            let key = (Reverse(bound), g.record, !g.forward, i64::MIN, 0);
            queue.push(Reverse((key, segments.len())));
            segments.push(s);
        }
    };
    for (n, g) in groups.iter().enumerate() {
        for (m, c) in g.components.iter().enumerate() {
            let s = Segment {
                group: n,
                component: m,
                lo: c.c0,
                hi: c.end(),
                seen: 0,
                scored: false,
                aln: None,
            };
            match &mut known {
                None => add(&mut segments, &mut queue, scratch, s),
                // Scored already ([`band_score`] of the whole band): queued with its key.
                Some(known) => {
                    if let Some((score, i, k, aln)) = known[n][m].take() {
                        let end = i as i64 + c.lo + k as i64 + 1;
                        let key = (Reverse(score), g.record, !g.forward, end, i + 1);
                        queue.push(Reverse((key, segments.len())));
                        segments.push(Segment {
                            scored: true,
                            aln,
                            ..s
                        });
                    }
                }
            }
        }
    }
    while out.len() < cap {
        let Some(Reverse((key, at))) = queue.pop() else {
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
                        scored: false,
                        aln: None,
                    };
                    add(&mut segments, &mut queue, scratch, s);
                }
                from = from.max(b);
            }
            continue;
        }
        let g = &groups[group];
        let read = patterns[usize::from(!g.forward)];
        let c = &g.components[component];
        if !segments[at].scored {
            let r = band_score(read, c, lo, hi, scratch);
            if let Some((score, i, k)) = r {
                if score >= min {
                    let end = i as i64 + c.lo + k as i64 + 1;
                    let key = (Reverse(score), g.record, !g.forward, end, i + 1);
                    segments[at].scored = true;
                    queue.push(Reverse((key, at)));
                }
            }
            continue;
        }
        // The best cell is known (the key): the rows below it and the columns after it do
        // not change its trace. Nor do the diagonals more than `reach` from its own: an
        // alignment of score `S` over at most `read_end` read bases has at most
        // `(2 read_end - S - 5) / 3` bases of gap, so every optimal path to the cell, and
        // every value the trace compares on it, lies within them.
        let (end, read_end) = (key.3, key.4);
        let score = key.0 .0;
        let reach = (2 * read_end as i64 - i64::from(score) - i64::from(GAP_OPEN))
            .max(0)
            .div_euclid(i64::from(GAP_EXTEND));
        let diagonal = end - read_end as i64;
        let diagonals = (c.lo.max(diagonal - reach), c.hi.min(diagonal + reach));
        let aln = match segments[at].aln.take() {
            Some(aln) => aln,
            None => best_within(&read[..read_end], c, lo, end, diagonals, scratch)
                .expect("a queued segment has an alignment"),
        };
        debug_assert_eq!((aln.score, aln.end), (score, end));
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
                    scored: false,
                    aln: None,
                };
                add(&mut segments, &mut queue, scratch, s);
            }
        }
        out.push((group, aln));
    }
    out
}

/// A band scored before [`loci`]: the result of [`band_score`], and its best alignment when
/// it was traced instead (the same cell: [`best_within`] over the whole band).
pub(crate) type Known = (i32, usize, usize, Option<Aln>);

/// The bands a budgeted search scores (spec, section 6), per group and band: the result of
/// [`band_score`] of the bands chosen that qualify, `None` for the others; and how many
/// qualify. A band whose ungapped alignment qualifies is traced at once: it qualifies, and
/// its alignment is the first locus [`loci`] would trace in it. The bands are taken by the
/// best ungapped alignment on one of their anchors' diagonals (high first), then in the
/// order of the groups and bands; a band is scored if
/// that alignment qualifies or its bound does. The choice stops when `cap` bands qualify
/// or after [`BUDGET_FAILURES`] bands in a row that do not: never before every band with a
/// qualifying ungapped alignment on an anchor's diagonal (they come first and qualify)
/// unless at the cap.
fn select(
    index: &Index,
    patterns: [&[u8]; 2],
    groups: &mut [Group],
    min: i32,
    cap: usize,
    scratch: &mut Scratch,
    memo: &mut Memo,
) -> (Vec<Vec<Option<Known>>>, usize) {
    use std::cmp::Reverse;
    let mut order: Vec<(Reverse<i32>, usize, usize)> = Vec::new();
    for (n, g) in groups.iter().enumerate() {
        for (m, c) in g.components.iter().enumerate() {
            order.push((Reverse(c.promise), n, m));
        }
    }
    order.sort_unstable();
    let mut known: Vec<Vec<Option<Known>>> = groups
        .iter()
        .map(|g| vec![None; g.components.len()])
        .collect();
    let (mut good, mut failures) = (0usize, 0u64);
    for (Reverse(u), n, m) in order {
        if good >= cap || failures >= BUDGET_FAILURES {
            break;
        }
        let g = &mut groups[n];
        let read = patterns[usize::from(!g.forward)];
        let c = &mut g.components[m];
        let key = (g.forward, g.record, c.lo, c.hi);
        let remembered = memo.get(&key).cloned();
        if remembered.as_ref().is_none_or(Option::is_some) && c.reference.is_empty() {
            let to = c.hi + read.len() as i64;
            let end = index.window(g.record, c.c0 as u64, to as u64, &mut c.reference);
            if end as i64 <= c.c0 {
                c.reference.clear();
                memo.insert(key, None);
                failures += 1;
                continue;
            }
            c.reference.resize(c.reference.len() + PAD, N);
        }
        let c = &*c;
        let scored = match remembered {
            Some(r) => r,
            None => {
                let r = if u >= min {
                    best_within(read, c, c.c0, c.end(), (c.lo, c.hi), scratch).map(|aln| {
                        let (i, j) = (aln.read_end - 1, aln.end - 1);
                        (aln.score, i, (j - i as i64 - c.lo) as usize, Some(aln))
                    })
                } else if band_bound(read, c, c.c0, c.end(), scratch) >= min {
                    band_score(read, c, c.c0, c.end(), scratch).map(|(s, i, k)| (s, i, k, None))
                } else {
                    None
                }
                .filter(|r| r.0 >= min);
                memo.insert(key, r.clone());
                r
            }
        };
        match scored {
            Some(r) => {
                known[n][m] = Some(r);
                good += 1;
                failures = 0;
            }
            None => failures += 1,
        }
    }
    (known, good)
}

/// The bands [`select`] scored for a read: (forward, record, lo, hi) -> its result.
type Memo = std::collections::HashMap<(bool, u32, i64, i64), Option<Known>>;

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
        // The reads in the order they are taken: with several threads, the most occurrences
        // of seeds first (a read of repeats can cost a thousand others), so that no thread
        // is left with one at the end. The order changes no result.
        let mut order: Vec<usize> = (0..reads.len()).collect();
        if threads > 1 {
            let mut cost = vec![0u64; reads.len()];
            let chunk = reads.len().div_ceil(threads);
            std::thread::scope(|scope| {
                for (part, reads) in cost.chunks_mut(chunk).zip(reads.chunks(chunk)) {
                    scope.spawn(move || {
                        for (c, read) in part.iter_mut().zip(reads) {
                            *c = self.seed_estimate(read, strands, options);
                        }
                    });
                }
            });
            order.sort_by_key(|i| std::cmp::Reverse(cost[*i]));
        }
        // One read at a time: the cost of a read varies by orders of magnitude (repeats).
        const BATCH: usize = 1;
        let work = || {
            let mut done: Vec<(usize, Vec<LocalHit>)> = Vec::new();
            loop {
                let start = next.fetch_add(BATCH, Ordering::Relaxed);
                if start >= reads.len() {
                    return done;
                }
                for &i in order.iter().skip(start).take(BATCH) {
                    done.push((i, self.local_one(&reads[i], strands, options)));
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

    /// The occurrences of the seeds of `read` in windows that do not overlap, both strands
    /// wanted: how much searching it may cost.
    fn seed_estimate(&self, read: &[u8], strands: Strands, options: &LocalOptions) -> u64 {
        let length = read.len();
        if guaranteed_run(length).is_none() {
            return 0;
        }
        let s = seed_length(length, options);
        let fm = self.forward();
        let rows = self.info().bases + 1;
        let mut total = 0u64;
        let complement: Vec<u8> = read
            .iter()
            .rev()
            .map(|c| if *c == N { N } else { 3 - c })
            .collect();
        for (pattern, forward) in [(read, true), (&complement[..], false)] {
            if !strands.wants(forward) || s > length {
                continue;
            }
            for j in (0..=length - s).step_by(s) {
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
                total += size;
            }
        }
        total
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
        // The intervals of the windows with many occurrences (see `locate_linked`).
        let mut todo_intervals: Vec<(u64, u64)> = Vec::new();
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
            if size >= LINKED_ROWS {
                todo_intervals.push((lo, lo + size));
            }
        }
        self.anchors_of_rows(pattern, s, 0, todo, &todo_intervals, out, None);
    }

    /// [`Index::run_anchors`] with one substitution: every occurrence of each `s`-base window
    /// of `pattern` with at most one differing base, found by backtracking on the FM-index
    /// (each window is matched from its right end, branching over the three other bases at
    /// each position until one substitution is spent). As there, only the occurrences that
    /// start a stretch on their diagonal are located: an occurrence of window `j` at text
    /// position `t` whose window `j - 1` also occurs at `t - 1` with at most one substitution
    /// (the base before agrees with the read, or it differs and window `j` is exact or
    /// differs only at its last base) is reached from there.
    fn mismatch_anchors(&self, pattern: &[u8], s: usize, out: &mut Vec<(u32, i64)>) {
        let length = pattern.len();
        if s < 2 || s > length {
            return;
        }
        let fm = self.forward();
        let rows = self.info().bases + 1;
        let primary = fm.primary;
        let mut todo: Vec<(u64, usize)> = Vec::new();
        let mut todo_intervals: Vec<(u64, u64)> = Vec::new();
        // (lo, size, next window position to match, from the right; the substitution's
        // position in the window).
        let mut stack: Vec<(u64, u64, usize, Option<usize>)> = Vec::new();
        for j in 0..=length - s {
            let window = &pattern[j..j + s];
            if window.iter().filter(|&&c| c == N).count() > 1 {
                continue;
            }
            stack.push((0, rows, s, None));
            while let Some((lo, size, at, sub)) = stack.pop() {
                if at == 0 {
                    let before = if j > 0 {
                        pattern[j - 1] as usize
                    } else {
                        N as usize
                    };
                    let reached_from_left = |row: u64| {
                        j > 0
                            && row != primary
                            && (fm.symbol(row) == before || sub.is_none() || sub == Some(s - 1))
                    };
                    for row in lo..lo + size {
                        if !reached_from_left(row) {
                            todo.push((row, j));
                        }
                    }
                    if size >= LINKED_ROWS {
                        todo_intervals.push((lo, lo + size));
                    }
                    continue;
                }
                let i = at - 1;
                let want = window[i] as usize;
                let (from, to) = (fm.occ(lo), fm.occ(lo + size));
                for c in 0..4usize {
                    let n = to[c] - from[c];
                    if n == 0 {
                        continue;
                    }
                    if c == want {
                        stack.push((fm.first[c] + from[c], n, i, sub));
                    } else if sub.is_none() {
                        stack.push((fm.first[c] + from[c], n, i, Some(i)));
                    }
                }
            }
        }
        self.anchors_of_rows(pattern, s, 1, todo, &todo_intervals, out, None);
    }

    /// The anchors of the occurrences `todo` (suffix-array row, read offset of the window
    /// that occurs there): their diagonals, each kept on every fragment where the read holds
    /// a window of `s` bases with at most `mismatches` substitutions on it (an exact run of
    /// `s` bases for 0). `intervals` are passed to [`Index::locate_linked`].
    /// With `promise`, also per anchor the best score of an ungapped alignment of the read on
    /// its diagonal, when one fragment holds the read's span there (else `i32::MIN`).
    #[allow(clippy::too_many_arguments)]
    fn anchors_of_rows(
        &self,
        pattern: &[u8],
        s: usize,
        mismatches: usize,
        mut todo: Vec<(u64, usize)>,
        intervals: &[(u64, u64)],
        out: &mut Vec<(u32, i64)>,
        mut promise: Option<&mut Vec<i32>>,
    ) {
        if todo.is_empty() {
            return;
        }
        let length = pattern.len();
        let fm = self.forward();
        let todo_intervals = intervals;
        todo.sort_unstable();
        let mut rows_wanted: Vec<u64> = todo.iter().map(|t| t.0).collect();
        rows_wanted.dedup();
        let positions = self.locate_linked(&fm, &rows_wanted, todo_intervals);
        // The text diagonal of each occurrence, once.
        let mut diagonals: Vec<i64> = Vec::with_capacity(todo.len());
        let mut u = 0usize;
        for (row, j) in &todo {
            while rows_wanted[u] != *row {
                u += 1;
            }
            diagonals.push(positions[u] as i64 - *j as i64);
        }
        diagonals.sort_unstable();
        diagonals.dedup();
        // The bands read the text around each diagonal: start loading it.
        for d in &diagonals {
            self.prefetch_text(d.max(&0).unsigned_abs());
        }
        let count = self.fragment_count();
        let bases = self.info().bases as i64;
        // The fragment of `from`: the diagonals ascend, so it only moves forward.
        let mut at = diagonals
            .first()
            .map_or(0, |d| self.fragment_at(d.max(&0).unsigned_abs()));
        let mut codes = vec![0u8; length];
        for d in diagonals {
            // Every fragment the read overlaps on this diagonal: the exact runs of `s` bases
            // in one fragment are the anchors.
            let (from, to) = (d.max(0), (d + length as i64).min(bases));
            if from >= to {
                continue;
            }
            // The last fragment starting at or before `from` (the diagonals of a read of a
            // transcriptome lie far apart, past many fragments: a search, not a walk).
            if at + 1 < count && self.fragment(at + 1).0 as i64 <= from {
                at = self.fragment_at(from as u64);
            }
            let (start, len, record, offset) = self.fragment(at);
            if start as i64 <= from && to <= (start + len) as i64 {
                // One fragment holds the read's span, so the window located (inside it)
                // is an exact run of `s` bases there.
                out.push((record, offset as i64 + d - start as i64));
                if let Some(promise) = promise.as_deref_mut() {
                    let codes = &mut codes[..(to - from) as usize];
                    self.decode(from as u64, codes);
                    let (mut run, mut best) = (0i32, 0i32);
                    for (&a, &b) in pattern[(from - d) as usize..].iter().zip(codes.iter()) {
                        run = (run + substitution(a, b)).max(0);
                        best = best.max(run);
                    }
                    promise.push(best);
                }
                continue;
            }
            let mut f = at;
            while f < count {
                let (start, len, record, offset) = self.fragment(f);
                if start as i64 >= to {
                    break;
                }
                let diagonal = offset as i64 + d - start as i64;
                if self.window_run(pattern, (start, len, offset), diagonal, mismatches) >= s {
                    out.push((record, diagonal));
                    if let Some(promise) = promise.as_deref_mut() {
                        promise.push(i32::MIN);
                    }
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

    /// [`Index::exact_runs`] with at most `mismatches` (0 or 1) substitutions: every diagonal
    /// on which `query` agrees with the forward strand of one record, within one fragment, on
    /// a stretch of at least `s` bases that differs from it at no more than `mismatches`
    /// positions (a query letter other than `ACGT` differs from every base). Sorted and
    /// distinct. Found by backtracking on the FM-index (`Index::mismatch_anchors`). The
    /// thermodynamic recall seeds with it (`thermo.md` 12.4).
    pub fn mismatch_runs(&self, query: &[u8], s: usize, mismatches: usize) -> Vec<(u32, i64)> {
        assert!(mismatches <= 1, "at most one substitution in a seed");
        if mismatches == 0 {
            return self.exact_runs(query, s);
        }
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
        self.mismatch_anchors(&pattern, s, &mut out);
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The text positions of `rows` (sorted, distinct): [`Index::locate`], with a shortcut
    /// for reads of repeats. A row is walked to the left (`LF`) until a sampled row, or
    /// until it reaches another of `rows` (after the first step: any of them, found by a
    /// merge; after later steps: one in `intervals`, the rows of the windows with at least
    /// [`LINKED_ROWS`] occurrences), whose position plus the steps taken is its own. In a
    /// run of `A` of the text, each occurrence of a window of `A` is one step from the next,
    /// so the run is walked once, not once per occurrence. The positions are those of
    /// [`Index::locate`]: a link goes to a smaller position, so the links end. The walks are
    /// interleaved, and the memory of each next step prefetched, so that their memory
    /// accesses overlap.
    pub(crate) fn locate_linked(
        &self,
        fm: &Fm,
        rows: &[u64],
        intervals: &[(u64, u64)],
    ) -> Vec<u64> {
        const LANES: usize = 32;
        const UNKNOWN: u64 = u64::MAX;
        let rate = u64::from(self.info().sa_rate);
        let samples = self.samples();
        let mut intervals: Vec<(u64, u64)> = intervals.to_vec();
        intervals.sort_unstable();
        intervals.dedup();
        // Per interval, the slice of `rows` inside it.
        let slices: Vec<(u64, u64, usize, usize)> = intervals
            .iter()
            .map(|&(lo, hi)| {
                let a = rows.partition_point(|r| *r < lo);
                let b = rows.partition_point(|r| *r < hi);
                (lo, hi, a, b)
            })
            .filter(|s| s.2 < s.3)
            .collect();
        let (low, high) = (
            slices.first().map_or(u64::MAX, |s| s.0),
            slices.last().map_or(0, |s| s.1),
        );
        // The index in `rows` of a row of an interval, if it is one of them.
        let member = |row: u64| -> Option<usize> {
            if row < low || row >= high {
                return None;
            }
            let k = slices.partition_point(|s| s.1 <= row);
            let &(lo, _, a, b) = slices.get(k)?;
            if row < lo {
                return None;
            }
            let at = a + rows[a..b].partition_point(|r| *r < row);
            (at < b && rows[at] == row).then_some(at)
        };
        let mut positions = vec![UNKNOWN; rows.len()];
        // Per row whose walk ended on another of `rows`: (that row, the steps taken).
        let mut links: Vec<(usize, u64)> = Vec::new();
        // The first step of every row, in order: the rows preceded by one base step to rows
        // in increasing order, so those that land on `rows` are found by a merge.
        let mut by_base: [Vec<(u64, usize)>; 4] = Default::default();
        for (i, &row) in rows.iter().enumerate() {
            if row.is_multiple_of(rate) {
                positions[i] = u64::from(samples[(row / rate) as usize]);
            } else if let Some(prior) = fm.step(row) {
                by_base[fm.symbol(row)].push((prior, i));
            } else {
                positions[i] = 0;
            }
        }
        // Walks still to do: (row, steps, index).
        let mut walks: Vec<(u64, u64, usize)> = Vec::new();
        for list in &by_base {
            let mut u = 0usize;
            for &(prior, i) in list {
                while u < rows.len() && rows[u] < prior {
                    u += 1;
                }
                if u < rows.len() && rows[u] == prior {
                    if links.is_empty() {
                        links = vec![(usize::MAX, 0); rows.len()];
                    }
                    links[i] = (u, 1);
                } else {
                    walks.push((prior, 1, i));
                }
            }
        }
        let mut lane_row = [0u64; LANES];
        let mut lane_steps = [0u64; LANES];
        let mut lane_index = [0usize; LANES];
        let mut active = [false; LANES];
        let (mut next, mut busy) = (0usize, 0usize);
        loop {
            for l in 0..LANES {
                if !active[l] && next < walks.len() {
                    (lane_row[l], lane_steps[l], lane_index[l]) = walks[next];
                    touch(fm, samples, rate, lane_row[l]);
                    active[l] = true;
                    next += 1;
                    busy += 1;
                }
            }
            if busy == 0 {
                break;
            }
            for l in 0..LANES {
                if !active[l] {
                    continue;
                }
                let row = lane_row[l];
                let i = lane_index[l];
                if row.is_multiple_of(rate) {
                    positions[i] = u64::from(samples[(row / rate) as usize]) + lane_steps[l];
                } else if let Some(prior) = fm.step(row) {
                    lane_row[l] = prior;
                    lane_steps[l] += 1;
                    let Some(k) = member(prior) else {
                        touch(fm, samples, rate, prior);
                        continue;
                    };
                    if links.is_empty() {
                        links = vec![(usize::MAX, 0); rows.len()];
                    }
                    links[i] = (k, lane_steps[l]);
                } else {
                    positions[i] = lane_steps[l];
                }
                active[l] = false;
                busy -= 1;
            }
        }
        // Follow the links to a located row and fill the path back.
        let mut path: Vec<usize> = Vec::new();
        for start in 0..links.len() {
            let mut at = start;
            while positions[at] == UNKNOWN {
                path.push(at);
                at = links[at].0;
            }
            let mut position = positions[at];
            while let Some(p) = path.pop() {
                position += links[p].1;
                positions[p] = position;
            }
        }
        positions
    }

    /// The longest exact run of `pattern` on a diagonal within one fragment.
    /// The longest stretch of `pattern` on `diagonal` inside one fragment with at most
    /// `mismatches` differing bases (the longest exact run for 0).
    fn window_run(
        &self,
        pattern: &[u8],
        fragment: (u64, u64, u64),
        diagonal: i64,
        mismatches: usize,
    ) -> usize {
        let (start, len, offset) = fragment;
        let from = (offset as i64 - diagonal).max(0) as usize;
        let to = ((offset + len) as i64 - diagonal).clamp(0, pattern.len() as i64) as usize;
        if from >= to {
            return 0;
        }
        let differs: Vec<bool> = (from..to)
            .map(|i| {
                let at = start as i64 + (diagonal + i as i64 - offset as i64);
                pattern[i] != self.base(at as u64)
            })
            .collect();
        let (mut left, mut count, mut longest) = (0usize, 0usize, 0usize);
        for (right, &d) in differs.iter().enumerate() {
            count += usize::from(d);
            while count > mismatches {
                count -= usize::from(differs[left]);
                left += 1;
            }
            longest = longest.max(right + 1 - left);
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
        let complement: Vec<u8> = read
            .iter()
            .rev()
            .map(|c| if *c == N { N } else { 3 - c })
            .collect();
        let patterns: [&[u8]; 2] = [read, &complement];
        let cap = options.max_loci.unwrap_or(usize::MAX);
        let mut scratch = Scratch::default();
        let hits = |groups: &[Group], found: Vec<(usize, Aln)>| -> Vec<LocalHit> {
            found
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
        };
        if let (Anchors::Index, LocalSearch::Budgeted { .. }) = (how, options.search) {
            let (groups, found) = self.budgeted(patterns, strands, s, options, min, &mut scratch);
            return hits(&groups, found);
        }
        // A read of repeats with a cap: first the search with the longer seed (spec, "The
        // cap"); its loci when there are enough.
        if how == Anchors::Index && cap < usize::MAX {
            let (seeds, beyond) = self.capped_seeds(patterns, strands, s, cap);
            let mut last = None;
            for seed in seeds {
                let groups = self.groups(
                    patterns,
                    strands,
                    how,
                    (seed, false),
                    band(length),
                    &[],
                    &[],
                );
                let found = loci(patterns, &groups, min, cap, &mut scratch, None);
                if found.len() >= cap {
                    return hits(&groups, found);
                }
                last = Some((groups, found));
            }
            if beyond {
                return last.map_or_else(Vec::new, |(groups, found)| hits(&groups, found));
            }
        }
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
        let groups = self.groups(
            patterns,
            strands,
            how,
            (s, options.one_mismatch),
            band(length),
            &one_mismatch,
            &records,
        );
        let found = loci(patterns, &groups, min, cap, &mut scratch, None);
        hits(&groups, found)
    }

    /// The bands of a search: per strand and record, the anchors of seed length `seed.0`
    /// (with `seed.1`, also the whole-read placements with one mismatch: `one_mismatch` for
    /// [`Anchors::Index`]) merged into bands of `g` diagonals on each side. `records` holds
    /// the records for the other kinds of anchors.
    #[allow(clippy::too_many_arguments)]
    fn groups(
        &self,
        patterns: [&[u8]; 2],
        strands: Strands,
        how: Anchors,
        seed: (usize, bool),
        g: i64,
        one_mismatch: &[crate::search::Hit],
        records: &[Vec<u8>],
    ) -> Vec<Group> {
        let (s, with_one_mismatch) = seed;
        let length = patterns[0].len();
        let mut groups: Vec<Group> = Vec::new();
        for (pattern, forward) in [(patterns[0], true), (patterns[1], false)] {
            if !strands.wants(forward) {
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
                        let diagonals = scan_anchors(pattern, codes, s, with_one_mismatch);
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
                    let mut reference =
                        Vec::with_capacity((hi + length as i64 - from) as usize + PAD);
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
                        components.push(Component::new(lo, hi, from, reference));
                    }
                }
                groups.push(Group {
                    record,
                    forward,
                    components,
                });
            }
        }
        groups
    }

    /// The loci of a read with [`LocalSearch::Budgeted`] (spec, section 6): the greedy loci of
    /// the bands of the seeds; when they are fewer than the cap and some offsets of the read
    /// are repeats, those of the bands of the seeds and of the occurrences sampled from the
    /// repeats.
    fn budgeted(
        &self,
        patterns: [&[u8]; 2],
        strands: Strands,
        s: usize,
        options: &LocalOptions,
        min: i32,
        scratch: &mut Scratch,
    ) -> (Vec<Group>, Vec<(usize, Aln)>) {
        let LocalSearch::Budgeted {
            per_seed,
            longest,
            sampled,
            interval,
        } = options.search
        else {
            unreachable!("a budgeted search")
        };
        let cap = options.max_loci.unwrap_or(usize::MAX);
        let mut anchors: [Vec<(u32, i64)>; 2] = Default::default();
        let mut promises: [Vec<i32>; 2] = Default::default();
        let mut frequent: Vec<(usize, Frequent)> = Vec::new();
        for (k, forward) in [(0, true), (1, false)] {
            if !strands.wants(forward) {
                continue;
            }
            let plan = self.budget_plan(patterns[k], s, per_seed, longest.max(s), interval);
            self.anchors_of_rows(
                patterns[k],
                s,
                0,
                plan.rows,
                &plan.intervals,
                &mut anchors[k],
                Some(&mut promises[k]),
            );
            frequent.extend(plan.frequent.into_iter().map(|f| (k, f)));
        }
        let groups = |anchors: &[Vec<(u32, i64)>; 2], promises: &[Vec<i32>; 2]| {
            self.budget_groups(patterns, anchors, promises, min)
        };
        let mut seeded = groups(&anchors, &promises);
        let mut memo = Memo::new();
        let (known, good) = select(self, patterns, &mut seeded, min, cap, scratch, &mut memo);
        if good >= cap || frequent.is_empty() || sampled == 0 {
            let found = loci(patterns, &seeded, min, cap, scratch, Some(known));
            return (seeded, found);
        }
        // The repeats: the longest windows first, then the forward strand, the offset; per
        // window its rows in order, but those of its seed (located above) and those preceded
        // by the read base before the window (the window one base longer occurs there).
        frequent.sort_by_key(|(k, f)| (std::cmp::Reverse(f.length), *k, f.p));
        let fm = self.forward();
        let mut rows: [Vec<(u64, usize)>; 2] = Default::default();
        let (mut taken, mut examined) = (0u64, 0u64);
        'windows: for (k, f) in &frequent {
            let before = if f.p > 0 {
                patterns[*k][f.p - 1] as usize
            } else {
                N as usize
            };
            for row in f.lo..f.lo + f.size {
                if f.seed.0 <= row && row < f.seed.1 {
                    continue;
                }
                if examined == BUDGET_EXAMINED * sampled {
                    break 'windows;
                }
                examined += 1;
                if row == fm.primary || fm.symbol(row) != before {
                    rows[*k].push((row, f.p));
                    taken += 1;
                    if taken == sampled {
                        break 'windows;
                    }
                }
            }
        }
        if taken == 0 {
            let found = loci(patterns, &seeded, min, cap, scratch, Some(known));
            return (seeded, found);
        }
        for (k, rows) in rows.into_iter().enumerate() {
            self.anchors_of_rows(
                patterns[k],
                s,
                0,
                rows,
                &[],
                &mut anchors[k],
                Some(&mut promises[k]),
            );
        }
        let mut all = groups(&anchors, &promises);
        let (known, _) = select(self, patterns, &mut all, min, cap, scratch, &mut memo);
        let found = loci(patterns, &all, min, cap, scratch, Some(known));
        (all, found)
    }

    /// The bands of a budgeted search (spec, section 6): per anchor `d` (record, diagonal),
    /// `u` the best score of an ungapped local alignment of the read on it, and the band
    /// `[d - w, d + w]` with `w` the most gap bases of an alignment of the read scoring at
    /// least `max(u, min)` (at most [`band`]); the bands of a record and strand that touch
    /// are merged, keeping the highest `u` ([`Component::promise`]).
    fn budget_groups(
        &self,
        patterns: [&[u8]; 2],
        anchors: &[Vec<(u32, i64)>; 2],
        promises: &[Vec<i32>; 2],
        min: i32,
    ) -> Vec<Group> {
        let length = patterns[0].len() as i64;
        let reach = |score: i32| {
            (2 * length - i64::from(score) - i64::from(GAP_OPEN)).max(0) / i64::from(GAP_EXTEND)
        };
        let mut groups: Vec<Group> = Vec::new();
        let mut codes: Vec<u8> = Vec::new();
        for (k, anchors) in anchors.iter().enumerate() {
            let pattern = patterns[k];
            let mut anchors: Vec<(u32, i64, i32)> = anchors
                .iter()
                .zip(&promises[k])
                .map(|(a, u)| (a.0, a.1, *u))
                .collect();
            anchors.sort_unstable();
            anchors.dedup_by_key(|a| (a.0, a.1));
            for chunk in anchors.chunk_by(|a, b| a.0 == b.0) {
                let record = chunk[0].0;
                let mut spans: Vec<(i64, i64, i32)> = Vec::with_capacity(chunk.len());
                for &(_, d, mut u) in chunk {
                    if u == i32::MIN {
                        // Across fragments: from the record, gaps as `N`.
                        let from = d.max(0);
                        let to = self.window(
                            record,
                            from as u64,
                            (d + length).max(0) as u64,
                            &mut codes,
                        );
                        let (mut run, mut best) = (0i32, 0i32);
                        for (x, &b) in codes
                            .iter()
                            .enumerate()
                            .take((to as i64 - from).max(0) as usize)
                        {
                            run = (run + substitution(pattern[(from - d) as usize + x], b)).max(0);
                            best = best.max(run);
                        }
                        u = best;
                    }
                    let w = reach(u.max(min));
                    spans.push((d - w, d + w, u));
                }
                spans.sort_unstable();
                let mut merged: Vec<(i64, i64, i32)> = Vec::new();
                for (lo, hi, u) in spans {
                    match merged.last_mut() {
                        Some(m) if lo <= m.1 + 1 => {
                            m.1 = m.1.max(hi);
                            m.2 = m.2.max(u);
                        }
                        _ => merged.push((lo, hi, u)),
                    }
                }
                let mut components = Vec::with_capacity(merged.len());
                for (lo, hi, u) in merged {
                    let from = lo.max(0);
                    if hi + length <= from {
                        continue;
                    }
                    // The reference is read when the band is scored ([`Index::select`]).
                    components.push(Component {
                        lo,
                        hi,
                        c0: from,
                        reference: Vec::new(),
                        promise: u,
                    });
                }
                groups.push(Group {
                    record,
                    forward: k == 0,
                    components,
                });
            }
        }
        groups
    }

    /// The seeds of `pattern` for [`LocalSearch::Budgeted`]: per offset `p` multiple of
    /// `interval`, the shortest window `[p, e)` of `s` to `longest` bases without `N` that
    /// occurs at most `per_seed` times. Its rows are located but those preceded by the
    /// `interval` read bases before the window when offset `p - interval` has a seed: that
    /// seed is a prefix of `[p - interval, e)` (the end of the seeds never decreases with the
    /// offset: a window that occurs at most `per_seed` times occurs at most as often one base
    /// longer), so that occurrence is located from `p - interval` or, recursively, before, on
    /// the same diagonal. The offsets whose window of `s` bases occurs more often are listed
    /// with their longest window that does (`frequent`).
    ///
    /// The end of a seed is found by matching windows backwards: the end of the seed before
    /// first (most offsets of a read of unique sequence stop there), then the longest window,
    /// then by halving.
    fn budget_plan(
        &self,
        pattern: &[u8],
        s: usize,
        per_seed: u64,
        longest: usize,
        interval: usize,
    ) -> Plan {
        let length = pattern.len();
        let mut plan = Plan::default();
        if s == 0 || s > length {
            return plan;
        }
        let fm = self.forward();
        let rows = self.info().bases + 1;
        // The suffix-array interval (lo, size) of the window `[p, e)`.
        let search = |p: usize, e: usize| -> (u64, u64) {
            let (mut lo, mut size) = (0u64, rows);
            for &c in pattern[p..e].iter().rev() {
                let c = c as usize;
                let (from, to) = (fm.occ(lo)[c], fm.occ(lo + size)[c]);
                lo = fm.first[c] + from;
                size = to - from;
                if size == 0 {
                    break;
                }
            }
            (lo, size)
        };
        // The first `N` at or after each offset.
        let mut clear = vec![length; length + 1];
        for p in (0..length).rev() {
            clear[p] = if pattern[p] == N { p } else { clear[p + 1] };
        }
        let interval = interval.max(1);
        // The end of the seed of the offset before (0: it has none).
        let mut floor = 0usize;
        let mut previous_seeded = false;
        for p in (0..=length - s).step_by(interval) {
            let limit = (p + longest).min(clear[p]);
            if p + s > limit {
                // An `N` in the first `s` bases: no seed, and no window to sample.
                floor = 0;
                previous_seeded = false;
                continue;
            }
            let first = floor.max(p + s).min(limit);
            // The seed (lo, size, end), and the longest window tried that occurs too often.
            let mut seed: Option<(u64, u64, usize)> = None;
            let mut too_often: Option<(u64, u64, usize)> = None;
            let r = search(p, first);
            if r.1 <= per_seed {
                seed = Some((r.0, r.1, first));
            } else {
                too_often = Some((r.0, r.1, first));
                if first < limit {
                    let r = search(p, limit);
                    if r.1 > per_seed {
                        too_often = Some((r.0, r.1, limit));
                    } else {
                        let (mut fails, mut works, mut best) = (first, limit, r);
                        while works - fails > 1 {
                            let mid = (fails + works) / 2;
                            let r = search(p, mid);
                            if r.1 <= per_seed {
                                (works, best) = (mid, r);
                            } else {
                                fails = mid;
                                too_often = Some((r.0, r.1, mid));
                            }
                        }
                        seed = Some((best.0, best.1, works));
                    }
                }
            }
            if let Some((lo, size, end)) = seed {
                // Skip the occurrences that the seed of `p - interval` reaches.
                let skip = previous_seeded && p >= interval;
                for row in lo..lo + size {
                    if !(skip && preceded(&fm, row, &pattern[p - interval..p])) {
                        plan.rows.push((row, p));
                    }
                }
                if size >= LINKED_ROWS {
                    plan.intervals.push((lo, lo + size));
                }
                floor = end;
                previous_seeded = true;
                if end > p + s {
                    // A repeat: its longest window that occurs too often.
                    let (lo, size) = match too_often {
                        Some((lo, size, e)) if e + 1 == end => (lo, size),
                        _ => search(p, end - 1),
                    };
                    plan.frequent.push(Frequent {
                        p,
                        length: end - 1 - p,
                        lo,
                        size,
                        seed: (seed.map_or(0, |s| s.0), seed.map_or(0, |s| s.0 + s.1)),
                    });
                }
            } else {
                floor = 0;
                previous_seeded = false;
                let (lo, size, end) = too_often.expect("a window tried");
                plan.frequent.push(Frequent {
                    p,
                    length: end - p,
                    lo,
                    size,
                    seed: (0, 0),
                });
            }
        }
        plan
    }

    /// The seed lengths of the searches of a read with a cap of `cap` loci tried before the
    /// full one (spec, "The cap"): for the budgets `b = CAPPED_OCCURRENCES * cap * 8^i`
    /// below the number of occurrences of the seeds of `s`, the shortest `k > s` whose seeds
    /// the search locates at most `b` times (the read length when none), longest first.
    fn capped_seeds(
        &self,
        patterns: [&[u8]; 2],
        strands: Strands,
        s: usize,
        cap: usize,
    ) -> (Vec<usize>, bool) {
        let length = patterns[0].len();
        let mut occurrences = vec![0u64; length + 2];
        // First the seeds of `s` bases alone: most reads stop there.
        for (pattern, forward) in [(patterns[0], true), (patterns[1], false)] {
            if strands.wants(forward) {
                self.seed_occurrences(pattern, s, s + 1, &mut occurrences);
            }
        }
        if occurrences[s] <= CAPPED_OCCURRENCES.saturating_mul(cap as u64) {
            return (Vec::new(), false);
        }
        occurrences.fill(0);
        for (pattern, forward) in [(patterns[0], true), (patterns[1], false)] {
            if strands.wants(forward) {
                self.seed_occurrences(pattern, s, length, &mut occurrences);
            }
        }
        let mut seeds: Vec<usize> = Vec::new();
        let mut budget = CAPPED_OCCURRENCES.saturating_mul(cap as u64);
        let mut round = 0u32;
        while budget < occurrences[s] {
            let k = (s..=length)
                .find(|k| occurrences[*k] <= budget)
                .unwrap_or(length);
            if seeds.last() != Some(&k) {
                seeds.push(k);
            }
            if round == CAPPED_ROUNDS {
                return (seeds, true);
            }
            round += 1;
            budget = budget.saturating_mul(CAPPED_GROWTH);
        }
        (seeds, false)
    }

    /// Adds to `out[k]`, for every seed length `k >= s`, the number of occurrences
    /// [`Index::run_anchors`] locates for `pattern` with seeds of `k` bases: per window, the
    /// occurrences not preceded by the read base before it.
    fn seed_occurrences(&self, pattern: &[u8], s: usize, longest: usize, out: &mut [u64]) {
        let fm = self.forward();
        let rows = self.info().bases + 1;
        let mut sizes: Vec<u64> = Vec::with_capacity(pattern.len() + 2);
        for end in s..=pattern.len() {
            // Sizes of the windows ending at `end`, by length up to `longest`.
            sizes.clear();
            sizes.push(rows);
            let (mut lo, mut size) = (0u64, rows);
            let mut whole = true;
            for &c in pattern[..end].iter().rev() {
                if sizes.len() > longest {
                    whole = false;
                    break;
                }
                if c == N {
                    break;
                }
                let c = c as usize;
                let (from, to) = (fm.occ(lo)[c], fm.occ(lo + size)[c]);
                lo = fm.first[c] + from;
                size = to - from;
                if size == 0 {
                    break;
                }
                sizes.push(size);
            }
            if whole {
                sizes.push(0);
            }
            for k in s..sizes.len().saturating_sub(1) {
                out[k] += sizes[k] - sizes[k + 1];
            }
        }
    }
}

/// The suffix of `row` is preceded in the text by `bases` (walked to the left by `LF`).
fn preceded(fm: &Fm, row: u64, bases: &[u8]) -> bool {
    let mut row = row;
    for (x, &b) in bases.iter().rev().enumerate() {
        if row == fm.primary || fm.symbol(row) != b as usize {
            return false;
        }
        if x + 1 < bases.len() {
            row = fm.step(row).expect("not the primary row");
        }
    }
    true
}

/// The occurrences [`Index::budget_plan`] chooses for one strand of a read.
#[derive(Default)]
struct Plan {
    /// Rows to locate, with the read offset of their window.
    rows: Vec<(u64, usize)>,
    /// The intervals of the seeds of at least [`LINKED_ROWS`] rows.
    intervals: Vec<(u64, u64)>,
    frequent: Vec<Frequent>,
}

/// An offset of a read whose window of `s` bases occurs more often than a seed may: its
/// longest such window, `length` bases, and its rows `[lo, lo + size)`; `seed` holds the rows
/// of its seed (inside them, located already), empty when it has none.
struct Frequent {
    p: usize,
    length: usize,
    lo: u64,
    size: u64,
    seed: (u64, u64),
}

/// `search: budgeted`: rows of repeats examined per occurrence sampled, at most.
const BUDGET_EXAMINED: u64 = 4;

/// `search: budgeted`: bands in a row that do not qualify after which no more are scored.
pub const BUDGET_FAILURES: u64 = 20;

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
        Component::new(lo, hi, 0, reference.to_vec())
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
            let c = Component::new(lo, hi, c0, reference[c0 as usize..].to_vec());
            let w_lo = c0 + (next() % 10) as i64;
            let w_hi = w_lo + (next() % 120) as i64;
            let fast = band_score(&read, &c, w_lo, w_hi, &mut scratch);
            let slow = band_dp::<true>(&read, &c, w_lo, w_hi, (c.lo, c.hi), &mut scratch);
            assert_eq!(fast, slow, "case {case}");
            let bound = band_bound(&read, &c, w_lo, w_hi, &mut scratch);
            assert!(bound >= fast.map_or(0, |f| f.0), "case {case}");
        }
    }

    /// The bound of the chains is at least the score, in 8 and in 16 bits, and is often
    /// below the least score where the band holds none.
    #[test]
    fn the_bound_is_above_the_score() {
        let mut state = 0x005e_edb0u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as usize
        };
        let mut scratch = Scratch::default();
        let (mut pruned, mut empty) = (0, 0);
        for case in 0..3000 {
            let m = 20 + next() % 200;
            let n = m + next() % 300;
            let reference: Vec<u8> = (0..n)
                .map(|_| {
                    if next() % 40 == 0 {
                        N
                    } else {
                        (next() % 4) as u8
                    }
                })
                .collect();
            let read: Vec<u8> = if case % 4 == 0 {
                (0..m).map(|_| (next() % 4) as u8).collect()
            } else {
                // A piece of the reference with substitutions, gaps of 1 to 6, `N`.
                let at = next() % (n - m + 1);
                let mut r: Vec<u8> = reference[at..at + m].to_vec();
                for _ in 0..next() % 12 {
                    let at = next() % r.len();
                    match next() % 4 {
                        0 => r[at] = (next() % 5) as u8,
                        1 => {
                            let k = (1 + next() % 6).min(r.len() - at);
                            if r.len() > k + 5 {
                                r.drain(at..at + k);
                            }
                        }
                        2 => {
                            for _ in 0..1 + next() % 6 {
                                r.insert(at, (next() % 4) as u8);
                            }
                        }
                        _ => r[at] = (r[at] + 1) % 4,
                    }
                }
                r
            };
            let g = band(read.len()).min(60);
            let d = (next() % n) as i64 - read.len() as i64 / 2;
            let (lo, hi) = (d - g, d + g + (next() % 20) as i64);
            let c0 = lo.max(0).min(n as i64 - 1);
            let c = Component::new(lo, hi, c0, reference[c0 as usize..].to_vec());
            let w_lo = c0 + (next() % 5) as i64;
            let w_hi = w_lo + (next() % (n + 50)) as i64;
            let fast = band_score(&read, &c, w_lo, w_hi, &mut scratch).map_or(0, |f| f.0);
            let bound = band_bound(&read, &c, w_lo, w_hi, &mut scratch);
            assert!(bound >= fast, "case {case}: {bound} < {fast}");
            if fast < min_score(read.len()) {
                empty += 1;
                pruned += usize::from(bound < min_score(read.len()));
            }
        }
        assert!(pruned * 2 > empty, "{pruned} of {empty}");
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
            None,
        );
        let spans: Vec<(i64, i64, i32)> = found
            .iter()
            .map(|(_, a)| (a.start, a.end, a.score))
            .collect();
        assert_eq!(spans, [(0, 30, 60), (60, 90, 60), (30, 60, 52)]);
    }
}
