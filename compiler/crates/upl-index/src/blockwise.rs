//! The transform and the suffix-array samples of a text built in parts, in bounded memory
//! (the blockwise suffix sorting of Kärkkäinen, 2007, as `bowtie-build` does it).
//!
//! The suffixes are split by their first `k` bases into rounds (a range of `k`-mers each,
//! the text padded with `A` past its end, which keeps the order). A round is collected by
//! all threads scanning the text, each position dropped into its `k`-mer's bucket; the
//! buckets are sorted by the threads, piece by piece, and the rows streamed out in order:
//! the transform as rank blocks, the samples, the row of `$`. A round holds 16 bytes per
//! suffix while it is sorted.
//!
//! A bucket is sorted by its 32-base words: sort by the word at depth 0, then each run of
//! equal words by the word at depth 32, and so on, up to a depth of at least `v` bases. Runs
//! still equal there are ordered by a difference cover sample (period `v = r^2`, the
//! members `0..r` and the multiples of `r`): for any two positions `i`, `j` there is a
//! `delta < v` such that `i + delta` and `j + delta` are both sampled, and two suffixes equal
//! over `v` bases are in the order of the suffixes `delta` further. The ranks of the sampled
//! suffixes come from the suffix array (libsais, 32-bit integer alphabet) of the string of
//! the names of their `v`-base windows, chained by residue: about `2 / r` of the text, 4
//! bytes each kept (8 while it is built).
//!
//! The output is the transform any suffix sort gives: the same bytes as libsais.

use crate::fm::{BLOCK_ROWS, BLOCK_WORDS};
use std::io::Write;
use std::sync::atomic::{AtomicI32, AtomicU32, AtomicUsize, Ordering as Atomic};
use std::sync::Mutex;

const LOW: u64 = 0x5555_5555_5555_5555;

/// The 32 bases of a word read first-in-lowest-bits, reordered first-in-highest-bits (the
/// order in which words compare like the strings).
#[inline]
fn msb_first(x: u64) -> u64 {
    let r = x.reverse_bits();
    ((r >> 1) & LOW) | ((r & LOW) << 1)
}

/// A text of 2-bit bases, base `i` at bits `2 (i % 32)` of word `i / 32`, zero past the end
/// and at least two words past the last base.
#[derive(Clone, Copy)]
pub(crate) struct Text<'a> {
    pub words: &'a [u64],
    pub n: u64,
}

impl Text<'_> {
    #[inline]
    pub fn base(&self, p: u64) -> u8 {
        ((self.words[(p / 32) as usize] >> (2 * (p % 32))) & 3) as u8
    }

    /// The 32 bases from `p <= n`, first base in the highest bits, `A` past the end.
    #[inline]
    pub fn word(&self, p: u64) -> u64 {
        let w = (p / 32) as usize;
        let s = 2 * (p % 32);
        let lo = self.words[w] >> s;
        let x = if s == 0 {
            lo
        } else {
            lo | self.words[w + 1] << (64 - s)
        };
        msb_first(x)
    }

    /// Calls `f(p, word(p) >> shift)` for `p` in `from..to` (`shift` at least 0: up to 32
    /// bases), a text word at a time.
    #[inline]
    fn prefixes(&self, from: u64, to: u64, shift: u32, mut f: impl FnMut(u64, u64)) {
        let mut p = from;
        while p < to {
            let w = (p / 32) as usize;
            let (x0, x1) = (msb_first(self.words[w]), msb_first(self.words[w + 1]));
            let end = ((w as u64 + 1) * 32).min(to);
            for q in p..end {
                let j = 2 * (q % 32);
                let x = if j == 0 { x0 } else { x0 << j | x1 >> (64 - j) };
                f(q, x >> shift);
            }
            p = end;
        }
    }
}

/// The words of the reversed text, with the two words of padding.
pub(crate) fn reversed(text: Text) -> Vec<u64> {
    let full = text.n.div_ceil(32) as usize;
    let mut out = vec![0u64; full + 2];
    for (w, slot) in out[..full].iter_mut().enumerate() {
        // Word `w` of the reversed text: the bases `[end - count, end)`, last one first.
        let end = text.n - 32 * w as u64;
        let start = end.saturating_sub(32);
        let count = end - start;
        let word = (start / 32) as usize;
        let s = 2 * (start % 32);
        let mut x = text.words[word] >> s;
        if s > 0 {
            x |= text.words[word + 1] << (64 - s);
        }
        if count < 32 {
            x &= (1u64 << (2 * count)) - 1;
        }
        *slot = msb_first(x) >> (2 * (32 - count));
    }
    out
}

/// The sampled positions of a difference cover and, once built, the ranks of their suffixes.
pub(crate) struct Cover {
    v: u64,
    members: Vec<u64>,
    /// Index in `members` of each residue modulo `v`, `u32::MAX` for the others.
    index_of: Vec<u32>,
    /// For each difference `d` modulo `v`, a member `x` with `x + d` a member too.
    x_of: Vec<u32>,
    /// The first entry of the chain of each member in the string of names.
    starts: Vec<u64>,
    /// The rank among the sampled suffixes, by index in the string of names.
    ranks: Vec<u32>,
}

impl Cover {
    pub fn new(r: u64, n: u64) -> Cover {
        let r = r.max(1);
        let v = r * r;
        let mut members: Vec<u64> = (0..r).chain((1..r).map(|i| i * r)).collect();
        members.sort_unstable();
        members.dedup();
        let mut index_of = vec![u32::MAX; v as usize];
        for (i, m) in members.iter().enumerate() {
            index_of[*m as usize] = i as u32;
        }
        let mut x_of = vec![u32::MAX; v as usize];
        for x in &members {
            for y in &members {
                let d = ((y + v - x) % v) as usize;
                if x_of[d] == u32::MAX {
                    x_of[d] = *x as u32;
                }
            }
        }
        debug_assert!(x_of.iter().all(|x| *x != u32::MAX), "a difference cover");
        let mut starts = Vec::with_capacity(members.len());
        let mut total = 0;
        for m in &members {
            starts.push(total);
            total += if *m < n { (n - 1 - m) / v + 1 } else { 0 };
        }
        Cover {
            v,
            members,
            index_of,
            x_of,
            starts,
            ranks: Vec::new(),
        }
    }

    /// The number of sampled positions of a text of `n` bases.
    pub fn len(&self, n: u64) -> u64 {
        self.members
            .iter()
            .map(|m| if *m < n { (n - 1 - m) / self.v + 1 } else { 0 })
            .sum()
    }

    #[inline]
    fn sampled(&self, p: u64) -> bool {
        self.index_of[(p % self.v) as usize] != u32::MAX
    }

    /// The index of a sampled position in the string of names.
    #[inline]
    fn slot(&self, p: u64) -> usize {
        let k = self.index_of[(p % self.v) as usize] as usize;
        (self.starts[k] + p / self.v) as usize
    }

    /// The order of the suffixes at `i` and `j`, which are equal over their first `v` bases.
    #[inline]
    fn compare(&self, i: u64, j: u64) -> std::cmp::Ordering {
        let (a, b) = (i % self.v, j % self.v);
        let x = u64::from(self.x_of[((b + self.v - a) % self.v) as usize]);
        let delta = (x + self.v - a) % self.v;
        self.ranks[self.slot(i + delta)].cmp(&self.ranks[self.slot(j + delta)])
    }
}

/// How the runs of suffixes still equal at the depth limit are left.
enum Ties<'a> {
    /// Marked in `tied` (equal to the previous one): the naming of the cover's windows.
    Mark,
    /// Ordered by the cover.
    Cover(&'a Cover),
}

struct Sorter<'a> {
    text: Text<'a>,
    /// The depth at which runs stop being split by words: a multiple of 32, at least `v`.
    limit: u64,
    ties: Ties<'a>,
}

impl Sorter<'_> {
    /// Sorts suffixes (positions in the low 32 bits of `e`) whose first `depth` bases are
    /// equal. An entry is (word at `depth`, bases left up to 32, position): a suffix that
    /// ends within the word sorts before the longer ones of the same word, as it should.
    fn sort(&self, e: &mut [u128], mut tied: Option<&mut [bool]>, depth: u64) {
        if e.len() < 2 {
            return;
        }
        let n = self.text.n;
        for x in e.iter_mut() {
            let p = u64::from(*x as u32);
            let at = p + depth;
            let left = (n - at).min(32);
            *x = u128::from(self.text.word(at)) << 64 | u128::from(left) << 32 | u128::from(p);
        }
        e.sort_unstable();
        let mut i = 0;
        while i < e.len() {
            let key = e[i] >> 32;
            let mut j = i + 1;
            while j < e.len() && e[j] >> 32 == key {
                j += 1;
            }
            // Equal entries have 32 bases left: the end of the text is in one suffix only.
            if j - i > 1 {
                let next = depth + 32;
                if next < self.limit {
                    self.sort(
                        &mut e[i..j],
                        tied.as_deref_mut().map(|t| &mut t[i..j]),
                        next,
                    );
                } else {
                    match self.ties {
                        Ties::Mark => {
                            if let Some(t) = tied.as_deref_mut() {
                                t[i + 1..j].iter_mut().for_each(|t| *t = true);
                            }
                        }
                        Ties::Cover(cover) => e[i..j].sort_unstable_by(|a, b| {
                            cover.compare(u64::from(*a as u32), u64::from(*b as u32))
                        }),
                    }
                }
            }
            i = j;
        }
    }
}

/// A range of `k`-mers whose suffixes are sorted together.
#[derive(Clone, Copy, Debug)]
struct Part {
    lo: u64,
    hi: u64,
    /// Suffixes in the part, and in the parts before it.
    size: u64,
    before: u64,
}

/// Consecutive ranges of `k`-mers with at most `cap` suffixes each (a single `k`-mer above
/// the cap makes a part alone).
fn parts(counts: &[AtomicU32], cap: u64) -> Vec<Part> {
    let mut out = Vec::new();
    let mut part = Part {
        lo: 0,
        hi: 0,
        size: 0,
        before: 0,
    };
    for (km, c) in counts.iter().enumerate() {
        let c = u64::from(c.load(Atomic::Relaxed));
        if part.size > 0 && part.size + c > cap {
            part.hi = km as u64;
            out.push(part);
            part = Part {
                lo: km as u64,
                hi: 0,
                size: 0,
                before: part.before + part.size,
            };
        }
        part.size += c;
    }
    if part.size > 0 {
        part.hi = counts.len() as u64;
        out.push(part);
    }
    out
}

/// The first entry of each `k`-mer of a part, and the end.
fn buckets(counts: &[AtomicU32], part: Part) -> Vec<usize> {
    let mut starts = Vec::with_capacity((part.hi - part.lo) as usize + 1);
    let mut at = 0usize;
    starts.push(0);
    for c in &counts[part.lo as usize..part.hi as usize] {
        at += c.load(Atomic::Relaxed) as usize;
        starts.push(at);
    }
    debug_assert_eq!(at as u64, part.size);
    starts
}

/// A pointer that threads write through at distinct indices.
struct Shared(*mut u128);
// SAFETY: every write goes to an index handed out once by an atomic counter (see `round`).
unsafe impl Sync for Shared {}

/// Sorts the suffixes of a round (`k`-mers `part.lo..part.hi`) on `threads` threads. The
/// threads scan the text together (`scan(t, f)` calls `f(p, k-mer)` for its share of the
/// positions) and drop each position into its `k`-mer's bucket; the buckets are then cut
/// into pieces of whole buckets, each sorted by one thread, and `work(offset in the round,
/// piece)` turns a sorted piece into its result. The results come back in order.
fn round<T: Send>(
    part: Part,
    counts: &[AtomicU32],
    scratch: &mut Vec<u128>,
    threads: usize,
    sorter: &Sorter,
    scan: impl Fn(usize, &mut dyn FnMut(u64, u64)) + Sync,
    work: impl Fn(usize, &[u128], &[bool]) -> T + Sync,
) -> Vec<T> {
    let tied = matches!(sorter.ties, Ties::Mark);
    let starts = buckets(counts, part);
    let fill: Vec<AtomicUsize> = starts[..starts.len() - 1]
        .iter()
        .map(|s| AtomicUsize::new(*s))
        .collect();
    // One buffer for all rounds: a buffer freed and another allocated can both stay
    // resident for a while (measured on macOS).
    let e = scratch;
    e.clear();
    e.resize(part.size as usize, 0);
    let base = Shared(e.as_mut_ptr());
    std::thread::scope(|scope| {
        for t in 0..threads {
            let (base, fill, scan) = (&base, &fill, &scan);
            scope.spawn(move || {
                scan(t, &mut |p, km| {
                    if km >= part.lo && km < part.hi {
                        let i = fill[(km - part.lo) as usize].fetch_add(1, Atomic::Relaxed);
                        // SAFETY: `i` is below the end of the bucket of `km` (the counts are
                        // those of the scan), so in bounds, and handed out once.
                        unsafe { base.0.add(i).write(u128::from(p)) };
                    }
                });
            });
        }
    });
    drop(fill);
    // Pieces of whole buckets, about a quarter of a thread's share each.
    let target = (part.size as usize).div_ceil(4 * threads).max(1);
    let mut cuts = vec![0usize];
    for s in &starts[1..] {
        if s - cuts[cuts.len() - 1] >= target || *s == part.size as usize {
            cuts.push(*s);
        }
    }
    cuts.dedup();
    let mut marks = vec![false; if tied { e.len() } else { 0 }];
    let mut pieces = Vec::with_capacity(cuts.len());
    let (mut rest, mut rest_marks) = (&mut e[..], &mut marks[..]);
    for (i, w) in cuts.windows(2).enumerate() {
        let (piece, after) = rest.split_at_mut(w[1] - w[0]);
        let (piece_marks, after_marks) = if tied {
            rest_marks.split_at_mut(w[1] - w[0])
        } else {
            (&mut [][..], rest_marks)
        };
        pieces.push((i, w[0], piece, piece_marks));
        (rest, rest_marks) = (after, after_marks);
    }
    let count = pieces.len();
    let queue = Mutex::new(pieces.into_iter());
    let results: Mutex<Vec<Option<T>>> = Mutex::new((0..count).map(|_| None).collect());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let (queue, results, starts, work) = (&queue, &results, &starts, &work);
            scope.spawn(move || loop {
                let Some((i, offset, piece, marks)) = queue.lock().expect("not poisoned").next()
                else {
                    return;
                };
                // The buckets of the piece, sorted one by one.
                let first = starts.partition_point(|s| *s < offset);
                let (mut from, last) = (offset, offset + piece.len());
                for end in starts[first + 1..].iter().take_while(|s| **s <= last) {
                    let (a, b) = (from - offset, end - offset);
                    let marks = (!marks.is_empty()).then(|| &mut marks[a..b]);
                    sorter.sort(&mut piece[a..b], marks, 0);
                    from = *end;
                }
                let out = work(offset, piece, marks);
                results.lock().expect("not poisoned")[i] = Some(out);
            });
        }
    });
    results
        .into_inner()
        .expect("not poisoned")
        .into_iter()
        .map(|r| r.expect("every piece done"))
        .collect()
}

/// Streams rows of a transform into rank blocks: the bytes `fm::pack` gives.
pub(crate) struct BlockWriter<W: Write> {
    out: W,
    block: [u64; BLOCK_WORDS],
    filled: u64,
    seen: [u64; 4],
    here: [u64; 4],
}

impl<W: Write> BlockWriter<W> {
    pub fn new(out: W) -> Self {
        BlockWriter {
            out,
            block: [0; BLOCK_WORDS],
            filled: 0,
            seen: [0; 4],
            here: [0; 4],
        }
    }

    #[inline]
    pub fn push(&mut self, symbol: u8) -> std::io::Result<()> {
        self.block[2 + (self.filled / 32) as usize] |=
            u64::from(symbol) << (2 * (self.filled % 32));
        self.here[symbol as usize] += 1;
        self.filled += 1;
        if self.filled == BLOCK_ROWS {
            self.flush_block()?;
        }
        Ok(())
    }

    fn flush_block(&mut self) -> std::io::Result<()> {
        self.block[0] = self.seen[0] | self.seen[1] << 32;
        self.block[1] = self.seen[2] | self.seen[3] << 32;
        let mut bytes = [0u8; BLOCK_WORDS * 8];
        for (chunk, word) in bytes.chunks_exact_mut(8).zip(self.block) {
            chunk.copy_from_slice(&word.to_le_bytes());
        }
        self.out.write_all(&bytes)?;
        for c in 0..4 {
            self.seen[c] += self.here[c];
        }
        self.block = [0; BLOCK_WORDS];
        self.here = [0; 4];
        self.filled = 0;
        Ok(())
    }

    /// Writes the last block (also when it has no row: `rows / BLOCK_ROWS + 1` blocks).
    pub fn finish(mut self) -> std::io::Result<W> {
        self.flush_block()?;
        self.out.flush()?;
        Ok(self.out)
    }
}

/// How the work is split (the defaults come from the memory budget).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Plan {
    /// Bases of the prefixes that define the parts.
    pub k: u32,
    /// The difference cover has period `r^2`.
    pub r: u64,
    /// The most suffixes sorted at once, a round (unless a single `k`-mer has more).
    pub cap: u64,
    pub threads: usize,
}

/// The memory the plan needs besides its parts: the text, the reversed text while it is
/// made, the `k`-mer counts, the cover being built.
pub(crate) fn fixed_bytes(n: u64, k: u32, r: u64) -> u64 {
    let text = (n.div_ceil(32) + 2) * 8;
    let counts = 2 * 4 * (1u64 << (2 * k));
    let cover = Cover::new(r, 0).members.len() as u64 * n.div_ceil(r * r) * 4;
    text + counts + 2 * cover
}

impl Plan {
    /// The plan for `n` bases in about `budget` bytes on `threads` threads.
    pub fn new(n: u64, budget: u64, threads: usize) -> Plan {
        let threads = threads.max(1);
        // 4^k near n / 64, at most 4^12 (16 M counters, 64 MB each table).
        let mut k = 1;
        while k < 12 && (1u64 << (2 * (k + 1))) <= n / 64 {
            k += 1;
        }
        let r = 32;
        // Per suffix of a round: 16 bytes sorted, 1 byte of transform after, 1 byte of
        // marks while the cover is named; 20 are counted, and 512 MB besides.
        let room = budget.saturating_sub(fixed_bytes(n, k, r) + (512 << 20));
        let cap = (room / 20).max(1 << 20);
        Plan { k, r, cap, threads }
    }
}

/// The transform of a text as written by [`BlockWriter`], the samples of its suffix array
/// every `rate` rows, and the row of `$`.
pub(crate) fn transform<W: Write, S: Write>(
    text: Text,
    plan: &Plan,
    rate: u64,
    blocks: &mut BlockWriter<W>,
    mut samples: Option<&mut S>,
    scratch: &mut Vec<u128>,
) -> std::io::Result<u64> {
    let n = text.n;
    let k = u64::from(plan.k);
    let shift = (64 - 2 * k) as u32;
    let mut cover = Cover::new(plan.r, n);
    let threads = plan.threads.max(1);

    // The k-mers of all suffixes and of the sampled ones.
    let table = || (0..1usize << (2 * k)).map(|_| AtomicU32::new(0)).collect();
    let (all, sampled): (Vec<AtomicU32>, Vec<AtomicU32>) = (table(), table());
    let chunk = n.div_ceil(threads as u64).max(1);
    std::thread::scope(|scope| {
        for t in 0..threads as u64 {
            let (all, sampled, cover) = (&all, &sampled, &cover);
            scope.spawn(move || {
                text.prefixes(
                    (t * chunk).min(n),
                    ((t + 1) * chunk).min(n),
                    shift,
                    |p, km| {
                        all[km as usize].fetch_add(1, Atomic::Relaxed);
                        if cover.sampled(p) {
                            sampled[km as usize].fetch_add(1, Atomic::Relaxed);
                        }
                    },
                );
            });
        }
    });

    // The cover: name the windows of the sampled positions, part by part.
    let limit = (cover.v.max(1)).div_ceil(32) * 32;
    let m = cover.len(n) as usize;
    let names: Vec<AtomicI32> = (0..m).map(|_| AtomicI32::new(0)).collect();
    {
        let sorter = Sorter {
            text,
            limit,
            ties: Ties::Mark,
        };
        let blocks_of_v = n.div_ceil(cover.v);
        let share = blocks_of_v.div_ceil(threads as u64);
        for part in parts(&sampled, plan.cap) {
            round(
                part,
                &sampled,
                scratch,
                threads,
                &sorter,
                |t, f| {
                    let t = t as u64;
                    for q in (t * share).min(blocks_of_v)..((t + 1) * share).min(blocks_of_v) {
                        for d in &cover.members {
                            let p = q * cover.v + d;
                            if p >= n {
                                break;
                            }
                            f(p, text.word(p) >> shift);
                        }
                    }
                },
                |offset, piece, tied| {
                    let mut name = 0;
                    for (i, x) in piece.iter().enumerate() {
                        if !tied[i] {
                            name = (part.before + (offset + i) as u64 + 1) as i32;
                        }
                        names[cover.slot(u64::from(*x as u32))].store(name, Atomic::Relaxed);
                    }
                },
            );
        }
    }
    drop(sampled);
    let mut names: Vec<i32> = names.into_iter().map(AtomicI32::into_inner).collect();
    if m > 0 {
        let mut sa = vec![0i32; m];
        // SAFETY: `names` and `sa` have `m` elements (`m` < 2^31: a sixteenth of the text at
        // most), the names are in `1..=m`, alphabet `m + 1`, no extra space (`fs` 0).
        let code = unsafe {
            libsais_sys::libsais::libsais_int(
                names.as_mut_ptr(),
                sa.as_mut_ptr(),
                m as i32,
                m as i32 + 1,
                0,
            )
        };
        if code != 0 {
            return Err(std::io::Error::other(format!(
                "libsais failed (code {code})"
            )));
        }
        for (rank, slot) in sa.iter().enumerate() {
            names[*slot as usize] = rank as i32;
        }
    }
    cover.ranks = names.into_iter().map(|x| x as u32).collect();

    // The suffixes, part by part; row 0 is the empty suffix.
    let mut primary = 0;
    blocks.push(if n > 0 { text.base(n - 1) } else { 0 })?;
    if let Some(s) = samples.as_deref_mut() {
        s.write_all(&(n as u32).to_le_bytes())?;
    }
    let sorter = Sorter {
        text,
        limit,
        ties: Ties::Cover(&cover),
    };
    struct Out {
        symbols: Vec<u8>,
        samples: Vec<u32>,
        primary: Option<u64>,
    }
    let share = n.div_ceil(threads as u64);
    for part in parts(&all, plan.cap) {
        let outs = round(
            part,
            &all,
            scratch,
            threads,
            &sorter,
            |t, f| {
                let t = t as u64;
                text.prefixes((t * share).min(n), ((t + 1) * share).min(n), shift, &mut *f);
            },
            |offset, piece, _| {
                let first = 1 + part.before + offset as u64;
                let mut out = Out {
                    symbols: Vec::with_capacity(piece.len()),
                    samples: Vec::new(),
                    primary: None,
                };
                for (i, x) in piece.iter().enumerate() {
                    let p = u64::from(*x as u32);
                    let row = first + i as u64;
                    if p == 0 {
                        out.primary = Some(row);
                        out.symbols.push(0);
                    } else {
                        out.symbols.push(text.base(p - 1));
                    }
                    if row.is_multiple_of(rate) {
                        out.samples.push(p as u32);
                    }
                }
                out
            },
        );
        for out in outs {
            if let Some(p) = out.primary {
                primary = p;
            }
            for s in out.symbols {
                blocks.push(s)?;
            }
            if let Some(s) = samples.as_deref_mut() {
                for v in out.samples {
                    s.write_all(&v.to_le_bytes())?;
                }
            }
        }
    }
    Ok(primary)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn packed(codes: &[u8]) -> Vec<u64> {
        let mut w = vec![0u64; codes.len().div_ceil(32) + 2];
        for (i, c) in codes.iter().enumerate() {
            w[i / 32] |= u64::from(*c) << (2 * (i % 32));
        }
        w
    }

    #[test]
    fn words_and_reversal() {
        let mut x = 12345u64;
        for n in [0usize, 1, 5, 31, 32, 33, 63, 64, 65, 200] {
            let codes: Vec<u8> = (0..n)
                .map(|_| {
                    x = x
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    (x >> 62) as u8
                })
                .collect();
            let words = packed(&codes);
            let text = Text {
                words: &words,
                n: n as u64,
            };
            for p in 0..=n {
                let want = (0..32).fold(0u64, |acc, i| {
                    acc << 2 | u64::from(*codes.get(p + i).unwrap_or(&0))
                });
                assert_eq!(text.word(p as u64), want, "n {n} p {p}");
            }
            for shift in [0, 40, 62] {
                let from = (n as u64).min(3);
                let mut seen = from;
                text.prefixes(from, n as u64, shift, |p, x| {
                    assert_eq!((p, x), (seen, text.word(p) >> shift));
                    seen += 1;
                });
                assert_eq!(seen, (n as u64).max(from));
            }
            let mut rev = codes.clone();
            rev.reverse();
            assert_eq!(reversed(text), packed(&rev), "n {n}");
        }
    }

    #[test]
    fn covers_cover_every_difference() {
        for r in 1..12 {
            let c = Cover::new(r, 1000);
            assert!(c.x_of.iter().all(|x| *x != u32::MAX));
            assert_eq!(
                c.len(1000),
                (0..1000).filter(|p| c.sampled(*p)).count() as u64
            );
            for d in 0..c.v {
                let x = u64::from(c.x_of[d as usize]);
                assert!(c.sampled(x) && c.sampled(x + d), "r {r} d {d}");
            }
        }
    }
}
