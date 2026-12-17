//! The Burrows-Wheeler transform of a text over `ACGT` with rank counters, and the two
//! operations the search needs: extending a bidirectional interval by one base, and stepping
//! from a row to the row of the preceding text position.
//!
//! The transform of `T$` (`$` sorts first) has `n + 1` rows. It is stored in blocks of
//! [`BLOCK_ROWS`] rows, 64 bytes each (one cache line): four 32-bit counters, the number of
//! `A`, `C`, `G`, `T` in the rows before the block, then 48 bytes of 2-bit symbols. The one
//! `$` is stored as `A` and remembered by its row (`primary`). A rank query reads one block.

pub(crate) const BLOCK_ROWS: u64 = 192;
pub(crate) const BLOCK_WORDS: usize = 8;
const LOW: u64 = 0x5555_5555_5555_5555;

/// Adds the number of symbols 1, 2 and 3 among the 32 of `word` (symbol 0 is what is left).
#[inline(always)]
fn tally(word: u64, c: &mut [u32; 3]) {
    let low = word & LOW;
    let high = (word >> 1) & LOW;
    let three = (low & high).count_ones();
    c[0] += low.count_ones() - three;
    c[1] += high.count_ones() - three;
    c[2] += three;
}

/// A transform as stored: the blocks, the row of `$`, and for each base the first row of
/// the suffixes that start with it.
#[derive(Clone, Copy)]
pub(crate) struct Fm<'a> {
    pub blocks: &'a [u64],
    pub primary: u64,
    pub first: [u64; 4],
}

impl Fm<'_> {
    /// The number of `A`, `C`, `G`, `T` in rows `[0, i)`.
    #[inline]
    pub fn occ(&self, i: u64) -> [u64; 4] {
        let at = (i / BLOCK_ROWS) as usize * BLOCK_WORDS;
        let rows = (i % BLOCK_ROWS) as usize;
        let block = &self.blocks[at..at + BLOCK_WORDS];
        let mut c = [0u32; 3];
        let full = rows / 32;
        for word in &block[2..2 + full] {
            tally(*word, &mut c);
        }
        let part = rows % 32;
        if part > 0 {
            tally(block[2 + full] & ((1u64 << (2 * part)) - 1), &mut c);
        }
        let a = rows as u32 - c[0] - c[1] - c[2];
        [
            (block[0] & 0xffff_ffff) + u64::from(a) - u64::from(i > self.primary),
            (block[0] >> 32) + u64::from(c[0]),
            (block[1] & 0xffff_ffff) + u64::from(c[1]),
            (block[1] >> 32) + u64::from(c[2]),
        ]
    }

    /// The symbol of a row (0 for the row of `$`: the caller compares with `primary`).
    #[inline]
    pub fn symbol(&self, row: u64) -> usize {
        let at = (row / BLOCK_ROWS) as usize * BLOCK_WORDS;
        let rows = (row % BLOCK_ROWS) as usize;
        ((self.blocks[at + 2 + rows / 32] >> (2 * (rows % 32))) & 3) as usize
    }

    /// The row of the suffix one position to the left of the suffix of `row`; `None` when
    /// that suffix is the whole text.
    #[inline]
    pub fn step(&self, row: u64) -> Option<u64> {
        if row == self.primary {
            return None;
        }
        // The rank of the row's own symbol only: one population count per word.
        let at = (row / BLOCK_ROWS) as usize * BLOCK_WORDS;
        let rows = (row % BLOCK_ROWS) as usize;
        let block = &self.blocks[at..at + BLOCK_WORDS];
        let c = ((block[2 + rows / 32] >> (2 * (rows % 32))) & 3) as usize;
        // Every 2-bit symbol of `pattern` is `c`; a symbol equal to `c` XORs to 0.
        let pattern = LOW * c as u64;
        let equal = |word: u64| {
            let x = word ^ pattern;
            !(x | (x >> 1)) & LOW
        };
        let full = rows / 32;
        let mut count = 0u32;
        for word in &block[2..2 + full] {
            count += equal(*word).count_ones();
        }
        let part = rows % 32;
        if part > 0 {
            count += (equal(block[2 + full]) & ((1u64 << (2 * part)) - 1)).count_ones();
        }
        let counter = (block[c / 2] >> (32 * (c % 2))) & 0xffff_ffff;
        // The row of `$` is stored as `A` and is not counted.
        let dollar = u64::from(c == 0 && row > self.primary);
        Some(self.first[c] + counter + u64::from(count) - dollar)
    }
}

/// The rows of the suffixes that start with a pattern, in the transform of the text (`lo`)
/// and in the transform of the reversed text for the reversed pattern (`lo_r`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Interval {
    pub lo: u64,
    pub lo_r: u64,
    pub size: u64,
}

/// The intervals of `cP` for the four bases `c`, from the interval of `P`: `main` is the
/// transform in which the pattern grows to the left (the text's own for a left extension, the
/// reversed text's for a right extension; the caller swaps `lo` and `lo_r` for the latter).
#[inline]
pub(crate) fn extend(main: &Fm, lo: u64, other: u64, size: u64) -> [(u64, u64, u64); 4] {
    let from = main.occ(lo);
    let to = main.occ(lo + size);
    // The occurrence that starts the text has no base before it: it sorts first.
    let mut before = other + u64::from(lo <= main.primary && main.primary < lo + size);
    let mut out = [(0, 0, 0); 4];
    for c in 0..4 {
        let count = to[c] - from[c];
        out[c] = (main.first[c] + from[c], before, count);
        before += count;
    }
    out
}

/// Packs the symbols of `rows` rows into blocks with their counters. `symbol(row)` is the
/// 2-bit symbol of a row (0 for the row of `$`); it is called from `threads` threads.
pub(crate) fn pack(rows: u64, threads: usize, symbol: impl Fn(u64) -> u8 + Sync) -> Vec<u64> {
    let blocks = (rows / BLOCK_ROWS + 1) as usize;
    let mut words = vec![0u64; blocks * BLOCK_WORDS];
    // Whole blocks per piece, so that no word is shared between threads.
    let piece = blocks.div_ceil(threads.max(1)).max(1) * BLOCK_WORDS;
    std::thread::scope(|scope| {
        for (n, chunk) in words.chunks_mut(piece).enumerate() {
            let symbol = &symbol;
            scope.spawn(move || {
                let first = (n * piece / BLOCK_WORDS) as u64 * BLOCK_ROWS;
                for (b, block) in chunk.chunks_mut(BLOCK_WORDS).enumerate() {
                    let start = first + b as u64 * BLOCK_ROWS;
                    for r in 0..BLOCK_ROWS.min(rows.saturating_sub(start)) {
                        block[2 + (r / 32) as usize] |=
                            u64::from(symbol(start + r)) << (2 * (r % 32));
                    }
                }
            });
        }
    });
    let mut seen = [0u64; 4];
    for (b, block) in words.chunks_mut(BLOCK_WORDS).enumerate() {
        block[0] = seen[0] | seen[1] << 32;
        block[1] = seen[2] | seen[3] << 32;
        let here = BLOCK_ROWS.min(rows.saturating_sub(b as u64 * BLOCK_ROWS));
        let mut c = [0u32; 3];
        for word in &block[2..] {
            tally(*word, &mut c);
        }
        seen[0] += here - u64::from(c[0] + c[1] + c[2]);
        seen[1] += u64::from(c[0]);
        seen[2] += u64::from(c[1]);
        seen[3] += u64::from(c[2]);
    }
    words
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranks_count_every_prefix() {
        let rows = 1000u64;
        let symbols: Vec<u8> = (0..rows).map(|i| ((i * 7 + i / 3) % 4) as u8).collect();
        let primary = 417u64;
        for threads in [1, 3] {
            let blocks = pack(rows, threads, |r| {
                if r == primary {
                    0
                } else {
                    symbols[r as usize]
                }
            });
            let fm = Fm {
                blocks: &blocks,
                primary,
                first: [0; 4],
            };
            let mut want = [0u64; 4];
            for i in 0..=rows {
                assert_eq!(fm.occ(i), want, "prefix {i}");
                if i < rows {
                    if i != primary {
                        want[symbols[i as usize] as usize] += 1;
                        assert_eq!(fm.symbol(i), symbols[i as usize] as usize);
                    } else {
                        assert_eq!(fm.symbol(i), 0);
                    }
                }
            }
        }
    }
}
