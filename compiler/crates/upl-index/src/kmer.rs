//! k-mer counts of a FASTA file for a given set of k-mers, in one pass and without an index:
//! the numbers `jellyfish count -m K [-C] [--if LIST] FASTA` followed by `jellyfish query`
//! gives (Jellyfish 2.3.1).
//!
//! **Definition.** The k-mers of the file are the windows of `k` consecutive bases of a
//! record, read as Jellyfish reads a FASTA file:
//!
//! - a line that starts with `>` begins a record, and no k-mer spans two records;
//! - line feeds inside a record are ignored, and so are carriage returns next to one (a run
//!   of `\r` right before or right after a line feed);
//! - `A C G T` in either case are bases; every other byte (`N`, other IUPAC codes, digits,
//!   blanks, a carriage return inside a line, ...) ends the current window: no k-mer
//!   contains it.
//!
//! (All 255 byte values other than the line feed were checked against the program at the
//! start, in the middle and at the end of a line. Not determined: a header line that begins
//! with carriage returns; it is read as a header here.)
//!
//! The stranded count of a k-mer is the number of windows equal to it. The canonical count
//! (`-C`) is the number of windows equal to it or to its reverse complement (a window that
//! is its own reverse complement counts once).
//!
//! [`max_counts`] gives per query the highest count among the k-mers of the query, as the
//! Jellyfish back end of `upl-align` does: 0 for a query shorter than `k`, `None` when a
//! k-mer of the query holds a byte other than `ACGT`.
//!
//! **Algorithm.** The distinct k-mers of the queries (their canonical forms with `-C`) go
//! into an open-addressing table of 128-bit keys. The file is memory-mapped and cut into
//! pieces at arbitrary bytes; each thread rolls the forward and reverse-complement k-mer over
//! a piece and looks every window up. A piece starts its scan early enough to hold the `k - 1`
//! bases before its first byte ([`prime`]) and counts the windows that end inside it, so a
//! window is counted by exactly one piece and the counts do not depend on the thread count.

use crate::{io, Error, MAX_K};
use std::path::Path;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

const RESET: u8 = 4;

const fn codes() -> [u8; 256] {
    let mut t = [RESET; 256];
    let bases = *b"ACGT";
    let mut i = 0;
    while i < 4 {
        t[bases[i] as usize] = i as u8;
        t[bases[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t
}
const CODE: [u8; 256] = codes();

const EMPTY: u128 = u128::MAX;

/// The k-mers asked for: open addressing, linear probing, at most half full.
struct Table {
    keys: Vec<u128>,
    shift: u32,
}

impl Table {
    fn new(kmers: usize) -> Table {
        let slots = (kmers * 2).next_power_of_two().max(1024);
        Table {
            keys: vec![EMPTY; slots],
            shift: 64 - slots.trailing_zeros(),
        }
    }

    #[inline]
    fn home(&self, key: u128) -> usize {
        let folded = (key as u64) ^ ((key >> 64) as u64).rotate_left(29);
        (folded.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> self.shift) as usize
    }

    fn insert(&mut self, key: u128) -> usize {
        let mut at = self.home(key);
        loop {
            if self.keys[at] == EMPTY {
                self.keys[at] = key;
                return at;
            }
            if self.keys[at] == key {
                return at;
            }
            at = (at + 1) & (self.keys.len() - 1);
        }
    }

    #[inline]
    fn find(&self, key: u128) -> Option<usize> {
        let mut at = self.home(key);
        loop {
            let held = self.keys[at];
            if held == key {
                return Some(at);
            }
            if held == EMPTY {
                return None;
            }
            at = (at + 1) & (self.keys.len() - 1);
        }
    }
}

/// The k-mers of a sequence of only bases, as keys; `None` when a window holds another byte.
fn keys_of(query: &[u8], k: usize, canonical: bool) -> Option<Vec<u128>> {
    let mask = (1u128 << (2 * k)) - 1;
    let (mut forward, mut reverse) = (0u128, 0u128);
    let mut keys = Vec::with_capacity((query.len() + 1).saturating_sub(k));
    if query.len() < k {
        return Some(keys);
    }
    for (i, &b) in query.iter().enumerate() {
        let code = CODE[b as usize];
        if code == RESET {
            return None;
        }
        forward = ((forward << 2) | u128::from(code)) & mask;
        reverse = (reverse >> 2) | (u128::from(3 - code) << (2 * (k - 1)));
        if i + 1 >= k {
            keys.push(if canonical {
                forward.min(reverse)
            } else {
                forward
            });
        }
    }
    Some(keys)
}

/// Whether the carriage return at `at` belongs to a line end: its run of carriage returns
/// touches a line feed (or the start of the file) on either side. Jellyfish ignores such a
/// run and ends the window at any other.
fn line_end_return(data: &[u8], at: usize) -> bool {
    let first = data[..at]
        .iter()
        .rposition(|b| *b != b'\r')
        .map_or(0, |i| i + 1);
    let after = data[at..]
        .iter()
        .position(|b| *b != b'\r')
        .map_or(data.len(), |i| at + i);
    first == 0 || data[first - 1] == b'\n' || data.get(after) == Some(&b'\n')
}

/// Whether the line that starts at `line` is a header: `>` first, after carriage returns.
fn is_header(data: &[u8], line: usize) -> bool {
    data[line..].iter().find(|b| **b != b'\r') == Some(&b'>')
}

/// Where the scan of a piece that begins at byte `from` starts, and whether that byte is
/// inside a header line: the start is early enough for the scan to hold, at `from`, the
/// bases of the window that ends there.
fn prime(data: &[u8], from: usize, k: usize) -> (usize, bool) {
    if from == 0 {
        return (0, false);
    }
    let line_start = |p: usize| {
        data[..p]
            .iter()
            .rposition(|b| *b == b'\n')
            .map_or(0, |i| i + 1)
    };
    let mut line = line_start(from);
    if line < from && is_header(data, line) {
        return (from, true);
    }
    let (mut at, mut bases) = (from, 0usize);
    loop {
        while at > line {
            if data[at - 1] == b'\r' && line_end_return(data, at - 1) {
                at -= 1;
                continue;
            }
            if CODE[data[at - 1] as usize] == RESET {
                return (at, false);
            }
            at -= 1;
            bases += 1;
            if bases + 1 >= k {
                return (at, false);
            }
        }
        if line == 0 {
            return (0, false);
        }
        let previous = line_start(line - 1);
        if is_header(data, previous) {
            return (line, false);
        }
        at = line - 1;
        line = previous;
    }
}

/// Counts the windows that end in `data[from..to]`.
fn scan(
    data: &[u8],
    from: usize,
    to: usize,
    k: usize,
    canonical: bool,
    table: &Table,
    counts: &[AtomicU64],
) {
    let (start, mut header) = prime(data, from, k);
    let mut line_start = start == 0 || data[start - 1] == b'\n';
    let mask = (1u128 << (2 * k)) - 1;
    let top = 2 * (k - 1);
    let (mut forward, mut reverse, mut run) = (0u128, 0u128, 0usize);
    for (at, &byte) in data[..to].iter().enumerate().skip(start) {
        if byte == b'\n' {
            header = false;
            line_start = true;
            continue;
        }
        if header {
            continue;
        }
        if line_start && byte == b'>' {
            header = true;
            line_start = false;
            run = 0;
            continue;
        }
        let code = CODE[byte as usize];
        if byte == b'\r' && line_end_return(data, at) {
            continue;
        }
        line_start = false;
        if code == RESET {
            run = 0;
            continue;
        }
        forward = ((forward << 2) | u128::from(code)) & mask;
        reverse = (reverse >> 2) | (u128::from(3 - code) << top);
        run += 1;
        if run >= k && at >= from {
            let key = if canonical {
                forward.min(reverse)
            } else {
                forward
            };
            if let Some(slot) = table.find(key) {
                counts[slot].fetch_add(1, Ordering::Relaxed);
            }
        }
    }
}

/// Per query, the highest count in `fasta` among its k-mers (module documentation).
pub fn max_counts(
    fasta: &Path,
    k: usize,
    canonical: bool,
    queries: &[&[u8]],
    threads: usize,
) -> Result<Vec<Option<u64>>, Error> {
    if k == 0 || k > MAX_K {
        return Err(Error::Query(format!(
            "k-mers of 1 to {MAX_K} bases are counted in process, not {k}"
        )));
    }
    let keys: Vec<Option<Vec<u128>>> = queries.iter().map(|q| keys_of(q, k, canonical)).collect();
    let distinct: std::collections::HashSet<u128> =
        keys.iter().flatten().flatten().copied().collect();
    if distinct.is_empty() {
        return Ok(keys.iter().map(|k| k.as_ref().map(|_| 0)).collect());
    }
    let mut table = Table::new(distinct.len());
    for key in &distinct {
        table.insert(*key);
    }
    let counts: Vec<AtomicU64> = (0..table.keys.len()).map(|_| AtomicU64::new(0)).collect();

    let file = std::fs::File::open(fasta).map_err(|e| io(fasta, e))?;
    if file.metadata().map_err(|e| io(fasta, e))?.len() > 0 {
        // SAFETY: read-only mapping of a reference file that is not modified during the run.
        let data = unsafe { memmap2::Mmap::map(&file) }.map_err(|e| io(fasta, e))?;
        if data.starts_with(&[0x1f, 0x8b]) {
            return Err(Error::Reference(format!(
                "{}: a compressed FASTA cannot be scanned for k-mers",
                fasta.display()
            )));
        }
        let threads = threads.max(1);
        let piece = (data.len() / (threads * 8)).max(1 << 20);
        let pieces = data.len().div_ceil(piece);
        let next = AtomicUsize::new(0);
        let work = || loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= pieces {
                return;
            }
            let to = ((i + 1) * piece).min(data.len());
            scan(&data, i * piece, to, k, canonical, &table, &counts);
        };
        if threads == 1 || pieces == 1 {
            work();
        } else {
            std::thread::scope(|scope| {
                for _ in 0..threads.min(pieces) {
                    scope.spawn(work);
                }
            });
        }
    }
    Ok(keys
        .iter()
        .map(|keys| {
            keys.as_ref().map(|keys| {
                keys.iter()
                    .map(|key| {
                        let slot = table.find(*key).expect("inserted");
                        counts[slot].load(Ordering::Relaxed)
                    })
                    .max()
                    .unwrap_or(0)
            })
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The definition, without a table or pieces.
    fn slow(text: &[u8], kmer: &[u8], canonical: bool) -> u64 {
        let rc: Vec<u8> = kmer
            .iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let mut count = 0;
        for record in text.split(|b| *b == b'>').skip(1) {
            let body: Vec<u8> = record
                .splitn(2, |b| *b == b'\n')
                .nth(1)
                .unwrap_or(&[])
                .iter()
                .filter(|b| **b != b'\n' && **b != b'\r')
                .map(u8::to_ascii_uppercase)
                .collect();
            for w in body.windows(kmer.len()) {
                if w == kmer || (canonical && w == rc) {
                    count += 1;
                }
            }
        }
        count
    }

    #[test]
    fn pieces_count_every_window_once() {
        // Headers that look like sequence, short lines, a record boundary inside a window.
        let mut text = Vec::new();
        let mut state = 7u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as usize
        };
        for record in 0..40 {
            text.extend_from_slice(format!(">ACGTACGT{record} ACGT\n").as_bytes());
            for _ in 0..next() % 6 {
                for _ in 0..next() % 9 {
                    text.push(b"ACGTacgtN"[next() % 9]);
                }
                if next() % 4 == 0 {
                    text.push(b'\r');
                }
                text.push(b'\n');
            }
        }
        let table_of = |kmers: &[Vec<u8>], k, canonical| {
            let mut table = Table::new(kmers.len());
            let slots: Vec<usize> = kmers
                .iter()
                .map(|m| table.insert(keys_of(m, k, canonical).unwrap()[0]))
                .collect();
            (table, slots)
        };
        for k in [1usize, 2, 3, 5, 8] {
            let kmers: Vec<Vec<u8>> = (0..30)
                .map(|_| (0..k).map(|_| b"ACGT"[next() % 4]).collect())
                .collect();
            for canonical in [false, true] {
                for piece in [1usize, 2, 3, 7, 64, text.len()] {
                    let (table, slots) = table_of(&kmers, k, canonical);
                    let counts: Vec<AtomicU64> =
                        (0..table.keys.len()).map(|_| AtomicU64::new(0)).collect();
                    let mut from = 0;
                    while from < text.len() {
                        let to = (from + piece).min(text.len());
                        scan(&text, from, to, k, canonical, &table, &counts);
                        from = to;
                    }
                    for (kmer, slot) in kmers.iter().zip(&slots) {
                        assert_eq!(
                            counts[*slot].load(Ordering::Relaxed),
                            slow(&text, kmer, canonical),
                            "k {k} canonical {canonical} piece {piece} {}",
                            String::from_utf8_lossy(kmer)
                        );
                    }
                }
            }
        }
    }
}
