//! Building an index file from a FASTA file.
//!
//! The reference is read as `bowtie-build` (1.3.1) reads it, so that positions and the set
//! of valid placements are Bowtie's:
//!
//! - a record starts at a line that begins with `>`; its name is the rest of that line up
//!   to the first white space;
//! - `A C G T` in either case are bases;
//! - the other IUPAC codes (`B D H K M N R S V W X Y`, either case) and `-` are gaps: they
//!   take a position and no placement may cover them;
//! - every other byte of a sequence line (other letters, digits, punctuation, `\r`) is
//!   skipped: it takes no position;
//! - a record without a base takes no part in any hit.
//!
//! Refused, because `bowtie-build` does not treat them in a way worth reproducing: `#` in a
//! sequence line (Bowtie drops hits of the record), `>` inside a sequence line.
//!
//! The text indexed is the concatenation of the maximal runs of bases (fragments); a
//! placement is valid when it lies inside one fragment, which the search checks after
//! locating (`Index::place`). The suffix arrays of the text and of the reversed text are
//! built one after the other, by libsais in memory or in parts (module `blockwise`) when the
//! memory budget is below what libsais takes; only every `sa_rate`-th row of the first is
//! kept. Both ways give the same file, byte for byte.
//!
//! Memory in memory: the text (1 byte per base, and n / 4 packed) and one suffix array (4
//! bytes per base up to 2^31 - 2 bases, 8 above) dominate: about 5.9 n bytes below 2 Gb,
//! 9.9 n above. In parts: the packed text, the difference cover (n / 4 bytes kept, n / 2
//! while it is built) and the parts being sorted (17 bytes per suffix), within the budget.
//! The sections are written to the file as they are made, the header last.

use crate::blockwise::{self, BlockWriter, Plan};
use crate::file::{rank_bytes, sample_count, BYTE_ORDER, HEADER_WORDS, MAGIC, SECTIONS, SIZE_WORD};
use crate::fm::{pack, BLOCK_ROWS};
use crate::{io, Error, FORMAT_VERSION, MAX_BASES};
use std::io::{BufRead, Seek, Write};
use std::path::Path;
use std::time::Instant;

#[derive(Debug, Clone)]
pub struct BuildOptions {
    /// Rows between two suffix-array samples: locating a hit takes this many steps on
    /// average, the samples 4 / `sa_rate` bytes per base.
    pub sa_rate: u32,
    /// Threads of the build: the packing of the transforms in memory (libsais runs on one
    /// thread), the sorting of the parts otherwise.
    pub threads: usize,
    /// The checksum of the FASTA to record in the header (64 hex digits), or empty.
    pub source_sha256: String,
    /// Build the suffix arrays with 64-bit entries whatever the size (they are needed above
    /// 2^31 - 2 bases only): lets small references test that path. The index is the same.
    pub force_64bit: bool,
    /// The memory the build may take, in bytes ([`default_memory`] when `None`). When the
    /// in-memory build would take more, the suffixes are sorted in parts: the same index,
    /// in about 0.6 bytes per base plus the parts, in more time.
    pub memory: Option<u64>,
}

impl Default for BuildOptions {
    fn default() -> BuildOptions {
        BuildOptions {
            sa_rate: crate::DEFAULT_SA_RATE,
            threads: 1,
            source_sha256: String::new(),
            force_64bit: false,
            memory: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct BuildReport {
    pub records: u64,
    pub bases: u64,
    pub fragments: u64,
    pub file_bytes: u64,
    /// Seconds reading the FASTA, building the two suffix arrays, packing and writing.
    pub read_seconds: f64,
    pub suffix_seconds: f64,
    pub pack_seconds: f64,
    /// Whether the suffixes were sorted in parts; `suffix_seconds` then holds the whole of
    /// the transforms and the samples.
    pub parts: bool,
}

const BASE_A: u8 = 0;
const GAP: u8 = 4;
const SKIP: u8 = 5;
const REFUSED: u8 = 6;

const fn classes() -> [u8; 256] {
    let mut t = [SKIP; 256];
    let bases = *b"ACGT";
    let mut i = 0;
    while i < 4 {
        t[bases[i] as usize] = BASE_A + i as u8;
        t[bases[i].to_ascii_lowercase() as usize] = BASE_A + i as u8;
        i += 1;
    }
    let gaps = *b"BDHKMNRSVWXY";
    let mut i = 0;
    while i < gaps.len() {
        t[gaps[i] as usize] = GAP;
        t[gaps[i].to_ascii_lowercase() as usize] = GAP;
        i += 1;
    }
    t[b'-' as usize] = GAP;
    t[b'#' as usize] = REFUSED;
    t[b'>' as usize] = REFUSED;
    t
}
const CLASS: [u8; 256] = classes();

/// The reference as the index holds it.
struct Text {
    /// The bases, 2 bits each (base `i` at bits `2 (i % 32)` of word `i / 32`), with two
    /// words of zeros after the last base.
    packed: Vec<u64>,
    bases: u64,
    counts: [u64; 4],
    names: Vec<u8>,
    name_ends: Vec<u64>,
    /// (start in the text, record, offset in the record)
    fragments: Vec<[u64; 3]>,
}

fn read(path: &Path) -> Result<Text, Error> {
    let file = std::fs::File::open(path).map_err(|e| io(path, e))?;
    let size = file.metadata().map_err(|e| io(path, e))?.len();
    let mut text = Text {
        packed: Vec::with_capacity((size / 32 + 3) as usize),
        bases: 0,
        counts: [0; 4],
        names: Vec::new(),
        name_ends: Vec::new(),
        fragments: Vec::new(),
    };
    // Read in pieces rather than mapped: the pages of a mapped FASTA count in the resident
    // size of the build (a genome FASTA is as large as its text).
    let mut reader = std::io::BufReader::with_capacity(1 << 22, file);
    let mut buffer: Vec<u8> = Vec::new();
    // The word being filled.
    let mut word = 0u64;
    // Offset in the current record, and whether the previous position was a base.
    let (mut offset, mut in_run, mut any) = (0u64, false, true);
    // The header line of the current record, with those of the empty records before it.
    let mut header: Vec<u8> = Vec::new();
    loop {
        buffer.clear();
        let got = reader
            .read_until(b'\n', &mut buffer)
            .map_err(|e| io(path, e))?;
        if got == 0 {
            break;
        }
        let line = buffer.strip_suffix(b"\n").unwrap_or(&buffer);
        if line.first() == Some(&b'>') {
            // A record without a single byte of sequence: Bowtie joins its header line with
            // the next one, and the hits of the next record carry the joined name (up to its
            // first white space). A record of only skipped bytes is dropped without that.
            if !text.name_ends.is_empty() && !any {
                text.name_ends.pop();
                let kept = text.name_ends.last().map_or(0, |e| *e as usize);
                text.names.truncate(kept);
            } else {
                header.clear();
            }
            header.extend_from_slice(line[1..].strip_suffix(b"\r").unwrap_or(&line[1..]));
            let name = header
                .split(|b| b.is_ascii_whitespace())
                .next()
                .unwrap_or(&[]);
            text.names.extend_from_slice(name);
            text.name_ends.push(text.names.len() as u64);
            (offset, in_run, any) = (0, false, false);
            continue;
        }
        if text.name_ends.is_empty() {
            // Before the first record: nothing Bowtie would index.
            continue;
        }
        let record = text.name_ends.len() as u64 - 1;
        any |= !line.is_empty();
        for &b in line {
            let class = CLASS[b as usize];
            if class < GAP {
                if !in_run {
                    text.fragments.push([text.bases, record, offset]);
                    in_run = true;
                }
                word |= u64::from(class) << (2 * (text.bases % 32));
                text.bases += 1;
                if text.bases.is_multiple_of(32) {
                    text.packed.push(word);
                    word = 0;
                }
                text.counts[class as usize] += 1;
                offset += 1;
            } else if class == GAP {
                in_run = false;
                offset += 1;
            } else if class == REFUSED {
                return Err(Error::Reference(format!(
                    "{}: `{}` in a sequence line of record `{}`: bowtie-build does not read such \
                     a reference reliably, and the native index refuses it (use the external \
                     back end, or clean the file)",
                    path.display(),
                    b as char,
                    String::from_utf8_lossy(
                        &text.names[text
                            .name_ends
                            .len()
                            .checked_sub(2)
                            .map_or(0, |i| text.name_ends[i] as usize)..]
                    )
                )));
            }
        }
    }
    if !text.bases.is_multiple_of(32) {
        text.packed.push(word);
    }
    text.packed.extend([0, 0]);
    text.packed.shrink_to_fit();
    if text.bases > MAX_BASES {
        return Err(Error::Reference(format!(
            "{}: {} bases; the native index holds at most {MAX_BASES}",
            path.display(),
            text.bases
        )));
    }
    if text.name_ends.len() as u64 > u64::from(u32::MAX) {
        return Err(Error::Reference(format!(
            "{}: more than {} records",
            path.display(),
            u32::MAX
        )));
    }
    Ok(text)
}

enum Suffixes {
    Small(Vec<i32>),
    Large(Vec<i64>),
}

impl Suffixes {
    /// The suffix array of `text` (symbols 0-3), without the empty suffix.
    fn of(text: &[u8], wide: bool) -> Result<Suffixes, Error> {
        let failed = |code: i64| Error::Reference(format!("libsais failed (code {code})"));
        if text.is_empty() {
            return Ok(Suffixes::Small(Vec::new()));
        }
        if text.len() < i32::MAX as usize - 1 && !wide {
            let mut sa = vec![0i32; text.len()];
            // SAFETY: `sa` has `text.len()` elements, no extra space is announced (`fs` 0)
            // and no frequency table is passed.
            let code = unsafe {
                libsais_sys::libsais::libsais(
                    text.as_ptr(),
                    sa.as_mut_ptr(),
                    text.len() as i32,
                    0,
                    std::ptr::null_mut(),
                )
            };
            if code != 0 {
                return Err(failed(i64::from(code)));
            }
            Ok(Suffixes::Small(sa))
        } else {
            let mut sa = vec![0i64; text.len()];
            // SAFETY: as above, for the 64-bit entry point.
            let code = unsafe {
                libsais_sys::libsais64::libsais64(
                    text.as_ptr(),
                    sa.as_mut_ptr(),
                    text.len() as i64,
                    0,
                    std::ptr::null_mut(),
                )
            };
            if code != 0 {
                return Err(failed(code));
            }
            Ok(Suffixes::Large(sa))
        }
    }

    /// The text position of the suffix of a row of the transform (row 0 is the empty suffix).
    #[inline]
    fn row(&self, row: u64, bases: u64) -> u64 {
        if row == 0 {
            return bases;
        }
        match self {
            Suffixes::Small(sa) => sa[row as usize - 1] as u64,
            Suffixes::Large(sa) => sa[row as usize - 1] as u64,
        }
    }

    /// The rank blocks of the transform, and the row of `$`.
    fn transform(&self, text: &[u8], threads: usize) -> (Vec<u64>, u64) {
        let bases = text.len() as u64;
        let blocks = pack(bases + 1, threads, |row| match self.row(row, bases) {
            0 => 0,
            p => text[p as usize - 1],
        });
        let primary = (0..=bases)
            .find(|row| self.row(*row, bases) == 0)
            .expect("one suffix is the whole text");
        (blocks, primary)
    }
}

fn bytes_of<T>(values: &[T]) -> &[u8] {
    // SAFETY: plain integers (u32, u64) have no padding and any alignment suits u8.
    unsafe {
        std::slice::from_raw_parts(values.as_ptr().cast::<u8>(), std::mem::size_of_val(values))
    }
}

/// The memory the in-memory build needs: the text (1 byte per base and packed), one suffix
/// array, the transform of one strand and the samples.
fn in_memory_bytes(bases: u64, rate: u64, wide: bool) -> u64 {
    let entry = if wide { 8 } else { 4 };
    bases * (1 + entry) + bases / 4 + bases / 3 + 4 * bases / rate + (64 << 20)
}

/// The memory budget of a build when none is given: `UPL_INDEX_MEMORY` (as
/// [`parse_memory`] reads it), or else half of the memory of the machine (on Linux, of the
/// control group's limit when it is lower), or 8 GiB when that is unknown.
pub fn default_memory() -> u64 {
    if let Some(bytes) = std::env::var("UPL_INDEX_MEMORY")
        .ok()
        .and_then(|v| parse_memory(&v).ok())
    {
        return bytes;
    }
    physical_memory().map_or(8 << 30, |m| m / 2)
}

fn physical_memory() -> Option<u64> {
    #[cfg(unix)]
    let machine = {
        // SAFETY: sysconf has no preconditions.
        let (pages, size) = unsafe {
            (
                libc::sysconf(libc::_SC_PHYS_PAGES),
                libc::sysconf(libc::_SC_PAGESIZE),
            )
        };
        (pages > 0 && size > 0).then(|| pages as u64 * size as u64)
    };
    #[cfg(not(unix))]
    let machine: Option<u64> = None;
    let limit = [
        "/sys/fs/cgroup/memory.max",
        "/sys/fs/cgroup/memory/memory.limit_in_bytes",
    ]
    .iter()
    .filter_map(|f| std::fs::read_to_string(f).ok())
    .filter_map(|s| s.trim().parse::<u64>().ok())
    .min();
    match (machine, limit) {
        (Some(m), Some(l)) => Some(m.min(l)),
        (m, l) => m.or(l),
    }
}

/// Reads a size of memory: bytes, or a number with `K`, `M`, `G` or `T` (powers of 1024;
/// a trailing `B` or `iB` is allowed, either case), e.g. `8G`, `512M`, `1.5GB`.
pub fn parse_memory(text: &str) -> Result<u64, String> {
    let bad = || format!("`{text}`: not a size of memory (e.g. 8G, 512M)");
    let lower = text.trim().to_ascii_lowercase();
    let digits = lower
        .strip_suffix("ib")
        .or_else(|| lower.strip_suffix('b'))
        .unwrap_or(&lower)
        .trim_end();
    let (number, scale) = match digits.chars().last() {
        Some('k') => (&digits[..digits.len() - 1], 1u64 << 10),
        Some('m') => (&digits[..digits.len() - 1], 1 << 20),
        Some('g') => (&digits[..digits.len() - 1], 1 << 30),
        Some('t') => (&digits[..digits.len() - 1], 1 << 40),
        _ => (digits, 1),
    };
    let value: f64 = number.trim().parse().map_err(|_| bad())?;
    if !(value.is_finite() && value >= 1.0) {
        return Err(bad());
    }
    Ok((value * scale as f64) as u64)
}

/// A file opened for writing at `offset`.
fn section(out: &Path, offset: u64) -> Result<std::io::BufWriter<std::fs::File>, Error> {
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .open(out)
        .map_err(|e| io(out, e))?;
    file.seek(std::io::SeekFrom::Start(offset))
        .map_err(|e| io(out, e))?;
    Ok(std::io::BufWriter::with_capacity(1 << 20, file))
}

/// Builds the index of `fasta` at `out` (which is overwritten; callers that share the place
/// write under a temporary name and rename).
pub fn build(fasta: &Path, out: &Path, options: &BuildOptions) -> Result<BuildReport, Error> {
    build_with(fasta, out, options, None)
}

/// [`build`], in parts by `plan` when given (tests), else as the memory budget decides.
pub(crate) fn build_with(
    fasta: &Path,
    out: &Path,
    options: &BuildOptions,
    plan: Option<Plan>,
) -> Result<BuildReport, Error> {
    let rate = u64::from(options.sa_rate.max(1));
    let started = Instant::now();
    let source_size = std::fs::metadata(fasta).map_err(|e| io(fasta, e))?.len();
    let mut text = read(fasta)?;
    let read_seconds = started.elapsed().as_secs_f64();
    let bases = text.bases;
    let wide = options.force_64bit || bases >= i32::MAX as u64 - 1;
    let budget = options.memory.unwrap_or_else(default_memory);
    let plan = plan.or_else(|| {
        (bases > 0 && in_memory_bytes(bases, rate, wide) > budget)
            .then(|| Plan::new(bases, budget, options.threads))
    });

    // The layout: every size is known before the suffixes are sorted.
    let fragments: Vec<u64> = text.fragments.iter().flatten().copied().collect();
    let text_words = bases.div_ceil(32) as usize;
    let sizes = [
        text.names.len() as u64,
        8 * text.name_ends.len() as u64,
        8 * fragments.len() as u64,
        rank_bytes(bases),
        rank_bytes(bases),
        4 * sample_count(bases, rate),
        8 * text_words as u64,
    ];
    let pad = |n: u64| n.div_ceil(64) * 64;
    let mut header = [0u64; HEADER_WORDS];
    header[0] = MAGIC;
    header[1] = u64::from(FORMAT_VERSION) | BYTE_ORDER << 32;
    header[2] = bases;
    header[5] = rate;
    header[6] = BLOCK_ROWS;
    header[7] = text.name_ends.len() as u64;
    header[8] = text.fragments.len() as u64;
    header[9..13].copy_from_slice(&text.counts);
    header[13] = source_size;
    let sha = options.source_sha256.as_bytes();
    if sha.len() == 64 && sha.iter().all(u8::is_ascii_hexdigit) {
        for (word, chunk) in header[14..22].iter_mut().zip(sha.chunks_exact(8)) {
            *word = u64::from_le_bytes(chunk.try_into().expect("8"));
        }
    }
    let mut offset = pad(HEADER_WORDS as u64 * 8);
    let mut offsets = [0u64; SECTIONS];
    for (s, size) in sizes.iter().enumerate() {
        offsets[s] = offset;
        header[22 + 2 * s] = offset;
        header[23 + 2 * s] = *size;
        offset = pad(offset + size);
    }
    header[SIZE_WORD] = offset;

    // The file, zeros between the sections; the sections in any order, the header last.
    let file = std::fs::File::create(out).map_err(|e| io(out, e))?;
    file.set_len(offset).map_err(|e| io(out, e))?;
    drop(file);
    let write = |at: u64, bytes: &[u8]| -> Result<(), Error> {
        let mut w = section(out, at)?;
        w.write_all(bytes)
            .and_then(|()| w.flush())
            .map_err(|e| io(out, e))
    };
    write(offsets[0], &text.names)?;
    write(offsets[1], bytes_of(&text.name_ends))?;
    write(offsets[2], bytes_of(&fragments))?;
    write(offsets[6], bytes_of(&text.packed[..text_words]))?;
    drop(fragments);

    let mut suffix_seconds = 0.0;
    let mut pack_seconds = 0.0;
    let timed = |total: &mut f64, since: Instant| *total += since.elapsed().as_secs_f64();
    let mut primaries = [0u64; 2];
    let mut scratch = Vec::new();
    for strand in 0..2 {
        if strand == 1 {
            text.packed = blockwise::reversed(blockwise::Text {
                words: &text.packed,
                n: bases,
            });
        }
        let words = blockwise::Text {
            words: &text.packed,
            n: bases,
        };
        if let Some(plan) = &plan {
            let at = Instant::now();
            let mut blocks = BlockWriter::new(section(out, offsets[3 + strand])?);
            let mut samples = section(out, offsets[5])?;
            primaries[strand] = blockwise::transform(
                words,
                plan,
                rate,
                &mut blocks,
                (strand == 0).then_some(&mut samples),
                &mut scratch,
            )
            .and_then(|primary| {
                blocks.finish()?;
                samples.flush()?;
                Ok(primary)
            })
            .map_err(|e| io(out, e))?;
            timed(&mut suffix_seconds, at);
        } else {
            let codes: Vec<u8> = (0..bases).map(|p| words.base(p)).collect();
            let at = Instant::now();
            let suffixes = Suffixes::of(&codes, wide)?;
            timed(&mut suffix_seconds, at);
            let at = Instant::now();
            let (blocks, primary) = suffixes.transform(&codes, options.threads);
            primaries[strand] = primary;
            write(offsets[3 + strand], bytes_of(&blocks))?;
            drop(blocks);
            if strand == 0 {
                let samples: Vec<u32> = (0..sample_count(bases, rate))
                    .map(|i| suffixes.row(i * rate, bases) as u32)
                    .collect();
                write(offsets[5], bytes_of(&samples))?;
            }
            timed(&mut pack_seconds, at);
        }
    }
    header[3] = primaries[0];
    header[4] = primaries[1];
    write(0, bytes_of(&header))?;
    Ok(BuildReport {
        records: text.name_ends.len() as u64,
        bases,
        fragments: text.fragments.len() as u64,
        file_bytes: offset,
        read_seconds,
        suffix_seconds,
        pack_seconds,
        parts: plan.is_some(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n.max(1)
        }
    }

    /// A sequence with what makes suffix sorting hard: runs of one base, tandem repeats,
    /// long copies (exact and with a few changes), gaps, skipped bytes, mixed case.
    fn sequence(rng: &mut Rng, len: usize) -> Vec<u8> {
        let mut s: Vec<u8> = Vec::with_capacity(len);
        while s.len() < len {
            match rng.below(9) {
                0 => {
                    let b = b"ACGTa"[rng.below(5) as usize];
                    let n = 1 + rng.below(150) as usize;
                    s.extend(std::iter::repeat_n(b, n));
                }
                1 => {
                    let unit: Vec<u8> = (0..1 + rng.below(12))
                        .map(|_| b"ACGT"[rng.below(4) as usize])
                        .collect();
                    for _ in 0..1 + rng.below(40) {
                        s.extend(&unit);
                    }
                }
                2 if s.len() > 10 => {
                    let from = rng.below(s.len() as u64) as usize;
                    let n = (1 + rng.below(300) as usize).min(s.len() - from);
                    let mut copy = s[from..from + n].to_vec();
                    if rng.below(2) == 0 {
                        for _ in 0..rng.below(3) {
                            let i = rng.below(n as u64) as usize;
                            copy[i] = b"ACGT"[rng.below(4) as usize];
                        }
                    }
                    s.extend(copy);
                }
                3 => {
                    let n = 1 + rng.below(20) as usize;
                    s.extend(std::iter::repeat_n(b"NnRx-"[rng.below(5) as usize], n));
                }
                _ => {
                    for _ in 0..1 + rng.below(80) {
                        s.push(b"ACGTacgt"[rng.below(8) as usize]);
                    }
                }
            }
        }
        s
    }

    fn fasta(rng: &mut Rng, max: usize) -> Vec<u8> {
        let mut f = Vec::new();
        for r in 0..1 + rng.below(6) {
            f.extend(format!(">r{r} description\n").bytes());
            let len = match rng.below(4) {
                0 => rng.below(4) as usize,
                _ => rng.below(max as u64) as usize,
            };
            for line in sequence(rng, len).chunks(60) {
                f.extend(line);
                f.push(b'\n');
            }
        }
        f
    }

    /// The suffixes sorted in parts give the bytes of libsais, whatever the parts, the cover,
    /// the threads and the sampling.
    #[test]
    fn parts_give_the_file_of_libsais() {
        let dir = std::env::temp_dir().join(format!("upl-index-parts-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut rng = Rng(7);
        let cases = std::env::var("UPL_INDEX_CASES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(150);
        for case in 0..cases {
            let max = [0, 5, 40, 300, 3000, 20000][case % 6];
            let fa = if case == 0 {
                b">only gaps\nNNNN\n>none\n".to_vec()
            } else {
                fasta(&mut rng, max)
            };
            let fasta_path = dir.join("ref.fa");
            std::fs::write(&fasta_path, &fa).unwrap();
            let options = BuildOptions {
                sa_rate: [1, 2, 7, 16, 32][case % 5],
                threads: 1 + case % 3,
                memory: Some(u64::MAX),
                ..BuildOptions::default()
            };
            let want_path = dir.join("libsais.fmi");
            let want = build_with(&fasta_path, &want_path, &options, None).unwrap();
            assert!(!want.parts);
            let want = std::fs::read(&want_path).unwrap();
            for (i, plan) in [
                Plan {
                    k: 1 + rng.below(5) as u32,
                    r: 1 + rng.below(9),
                    cap: 1 + rng.below(50),
                    threads: 1 + rng.below(4) as usize,
                },
                Plan {
                    k: 1 + rng.below(3) as u32,
                    r: 32,
                    cap: 1 + rng.below(5000),
                    threads: 2,
                },
            ]
            .into_iter()
            .enumerate()
            {
                let got_path = dir.join("parts.fmi");
                let report = build_with(&fasta_path, &got_path, &options, Some(plan)).unwrap();
                assert!(report.parts);
                assert!(
                    std::fs::read(&got_path).unwrap() == want,
                    "case {case} plan {i} {plan:?}: {}",
                    String::from_utf8_lossy(&fa[..fa.len().min(2000)])
                );
            }
        }
        // A budget below the in-memory build chooses the parts by itself.
        let fasta_path = dir.join("ref.fa");
        std::fs::write(&fasta_path, fasta(&mut rng, 50000)).unwrap();
        let options = BuildOptions {
            memory: Some(1),
            threads: 3,
            ..BuildOptions::default()
        };
        let report = build(&fasta_path, &dir.join("parts.fmi"), &options).unwrap();
        assert!(report.parts);
        let options = BuildOptions {
            memory: Some(u64::MAX),
            ..options
        };
        let report = build(&fasta_path, &dir.join("libsais.fmi"), &options).unwrap();
        assert!(!report.parts);
        assert!(
            std::fs::read(dir.join("parts.fmi")).unwrap()
                == std::fs::read(dir.join("libsais.fmi")).unwrap()
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn memory_sizes() {
        assert_eq!(parse_memory("8G"), Ok(8 << 30));
        assert_eq!(parse_memory("8gb"), Ok(8 << 30));
        assert_eq!(parse_memory(" 512MiB "), Ok(512 << 20));
        assert_eq!(parse_memory("1.5G"), Ok(3 << 29));
        assert_eq!(parse_memory("123456"), Ok(123456));
        assert_eq!(parse_memory("2T"), Ok(2 << 40));
        for bad in ["", "G", "8X", "-1G", "0", "eight"] {
            assert!(parse_memory(bad).is_err(), "{bad}");
        }
        assert!(default_memory() >= 1 << 20);
    }
}
