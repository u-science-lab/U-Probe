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
//! built one after the other by libsais; only every `sa_rate`-th row of the first is kept.
//!
//! Memory: the text (1 byte per base) and one suffix array (4 bytes per base up to 2^31 - 2
//! bases, 8 above) dominate: about 5.9 n bytes below 2 Gb, 9.9 n above (the packed text,
//! n / 4, is kept from the first suffix array to the end).

use crate::file::{rank_bytes, sample_count, BYTE_ORDER, HEADER_WORDS, MAGIC, SECTIONS, SIZE_WORD};
use crate::fm::{pack, BLOCK_ROWS};
use crate::{io, Error, FORMAT_VERSION, MAX_BASES};
use std::io::Write;
use std::path::Path;
use std::time::Instant;

#[derive(Debug, Clone)]
pub struct BuildOptions {
    /// Rows between two suffix-array samples: locating a hit takes this many steps on
    /// average, the samples 4 / `sa_rate` bytes per base.
    pub sa_rate: u32,
    /// Threads of the packing of the transforms (libsais runs on one thread).
    pub threads: usize,
    /// The checksum of the FASTA to record in the header (64 hex digits), or empty.
    pub source_sha256: String,
    /// Build the suffix arrays with 64-bit entries whatever the size (they are needed above
    /// 2^31 - 2 bases only): lets small references test that path. The index is the same.
    pub force_64bit: bool,
}

impl Default for BuildOptions {
    fn default() -> BuildOptions {
        BuildOptions {
            sa_rate: crate::DEFAULT_SA_RATE,
            threads: 1,
            source_sha256: String::new(),
            force_64bit: false,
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
    codes: Vec<u8>,
    names: Vec<u8>,
    name_ends: Vec<u64>,
    /// (start in the text, record, offset in the record)
    fragments: Vec<[u64; 3]>,
}

fn read(path: &Path) -> Result<Text, Error> {
    let file = std::fs::File::open(path).map_err(|e| io(path, e))?;
    let size = file.metadata().map_err(|e| io(path, e))?.len();
    let mut text = Text {
        codes: Vec::new(),
        names: Vec::new(),
        name_ends: Vec::new(),
        fragments: Vec::new(),
    };
    if size == 0 {
        return Ok(text);
    }
    // SAFETY: read-only mapping of a reference file that is not modified during the build.
    let data = unsafe { memmap2::Mmap::map(&file) }.map_err(|e| io(path, e))?;
    text.codes.reserve(data.len());
    // Offset in the current record, and whether the previous position was a base.
    let (mut offset, mut in_run, mut any) = (0u64, false, true);
    // The header line of the current record, with those of the empty records before it.
    let mut header: Vec<u8> = Vec::new();
    for line in data.split(|b| *b == b'\n') {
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
                    text.fragments
                        .push([text.codes.len() as u64, record, offset]);
                    in_run = true;
                }
                text.codes.push(class);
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
    if text.codes.len() as u64 > MAX_BASES {
        return Err(Error::Reference(format!(
            "{}: {} bases; the native index holds at most {MAX_BASES}",
            path.display(),
            text.codes.len()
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

/// Builds the index of `fasta` at `out` (which is overwritten; callers that share the place
/// write under a temporary name and rename).
pub fn build(fasta: &Path, out: &Path, options: &BuildOptions) -> Result<BuildReport, Error> {
    let rate = u64::from(options.sa_rate.max(1));
    let started = Instant::now();
    let source_size = std::fs::metadata(fasta).map_err(|e| io(fasta, e))?.len();
    let mut text = read(fasta)?;
    let read_seconds = started.elapsed().as_secs_f64();
    let bases = text.codes.len() as u64;
    let mut counts = [0u64; 4];
    for c in &text.codes {
        counts[*c as usize] += 1;
    }

    let mut suffix_seconds = 0.0;
    let mut pack_seconds = 0.0;
    let timed = |total: &mut f64, since: Instant| *total += since.elapsed().as_secs_f64();

    let at = Instant::now();
    let suffixes = Suffixes::of(&text.codes, options.force_64bit)?;
    timed(&mut suffix_seconds, at);
    let at = Instant::now();
    let (forward, primary_forward) = suffixes.transform(&text.codes, options.threads);
    let samples: Vec<u32> = (0..sample_count(bases, rate))
        .map(|i| suffixes.row(i * rate, bases) as u32)
        .collect();
    drop(suffixes);
    timed(&mut pack_seconds, at);

    // The text itself, 2 bits per base, for local alignment.
    let mut packed = vec![0u64; bases.div_ceil(32) as usize];
    for (i, c) in text.codes.iter().enumerate() {
        packed[i / 32] |= u64::from(*c) << (2 * (i % 32));
    }

    text.codes.reverse();
    let at = Instant::now();
    let suffixes = Suffixes::of(&text.codes, options.force_64bit)?;
    timed(&mut suffix_seconds, at);
    let at = Instant::now();
    let (reverse, primary_reverse) = suffixes.transform(&text.codes, options.threads);
    drop(suffixes);
    text.codes = Vec::new();

    let fragments: Vec<u64> = text.fragments.iter().flatten().copied().collect();
    let sections: [&[u8]; SECTIONS] = [
        &text.names,
        bytes_of(&text.name_ends),
        bytes_of(&fragments),
        bytes_of(&forward),
        bytes_of(&reverse),
        bytes_of(&samples),
        bytes_of(&packed),
    ];
    debug_assert_eq!(sections[3].len() as u64, rank_bytes(bases));
    let pad = |n: u64| n.div_ceil(64) * 64;
    let mut header = [0u64; HEADER_WORDS];
    header[0] = MAGIC;
    header[1] = u64::from(FORMAT_VERSION) | BYTE_ORDER << 32;
    header[2] = bases;
    header[3] = primary_forward;
    header[4] = primary_reverse;
    header[5] = rate;
    header[6] = BLOCK_ROWS;
    header[7] = text.name_ends.len() as u64;
    header[8] = text.fragments.len() as u64;
    header[9..13].copy_from_slice(&counts);
    header[13] = source_size;
    let sha = options.source_sha256.as_bytes();
    if sha.len() == 64 && sha.iter().all(u8::is_ascii_hexdigit) {
        for (word, chunk) in header[14..22].iter_mut().zip(sha.chunks_exact(8)) {
            *word = u64::from_le_bytes(chunk.try_into().expect("8"));
        }
    }
    let mut offset = pad(HEADER_WORDS as u64 * 8);
    for (s, section) in sections.iter().enumerate() {
        header[22 + 2 * s] = offset;
        header[23 + 2 * s] = section.len() as u64;
        offset = pad(offset + section.len() as u64);
    }
    header[SIZE_WORD] = offset;

    let file = std::fs::File::create(out).map_err(|e| io(out, e))?;
    let mut w = std::io::BufWriter::with_capacity(1 << 20, file);
    let mut written = 0u64;
    let mut put = |bytes: &[u8]| -> std::io::Result<()> {
        w.write_all(bytes)?;
        let end = pad(written + bytes.len() as u64);
        w.write_all(&vec![0u8; (end - written - bytes.len() as u64) as usize])?;
        written = end;
        Ok(())
    };
    put(bytes_of(&header)).map_err(|e| io(out, e))?;
    for section in sections {
        put(section).map_err(|e| io(out, e))?;
    }
    w.flush().map_err(|e| io(out, e))?;
    timed(&mut pack_seconds, at);
    Ok(BuildReport {
        records: text.name_ends.len() as u64,
        bases,
        fragments: text.fragments.len() as u64,
        file_bytes: offset,
        read_seconds,
        suffix_seconds,
        pack_seconds,
    })
}
