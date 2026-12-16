//! The index file and its memory-mapped use.
//!
//! One little-endian file; every section starts at a multiple of 64 bytes.
//!
//! ```text
//! header, 40 words of 64 bits
//!    0      magic "UPLFMIDX"
//!    1      format version (low 32 bits), byte-order mark 0x01020304 (high 32 bits)
//!    2      n: bases of the text (the reference without its gaps)
//!    3, 4   row of `$` in the transform of the text, of the reversed text
//!    5      rows between two suffix-array samples
//!    6      rows per rank block (192)
//!    7, 8   number of records, of fragments
//!    9-12   number of A, C, G, T
//!    13     size in bytes of the FASTA file indexed
//!    14-21  its SHA-256 as 64 hex digits (the checksum of the lock file: whole file up to
//!           256 MiB, first and last MiB above), or zero bytes when the builder was given none
//!    22-35  seven sections as (offset, bytes): record names, record name ends, fragments,
//!           transform of the text, transform of the reversed text, suffix-array samples,
//!           the text
//!    36     size of the file in bytes
//!    37-39  zero
//! record names       the names (up to the first white space of the header line), concatenated
//! record name ends   one u64 per record: the end of its name in the section above
//! fragments          three u64 per maximal run of ACGT: start in the text, record, offset
//!                    in the record; sorted by start
//! transforms         rank blocks (`fm.rs`): n / 192 + 1 blocks of 64 bytes each
//! samples            one u32 per row r with r % rate == 0: the text position of its suffix
//! text               the text itself, 2 bits per base (A C G T = 0 1 2 3), 32 bases per
//!                    u64 from the low bits: what local alignment compares against
//! ```
//!
//! Format version 1 (before the text section) is refused: build the index again.

use crate::fm::{Fm, BLOCK_ROWS, BLOCK_WORDS};
use crate::{io, Error, FORMAT_VERSION};
use std::path::{Path, PathBuf};

pub(crate) const MAGIC: u64 = u64::from_le_bytes(*b"UPLFMIDX");
pub(crate) const BYTE_ORDER: u64 = 0x0102_0304;
pub(crate) const HEADER_WORDS: usize = 40;
pub(crate) const SECTIONS: usize = 7;
const NAMES: usize = 0;
const NAME_ENDS: usize = 1;
const FRAGMENTS: usize = 2;
const FORWARD: usize = 3;
const REVERSE: usize = 4;
const SAMPLES: usize = 5;
const TEXT: usize = 6;
/// Header word holding the size of the file.
pub(crate) const SIZE_WORD: usize = 22 + 2 * SECTIONS;

/// What the header of an index says.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Info {
    pub format_version: u32,
    /// Bases of the reference outside gaps.
    pub bases: u64,
    pub records: u64,
    /// Maximal runs of `ACGT`.
    pub fragments: u64,
    pub sa_rate: u32,
    pub block_rows: u32,
    /// Size of the FASTA file the index was built from.
    pub source_size: u64,
    /// Its checksum as the builder was given it; empty when it was given none.
    pub source_sha256: String,
    pub file_bytes: u64,
}

/// An index file mapped into memory. Cheap to share between threads; pages are read from
/// the file as the search touches them.
pub struct Index {
    map: memmap2::Mmap,
    path: PathBuf,
    info: Info,
    sections: [(usize, usize); SECTIONS],
    primary: [u64; 2],
    first: [u64; 4],
}

pub(crate) fn rank_bytes(bases: u64) -> u64 {
    ((bases + 1) / BLOCK_ROWS + 1) * (BLOCK_WORDS as u64) * 8
}

pub(crate) fn sample_count(bases: u64, rate: u64) -> u64 {
    (bases + 1).div_ceil(rate)
}

pub(crate) fn text_bytes(bases: u64) -> u64 {
    bases.div_ceil(32) * 8
}

impl Index {
    pub fn open(path: &Path) -> Result<Index, Error> {
        let file = std::fs::File::open(path).map_err(|e| io(path, e))?;
        // SAFETY: the mapping is read-only; the file is written once under a temporary name
        // and renamed, and is not modified afterwards by this program.
        let map = unsafe { memmap2::Mmap::map(&file) }.map_err(|e| io(path, e))?;
        let bad = |what: &str| Error::Format(format!("{}: {what}", path.display()));
        if map.len() < HEADER_WORDS * 8 {
            return Err(bad("not a upl-index file (too short)"));
        }
        let word = |i: usize| u64::from_le_bytes(map[i * 8..i * 8 + 8].try_into().expect("8"));
        if word(0) != MAGIC {
            return Err(bad("not a upl-index file"));
        }
        let version = (word(1) & 0xffff_ffff) as u32;
        if version != FORMAT_VERSION || word(1) >> 32 != BYTE_ORDER {
            return Err(bad(&format!(
                "index format version {version}, this program reads version {FORMAT_VERSION}: \
                 build the index again"
            )));
        }
        let (bases, rate, records, fragments) = (word(2), word(5), word(7), word(8));
        if word(SIZE_WORD) != map.len() as u64 {
            return Err(bad("the file is truncated"));
        }
        if rate == 0 || word(6) != BLOCK_ROWS || bases > crate::MAX_BASES {
            return Err(bad("unsupported parameters"));
        }
        let mut sections = [(0usize, 0usize); SECTIONS];
        for (s, section) in sections.iter_mut().enumerate() {
            let (offset, bytes) = (word(22 + 2 * s), word(23 + 2 * s));
            if offset % 64 != 0
                || offset
                    .checked_add(bytes)
                    .is_none_or(|e| e > word(SIZE_WORD))
            {
                return Err(bad("a section lies outside the file"));
            }
            *section = (offset as usize, bytes as usize);
        }
        let want = [
            sections[NAMES].1 as u64,
            records * 8,
            fragments * 24,
            rank_bytes(bases),
            rank_bytes(bases),
            sample_count(bases, rate) * 4,
            text_bytes(bases),
        ];
        if (0..SECTIONS).any(|s| sections[s].1 as u64 != want[s])
            || word(3) > bases
            || word(4) > bases
            || (9..13).map(word).sum::<u64>() != bases
        {
            return Err(bad("the header does not describe the file"));
        }
        let sha = &map[14 * 8..22 * 8];
        let info = Info {
            format_version: version,
            bases,
            records,
            fragments,
            sa_rate: rate as u32,
            block_rows: BLOCK_ROWS as u32,
            source_size: word(13),
            source_sha256: if sha.iter().all(u8::is_ascii_hexdigit) {
                String::from_utf8_lossy(sha).into_owned()
            } else {
                String::new()
            },
            file_bytes: word(SIZE_WORD),
        };
        let mut first = [1u64; 4];
        for c in 1..4 {
            first[c] = first[c - 1] + word(8 + c);
        }
        let index = Index {
            path: path.to_path_buf(),
            info,
            sections,
            primary: [word(3), word(4)],
            first,
            map,
        };
        if index.words(NAME_ENDS).last().copied().unwrap_or(0) != sections[NAMES].1 as u64 {
            return Err(bad("the record names do not fit their table"));
        }
        Ok(index)
    }

    pub fn info(&self) -> &Info {
        &self.info
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    fn bytes(&self, section: usize) -> &[u8] {
        let (offset, bytes) = self.sections[section];
        &self.map[offset..offset + bytes]
    }

    fn words(&self, section: usize) -> &[u64] {
        let bytes = self.bytes(section);
        // SAFETY: the mapping is page-aligned and the section offset a multiple of 64, so the
        // bytes are aligned for u64; `open` checked that the section lies in the file; any
        // bit pattern is a u64.
        unsafe { std::slice::from_raw_parts(bytes.as_ptr().cast::<u64>(), bytes.len() / 8) }
    }

    fn samples(&self) -> &[u32] {
        let bytes = self.bytes(SAMPLES);
        // SAFETY: as in `words`, for u32.
        unsafe { std::slice::from_raw_parts(bytes.as_ptr().cast::<u32>(), bytes.len() / 4) }
    }

    /// The transform of the text.
    pub(crate) fn forward(&self) -> Fm<'_> {
        Fm {
            blocks: self.words(FORWARD),
            primary: self.primary[0],
            first: self.first,
        }
    }

    /// The transform of the reversed text.
    pub(crate) fn reverse(&self) -> Fm<'_> {
        Fm {
            blocks: self.words(REVERSE),
            primary: self.primary[1],
            first: self.first,
        }
    }

    /// The name of a record: its header line up to the first white space.
    pub fn record_name(&self, record: u32) -> std::borrow::Cow<'_, str> {
        let ends = self.words(NAME_ENDS);
        let i = record as usize;
        let start = if i == 0 { 0 } else { ends[i - 1] as usize };
        String::from_utf8_lossy(&self.bytes(NAMES)[start..ends[i] as usize])
    }

    /// The text position of the suffix of a row: steps to the left until a sampled row.
    pub(crate) fn locate(&self, forward: &Fm, mut row: u64) -> u64 {
        let rate = u64::from(self.info.sa_rate);
        let mut steps = 0u64;
        while !row.is_multiple_of(rate) {
            match forward.step(row) {
                Some(next) => row = next,
                None => return steps,
            }
            steps += 1;
        }
        u64::from(self.samples()[(row / rate) as usize]) + steps
    }

    /// [`Index::locate`] for many rows at once, in place: the walks of several rows are
    /// interleaved so that their memory accesses overlap.
    pub(crate) fn locate_many(&self, forward: &Fm, rows: &mut [u64]) {
        const LANES: usize = 16;
        let rate = u64::from(self.info.sa_rate);
        let samples = self.samples();
        for chunk in rows.chunks_mut(LANES) {
            let mut steps = [0u64; LANES];
            let mut done = [false; LANES];
            let mut left = chunk.len();
            while left > 0 {
                for (n, row) in chunk.iter_mut().enumerate() {
                    if done[n] {
                        continue;
                    }
                    if row.is_multiple_of(rate) {
                        *row = u64::from(samples[(*row / rate) as usize]) + steps[n];
                    } else if let Some(next) = forward.step(*row) {
                        *row = next;
                        steps[n] += 1;
                        continue;
                    } else {
                        *row = steps[n];
                    }
                    done[n] = true;
                    left -= 1;
                }
            }
        }
    }

    /// The record and the offset in it of `length` bases at a text position; `None` when
    /// they are not inside one fragment (the placement would span a gap or two records).
    pub(crate) fn place(&self, position: u64, length: u64) -> Option<(u32, u64)> {
        let table = self.words(FRAGMENTS);
        let count = table.len() / 3;
        let (mut lo, mut hi) = (0usize, count);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if table[mid * 3] <= position {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let i = lo.checked_sub(1)?;
        let end = if lo < count {
            table[lo * 3]
        } else {
            self.info.bases
        };
        (position + length <= end).then(|| {
            (
                table[i * 3 + 1] as u32,
                table[i * 3 + 2] + (position - table[i * 3]),
            )
        })
    }

    /// The number of fragments (maximal runs of bases).
    pub(crate) fn fragment_count(&self) -> usize {
        self.words(FRAGMENTS).len() / 3
    }

    /// Fragment `i`: (start in the text, length, record, offset in the record).
    pub(crate) fn fragment(&self, i: usize) -> (u64, u64, u32, u64) {
        let table = self.words(FRAGMENTS);
        let end = if i + 1 < table.len() / 3 {
            table[(i + 1) * 3]
        } else {
            self.info.bases
        };
        (
            table[i * 3],
            end - table[i * 3],
            table[i * 3 + 1] as u32,
            table[i * 3 + 2],
        )
    }

    /// The fragment that holds a text position.
    pub(crate) fn fragment_at(&self, position: u64) -> usize {
        let table = self.words(FRAGMENTS);
        let (mut lo, mut hi) = (0usize, table.len() / 3);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if table[mid * 3] <= position {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        lo.saturating_sub(1)
    }

    /// The first fragment of `record` or of a later record (fragments are in record order).
    pub(crate) fn first_fragment(&self, record: u32) -> usize {
        let table = self.words(FRAGMENTS);
        let (mut lo, mut hi) = (0usize, table.len() / 3);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if table[mid * 3 + 1] < u64::from(record) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        lo
    }

    /// The base at a text position (0-3).
    #[inline]
    pub(crate) fn base(&self, position: u64) -> u8 {
        let text = self.words(TEXT);
        ((text[(position / 32) as usize] >> (2 * (position % 32))) & 3) as u8
    }

    /// The offset after the last base of a record (0 for a record without a base).
    pub fn record_length(&self, record: u32) -> u64 {
        let next = self.first_fragment(record + 1);
        if next == 0 || self.fragment(next - 1).2 != record {
            return 0;
        }
        let (_, length, _, offset) = self.fragment(next - 1);
        offset + length
    }

    /// Offsets `[from, to)` of a record as the index holds them: `ACGT`, and `N` for a gap;
    /// `to` is clipped to [`Index::record_length`].
    pub fn sequence(&self, record: u32, from: u64, to: u64) -> Vec<u8> {
        let mut codes = Vec::new();
        self.window(record, from, to, &mut codes);
        codes.into_iter().map(|c| b"ACGTN"[c as usize]).collect()
    }

    /// Offsets `[from, to)` of `record` as codes 0-3, and 4 for a gap (a position that is
    /// not a base: an IUPAC code or `-` of the FASTA). Positions before the first base and
    /// after the last base of the record are gaps too; `to` is clipped to the end of the
    /// last base. Returns that end.
    pub(crate) fn window(&self, record: u32, from: u64, to: u64, out: &mut Vec<u8>) -> u64 {
        out.clear();
        let mut f = self.first_fragment(record);
        // The end of the record's bases.
        let count = self.fragment_count();
        let mut last = f;
        while last < count && self.fragment(last).2 == record {
            last += 1;
        }
        if last == f {
            return from;
        }
        let (_, length, _, offset) = self.fragment(last - 1);
        let to = to.min(offset + length);
        if to <= from {
            return to;
        }
        out.resize((to - from) as usize, 4);
        // Skip the fragments that end before `from` (binary search within the record).
        let (mut lo, mut hi) = (f, last);
        while lo < hi {
            let mid = (lo + hi) / 2;
            let (_, length, _, offset) = self.fragment(mid);
            if offset + length <= from {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        f = lo;
        while f < last {
            let (start, length, _, offset) = self.fragment(f);
            if offset >= to {
                break;
            }
            let a = offset.max(from);
            let b = (offset + length).min(to);
            for o in a..b {
                out[(o - from) as usize] = self.base(start + (o - offset));
            }
            f += 1;
        }
        to
    }
}
