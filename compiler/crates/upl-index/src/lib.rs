//! In-process search back ends of the U-Probe compiler (`compiler/spec/native-index.md`).
//!
//! Two searches of U-Probe have an exact definition, so a program that implements the
//! definition gives the results of the external program on every input:
//!
//! - **Exhaustive mismatch search** ([`Index::search`]): every end-to-end placement of a read
//!   with at most N substitutions and no indel, on the strands asked: the hit set of
//!   `bowtie -v N -a [--norc|--nofw]` (Bowtie 1). [`build`] writes a bidirectional FM-index of
//!   a FASTA file (the transcriptome or the genome); [`Index::open`] maps it into memory.
//! - **Exhaustive local alignment** ([`Index::local_search`], [`local`]): every locus where
//!   a read aligns locally with the scoring of `bowtie2 --very-sensitive-local` and at least
//!   its minimum score, found from exact seeds with a proven guarantee
//!   (`compiler/spec/native-local.md`). Not Bowtie 2's hit set: a superset of it.
//! - **k-mer counts** ([`kmer::max_counts`]): how often the k-mers of the queries occur in a
//!   FASTA file, canonical or stranded: the counts of `jellyfish count [-C]` followed by
//!   `jellyfish query`, found in one pass over the file without an index.
//!
//! The crate knows nothing of U-Probe: `upl-align` puts both behind its back-end traits.
//!
//! Byte order: the index file is little-endian and is used as mapped, so the crate builds
//! on little-endian targets only.

#[cfg(target_endian = "big")]
compile_error!("upl-index reads its index files as mapped and supports little-endian targets only");

mod blockwise;
mod build;
mod file;
mod fm;
pub mod kmer;
pub mod local;
mod search;

pub use build::{build, default_memory, parse_memory, BuildOptions, BuildReport};
pub use file::{Index, Info};
pub use local::{LocalHit, LocalOptions, LocalSearch};
pub use search::{Hit, Strands};

use std::fmt;

/// The version of the index file format ([`file`]): an index of another version is refused.
pub const FORMAT_VERSION: u32 = 2;

/// Rows between two sampled suffix-array values by default (`BuildOptions::sa_rate`).
pub const DEFAULT_SA_RATE: u32 = 16;

/// The most substitutions a search may allow (the range of Bowtie's `-v`).
pub const MAX_MISMATCHES: u8 = 3;

/// The longest reference, in bases outside gaps: suffix-array samples and rank counters are
/// 32-bit.
pub const MAX_BASES: u64 = u32::MAX as u64 - 1;

/// The largest k of [`kmer::max_counts`]: a k-mer is held in 128 bits.
pub const MAX_K: usize = 63;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// A file could not be read or written.
    Io(String),
    /// The file is not an index of this format version, or is damaged.
    Format(String),
    /// The reference cannot be indexed with the semantics of Bowtie (see the message).
    Reference(String),
    /// The search is outside what Bowtie defines; the message is Bowtie's own where it has one.
    Query(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            Error::Io(m) | Error::Format(m) | Error::Reference(m) | Error::Query(m) => {
                f.write_str(m)
            }
        }
    }
}

impl std::error::Error for Error {}

pub(crate) fn io(path: &std::path::Path, e: std::io::Error) -> Error {
    Error::Io(format!("{}: {e}", path.display()))
}
