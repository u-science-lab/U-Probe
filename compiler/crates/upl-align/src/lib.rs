//! Alignment and k-mer back ends of the U-Probe compiler (`compiler/spec/align.md`).
//!
//! U-Probe 0.7.0 answers three questions with external programs: which transcripts hold a
//! site of a sequence (Bowtie 1 exhaustively within N substitutions, or Bowtie 2 local
//! alignment), where a sequence aligns in the genome (Bowtie 2), and how often its k-mers
//! occur in the genome (Jellyfish). This crate runs the same programs with the same
//! parameters as child processes, streaming queries in and hits out, and manages the indexes
//! in the directory layout of 0.7.0 so that either program can use what the other built.
//!
//! - [`tools`]: finding the programs (`UPL_TOOLS_DIR`, then `PATH`), versions, install hints.
//! - [`gtf`]: the exon lines of a GTF as 0.7.0 reads them: gene keys, names, biotypes,
//!   transcript records, and the transcriptome FASTA (`transcript.fa`).
//! - [`index`]: where indexes live, building them, their identity and staleness.
//! - [`fold`]: minimum free energies from `RNAfold` (ViennaRNA), as 0.7.0 `fold_score`, or
//!   the same energies in process (`upl-fold`, `compiler/spec/native-fold.md`).
//! - [`blast`]: `blastn-short` of a set of oligos against itself (0.7.0
//!   `cross_hybridization`).
//! - [`xhyb`]: its in-process counterpart, an exhaustive search with blastn-short's scores
//!   that finds every conflict blastn finds (`compiler/spec/cross-hybridization.md`).
//! - [`search`]: the [`search::Searcher`] and [`search::KmerCounter`] traits and their
//!   process-backed implementations.
//! - [`native`]: the same traits answered in process by `upl-index` (the hit set of Bowtie 1
//!   and the counts of Jellyfish, `compiler/spec/native-index.md`), and [`Backend`], the
//!   choice between the two.

pub mod blast;
pub mod fold;
pub mod gtf;
pub mod index;
pub mod native;
pub mod search;
pub mod tools;
pub mod xhyb;

use std::fmt;

/// Which implementation answers the searches that have an in-process one
/// (`--backend`): `mapped_genes` (end to end and local), `mapped_sites`, `kmer_count` and
/// `fold`. The local search is defined differently from Bowtie 2's (`spec/native-local.md`).
/// `cross_hybridization` runs blastn whatever is asked (`search: seeded`, the default);
/// `search: exhaustive` opts into the in-process [`xhyb`] search, under any back end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Backend {
    /// The external programs, as U-Probe 0.7.0.
    External,
    /// The in-process back ends (the default).
    #[default]
    Native,
    /// Per search, whichever is ready: the native index when it exists, else the external
    /// index when it exists and its program is installed, else the native one (built when
    /// building is allowed). k-mer counts: in process, except a genome-wide count whose
    /// Jellyfish table exists. `fold`: in process.
    Auto,
}

impl Backend {
    pub fn parse(word: &str) -> Option<Backend> {
        match word {
            "external" => Some(Backend::External),
            "native" => Some(Backend::Native),
            "auto" => Some(Backend::Auto),
            _ => None,
        }
    }
    pub fn as_str(self) -> &'static str {
        match self {
            Backend::External => "external",
            Backend::Native => "native",
            Backend::Auto => "auto",
        }
    }
}

/// What went wrong in a back end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorKind {
    /// A program is not installed (not in `UPL_TOOLS_DIR`, not on `PATH`).
    MissingProgram,
    /// An index is not built, or incomplete.
    MissingIndex,
    /// An index was built from other reference files than the bound ones.
    StaleIndex,
    /// A program ran and failed, or wrote something unexpected.
    Failed,
    /// A file could not be read or written.
    Io,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlignError {
    pub kind: ErrorKind,
    pub message: String,
}

impl AlignError {
    pub fn new(kind: ErrorKind, message: impl Into<String>) -> AlignError {
        AlignError {
            kind,
            message: message.into(),
        }
    }
    pub fn io(path: &std::path::Path, e: std::io::Error) -> AlignError {
        AlignError::new(ErrorKind::Io, format!("{}: {e}", path.display()))
    }
    pub fn failed(message: impl Into<String>) -> AlignError {
        AlignError::new(ErrorKind::Failed, message)
    }
}

impl fmt::Display for AlignError {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for AlignError {}

impl From<upl_ref::RefError> for AlignError {
    fn from(e: upl_ref::RefError) -> AlignError {
        AlignError::new(ErrorKind::Io, e.to_string())
    }
}

/// The reverse complement U-Probe writes for transcript sequences (`uprobe.core.utils.BASEMAP`):
/// IUPAC codes are complemented with their case kept, any other byte is left as it is.
pub fn reverse_complement_iupac(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| {
            let c = match b.to_ascii_uppercase() {
                b'A' => b'T',
                b'T' | b'U' => b'A',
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
                b'S' | b'W' | b'N' => b.to_ascii_uppercase(),
                _ => return b,
            };
            if b.is_ascii_lowercase() {
                c.to_ascii_lowercase()
            } else {
                c
            }
        })
        .collect()
}

/// The reverse complement of an upper-case query (`ACGT`; anything else becomes `N`).
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        })
        .collect()
}
