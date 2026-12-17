//! The in-process back ends: [`Native`] answers [`Searcher`] from an FM-index of `upl-index`
//! with the hit set of Bowtie 1 (`bowtie -v N -a`) end to end, and with the exhaustive local
//! search in place of Bowtie 2 (`compiler/spec/native-local.md`: every alignment Bowtie 2
//! reports, and those its heuristics miss); [`NativeKmers`] answers [`KmerCounter`] by one
//! pass over the genome FASTA with the counts of Jellyfish. The results come in the types of
//! the external programs, so everything after the search is one code path.

use crate::search::{intern, Clock, Hit, Hits, KmerCounter, Mode, Names, Params, Searcher, Strand};
use crate::{AlignError, ErrorKind};
use std::path::Path;
use std::time::Instant;

/// The name the lock file and the logs give the in-process back ends.
pub const PROGRAM: &str = "upl-index";

/// What the lock file records as the version: the crate and the index format.
pub fn version() -> String {
    format!(
        "{} (index format {})",
        env!("CARGO_PKG_VERSION"),
        upl_index::FORMAT_VERSION
    )
}

pub(crate) fn error(e: upl_index::Error) -> AlignError {
    let kind = match &e {
        upl_index::Error::Io(_) => ErrorKind::Io,
        upl_index::Error::Format(_) => ErrorKind::StaleIndex,
        upl_index::Error::Reference(_) | upl_index::Error::Query(_) => ErrorKind::Failed,
    };
    AlignError::new(kind, format!("{PROGRAM}: {e}"))
}

/// An FM-index of `upl-index`, memory-mapped.
pub struct Native {
    index: upl_index::Index,
    clock: Clock,
}

impl Native {
    pub fn open(path: &Path) -> Result<Native, AlignError> {
        Ok(Native {
            index: upl_index::Index::open(path).map_err(error)?,
            clock: Clock::default(),
        })
    }

    pub fn info(&self) -> &upl_index::Info {
        self.index.info()
    }

    /// The index itself (the thermodynamic recall reads it directly).
    pub fn index(&self) -> &upl_index::Index {
        &self.index
    }
}

impl Searcher for Native {
    fn program(&self) -> &str {
        PROGRAM
    }
    fn clock(&self) -> &Clock {
        &self.clock
    }
    /// End to end: the hits Bowtie 1 reports for the same queries and parameters, equal
    /// `Hits`. Local: the exhaustive local search (`spec/native-local.md`), or the budgeted
    /// one (`Mode::Local { budgeted: true }`, section 6), at most [`LOCAL_CAP`] loci per
    /// query, the best first.
    fn search(&self, index: &Path, queries: &[&[u8]], params: &Params) -> Result<Hits, AlignError> {
        if index != self.index.path() {
            return Err(AlignError::failed(format!(
                "the native index {} is open, not {}",
                self.index.path().display(),
                index.display()
            )));
        }
        let strands = match params.strand {
            Strand::Both => upl_index::Strands::Both,
            Strand::Sense => upl_index::Strands::Forward,
            Strand::Antisense => upl_index::Strands::Reverse,
        };
        let mismatches = match params.mode {
            Mode::EndToEnd { mismatches } => mismatches,
            Mode::Local { budgeted } => {
                return self.local(queries, strands, params.threads.max(1), budgeted);
            }
        };
        let started = Instant::now();
        let found = self
            .index
            .search(queries, mismatches, strands, params.threads.max(1));
        self.clock.add(started);
        let mut names = Names::default();
        // Record of the index -> its number among the names met, as the Bowtie reader numbers.
        let mut ids: std::collections::HashMap<u32, u32> = std::collections::HashMap::new();
        let by_query: Vec<Vec<Hit>> = found
            .map_err(error)?
            .into_iter()
            .zip(queries)
            .map(|(hits, query)| {
                hits.into_iter()
                    .map(|h| Hit {
                        reference: *ids.entry(h.record).or_insert_with(|| {
                            intern(&mut names, &self.index.record_name(h.record))
                        }),
                        start: h.start,
                        end: h.start + query.len() as u64,
                        forward: h.forward,
                        mismatches: Some(h.mismatches),
                    })
                    .collect()
            })
            .collect();
        Ok(Hits::finish(names, by_query, true))
    }
}

/// The most loci of a query a local search reports, as `bowtie2 -k 100`: the first ones in
/// the order of the search (score, then record, strand, end; `spec/native-local.md`).
pub const LOCAL_CAP: usize = 100;

impl Native {
    fn local(
        &self,
        queries: &[&[u8]],
        strands: upl_index::Strands,
        threads: usize,
        budgeted: bool,
    ) -> Result<Hits, AlignError> {
        let started = Instant::now();
        let options = upl_index::LocalOptions {
            max_loci: Some(LOCAL_CAP),
            search: if budgeted {
                upl_index::LocalSearch::BUDGETED
            } else {
                upl_index::LocalSearch::Exhaustive
            },
            ..upl_index::LocalOptions::default()
        };
        let found = self
            .index
            .local_search_with(queries, strands, threads, &options);
        self.clock.add(started);
        let mut names = Names::default();
        let mut ids: std::collections::HashMap<u32, u32> = std::collections::HashMap::new();
        let by_query: Vec<Vec<Hit>> = found
            .map_err(error)?
            .into_iter()
            .map(|hits| {
                hits.into_iter()
                    .map(|h| Hit {
                        reference: *ids.entry(h.record).or_insert_with(|| {
                            intern(&mut names, &self.index.record_name(h.record))
                        }),
                        start: h.start,
                        end: h.end,
                        forward: h.forward,
                        mismatches: None,
                    })
                    .collect()
            })
            .collect();
        // The order of the search is kept: it is the order of the `-k` cap.
        Ok(Hits::finish(names, by_query, false))
    }
}

/// k-mer counts by one pass over a FASTA file per call; `index` of
/// [`KmerCounter::max_counts`] is the FASTA.
pub struct NativeKmers {
    /// A k-mer and its reverse complement are counted together (`jellyfish count -C`).
    pub canonical: bool,
    pub threads: usize,
    clock: Clock,
}

impl NativeKmers {
    pub fn new(canonical: bool, threads: usize) -> NativeKmers {
        NativeKmers {
            canonical,
            threads,
            clock: Clock::default(),
        }
    }
}

impl KmerCounter for NativeKmers {
    fn program(&self) -> &str {
        PROGRAM
    }
    fn clock(&self) -> &Clock {
        &self.clock
    }
    fn max_counts(
        &self,
        index: &Path,
        k: usize,
        queries: &[&[u8]],
    ) -> Result<Vec<Option<u64>>, AlignError> {
        let started = Instant::now();
        let counts = upl_index::kmer::max_counts(index, k, self.canonical, queries, self.threads);
        self.clock.add(started);
        counts.map_err(error)
    }
}
