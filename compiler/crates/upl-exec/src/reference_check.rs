//! The reference check of the auxiliary sequences of a protocol (`W0610`,
//! `spec/encoding.md` 7): a readout or component that shares a run of `k` nt or more with a
//! transcript of the bound reference, in either orientation, could hybridise to that RNA in the
//! sample. Exact shared k-mers over the transcriptome as the executor extracts it from the GTF
//! and the FASTA (`upl_align::gtf::write_transcripts`, streamed, no file written); every
//! transcript is checked (expression is not weighed). Deterministic: the hits come in order of
//! the longest shared run, then of the transcript in the transcriptome.
//!
//! How long a run is worth a warning depends on the size of the reference and on the length
//! of the sequence ([`threshold`]): the scan keeps every run of [`MIN_RUN`] nt or more, counts
//! the transcript bases it reads, and the caller reports the runs that reach the threshold of
//! their sequence.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use upl_align::gtf::GeneTable;
use upl_plan::Plan;

/// A transcript sharing a run of at least `k` nt with an auxiliary sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReferenceHit {
    /// The `transcript.fa` record (`{gene_id}_{transcript_id}`).
    pub record: String,
    /// The transcript id.
    pub transcript: String,
    /// The gene, as off-target lists write it (its name, else its id).
    pub gene: String,
    /// The longest exact run shared, in nt.
    pub shared: usize,
    /// Whether the run is shared by the reverse complement of the sequence (the sequence as
    /// written pairs with the transcript); `false`: the sequence as written occurs in it.
    pub reverse_complement: bool,
}

/// The shortest shared run the check ever reports, and the length of the seeds of the scan:
/// a run below it is not looked for. Inferred from Moffitt 2016's 11-nt rule
/// (`spec/encoding.md` 7).
pub const MIN_RUN: usize = upl_check::encoding::MAX_SHARED_REFERENCE;

/// The chance level of [`threshold`]: the expected number of runs of the threshold length
/// that a random sequence shares with the reference is at most this. A constant of the
/// compiler, not a protocol setting (`spec/encoding.md` 7, `spec/notes/w0610-hg38`): 0.05
/// warns about 1 % of random 20-mers on the human transcriptome and none of the
/// standard-library sequences of 18 nt or more.
pub const CHANCE_LEVEL: f64 = 0.05;

/// The run length from which a sequence of `length` nt is reported against a reference of
/// `transcript_bases` bases (`W0610`): the smallest `k >= MIN_RUN` with
/// `(length - k + 1) * 2 * transcript_bases / 4^k <= CHANCE_LEVEL`, at most `length`. The
/// left side is the expected number of exact runs of `k` nt that a uniform random sequence
/// shares with that many bases read on both strands. "At most `length`": a sequence too short
/// to meet the level is reported when the whole of it occurs in a transcript. A sequence
/// shorter than [`MIN_RUN`] has the threshold [`MIN_RUN`], which it cannot reach.
pub fn threshold(length: usize, transcript_bases: u64) -> usize {
    let mut k = MIN_RUN;
    while k < length && expected_runs(length, k, transcript_bases) > CHANCE_LEVEL {
        k += 1;
    }
    k
}

/// The expected number of exact runs of `k` nt that a uniform random sequence of `length` nt
/// shares with `transcript_bases` bases read on both strands:
/// `(length - k + 1) * 2 * transcript_bases / 4^k` (0 when `k > length`).
pub fn expected_runs(length: usize, k: usize, transcript_bases: u64) -> f64 {
    if k > length {
        return 0.0;
    }
    (length - k + 1) as f64 * 2.0 * transcript_bases as f64 / 4f64.powi(k as i32)
}

fn base(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

/// Upper case, `U` as `T`; other letters kept (they match nothing).
fn normalise(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            c => c,
        })
        .collect()
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            c => *c,
        })
        .collect()
}

/// Calls `f(start, code)` for each k-mer of only `ACGT`/`U` (2-bit codes, `k <= 32`).
fn kmers(seq: &[u8], k: usize, mut f: impl FnMut(usize, u64)) {
    let mask = if k >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let (mut code, mut run) = (0u64, 0usize);
    for (i, b) in seq.iter().enumerate() {
        match base(*b) {
            Some(c) => {
                code = ((code << 2) | c) & mask;
                run += 1;
                if run >= k {
                    f(i + 1 - k, code);
                }
            }
            None => run = 0,
        }
    }
}

/// Finds the shared runs of `>= k` nt between a set of query sequences and the transcripts
/// fed to [`SharedKmers::scan`] one by one.
pub struct SharedKmers {
    k: usize,
    /// The query sequences: as written, and their reverse complement (normalised).
    queries: Vec<[Vec<u8>; 2]>,
    /// k-mer code -> (query, orientation, start).
    seeds: HashMap<u64, Vec<(usize, usize, usize)>>,
    /// One bit per value of the low [`FILTER_BITS`] bits of a k-mer code: set when a seed has
    /// them. Read before `seeds`, so that a k-mer of the transcriptome that no query holds
    /// (nearly all of them) costs one lookup in a table that stays in the cache and no hash.
    filter: Vec<u64>,
    /// (query, transcript order) -> best hit.
    best: BTreeMap<(usize, usize), ReferenceHit>,
    scanned: usize,
    /// Bases of the transcripts scanned.
    bases: u64,
}

/// 2^20 bits (128 KiB): the last 10 bases of a k-mer.
const FILTER_BITS: u32 = 20;

fn filter_slot(code: u64) -> (usize, u64) {
    let low = code & ((1 << FILTER_BITS) - 1);
    ((low >> 6) as usize, 1 << (low & 63))
}

impl SharedKmers {
    /// `k` is clamped to 4..=32.
    pub fn new(queries: &[(String, String)], k: usize) -> SharedKmers {
        let k = k.clamp(4, 32);
        let mut seeds: HashMap<u64, Vec<(usize, usize, usize)>> = HashMap::new();
        let queries: Vec<[Vec<u8>; 2]> = queries
            .iter()
            .map(|(_, s)| {
                let fwd = normalise(s.as_bytes());
                let rc = reverse_complement(&fwd);
                [fwd, rc]
            })
            .collect();
        for (q, pair) in queries.iter().enumerate() {
            for (o, seq) in pair.iter().enumerate() {
                kmers(seq, k, |start, code| {
                    seeds.entry(code).or_default().push((q, o, start))
                });
            }
        }
        let mut filter = vec![0u64; 1 << (FILTER_BITS - 6)];
        for code in seeds.keys() {
            let (word, bit) = filter_slot(*code);
            filter[word] |= bit;
        }
        SharedKmers {
            k,
            queries,
            seeds,
            filter,
            best: BTreeMap::new(),
            scanned: 0,
            bases: 0,
        }
    }

    /// Looks at one transcript; `gene` and `transcript` label its hits.
    pub fn scan(&mut self, record: &str, transcript: &str, gene: &str, seq: &[u8]) {
        let order = self.scanned;
        self.scanned += 1;
        self.bases += seq.len() as u64;
        if self.seeds.is_empty() {
            return;
        }
        let seq = normalise(seq);
        let mut found: Vec<(usize, usize, usize)> = Vec::new();
        kmers(&seq, self.k, |at, code| {
            let (word, bit) = filter_slot(code);
            if self.filter[word] & bit == 0 {
                return;
            }
            if let Some(list) = self.seeds.get(&code) {
                for &(q, o, start) in list {
                    // The run along this diagonal, extended both ways.
                    let query = &self.queries[q][o];
                    let (mut left, mut right) = (0, self.k);
                    while left < start && left < at && query[start - left - 1] == seq[at - left - 1]
                    {
                        left += 1;
                    }
                    while start + right < query.len()
                        && at + right < seq.len()
                        && query[start + right] == seq[at + right]
                    {
                        right += 1;
                    }
                    found.push((q, o, left + right));
                }
            }
        });
        for (q, o, shared) in found {
            let better = self.best.get(&(q, order)).is_none_or(|h| shared > h.shared);
            if better {
                self.best.insert(
                    (q, order),
                    ReferenceHit {
                        record: record.to_string(),
                        transcript: transcript.to_string(),
                        gene: gene.to_string(),
                        shared,
                        reverse_complement: o == 1,
                    },
                );
            }
        }
    }

    /// The hits of each query, in query order: the longest shared run first, then in order of
    /// the transcripts scanned.
    pub fn finish(self) -> Vec<Vec<ReferenceHit>> {
        let mut out: Vec<Vec<(usize, ReferenceHit)>> = vec![Vec::new(); self.queries.len()];
        for ((q, order), hit) in self.best {
            out[q].push((order, hit));
        }
        out.into_iter()
            .map(|mut hits| {
                hits.sort_by(|a, b| b.1.shared.cmp(&a.1.shared).then(a.0.cmp(&b.0)));
                hits.into_iter().map(|(_, h)| h).collect()
            })
            .collect()
    }
}

/// The transcripts (`(record, sequence)`) sharing a run of `>= k` nt with each query
/// `(name, sequence)`, in either orientation; see [`SharedKmers`]. Gene and transcript ids are
/// read from the record name (`{gene_id}_{transcript_id}`).
pub fn shared_kmer_hits(
    transcripts: &[(String, Vec<u8>)],
    queries: &[(String, String)],
    k: usize,
) -> Vec<Vec<ReferenceHit>> {
    let mut m = SharedKmers::new(queries, k);
    for (record, seq) in transcripts {
        let (gene, transcript) = record.split_once('_').unwrap_or((record, record));
        m.scan(record, transcript, gene, seq);
    }
    m.finish()
}

/// A `Write` that hands each record of a one-line-per-sequence FASTA to a function.
struct Records<F: FnMut(&str, &[u8])> {
    line: Vec<u8>,
    header: Option<String>,
    f: F,
}

impl<F: FnMut(&str, &[u8])> std::io::Write for Records<F> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        for &b in buf {
            if b != b'\n' {
                self.line.push(b);
                continue;
            }
            if let Some(name) = self.line.strip_prefix(b">") {
                self.header = Some(String::from_utf8_lossy(name).into_owned());
            } else if let Some(name) = self.header.take() {
                (self.f)(&name, &self.line);
            }
            self.line.clear();
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// What [`auxiliary_hits`] found, and what it cost.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Searched {
    /// Per query, in query order: its hits (see [`SharedKmers::finish`]).
    pub hits: Vec<Vec<ReferenceHit>>,
    /// Transcripts read.
    pub transcripts: usize,
    /// Their bases, summed: the size of the reference for [`threshold`].
    pub transcript_bases: u64,
    /// Wall-clock seconds by part, in order: `gene_table` (the genes of the annotation),
    /// `transcripts` (reading the exons and splicing them from the FASTA), `scan` (looking for
    /// shared runs).
    pub parts: Vec<(&'static str, f64)>,
}

/// `W0610` for a plan: the transcripts of the plan's reference (from its GTF and FASTA, as the
/// executor extracts them) sharing a run of `>= k` nt with each `(name, sequence)`, in either
/// orientation; every transcript is checked, and its bases are counted. The caller keeps the
/// hits that reach the [`threshold`] of their sequence. `Err`: why the check could not run (no
/// reference, no GTF, files unreadable).
pub fn auxiliary_hits(
    plan: &Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
    sequences: &[(String, String)],
    k: usize,
) -> Result<Searched, String> {
    use std::time::Instant;
    let resolved =
        crate::bind::resolve_reference(plan, genomes, base_dir).map_err(|(_, message)| message)?;
    let entry = &resolved.entry;
    let fasta_path = entry
        .fasta
        .as_ref()
        .ok_or_else(|| format!("reference `{}` has no `fasta`", entry.name))?;
    let gtf = entry
        .gtf
        .as_ref()
        .ok_or_else(|| format!("reference `{}` has no `gtf`", entry.name))?;
    let started = Instant::now();
    let fasta = upl_ref::Fasta::open(fasta_path).map_err(|e| e.to_string())?;
    let genes = GeneTable::read(gtf).map_err(|e| e.to_string())?;
    let table_seconds = started.elapsed().as_secs_f64();
    let mut m = SharedKmers::new(sequences, k);
    let mut scan_seconds = 0.0;
    let started = Instant::now();
    let mut sink = Records {
        line: Vec::new(),
        header: None,
        f: |record: &str, seq: &[u8]| {
            let at = Instant::now();
            let key = genes.gene_of(record);
            m.scan(record, &genes.transcript_id(record), &genes.label(key), seq);
            scan_seconds += at.elapsed().as_secs_f64();
        },
    };
    upl_align::gtf::write_transcripts(gtf, &fasta, &mut sink).map_err(|e| e.to_string())?;
    drop(sink);
    let read_seconds = (started.elapsed().as_secs_f64() - scan_seconds).max(0.0);
    Ok(Searched {
        transcripts: m.scanned,
        transcript_bases: m.bases,
        hits: m.finish(),
        parts: vec![
            ("gene_table", table_seconds),
            ("transcripts", read_seconds),
            ("scan", scan_seconds),
        ],
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_runs_in_either_orientation() {
        let transcripts = vec![
            (
                "G1_T1".to_string(),
                b"ttttACGTACGGATCCATGCAAGGttttGGGGCCCC".to_vec(),
            ),
            ("G2_T2".to_string(), b"AAAAAAAAAAAAAAAAAAAAAAAAA".to_vec()),
            // The reverse complement of the 16 nt shared with T1, with one mismatch at 9.
            ("G3_T3".to_string(), b"CCTTGCATTGATCCGTACGT".to_vec()),
        ];
        let queries = vec![
            ("planted".to_string(), "ACGTACGGATCCATGCAAGG".to_string()),
            ("other".to_string(), "CGCGTATATGCGCATATCGC".to_string()),
            // Reverse complement of a 14-nt run of T1, in RNA letters.
            ("rc".to_string(), "uugcauggauccgu".to_string()),
        ];
        let hits = shared_kmer_hits(&transcripts, &queries, 14);
        assert_eq!(hits.len(), 3);
        // planted: 20 nt with T1 (as written); T3 holds its reverse complement broken by a
        // mismatch into runs of 8 and 11 nt: no hit.
        assert_eq!(hits[0].len(), 1);
        assert_eq!(hits[0][0].transcript, "T1");
        assert_eq!(hits[0][0].gene, "G1");
        assert_eq!(hits[0][0].shared, 20);
        assert!(!hits[0][0].reverse_complement);
        assert!(hits[1].is_empty());
        assert_eq!(hits[2].len(), 1);
        assert_eq!(hits[2][0].transcript, "T1");
        assert_eq!(hits[2][0].shared, 14);
        assert!(hits[2][0].reverse_complement);
        // Below k: no hit.
        let short = shared_kmer_hits(&transcripts, &queries[2..], 15);
        assert!(short[0].is_empty());
    }

    /// The table read before the seeds holds the last 10 bases of each seed: a k-mer of
    /// the transcript that ends like a seed and starts otherwise passes it and is no hit.
    #[test]
    fn the_prefilter_does_not_decide_a_hit() {
        let query = "ACGTACGGATCCATGCAAGG";
        let queries = vec![("q".to_string(), query.to_string())];
        // Every 14-mer of the transcript shares its last 10 bases with a 14-mer of the
        // query at most; the first 4 differ.
        let near = format!("TTTT{}", &query[4..14]);
        let transcripts = vec![
            ("A_a".to_string(), near.clone().into_bytes()),
            ("B_b".to_string(), query.as_bytes()[..14].to_vec()),
        ];
        let m = SharedKmers::new(&queries, 14);
        let mut passes = 0;
        kmers(near.as_bytes(), 14, |_, code| {
            let (word, bit) = filter_slot(code);
            passes += usize::from(m.filter[word] & bit != 0);
            assert!(!m.seeds.contains_key(&code));
        });
        assert_eq!(passes, 1);
        let hits = shared_kmer_hits(&transcripts, &queries, 14);
        assert_eq!(hits[0].len(), 1);
        assert_eq!((hits[0][0].gene.as_str(), hits[0][0].shared), ("B", 14));
    }

    /// `spec/notes/w0610-hg38`: the human transcriptome (GRCh38, Ensembl 113) has
    /// 564,119,462 transcript bases.
    #[test]
    fn the_threshold_grows_with_the_reference_and_the_sequence() {
        const HG38: u64 = 564_119_462;
        assert_eq!(threshold(20, HG38), 18);
        assert_eq!(threshold(30, HG38), 19);
        assert_eq!(threshold(72, HG38), 21);
        // The table of the note.
        for (bases, expected) in [
            (100_000, [14, 14, 14]),
            (1_000_000, [15, 15, 16]),
            (4_600_000, [16, 16, 17]),
            (35_000_000, [17, 18, 19]),
        ] {
            assert_eq!(
                [20, 30, 72].map(|l| threshold(l, bases)),
                expected,
                "{bases}"
            );
        }
        // Small references keep 14 nt, up to the sizes the note gives (959 kb for a
        // 20-mer, 395 kb for a 30-mer, 114 kb for 72 nt).
        assert_eq!(threshold(20, 0), 14);
        assert_eq!((threshold(20, 958_000), threshold(20, 960_000)), (14, 15));
        assert_eq!((threshold(30, 394_000), threshold(30, 396_000)), (14, 15));
        assert_eq!((threshold(72, 113_000), threshold(72, 115_000)), (14, 15));
        // At most the length of the sequence; a sequence too short to hold a run of 14 nt
        // keeps 14.
        assert_eq!(threshold(15, HG38), 15);
        assert_eq!(threshold(18, u64::MAX), 18);
        assert_eq!(threshold(14, HG38), 14);
        assert_eq!(threshold(10, HG38), 14);
        // The level is met at the threshold and not one below it.
        let expected = |l: usize, k: usize| expected_runs(l, k, HG38);
        assert!(expected(20, 18) <= CHANCE_LEVEL && expected(20, 17) > CHANCE_LEVEL);
        assert!(expected(72, 21) <= CHANCE_LEVEL && expected(72, 20) > CHANCE_LEVEL);
        assert!((expected(20, 18) - 0.0493).abs() < 1e-4);
    }

    #[test]
    fn the_bases_of_the_transcripts_are_counted() {
        let mut m = SharedKmers::new(
            &[("q".to_string(), "ACGTACGGATCCATGCAAGG".to_string())],
            MIN_RUN,
        );
        m.scan("A_a", "a", "A", b"GGATCCATGCAAGGTT");
        m.scan("B_b", "b", "B", b"ACGTNNNN");
        assert_eq!((m.scanned, m.bases), (2, 24));
        // Also without a query that can seed.
        let mut m = SharedKmers::new(&[("q".to_string(), "ACGT".to_string())], MIN_RUN);
        m.scan("A_a", "a", "A", b"GGATCCATGCAAGGTT");
        assert_eq!(m.bases, 16);
    }

    #[test]
    fn longest_run_first_and_deterministic() {
        let transcripts = vec![
            ("A_a".to_string(), b"GGATCCATGCAAGGTT".to_vec()),
            ("B_b".to_string(), b"ACGTACGGATCCATGCAAGG".to_vec()),
        ];
        let queries = vec![("q".to_string(), "ACGTACGGATCCATGCAAGG".to_string())];
        let hits = shared_kmer_hits(&transcripts, &queries, 14);
        let order: Vec<_> = hits[0]
            .iter()
            .map(|h| (h.gene.as_str(), h.shared))
            .collect();
        assert_eq!(order, [("B", 20), ("A", 14)]);
        assert_eq!(hits, shared_kmer_hits(&transcripts, &queries, 14));
    }
}
