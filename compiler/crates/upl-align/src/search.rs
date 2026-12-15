//! "Search these sequences against this index with these parameters": the back-end traits
//! and their implementations on Bowtie, Bowtie 2 and Jellyfish child processes.
//!
//! Queries are streamed to the program's standard input and hits are read from its standard
//! output while it runs; nothing is written to disk. The command lines are those of U-Probe
//! 0.7.0 (`uprobe/core/attributes/_attributes.py`) except for the input and output arguments
//! (`compiler/spec/align.md`).
//!
//! Determinism. The result of a search is a function of the query set alone:
//! - hits are keyed by query and reference *name*, never by arrival order (with several
//!   threads the programs write queries in any order);
//! - Bowtie 1 hits of a query are sorted (reference name, position, strand);
//! - Bowtie 2 seeds its pseudo-random choices from the read name, sequence and qualities, so
//!   every read is named by its own sequence: the alignments of a sequence, and their order,
//!   do not depend on the other queries, their order, or the thread count.

use crate::tools::Tools;
use crate::{AlignError, ErrorKind};
use std::cell::Cell;
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

/// The strand of the reference a site may lie on, relative to the query.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Strand {
    /// The query itself or its reverse complement occurs.
    Both,
    /// The query itself occurs (`--norc`).
    Sense,
    /// The reverse complement of the query occurs (`--nofw`).
    Antisense,
}

impl Strand {
    pub fn parse(word: &str) -> Option<Strand> {
        match word {
            "both" => Some(Strand::Both),
            "sense" => Some(Strand::Sense),
            "antisense" => Some(Strand::Antisense),
            _ => None,
        }
    }
    pub fn as_str(self) -> &'static str {
        match self {
            Strand::Both => "both",
            Strand::Sense => "sense",
            Strand::Antisense => "antisense",
        }
    }
    /// The option of both Bowtie and Bowtie 2 (0.7.0 `STRAND_OPTIONS`).
    fn option(self) -> Option<&'static str> {
        match self {
            Strand::Both => None,
            Strand::Sense => Some("--norc"),
            Strand::Antisense => Some("--nofw"),
        }
    }
}

/// How sites are searched.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Mode {
    /// Every end-to-end site within this many substitutions, no indels (Bowtie 1 `-v N -a`).
    EndToEnd { mismatches: u8 },
    /// Local alignment, at most 100 alignments per query (Bowtie 2 `-k 100
    /// --very-sensitive-local`).
    Local,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Params {
    pub mode: Mode,
    pub strand: Strand,
    pub threads: usize,
}

/// One site of a query.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Hit {
    /// Index into [`Hits::references`].
    pub reference: u32,
    /// 0-based start and exclusive end on the reference.
    pub start: u64,
    pub end: u64,
    /// The query itself occurs (`+`), not its reverse complement.
    pub forward: bool,
    /// Substitutions of an end-to-end site; `None` for a local alignment.
    pub mismatches: Option<u8>,
}

/// The sites of a batch of queries.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Hits {
    /// Reference names, sorted.
    pub references: Vec<String>,
    /// Per query, in the order of the queries given.
    pub by_query: Vec<Vec<Hit>>,
}

impl Hits {
    /// Reference names become sorted indexes; `sort`: the hits of each query are sorted too.
    fn finish(names: HashMap<String, u32>, mut by_query: Vec<Vec<Hit>>, sort: bool) -> Hits {
        let mut order: Vec<(String, u32)> = names.into_iter().collect();
        order.sort();
        let mut remap = vec![0u32; order.len()];
        for (new, (_, old)) in order.iter().enumerate() {
            remap[*old as usize] = new as u32;
        }
        for hits in &mut by_query {
            for hit in hits.iter_mut() {
                hit.reference = remap[hit.reference as usize];
            }
            if sort {
                hits.sort_unstable();
            }
        }
        Hits {
            references: order.into_iter().map(|(name, _)| name).collect(),
            by_query,
        }
    }
}

/// Seconds spent inside child processes and the number of calls.
#[derive(Debug, Default)]
pub struct Clock {
    seconds: Cell<f64>,
    calls: Cell<u64>,
}

impl Clock {
    pub fn seconds(&self) -> f64 {
        self.seconds.get()
    }
    pub fn calls(&self) -> u64 {
        self.calls.get()
    }
    pub(crate) fn add(&self, started: Instant) {
        self.seconds
            .set(self.seconds.get() + started.elapsed().as_secs_f64());
        self.calls.set(self.calls.get() + 1);
    }
}

/// A back end that finds the sites of sequences in an index.
pub trait Searcher {
    /// `bowtie`, `bowtie2`, ...
    fn program(&self) -> &str;
    /// The sites of every query (upper-case DNA). An empty query has no site.
    fn search(&self, index: &Path, queries: &[&[u8]], params: &Params) -> Result<Hits, AlignError>;
    fn clock(&self) -> &Clock;
}

/// A back end that counts the k-mers of sequences in a k-mer index.
pub trait KmerCounter {
    fn program(&self) -> &str;
    /// Per query, the highest count among its k-mers as the index holds them (0 when the
    /// query has no k-mer of only `ACGT`). A canonical index counts a k-mer and its reverse
    /// complement together.
    fn max_counts(&self, index: &Path, k: usize, queries: &[&[u8]])
        -> Result<Vec<u64>, AlignError>;
    fn clock(&self) -> &Clock;
}

/// Runs a command, feeding `input` to its standard input from a second thread while its
/// standard output is read line by line; a non-zero exit is an error with the end of its
/// standard error.
pub(crate) fn stream(
    mut command: Command,
    what: &str,
    input: impl FnOnce(&mut dyn Write) -> std::io::Result<()> + Send,
    mut on_line: impl FnMut(&[u8]) -> Result<(), AlignError>,
) -> Result<(), AlignError> {
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| AlignError::failed(format!("{what} cannot start: {e}")))?;
    let stdin = child.stdin.take().expect("piped stdin");
    let stdout = child.stdout.take().expect("piped stdout");
    let mut stderr = child.stderr.take().expect("piped stderr");
    let (result, log) = std::thread::scope(|scope| {
        let writer = scope.spawn(move || {
            let mut out = std::io::BufWriter::with_capacity(1 << 16, stdin);
            // A closed pipe means the program stopped early; its exit status tells why.
            let _ = input(&mut out).and_then(|()| out.flush());
        });
        let errors = scope.spawn(move || {
            let mut text = Vec::new();
            let _ = stderr.read_to_end(&mut text);
            text
        });
        let mut reader = BufReader::with_capacity(1 << 16, stdout);
        let mut line = Vec::new();
        let mut result = Ok(());
        loop {
            line.clear();
            match reader.read_until(b'\n', &mut line) {
                Ok(0) => break,
                Ok(_) => {
                    if result.is_ok() {
                        result = on_line(line.trim_ascii_end());
                    }
                }
                Err(e) => {
                    result = Err(AlignError::failed(format!("reading from {what}: {e}")));
                    break;
                }
            }
        }
        drop(reader);
        let _ = writer.join();
        (result, errors.join().unwrap_or_default())
    });
    let status = child
        .wait()
        .map_err(|e| AlignError::failed(format!("{what}: {e}")))?;
    if !status.success() {
        let text = String::from_utf8_lossy(&log);
        let tail: Vec<&str> = text
            .lines()
            .filter(|l| !l.trim().is_empty())
            .rev()
            .take(6)
            .collect();
        return Err(AlignError::failed(format!(
            "{what} failed ({status}): {}",
            tail.into_iter().rev().collect::<Vec<_>>().join(" | ")
        )));
    }
    result
}

fn text(bytes: &[u8]) -> &str {
    std::str::from_utf8(bytes).unwrap_or("")
}

fn intern(names: &mut HashMap<String, u32>, name: &str) -> u32 {
    if let Some(id) = names.get(name) {
        return *id;
    }
    let id = names.len() as u32;
    names.insert(name.to_string(), id);
    id
}

/// Bowtie 1: `bowtie -f -v N -a -p T --suppress 5,6,7 [--norc|--nofw] INDEX -`.
pub struct Bowtie {
    tools: Tools,
    path: PathBuf,
    clock: Clock,
}

impl Bowtie {
    pub fn new(tools: &Tools) -> Result<Bowtie, AlignError> {
        Ok(Bowtie {
            path: tools.require("bowtie", "`mapped_genes(method: end_to_end)`")?,
            tools: tools.clone(),
            clock: Clock::default(),
        })
    }
}

impl Searcher for Bowtie {
    fn program(&self) -> &str {
        "bowtie"
    }
    fn clock(&self) -> &Clock {
        &self.clock
    }
    fn search(&self, index: &Path, queries: &[&[u8]], params: &Params) -> Result<Hits, AlignError> {
        let Mode::EndToEnd { mismatches } = params.mode else {
            return Err(AlignError::failed("bowtie searches end to end only"));
        };
        let mut by_query: Vec<Vec<Hit>> = vec![Vec::new(); queries.len()];
        if queries.iter().all(|q| q.is_empty()) {
            return Ok(Hits::finish(HashMap::new(), by_query, true));
        }
        let mut command = self.tools.command(&self.path);
        command
            .args(["-f", "-v", &mismatches.to_string(), "-a", "-p"])
            .arg(params.threads.max(1).to_string())
            .args(["--suppress", "5,6,7"]);
        command.args(params.strand.option());
        command.arg(index).arg("-");
        let mut names: HashMap<String, u32> = HashMap::new();
        let lengths: Vec<u64> = queries.iter().map(|q| q.len() as u64).collect();
        let started = Instant::now();
        let result = stream(
            command,
            "bowtie",
            |out| {
                for (i, query) in queries.iter().enumerate() {
                    if !query.is_empty() {
                        writeln!(out, ">{i}")?;
                        out.write_all(query)?;
                        out.write_all(b"\n")?;
                    }
                }
                Ok(())
            },
            |line| {
                // query, strand, reference, 0-based offset, mismatches ("3:G>T,10:A>C")
                let mut fields = line.split(|b| *b == b'\t');
                let bad =
                    || AlignError::failed(format!("unexpected bowtie output: {}", text(line)));
                let query: usize = text(fields.next().ok_or_else(bad)?)
                    .parse()
                    .map_err(|_| bad())?;
                let forward = fields.next().ok_or_else(bad)? == b"+";
                let reference = text(fields.next().ok_or_else(bad)?);
                let start: u64 = text(fields.next().ok_or_else(bad)?)
                    .parse()
                    .map_err(|_| bad())?;
                let found = match fields.next() {
                    Some(d) if !d.is_empty() => d.split(|b| *b == b',').count() as u8,
                    _ => 0,
                };
                let hits = by_query.get_mut(query).ok_or_else(bad)?;
                hits.push(Hit {
                    reference: intern(&mut names, reference),
                    start,
                    end: start + lengths[query],
                    forward,
                    mismatches: Some(found),
                });
                Ok(())
            },
        );
        self.clock.add(started);
        result?;
        Ok(Hits::finish(names, by_query, true))
    }
}

/// Bowtie 2: `bowtie2 -x INDEX -U - --no-hd -k 100 --very-sensitive-local [--norc|--nofw] -p T`,
/// reads in FASTQ with the quality `~` at every base, as 0.7.0 writes them.
pub struct Bowtie2 {
    tools: Tools,
    path: PathBuf,
    clock: Clock,
}

impl Bowtie2 {
    pub fn new(tools: &Tools, needed_by: &str) -> Result<Bowtie2, AlignError> {
        Ok(Bowtie2 {
            path: tools.require("bowtie2", needed_by)?,
            tools: tools.clone(),
            clock: Clock::default(),
        })
    }
}

/// Bases of the reference an alignment covers: `M`, `=`, `X`, `D`, `N` of the CIGAR.
pub fn cigar_reference_length(cigar: &[u8]) -> u64 {
    let (mut total, mut number) = (0u64, 0u64);
    for &b in cigar {
        if b.is_ascii_digit() {
            number = number * 10 + u64::from(b - b'0');
        } else {
            if matches!(b, b'M' | b'=' | b'X' | b'D' | b'N') {
                total += number;
            }
            number = 0;
        }
    }
    total
}

impl Searcher for Bowtie2 {
    fn program(&self) -> &str {
        "bowtie2"
    }
    fn clock(&self) -> &Clock {
        &self.clock
    }
    fn search(&self, index: &Path, queries: &[&[u8]], params: &Params) -> Result<Hits, AlignError> {
        if params.mode != Mode::Local {
            return Err(AlignError::failed(
                "bowtie2 is used for local alignment only",
            ));
        }
        let mut by_query: Vec<Vec<Hit>> = vec![Vec::new(); queries.len()];
        // One read per distinct sequence, named by the sequence.
        let mut first: HashMap<&[u8], usize> = HashMap::new();
        for (i, query) in queries.iter().enumerate() {
            if !query.is_empty() {
                first.entry(query).or_insert(i);
            }
        }
        if first.is_empty() {
            return Ok(Hits::finish(HashMap::new(), by_query, false));
        }
        let mut command = self.tools.command(&self.path);
        command.arg("-x").arg(index).args([
            "-U",
            "-",
            "--no-hd",
            "-k",
            "100",
            "--very-sensitive-local",
        ]);
        command.args(params.strand.option());
        command.arg("-p").arg(params.threads.max(1).to_string());
        let mut names: HashMap<String, u32> = HashMap::new();
        let started = Instant::now();
        let mut order: Vec<(&[u8], usize)> = first.iter().map(|(q, i)| (*q, *i)).collect();
        order.sort_by_key(|(_, i)| *i);
        let result = stream(
            command,
            "bowtie2",
            |out| {
                for (query, _) in &order {
                    out.write_all(b"@")?;
                    out.write_all(query)?;
                    out.write_all(b"\n")?;
                    out.write_all(query)?;
                    out.write_all(b"\n+\n")?;
                    out.write_all(&vec![b'~'; query.len()])?;
                    out.write_all(b"\n")?;
                }
                Ok(())
            },
            |line| {
                if line.first() == Some(&b'@') {
                    return Ok(());
                }
                let fields: Vec<&[u8]> = line.splitn(7, |b| *b == b'\t').collect();
                let bad =
                    || AlignError::failed(format!("unexpected bowtie2 output: {}", text(line)));
                if fields.len() < 6 {
                    return Err(bad());
                }
                let flag: u32 = text(fields[1]).parse().map_err(|_| bad())?;
                if flag & 4 != 0 {
                    return Ok(());
                }
                let query = *first.get(fields[0]).ok_or_else(bad)?;
                let position: u64 = text(fields[3]).parse().map_err(|_| bad())?;
                let start = position.saturating_sub(1);
                by_query[query].push(Hit {
                    reference: intern(&mut names, text(fields[2])),
                    start,
                    end: start + cigar_reference_length(fields[5]),
                    forward: flag & 16 == 0,
                    mismatches: None,
                });
                Ok(())
            },
        );
        self.clock.add(started);
        result?;
        // Queries with the same sequence share the alignments of its one read.
        for (i, query) in queries.iter().enumerate() {
            if let Some(&source) = first.get(query) {
                if source != i {
                    by_query[i] = by_query[source].clone();
                }
            }
        }
        Ok(Hits::finish(names, by_query, false))
    }
}

/// Jellyfish: `jellyfish query INDEX -s /dev/stdin`, one FASTA record per query; the
/// output has one line `KMER COUNT` per k-mer of only `ACGT`, in order.
pub struct Jellyfish {
    tools: Tools,
    path: PathBuf,
    clock: Clock,
}

impl Jellyfish {
    pub fn new(tools: &Tools) -> Result<Jellyfish, AlignError> {
        Ok(Jellyfish {
            path: tools.require("jellyfish", "`kmer_count`")?,
            tools: tools.clone(),
            clock: Clock::default(),
        })
    }
}

/// The number of k-mers of only `ACGT` in a sequence.
pub fn valid_kmers(seq: &[u8], k: usize) -> u64 {
    let mut total = 0u64;
    let mut run = 0usize;
    for b in seq.iter().chain(std::iter::once(&b'N')) {
        if matches!(b, b'A' | b'C' | b'G' | b'T') {
            run += 1;
        } else {
            total += (run + 1).saturating_sub(k) as u64;
            run = 0;
        }
    }
    total
}

impl KmerCounter for Jellyfish {
    fn program(&self) -> &str {
        "jellyfish"
    }
    fn clock(&self) -> &Clock {
        &self.clock
    }
    fn max_counts(
        &self,
        index: &Path,
        k: usize,
        queries: &[&[u8]],
    ) -> Result<Vec<u64>, AlignError> {
        let expected: Vec<u64> = queries.iter().map(|q| valid_kmers(q, k)).collect();
        let mut counts = vec![0u64; queries.len()];
        if expected.iter().all(|n| *n == 0) {
            return Ok(counts);
        }
        let mut command = self.tools.command(&self.path);
        command.arg("query").arg(index).args(["-s", "/dev/stdin"]);
        let (mut query, mut left) = (0usize, 0u64);
        let mut lines = 0u64;
        let started = Instant::now();
        let result = stream(
            command,
            "jellyfish query",
            |out| {
                for (i, q) in queries.iter().enumerate() {
                    if expected[i] > 0 {
                        writeln!(out, ">{i}")?;
                        out.write_all(q)?;
                        out.write_all(b"\n")?;
                    }
                }
                Ok(())
            },
            |line| {
                while left == 0 {
                    if query >= expected.len() {
                        return Err(AlignError::failed(
                            "jellyfish query wrote more lines than k-mers",
                        ));
                    }
                    left = expected[query];
                    if left == 0 {
                        query += 1;
                    }
                }
                let count: u64 = line
                    .rsplit(|b| *b == b' ')
                    .next()
                    .and_then(|c| text(c).parse().ok())
                    .ok_or_else(|| {
                        AlignError::failed(format!("unexpected jellyfish output: {}", text(line)))
                    })?;
                counts[query] = counts[query].max(count);
                lines += 1;
                left -= 1;
                if left == 0 {
                    query += 1;
                }
                Ok(())
            },
        );
        self.clock.add(started);
        result?;
        let total: u64 = expected.iter().sum();
        if lines != total {
            return Err(AlignError::new(
                ErrorKind::Failed,
                format!("jellyfish query wrote {lines} lines for {total} k-mers"),
            ));
        }
        Ok(counts)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigar_lengths_count_reference_bases() {
        assert_eq!(cigar_reference_length(b"30M"), 30);
        assert_eq!(cigar_reference_length(b"3S20M2I5M1D4M6S"), 30);
        assert_eq!(cigar_reference_length(b"*"), 0);
    }

    #[test]
    fn kmers_stop_at_other_letters() {
        assert_eq!(valid_kmers(b"ACGTACGT", 4), 5);
        assert_eq!(valid_kmers(b"ACGTNACGT", 4), 2);
        assert_eq!(valid_kmers(b"ACG", 4), 0);
    }

    #[test]
    fn reference_names_are_sorted_whatever_the_arrival_order() {
        let mut names = HashMap::new();
        let (b, a) = (intern(&mut names, "b"), intern(&mut names, "a"));
        let hit = |reference, start| Hit {
            reference,
            start,
            end: start + 3,
            forward: true,
            mismatches: Some(0),
        };
        let hits = Hits::finish(names, vec![vec![hit(b, 5), hit(a, 9), hit(a, 2)]], true);
        assert_eq!(hits.references, ["a", "b"]);
        let got: Vec<(u32, u64)> = hits.by_query[0]
            .iter()
            .map(|h| (h.reference, h.start))
            .collect();
        assert_eq!(got, [(0, 2), (0, 9), (1, 5)]);
    }
}
