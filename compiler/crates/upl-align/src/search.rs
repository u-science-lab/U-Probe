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
//!   every read is named from its own sequence ([`ReadNames`]): the alignments of a
//!   sequence, and their order, do not depend on the other queries, their order, or the
//!   thread count.

use crate::tools::Tools;
use crate::{AlignError, ErrorKind};
use std::cell::Cell;
use std::collections::HashMap;
use std::io::{Read, Write};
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
    /// --very-sensitive-local`). `budgeted`: `search: budgeted`, the in-process search bounds
    /// its work per query (`native-local.md` 6); Bowtie 2, budgeted by its own design, runs
    /// the same either way.
    Local { budgeted: bool },
}

/// How the reads given to Bowtie 2 are named. Bowtie 2 seeds its pseudo-random choices from
/// the read name (with the sequence and qualities): the name decides the order of equally
/// good alignments and, inside repeats, which ones are found.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum ReadNames {
    /// The sequence itself.
    #[default]
    Sequence,
    /// `s` and the first 20 hex digits of the SHA-1 of the sequence: the names U-Probe gives
    /// the reads of `mapped_sites` (`sequence_read_name`), so that the same alignments come
    /// out in the same order.
    Sha1,
}

impl ReadNames {
    pub fn name(self, sequence: &[u8]) -> Vec<u8> {
        match self {
            ReadNames::Sequence => sequence.to_vec(),
            ReadNames::Sha1 => {
                let mut name = vec![b's'];
                for byte in &sha1(sequence)[..10] {
                    name.extend_from_slice(format!("{byte:02x}").as_bytes());
                }
                name
            }
        }
    }
}

/// SHA-1 (FIPS 180-4) of `data`; used only to name reads as U-Probe does.
fn sha1(data: &[u8]) -> [u8; 20] {
    let mut h: [u32; 5] = [0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0];
    let mut message = data.to_vec();
    message.push(0x80);
    while message.len() % 64 != 56 {
        message.push(0);
    }
    message.extend_from_slice(&((data.len() as u64) * 8).to_be_bytes());
    for block in message.chunks_exact(64) {
        let mut w = [0u32; 80];
        for (i, word) in block.chunks_exact(4).enumerate() {
            w[i] = u32::from_be_bytes([word[0], word[1], word[2], word[3]]);
        }
        for i in 16..80 {
            w[i] = (w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16]).rotate_left(1);
        }
        let [mut a, mut b, mut c, mut d, mut e] = h;
        for (i, word) in w.iter().enumerate() {
            let (f, k) = match i {
                0..=19 => ((b & c) | (!b & d), 0x5A827999),
                20..=39 => (b ^ c ^ d, 0x6ED9EBA1),
                40..=59 => ((b & c) | (b & d) | (c & d), 0x8F1BBCDC),
                _ => (b ^ c ^ d, 0xCA62C1D6u32),
            };
            let t = a
                .rotate_left(5)
                .wrapping_add(f)
                .wrapping_add(e)
                .wrapping_add(k)
                .wrapping_add(*word);
            (e, d, c, b, a) = (d, c, b.rotate_left(30), a, t);
        }
        for (state, value) in h.iter_mut().zip([a, b, c, d, e]) {
            *state = state.wrapping_add(value);
        }
    }
    let mut out = [0u8; 20];
    for (chunk, word) in out.chunks_exact_mut(4).zip(h) {
        chunk.copy_from_slice(&word.to_be_bytes());
    }
    out
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Params {
    pub mode: Mode,
    pub strand: Strand,
    pub threads: usize,
    /// Read names of a Bowtie 2 search; not read by the other programs.
    pub names: ReadNames,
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
    pub(crate) fn finish(names: Names, mut by_query: Vec<Vec<Hit>>, sort: bool) -> Hits {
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
    /// Of `seconds`: writing the queries to the program (a second thread, concurrent).
    write: Cell<f64>,
    /// Of `seconds`: reading the program's lines into hits (this process, not the program).
    parse: Cell<f64>,
}

impl Clock {
    pub fn seconds(&self) -> f64 {
        self.seconds.get()
    }
    pub fn calls(&self) -> u64 {
        self.calls.get()
    }
    /// Seconds the writer thread spent sending the queries (within `seconds`, concurrent).
    pub fn write_seconds(&self) -> f64 {
        self.write.get()
    }
    /// Seconds this process spent turning output lines into hits (within `seconds`).
    pub fn parse_seconds(&self) -> f64 {
        self.parse.get()
    }
    pub(crate) fn add(&self, started: Instant) {
        self.seconds
            .set(self.seconds.get() + started.elapsed().as_secs_f64());
        self.calls.set(self.calls.get() + 1);
    }
    pub(crate) fn add_stream(&self, write: f64, parse: f64) {
        self.write.set(self.write.get() + write);
        self.parse.set(self.parse.get() + parse);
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
    /// Per query, the highest count among its k-mers as the index holds them: 0 for a query
    /// shorter than `k`, `None` when one of its k-mers holds a letter other than `ACGT` (`N`:
    /// the count of that k-mer is unknown, as U-Probe writes NaN). A canonical index counts a
    /// k-mer and its reverse complement together.
    fn max_counts(
        &self,
        index: &Path,
        k: usize,
        queries: &[&[u8]],
    ) -> Result<Vec<Option<u64>>, AlignError>;
    fn clock(&self) -> &Clock;
}

/// Runs a command, feeding `input` to its standard input from a second thread while its
/// standard output is read line by line; a non-zero exit is an error with the end of its
/// standard error.
pub(crate) fn stream(
    command: Command,
    what: &str,
    input: impl FnOnce(&mut dyn Write) -> std::io::Result<()> + Send,
    on_line: impl FnMut(&[u8]) -> Result<(), AlignError>,
) -> Result<(), AlignError> {
    stream_timed(command, what, input, on_line, None)
}

/// [`stream`], adding to `clock` the seconds of the writer thread and the seconds spent in
/// `on_line` (the time of the reading loop less the time it waited for the program; measured
/// per block read, not per line).
pub(crate) fn stream_timed(
    mut command: Command,
    what: &str,
    input: impl FnOnce(&mut dyn Write) -> std::io::Result<()> + Send,
    mut on_line: impl FnMut(&[u8]) -> Result<(), AlignError>,
    clock: Option<&Clock>,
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
            let started = Instant::now();
            // A closed pipe means the program stopped early; its exit status tells why.
            let _ = input(&mut out).and_then(|()| out.flush());
            started.elapsed().as_secs_f64()
        });
        let errors = scope.spawn(move || {
            let mut text = Vec::new();
            let _ = stderr.read_to_end(&mut text);
            text
        });
        // A third thread empties the program's standard output into blocks, so that the
        // program goes on while the lines of the previous block are read here (a pipe holds
        // only 64 KiB). The channel is bounded: at most `BLOCKS` blocks wait.
        const BLOCK: u64 = 1 << 18;
        const BLOCKS: usize = 64;
        let (send, blocks) = std::sync::mpsc::sync_channel::<Vec<u8>>(BLOCKS);
        let drain = scope.spawn(move || -> std::io::Result<()> {
            let mut stdout = stdout;
            loop {
                let mut block = Vec::with_capacity(BLOCK as usize);
                if stdout.by_ref().take(BLOCK).read_to_end(&mut block)? == 0
                    || send.send(block).is_err()
                {
                    return Ok(());
                }
            }
        });
        // The start of a line that the next block continues.
        let mut carry: Vec<u8> = Vec::new();
        let mut result = Ok(());
        let reading = Instant::now();
        let mut waited = 0.0f64;
        loop {
            let asked = Instant::now();
            let block = blocks.recv();
            waited += asked.elapsed().as_secs_f64();
            let Ok(block) = block else {
                break;
            };
            let mut rest = &block[..];
            while let Some(end) = rest.iter().position(|b| *b == b'\n') {
                if result.is_ok() {
                    result = if carry.is_empty() {
                        on_line(rest[..end].trim_ascii_end())
                    } else {
                        carry.extend_from_slice(&rest[..end]);
                        on_line(carry.trim_ascii_end())
                    };
                }
                carry.clear();
                rest = &rest[end + 1..];
            }
            carry.extend_from_slice(rest);
        }
        if !carry.is_empty() && result.is_ok() {
            result = on_line(carry.trim_ascii_end());
        }
        let parsed = reading.elapsed().as_secs_f64() - waited;
        if let Ok(Err(e)) = drain.join() {
            if result.is_ok() {
                result = Err(AlignError::failed(format!("reading from {what}: {e}")));
            }
        }
        let wrote = writer.join().unwrap_or(0.0);
        if let Some(clock) = clock {
            clock.add_stream(wrote, parsed.max(0.0));
        }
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

/// An unsigned decimal number of only digits.
fn digits(bytes: &[u8]) -> Option<u64> {
    if bytes.is_empty() || bytes.len() > 18 {
        return None;
    }
    bytes.iter().try_fold(0u64, |n, b| {
        b.is_ascii_digit().then(|| n * 10 + u64::from(b - b'0'))
    })
}

/// FNV-1a: reference names are hashed once per alignment line, and the default hasher of
/// the standard library costs several times the rest of the line.
#[derive(Clone, Copy)]
pub(crate) struct Fnv(u64);

impl Default for Fnv {
    fn default() -> Fnv {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
}

impl std::hash::Hasher for Fnv {
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.0 = (self.0 ^ u64::from(*b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

/// Reference name -> its number in order of first appearance.
pub(crate) type Names = HashMap<String, u32, std::hash::BuildHasherDefault<Fnv>>;

pub(crate) fn intern(names: &mut Names, name: &str) -> u32 {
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
            return Ok(Hits::finish(Names::default(), by_query, true));
        }
        let mut command = self.tools.command(&self.path);
        command
            .args(["-f", "-v", &mismatches.to_string(), "-a", "-p"])
            .arg(params.threads.max(1).to_string())
            .args(["--suppress", "5,6,7"]);
        command.args(params.strand.option());
        command.arg(index).arg("-");
        let mut names = Names::default();
        let lengths: Vec<u64> = queries.iter().map(|q| q.len() as u64).collect();
        let started = Instant::now();
        let result = stream_timed(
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
                let query = digits(fields.next().ok_or_else(bad)?).ok_or_else(bad)? as usize;
                let forward = fields.next().ok_or_else(bad)? == b"+";
                let reference = text(fields.next().ok_or_else(bad)?);
                let start = digits(fields.next().ok_or_else(bad)?).ok_or_else(bad)?;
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
            Some(&self.clock),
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
        if !matches!(params.mode, Mode::Local { .. }) {
            return Err(AlignError::failed(
                "bowtie2 is used for local alignment only",
            ));
        }
        let mut by_query: Vec<Vec<Hit>> = vec![Vec::new(); queries.len()];
        // One read per distinct sequence, named from the sequence.
        let mut first: HashMap<&[u8], usize> = HashMap::new();
        for (i, query) in queries.iter().enumerate() {
            if !query.is_empty() {
                first.entry(query).or_insert(i);
            }
        }
        if first.is_empty() {
            return Ok(Hits::finish(Names::default(), by_query, false));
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
        let mut names = Names::default();
        let started = Instant::now();
        let mut order: Vec<(&[u8], usize)> = first.iter().map(|(q, i)| (*q, *i)).collect();
        order.sort_by_key(|(_, i)| *i);
        let read_names: Vec<Vec<u8>> = order.iter().map(|(q, _)| params.names.name(q)).collect();
        let by_name: HashMap<&[u8], usize> = read_names
            .iter()
            .zip(&order)
            .map(|(name, (_, i))| (name.as_slice(), *i))
            .collect();
        let result = stream_timed(
            command,
            "bowtie2",
            |out| {
                for (query, name) in order.iter().map(|(q, _)| q).zip(&read_names) {
                    out.write_all(b"@")?;
                    out.write_all(name)?;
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
                let query = *by_name.get(fields[0]).ok_or_else(bad)?;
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
            Some(&self.clock),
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
    ) -> Result<Vec<Option<u64>>, AlignError> {
        // `jellyfish query -s` writes one line per k-mer of `ACGT` and none for another: each
        // query owns as many lines as it has such k-mers.
        let expected: Vec<u64> = queries.iter().map(|q| valid_kmers(q, k)).collect();
        let mut counts = vec![0u64; queries.len()];
        let finish = |counts: Vec<u64>| -> Vec<Option<u64>> {
            counts
                .into_iter()
                .zip(queries.iter().zip(&expected))
                .map(|(count, (q, valid))| {
                    let all = (q.len() + 1).saturating_sub(k) as u64;
                    (*valid == all).then_some(count)
                })
                .collect()
        };
        if expected.iter().all(|n| *n == 0) {
            return Ok(finish(counts));
        }
        let mut command = self.tools.command(&self.path);
        command.arg("query").arg(index).args(["-s", "/dev/stdin"]);
        let (mut query, mut left) = (0usize, 0u64);
        let mut lines = 0u64;
        let started = Instant::now();
        let result = stream_timed(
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
            Some(&self.clock),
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
        Ok(finish(counts))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_names_as_u_probe() {
        // hashlib.sha1(b"abc").hexdigest()
        let hex: String = sha1(b"abc").iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(hex, "a9993e364706816aba3e25717850c26c9cd0d89d");
        assert_eq!(ReadNames::Sha1.name(b"abc"), b"sa9993e364706816aba3e");
        assert_eq!(ReadNames::Sequence.name(b"ACGT"), b"ACGT");
        // Two blocks.
        let long = vec![b'A'; 70];
        let hex: String = sha1(&long).iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(hex, "049dbd0c7c40ce1a9a322531c994778cae8f3f0f");
    }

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
        let mut names = Names::default();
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
