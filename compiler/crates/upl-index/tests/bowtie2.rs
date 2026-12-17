//! The exhaustive local search (`Index::local_search`, `spec/native-local.md`):
//!
//! - against a scan without the index: the same loci, exactly, on random references (the
//!   seeds of the FM-index find every anchor), and for reads of at most 31 bases the loci of
//!   plain Smith-Waterman over whole records (the completeness proven for those lengths);
//! - against Bowtie 2 (`bowtie2 --very-sensitive-local -k 100 [--norc|--nofw]`, reads in
//!   FASTQ with quality `~`, as U-Probe runs it): every alignment Bowtie 2 reports has a
//!   native hit on the same record and strand whose span overlaps it, with a score at least
//!   as high; the hits Bowtie 2 does not report are counted.
//!
//! Seeded: the same cases every run. `UPL_INDEX_CASES` sets the number of references
//! (default 30). Without `bowtie2` and `bowtie2-build` the comparison with Bowtie 2 says so
//! on standard error and passes.

mod common;

use common::{reverse_complement, Rng, Style};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use upl_index::local::{
    guaranteed_run, seed_length, LocalOptions, CAPPED_GROWTH, CAPPED_OCCURRENCES, CAPPED_ROUNDS,
};
use upl_index::{BuildOptions, Index, LocalHit, Strands};

fn cases() -> u64 {
    std::env::var("UPL_INDEX_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(30)
}

/// Records of bases with runs of `N` and lower case; none empty.
fn reference(rng: &mut Rng) -> Vec<(String, Vec<u8>)> {
    let style = Style {
        gaps: b"N",
        odd: b"",
        lower_case: true,
    };
    let mut records: Vec<(String, Vec<u8>)> = common::records(rng, style)
        .into_iter()
        .filter(|(_, s)| s.iter().any(|b| b"ACGTacgt".contains(b)))
        .collect();
    if records.is_empty() {
        records.push(("r0".into(), rng.bases(300)));
    }
    records
}

/// Reads of 18 to 130 bases: pieces of the reference with substitutions, insertions,
/// deletions and `N`, random flanks (soft clipping), reverse complements; random reads.
fn reads(
    rng: &mut Rng,
    records: &[(String, Vec<u8>)],
    count: usize,
    longest: usize,
) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    while out.len() < count {
        let length = rng.range(18, longest);
        let (_, seq) = &records[rng.range(0, records.len() - 1)];
        let mut read: Vec<u8> = if rng.chance(85) && seq.len() >= 20 {
            let length = length.min(seq.len());
            let at = rng.range(0, seq.len() - length);
            seq[at..at + length]
                .iter()
                .map(|b| {
                    let b = b.to_ascii_uppercase();
                    if b"ACGT".contains(&b) {
                        b
                    } else {
                        b'N'
                    }
                })
                .collect()
        } else {
            rng.bases(length)
        };
        for _ in 0..rng.range(0, 5) {
            if read.len() < 4 {
                break;
            }
            let at = rng.range(1, read.len() - 2);
            match rng.range(0, 9) {
                0..=4 => read[at] = rng.pick(b"ACGT"),
                5 | 6 => {
                    let n = rng.range(1, 3);
                    let bases = rng.bases(n);
                    read.splice(at..at, bases);
                }
                7 | 8 => {
                    let n = rng.range(1, 3).min(read.len() - at - 1);
                    read.drain(at..at + n);
                }
                _ => read[at] = b'N',
            }
        }
        if rng.chance(30) {
            let n = rng.range(1, 25);
            let flank = rng.bases(n);
            read.splice(0..0, flank);
        }
        if rng.chance(30) {
            let n = rng.range(1, 25);
            read.extend(rng.bases(n));
        }
        read.truncate(longest);
        if rng.chance(45) {
            read = reverse_complement(&read);
        }
        out.push(read);
    }
    out
}

fn build(rng: &mut Rng, dir: &Path, records: &[(String, Vec<u8>)]) -> (std::path::PathBuf, Index) {
    let fasta = dir.join("ref.fa");
    std::fs::write(&fasta, common::fasta(rng, records)).unwrap();
    let path = dir.join("ref.fmi");
    upl_index::build(&fasta, &path, &BuildOptions::default()).unwrap();
    (fasta, Index::open(&path).unwrap())
}

const STRANDS: [Strands; 3] = [Strands::Both, Strands::Forward, Strands::Reverse];

/// The FM-index seeds find the anchors a direct scan finds: the loci are equal, for the
/// default options and for other seed lengths. Reads of at most 31 bases without `N` on
/// references without gaps: the loci of plain Smith-Waterman over whole records.
#[test]
fn local_search_equals_the_scan() {
    let dir = common::scratch("local-scan");
    let mut rng = Rng(0x10ca1);
    let (mut searches, mut hits, mut complete) = (0usize, 0usize, 0usize);
    for case in 0..cases() {
        let mut records = reference(&mut rng);
        if case % 2 == 1 {
            // Runs of `A` and of `CA`: seeds of many occurrences, a step of `LF` apart (the
            // linked walks of the search's locate).
            let mut seq = Vec::new();
            for k in 0..40 {
                let n = rng.range(10, 40);
                seq.extend(rng.bases(n));
                let n = rng.range(16, 40);
                seq.extend((0..n).map(|t| if k % 2 == 0 { b'A' } else { b"CA"[t % 2] }));
            }
            records.push(("runs".to_string(), seq));
        }
        let gapless = case % 3 == 0;
        if gapless {
            for (_, s) in &mut records {
                s.retain(|b| b"ACGTacgt".contains(b));
            }
            records.retain(|(_, s)| !s.is_empty());
        }
        let (_, index) = build(&mut rng, &dir, &records);
        let mut reads = reads(&mut rng, &records, 25, 90);
        reads.extend(self::reads(&mut rng, &records, 25, 31));
        let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
        for (n, strands) in STRANDS.into_iter().enumerate() {
            let options = match (case + n as u64) % 3 {
                0 => LocalOptions::default(),
                1 => LocalOptions {
                    seed_floor: 12,
                    complete_from: 10,
                    ..LocalOptions::default()
                },
                _ => LocalOptions {
                    seed_floor: 20,
                    one_mismatch: false,
                    ..LocalOptions::default()
                },
            };
            let found = index
                .local_search_with(&queries, strands, 3, &options)
                .unwrap();
            let scanned = index.local_search_scan(&queries, strands, &options, false);
            for ((read, a), b) in reads.iter().zip(&found).zip(&scanned) {
                assert_eq!(
                    a,
                    b,
                    "case {case}, read {}, {strands:?}, {options:?}",
                    String::from_utf8_lossy(read)
                );
                searches += 1;
                hits += a.len();
            }
            if gapless && options == LocalOptions::default() {
                for (read, a) in reads.iter().zip(&found) {
                    if read.len() > 31 || read.contains(&b'N') {
                        continue;
                    }
                    let plain = index.local_search_scan(&[&read[..]], strands, &options, true);
                    assert_eq!(
                        a,
                        &plain[0],
                        "complete: case {case}, read {}, {strands:?}",
                        String::from_utf8_lossy(read)
                    );
                    complete += 1;
                }
            }
        }
    }
    let _ = writeln!(
        std::io::stderr(),
        "local search equals the scan: {searches} searches, {hits} hits; {complete} \
         searches equal plain Smith-Waterman"
    );
}

/// The text of an index (the bases of the records, concatenated) with its 13-mers: the
/// shortest seed.
struct Text {
    bases: Vec<u8>,
    kmers: HashMap<Vec<u8>, Vec<usize>>,
}

const SHORTEST_SEED: usize = 13;

impl Text {
    fn new(records: &[(String, Vec<u8>)]) -> Text {
        let bases: Vec<u8> = records
            .iter()
            .flat_map(|(_, seq)| seq.iter())
            .map(u8::to_ascii_uppercase)
            .filter(|b| b"ACGT".contains(b))
            .collect();
        let mut kmers: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
        for p in 0..bases.len().saturating_sub(SHORTEST_SEED - 1) {
            kmers
                .entry(bases[p..p + SHORTEST_SEED].to_vec())
                .or_default()
                .push(p);
        }
        Text { bases, kmers }
    }

    /// Adds to `out[k]` the occurrences the search locates for the seeds of `k` bases of
    /// `read` (one strand), every `k >= 13`: per window of `k` bases without `N`, its
    /// occurrences not preceded by the read base before the window.
    fn located(&self, read: &[u8], out: &mut [u64]) {
        let text = &self.bases;
        for j in 0..read.len().saturating_sub(SHORTEST_SEED - 1) {
            let Some(at) = self.kmers.get(&read[j..j + SHORTEST_SEED]) else {
                continue;
            };
            for &p in at {
                if j > 0 && p > 0 && read[j - 1] != b'N' && text[p - 1] == read[j - 1] {
                    continue;
                }
                let run = read[j..]
                    .iter()
                    .zip(&text[p..])
                    .take_while(|(a, b)| a == b)
                    .count();
                if run >= SHORTEST_SEED {
                    for slot in &mut out[SHORTEST_SEED..=run] {
                        *slot += 1;
                    }
                }
            }
        }
    }
}

/// The loci of a read with a cap, as `spec/native-local.md` 2 defines them ("The cap"),
/// from searches without a cap: when the seeds of the read occur more than
/// `CAPPED_OCCURRENCES * cap` times, the first search with a longer seed (`k`, the shortest
/// whose seeds occur at most `CAPPED_OCCURRENCES * cap * CAPPED_GROWTH^i` times, `i` up to
/// `CAPPED_ROUNDS`) that finds `cap` loci gives the first `cap` of them; else the search
/// itself when its seeds occur at most `CAPPED_OCCURRENCES * cap *
/// CAPPED_GROWTH^CAPPED_ROUNDS` times, and above the last search with a longer seed.
fn capped_loci(
    index: &Index,
    text: &Text,
    read: &[u8],
    strands: Strands,
    cap: usize,
    all: &[LocalHit],
) -> (Vec<LocalHit>, bool) {
    let upper: Vec<u8> = read.to_ascii_uppercase();
    let length = upper.len();
    let s = seed_length(length, &LocalOptions::default());
    let mut table = vec![0u64; length + 1];
    if strands != Strands::Reverse {
        text.located(&upper, &mut table);
    }
    if strands != Strands::Forward {
        text.located(&reverse_complement(&upper), &mut table);
    }
    let occurrences = |k: usize| table[k];
    let mut budget = CAPPED_OCCURRENCES * cap as u64;
    let full = if s <= length && guaranteed_run(length).is_some() {
        occurrences(s)
    } else {
        0
    };
    let mut tried = Vec::new();
    let mut last = Vec::new();
    let mut round = 0;
    while budget < full {
        let k = (s..=length)
            .find(|k| occurrences(*k) <= budget)
            .unwrap_or(length);
        if !tried.contains(&k) {
            tried.push(k);
            let options = LocalOptions {
                seed_floor: k,
                complete_from: k,
                one_mismatch: false,
                max_loci: None,
                ..LocalOptions::default()
            };
            let found = index
                .local_search_with(&[read], strands, 1, &options)
                .unwrap()
                .remove(0);
            if found.len() >= cap {
                return (found[..cap].to_vec(), false);
            }
            last = found;
        }
        if round == CAPPED_ROUNDS {
            return (last, true);
        }
        round += 1;
        budget *= CAPPED_GROWTH;
    }
    (all[..all.len().min(cap)].to_vec(), false)
}

/// The loci do not depend on the thread count, and a cap keeps the loci its definition
/// gives: the first loci of the uncapped list for a read whose seeds occur at most
/// `CAPPED_OCCURRENCES * cap` times, else those of searches with longer seeds.
#[test]
fn local_search_does_not_depend_on_threads_and_caps_keep_the_first_loci() {
    let dir = common::scratch("local-threads");
    let mut rng = Rng(77);
    let (mut capped_reads, mut longer_seeds, mut reads_checked) = (0, 0, 0);
    let mut beyond = 0;
    for case in 0..4 {
        // Repeats: a unit copied many times with a few changes, so that reads have many loci.
        let unit_length = rng.range(60, 140);
        let unit = rng.bases(unit_length);
        let mut records = reference(&mut rng);
        for r in 0..rng.range(1, 3) {
            let mut seq = Vec::new();
            for _ in 0..rng.range(10, 40) {
                let mut copy = unit.clone();
                for _ in 0..rng.range(0, 8) {
                    let at = rng.range(0, copy.len() - 1);
                    copy[at] = rng.pick(b"ACGTN");
                }
                if rng.chance(50) {
                    copy = reverse_complement(&copy);
                }
                seq.extend(copy);
                let n = rng.range(0, 30);
                seq.extend(rng.bases(n));
            }
            records.push((format!("repeat{r}"), seq));
        }
        // Runs of `A` between random bases: a read over one has many seed occurrences and
        // few loci, so that the last search with a longer seed stands for the full one.
        let mut seq = Vec::new();
        for _ in 0..rng.range(200, 300) {
            let n = rng.range(20, 60);
            seq.extend(rng.bases(n));
            seq.extend(std::iter::repeat_n(b'A', rng.range(16, 30)));
        }
        records.push(("runs".to_string(), seq));
        let (_, index) = build(&mut rng, &dir, &records);
        let text = Text::new(&records);
        let reads = reads(&mut rng, &records, 120, 130);
        let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
        let strands = STRANDS[case % 3];
        let one = index.local_search(&queries, strands, 1).unwrap();
        for threads in [2, 5] {
            assert_eq!(one, index.local_search(&queries, strands, threads).unwrap());
        }
        for cap in [1, 3, 10] {
            let options = LocalOptions {
                max_loci: Some(cap),
                ..LocalOptions::default()
            };
            let capped = index
                .local_search_with(&queries, strands, 3, &options)
                .unwrap();
            assert_eq!(
                capped,
                index
                    .local_search_with(&queries, strands, 1, &options)
                    .unwrap()
            );
            for ((read, all), first) in reads.iter().zip(&one).zip(&capped) {
                let (want, last) = capped_loci(&index, &text, read, strands, cap, all);
                assert_eq!(
                    &want,
                    first,
                    "case {case}, cap {cap}, read {}",
                    String::from_utf8_lossy(read)
                );
                capped_reads += usize::from(all.len() > cap);
                longer_seeds += usize::from(first[..] != all[..all.len().min(cap)]);
                beyond += usize::from(last);
                reads_checked += 1;
                // Every locus kept is a qualifying alignment the search reports without a
                // cap, or one of a search with a longer seed: its score is that of a locus
                // of the uncapped list overlapping it or less.
                for h in first {
                    assert!(all.iter().any(|a| a.record == h.record
                        && a.forward == h.forward
                        && a.start < h.end
                        && h.start < a.end
                        && a.score >= h.score));
                }
            }
        }
    }
    let _ = writeln!(
        std::io::stderr(),
        "caps: {reads_checked} capped searches, {capped_reads} above the cap, {longer_seeds} \
         from a longer seed, {beyond} \
         from the last one (seeds above the last budget)"
    );
    assert!(capped_reads > 50, "{capped_reads}");
    assert!(beyond > 10, "{beyond}");
}

/// One alignment of Bowtie 2: (record name, forward, start, end, score).
type Alignment = (String, bool, u64, u64, i32);

fn bowtie2(
    program: &Path,
    index: &Path,
    reads: &[Vec<u8>],
    strands: Strands,
) -> Vec<Vec<Alignment>> {
    let mut command = Command::new(program);
    command.arg("-x").arg(index).args([
        "-U",
        "-",
        "--no-hd",
        "-k",
        "100",
        "--very-sensitive-local",
    ]);
    match strands {
        Strands::Both => {}
        Strands::Forward => {
            command.arg("--norc");
        }
        Strands::Reverse => {
            command.arg("--nofw");
        }
    }
    command.args(["-p", "2"]);
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let mut input = Vec::new();
    for (i, read) in reads.iter().enumerate() {
        writeln!(input, "@{i}").unwrap();
        input.extend_from_slice(read);
        input.extend_from_slice(b"\n+\n");
        input.extend(std::iter::repeat_n(b'~', read.len()));
        input.push(b'\n');
    }
    let writer = std::thread::spawn(move || {
        let _ = stdin.write_all(&input);
    });
    let out = child.wait_with_output().unwrap();
    writer.join().unwrap();
    assert!(
        out.status.success(),
        "bowtie2: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let mut found = vec![Vec::new(); reads.len()];
    for line in String::from_utf8_lossy(&out.stdout).lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let flag: u32 = f[1].parse().unwrap();
        if flag & 4 != 0 {
            continue;
        }
        let start = f[3].parse::<u64>().unwrap() - 1;
        let mut span = 0u64;
        let mut number = 0u64;
        for b in f[5].bytes() {
            if b.is_ascii_digit() {
                number = number * 10 + u64::from(b - b'0');
            } else {
                if b"MDN=X".contains(&b) {
                    span += number;
                }
                number = 0;
            }
        }
        let score: i32 = f
            .iter()
            .find_map(|x| x.strip_prefix("AS:i:"))
            .unwrap()
            .parse()
            .unwrap();
        found[f[0].parse::<usize>().unwrap()].push((
            f[2].to_string(),
            flag & 16 == 0,
            start,
            start + span,
            score,
        ));
    }
    found
}

/// Every alignment of Bowtie 2 is found: a native hit on the same record and strand, its
/// span overlapping, its score at least Bowtie 2's.
#[test]
fn local_search_finds_every_alignment_of_bowtie2() {
    let (Some(aligner), Some(builder)) = (common::tool("bowtie2"), common::tool("bowtie2-build"))
    else {
        common::skipped(
            "local_search_finds_every_alignment_of_bowtie2",
            "bowtie2 or bowtie2-build",
        );
        return;
    };
    let dir = common::scratch("local-bowtie2");
    let mut rng = Rng(0xb0_7132);
    let mut stats: BTreeMap<&str, usize> = BTreeMap::new();
    let mut misses: Vec<String> = Vec::new();
    for case in 0..cases() {
        let records = reference(&mut rng);
        let (fasta, index) = build(&mut rng, &dir, &records);
        let prefix = dir.join("bt2");
        let status = Command::new(&builder)
            .arg("-q")
            .arg(&fasta)
            .arg(&prefix)
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status()
            .unwrap();
        assert!(status.success(), "bowtie2-build failed on case {case}");
        let reads = reads(&mut rng, &records, 60, 130);
        let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
        for strands in STRANDS {
            let theirs = bowtie2(&aligner, &prefix, &reads, strands);
            let ours = index.local_search(&queries, strands, 2).unwrap();
            for (i, (theirs, ours)) in theirs.iter().zip(&ours).enumerate() {
                *stats.entry("reads").or_default() += 1;
                *stats.entry("bowtie2 alignments").or_default() += theirs.len();
                *stats.entry("native hits").or_default() += ours.len();
                let name = |h: &LocalHit| index.record_name(h.record).into_owned();
                let same = |a: &Alignment, h: &LocalHit| {
                    name(h) == a.0 && h.forward == a.1 && h.start < a.3 && a.2 < h.end
                };
                for a in theirs {
                    match ours.iter().filter(|h| same(a, h)).map(|h| h.score).max() {
                        Some(score) if score >= a.4 => {
                            *stats.entry("bowtie2 alignments found").or_default() += 1;
                            if score == a.4 {
                                *stats.entry("  with the same score").or_default() += 1;
                            }
                            if ours.iter().any(|h| {
                                same(a, h) && h.start == a.2 && h.end == a.3 && h.score == a.4
                            }) {
                                *stats.entry("  with the same span and score").or_default() += 1;
                            }
                        }
                        best => misses.push(format!(
                            "case {case} read {i} {} ({} nt, seed {}), {strands:?}: bowtie2 \
                             {a:?}, native best there {best:?}; native hits {:?}",
                            String::from_utf8_lossy(&reads[i]),
                            reads[i].len(),
                            seed_length(reads[i].len(), &LocalOptions::default()),
                            ours.iter()
                                .map(|h| (name(h), h.forward, h.start, h.end, h.score, &h.cigar))
                                .collect::<Vec<_>>()
                        )),
                    }
                }
                // Bowtie 2's loci: its alignments with overlapping spans merged.
                let mut spans: Vec<(&str, bool, u64, u64)> = theirs
                    .iter()
                    .map(|a| (a.0.as_str(), a.1, a.2, a.3))
                    .collect();
                spans.sort();
                let mut loci = 0;
                let mut last: Option<(&str, bool, u64)> = None;
                for (n, f, a, b) in spans {
                    match &mut last {
                        Some((ln, lf, end)) if *ln == n && *lf == f && a < *end => {
                            *end = (*end).max(b)
                        }
                        _ => {
                            loci += 1;
                            last = Some((n, f, b));
                        }
                    }
                }
                *stats
                    .entry("bowtie2 loci (overlapping alignments merged)")
                    .or_default() += loci;
                let extra = ours
                    .iter()
                    .filter(|h| !theirs.iter().any(|a| same(a, h)))
                    .count();
                *stats.entry("native hits bowtie2 lacks").or_default() += extra;
                if extra > 0 {
                    *stats.entry("reads with such hits").or_default() += 1;
                }
                if theirs.is_empty() && !ours.is_empty() {
                    *stats
                        .entry("reads bowtie2 leaves unaligned, native aligns")
                        .or_default() += 1;
                }
            }
        }
    }
    let text: Vec<String> = stats.iter().map(|(k, v)| format!("{k}: {v}")).collect();
    let _ = writeln!(
        std::io::stderr(),
        "local search vs bowtie2 ({} references): {}",
        cases(),
        text.join(", ")
    );
    assert!(
        misses.is_empty(),
        "{} bowtie2 alignment(s) not found:\n{}",
        misses.len(),
        misses.join("\n")
    );
}
