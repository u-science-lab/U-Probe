//! Timing and comparison tool for the in-process back ends (`spec/native-index.md`, 7).
//!
//! ```text
//! upl-index-bench build  FASTA INDEX [-p THREADS] [--sa-rate N] [--memory 8G]
//! upl-index-bench search INDEX READS.fa -v N [-p THREADS] [--hits FILE]
//! upl-index-bench kmer   FASTA K QUERIES.fa [-p THREADS] [--stranded] [--counts FILE]
//! upl-index-bench sample INDEX COUNT MIN MAX SEED READS.fa [READS.fq]
//! upl-index-bench local  INDEX READS.fa [-p THREADS] [--cap N] [--budgeted] [--hits FILE]
//!                        [--compare SAM]
//! upl-index-bench fasta  INDEX OUT.fa
//! ```
//!
//! `sample` draws reads of MIN to MAX bases from the reference (without `N`), the record
//! chosen in proportion to its length; the FASTQ has the quality `~` (as U-Probe writes
//! Bowtie 2 reads) and names the reads 0, 1, ... `local` runs the exhaustive local search
//! (both strands), keeping the first N loci per read with `--cap N` (U-Probe: 100; give no
//! cap with `--compare`), with `--budgeted` the budgeted search (`search: budgeted`;
//! `--budget PER_SEED,LONGEST,SAMPLED[,INTERVAL]` sets its budgets); `--hits` writes
//! `READ STRAND RECORD START END SCORE CIGAR` per locus in the order of the search; `--compare` reads the SAM of `bowtie2 -x IDX -U READS.fq --no-hd
//! -k 100 --very-sensitive-local` and checks that every Bowtie 2 alignment has a native
//! locus on the same record and strand, overlapping, with a score at least as high.
//!
//! `fasta` writes the reference as the index holds it (gaps as `N`, without the gaps before
//! the first and after the last base of a record), for building a Bowtie 2 index of the same
//! text.
//!
//! `search --hits` writes one line per hit, `READ STRAND RECORD OFFSET MISMATCHES` (tabs;
//! `READ` is the 0-based number of the read), sorted: the columns of
//! `bowtie --suppress 5,6,7` with the mismatch descriptors counted. `kmer --counts` writes
//! one line per query, the highest count of its k-mers (`NA` when undefined).

use std::io::Write;
use std::path::Path;
use std::time::Instant;

fn reads(path: &str) -> Vec<Vec<u8>> {
    let text = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    text.split(|b| *b == b'\n')
        .filter(|l| !l.is_empty() && l[0] != b'>')
        .map(<[u8]>::to_vec)
        .collect()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let flag = |name: &str| {
        args.iter()
            .position(|a| a == name)
            .map(|i| args[i + 1].clone())
    };
    let threads: usize = flag("-p").map_or(1, |v| v.parse().expect("-p N"));
    let started = Instant::now();
    match args.first().map(String::as_str) {
        Some("build") => {
            let options = upl_index::BuildOptions {
                sa_rate: flag("--sa-rate")
                    .map_or(upl_index::DEFAULT_SA_RATE, |v| v.parse().unwrap()),
                threads,
                memory: flag("--memory")
                    .map(|v| upl_index::parse_memory(&v).unwrap_or_else(|e| panic!("{e}"))),
                ..upl_index::BuildOptions::default()
            };
            let report = upl_index::build(Path::new(&args[1]), Path::new(&args[2]), &options)
                .unwrap_or_else(|e| panic!("{e}"));
            println!(
                "built in {:.1} s: {report:?}",
                started.elapsed().as_secs_f64()
            );
        }
        Some("search") => {
            let index =
                upl_index::Index::open(Path::new(&args[1])).unwrap_or_else(|e| panic!("{e}"));
            let reads = reads(&args[2]);
            let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
            let mismatches: u8 = flag("-v").map_or(0, |v| v.parse().expect("-v N"));
            let opened = started.elapsed().as_secs_f64();
            let at = Instant::now();
            let hits = index
                .search(&queries, mismatches, upl_index::Strands::Both, threads)
                .unwrap_or_else(|e| panic!("{e}"));
            let seconds = at.elapsed().as_secs_f64();
            let total: usize = hits.iter().map(Vec::len).sum();
            println!(
                "{} reads, -v {mismatches}, {threads} thread(s): {total} hits in {seconds:.2} s \
                 (index opened in {opened:.3} s)",
                reads.len()
            );
            if let Some(path) = flag("--hits") {
                let mut lines: Vec<String> = Vec::with_capacity(total);
                for (i, found) in hits.iter().enumerate() {
                    for h in found {
                        lines.push(format!(
                            "{i}\t{}\t{}\t{}\t{}",
                            if h.forward { '+' } else { '-' },
                            index.record_name(h.record),
                            h.start,
                            h.mismatches
                        ));
                    }
                }
                lines.sort_unstable();
                let mut out = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
                for line in lines {
                    writeln!(out, "{line}").unwrap();
                }
            }
        }
        Some("kmer") => {
            let k: usize = args[2].parse().expect("K");
            let reads = reads(&args[3]);
            let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
            let canonical = !args.iter().any(|a| a == "--stranded");
            let counts =
                upl_index::kmer::max_counts(Path::new(&args[1]), k, canonical, &queries, threads)
                    .unwrap_or_else(|e| panic!("{e}"));
            println!(
                "{} queries, k {k}, canonical {canonical}, {threads} thread(s): counted in {:.2} s",
                reads.len(),
                started.elapsed().as_secs_f64()
            );
            if let Some(path) = flag("--counts") {
                let mut out = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
                for c in counts {
                    match c {
                        Some(c) => writeln!(out, "{c}").unwrap(),
                        None => writeln!(out, "NA").unwrap(),
                    }
                }
            }
        }
        Some("sample") => {
            let index =
                upl_index::Index::open(Path::new(&args[1])).unwrap_or_else(|e| panic!("{e}"));
            let count: usize = args[2].parse().expect("COUNT");
            let (min, max): (u64, u64) = (args[3].parse().unwrap(), args[4].parse().unwrap());
            let mut state: u64 = args[5].parse().expect("SEED");
            let mut next = move || {
                state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let mut z = state;
                z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
                z ^ (z >> 31)
            };
            let lengths: Vec<u64> = (0..index.info().records as u32)
                .map(|r| index.record_length(r))
                .collect();
            let total: u64 = lengths.iter().sum();
            let mut fa = std::io::BufWriter::new(std::fs::File::create(&args[6]).unwrap());
            let mut fq = args
                .get(7)
                .map(|p| std::io::BufWriter::new(std::fs::File::create(p).unwrap()));
            let mut made = 0;
            while made < count {
                let length = min + next() % (max - min + 1);
                let mut at = next() % total;
                let mut record = 0;
                while at >= lengths[record] {
                    at -= lengths[record];
                    record += 1;
                }
                if at + length > lengths[record] {
                    continue;
                }
                let read = index.sequence(record as u32, at, at + length);
                if read.contains(&b'N') {
                    continue;
                }
                writeln!(fa, ">{made}\n{}", String::from_utf8_lossy(&read)).unwrap();
                if let Some(fq) = fq.as_mut() {
                    writeln!(
                        fq,
                        "@{made}\n{}\n+\n{}",
                        String::from_utf8_lossy(&read),
                        "~".repeat(read.len())
                    )
                    .unwrap();
                }
                made += 1;
            }
        }
        Some("local") => {
            let index =
                upl_index::Index::open(Path::new(&args[1])).unwrap_or_else(|e| panic!("{e}"));
            let reads = reads(&args[2]);
            let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
            let at = Instant::now();
            // `--budgeted` (U-Probe's `search: budgeted`), or
            // `--budget PER_SEED,LONGEST,SAMPLED[,INTERVAL]`.
            let search = match flag("--budget") {
                Some(v) => {
                    let n: Vec<u64> = v.split(',').map(|x| x.parse().expect("--budget")).collect();
                    upl_index::LocalSearch::Budgeted {
                        per_seed: n[0],
                        longest: n[1] as usize,
                        sampled: n[2],
                        interval: n
                            .get(3)
                            .map_or(upl_index::local::BUDGET_INTERVAL, |i| *i as usize),
                    }
                }
                None if args.iter().any(|a| a == "--budgeted") => upl_index::LocalSearch::BUDGETED,
                None => upl_index::LocalSearch::Exhaustive,
            };
            let options = upl_index::LocalOptions {
                max_loci: flag("--cap").map(|v| v.parse().expect("--cap N")),
                search,
                ..upl_index::LocalOptions::default()
            };
            let hits = index
                .local_search_with(&queries, upl_index::Strands::Both, threads, &options)
                .unwrap_or_else(|e| panic!("{e}"));
            let seconds = at.elapsed().as_secs_f64();
            let total: usize = hits.iter().map(Vec::len).sum();
            let capped: usize = hits.iter().map(|h| h.len().min(100)).sum();
            let many = hits.iter().filter(|h| h.len() > 100).count();
            let none = hits.iter().filter(|h| h.is_empty()).count();
            println!(
                "{} reads, {threads} thread(s): {total} loci ({capped} after the cap of 100; {many} \
                 reads above it, {none} without a locus) in {seconds:.2} s",
                reads.len()
            );
            if let Some(path) = flag("--hits") {
                let mut out = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
                for (i, found) in hits.iter().enumerate() {
                    for h in found {
                        writeln!(
                            out,
                            "{i}\t{}\t{}\t{}\t{}\t{}\t{}",
                            if h.forward { '+' } else { '-' },
                            index.record_name(h.record),
                            h.start,
                            h.end,
                            h.score,
                            h.cigar
                        )
                        .unwrap();
                    }
                }
            }
            if let Some(path) = flag("--compare") {
                compare(&index, &reads, &hits, &path);
            }
        }
        Some("fasta") => {
            let index =
                upl_index::Index::open(Path::new(&args[1])).unwrap_or_else(|e| panic!("{e}"));
            let mut out = std::io::BufWriter::new(std::fs::File::create(&args[2]).unwrap());
            for r in 0..index.info().records as u32 {
                writeln!(out, ">{}", index.record_name(r)).unwrap();
                let length = index.record_length(r);
                let mut from = 0;
                while from < length {
                    let to = (from + 60).min(length);
                    out.write_all(&index.sequence(r, from, to)).unwrap();
                    out.write_all(b"\n").unwrap();
                    from = to;
                }
            }
        }
        _ => {
            eprintln!(
                "usage: upl-index-bench build|search|kmer|sample|local|fasta ... (see the source)"
            )
        }
    }
}

/// One Bowtie 2 alignment: record name, forward, start, end, score.
type Alignment = (String, bool, u64, u64, i32);

/// Checks the SAM of Bowtie 2 against the native loci (`local --compare`).
fn compare(
    index: &upl_index::Index,
    reads: &[Vec<u8>],
    hits: &[Vec<upl_index::LocalHit>],
    sam: &str,
) {
    let text = std::fs::read_to_string(sam).unwrap_or_else(|e| panic!("{sam}: {e}"));
    let mut theirs: Vec<Vec<Alignment>> = vec![Vec::new(); reads.len()];
    for line in text.lines().filter(|l| !l.starts_with('@')) {
        let f: Vec<&str> = line.split('\t').collect();
        let flag: u32 = f[1].parse().unwrap();
        if flag & 4 != 0 {
            continue;
        }
        let start = f[3].parse::<u64>().unwrap() - 1;
        let (mut span, mut number) = (0u64, 0u64);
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
        theirs[f[0].parse::<usize>().unwrap()].push((
            f[2].to_string(),
            flag & 16 == 0,
            start,
            start + span,
            score,
        ));
    }
    let (mut alignments, mut found, mut same, mut misses) = (0usize, 0usize, 0usize, 0usize);
    let (mut extra, mut gained, mut unaligned, mut capped, mut loci) =
        (0usize, 0usize, 0usize, 0usize, 0usize);
    for (i, (theirs, ours)) in theirs.iter().zip(hits).enumerate() {
        let name = |h: &upl_index::LocalHit| index.record_name(h.record).into_owned();
        let overlap = |a: &Alignment, h: &upl_index::LocalHit| {
            name(h) == a.0 && h.forward == a.1 && h.start < a.3 && a.2 < h.end
        };
        if theirs.len() >= 100 {
            capped += 1;
        }
        loci += ours.len();
        for a in theirs {
            alignments += 1;
            match ours.iter().filter(|h| overlap(a, h)).map(|h| h.score).max() {
                Some(s) if s >= a.4 => {
                    found += 1;
                    if s == a.4 {
                        same += 1;
                    }
                }
                best => {
                    misses += 1;
                    if misses <= 20 {
                        println!(
                            "MISS read {i} ({} nt): bowtie2 {a:?}, native best there {best:?}",
                            reads[i].len()
                        );
                    }
                }
            }
        }
        let more = ours
            .iter()
            .filter(|h| !theirs.iter().any(|a| overlap(a, h)))
            .count();
        extra += more;
        if more > 0 {
            gained += 1;
        }
        if theirs.is_empty() && !ours.is_empty() {
            unaligned += 1;
        }
    }
    println!(
        "bowtie2: {alignments} alignments ({capped} reads at its cap of 100); found {found} \
         ({same} with the same score), missed {misses}; native: {loci} loci (uncapped), {extra} \
         not overlapping a bowtie2 alignment, on {gained} reads; {unaligned} reads bowtie2 \
         leaves unaligned have native loci"
    );
}
