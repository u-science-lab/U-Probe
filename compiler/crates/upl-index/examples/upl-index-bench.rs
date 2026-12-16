//! Timing and comparison tool for the in-process back ends (`spec/native-index.md`, 7).
//!
//! ```text
//! upl-index-bench build  FASTA INDEX [-p THREADS] [--sa-rate N]
//! upl-index-bench search INDEX READS.fa -v N [-p THREADS] [--hits FILE]
//! upl-index-bench kmer   FASTA K QUERIES.fa [-p THREADS] [--stranded] [--counts FILE]
//! ```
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
        _ => eprintln!("usage: upl-index-bench build|search|kmer ... (see the source)"),
    }
}
