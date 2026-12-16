//! The counts of `kmer::max_counts` equal those of Jellyfish (`jellyfish count -m K [-C]`,
//! genome-wide and with `--if LIST` as U-Probe's `locus_only` runs it, then `jellyfish
//! query`) on random FASTA files: gaps, IUPAC codes, lower case, odd bytes, carriage
//! returns, short lines, many short records; k from 2 to 63, canonical and stranded.
//!
//! Seeded. `UPL_INDEX_CASES` sets the number of references (default 40; each counted for
//! three k, both ways, 80 k-mers). Without `jellyfish` the test says so and passes.

mod common;

use common::{reverse_complement, Rng, Style};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

/// `jellyfish count` then `jellyfish query` of every k-mer; `None` when the count fails.
fn jellyfish(
    program: &Path,
    dir: &Path,
    fasta: &Path,
    k: usize,
    canonical: bool,
    listed: bool,
    kmers: &[Vec<u8>],
) -> Option<Vec<u64>> {
    let (index, list, queries) = (dir.join("k.jf"), dir.join("list.fa"), dir.join("q.fa"));
    let mut text = Vec::new();
    let mut both = Vec::new();
    for (i, kmer) in kmers.iter().enumerate() {
        writeln!(text, ">{i}").unwrap();
        text.extend_from_slice(kmer);
        text.push(b'\n');
        // As U-Probe lists the candidates of a locus: the sequence and its reverse complement.
        writeln!(both, ">{i}").unwrap();
        both.extend_from_slice(kmer);
        writeln!(both, "\n>{i}r").unwrap();
        both.extend(reverse_complement(kmer));
        both.push(b'\n');
    }
    std::fs::write(&queries, &text).unwrap();
    std::fs::write(&list, &both).unwrap();
    let mut count = Command::new(program);
    count.args(["count", "-m", &k.to_string(), "-s", "100000", "-t", "2"]);
    if jellyfish_before_2_3(program) {
        // Jellyfish 2.2.10 with its default 7-bit counters reported 99 for a 2-mer that
        // occurs 227 times (227 - 128); with 16-bit counters it reports 227, as 2.3.1 does
        // with the default (spec/native-index.md, section 8).
        count.args(["-c", "16"]);
    }
    if canonical {
        count.arg("-C");
    }
    if listed {
        count.arg("--if").arg(&list);
    }
    let status = count
        .arg("-o")
        .arg(&index)
        .arg(fasta)
        .stderr(Stdio::null())
        .status()
        .unwrap();
    if !status.success() {
        return None;
    }
    let out = Command::new(program)
        .arg("query")
        .arg(&index)
        .arg("-s")
        .arg(&queries)
        .output()
        .unwrap();
    assert!(out.status.success(), "jellyfish query failed");
    let counts: Vec<u64> = String::from_utf8_lossy(&out.stdout)
        .lines()
        .map(|l| l.rsplit(' ').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(counts.len(), kmers.len(), "one line per k-mer");
    Some(counts)
}

#[test]
fn counts_equal_jellyfish_on_random_references() {
    let Some(program) = common::tool("jellyfish") else {
        common::skipped("upl-index tests/jellyfish.rs", "jellyfish");
        return;
    };
    let references: usize = std::env::var("UPL_INDEX_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40);
    let dir = common::scratch("jellyfish");
    let mut rng = Rng(20261216);
    let (mut compared, mut present, mut failed) = (0u64, 0u64, 0u64);
    for case in 0..references {
        let style = Style {
            gaps: if case % 4 == 0 {
                b""
            } else {
                b"NNNNnRYKMSWBDHVX-"
            },
            odd: if case % 3 == 0 { b"e*5.Z\r\r " } else { b"" },
            lower_case: case % 2 == 0,
        };
        let records = common::records(&mut rng, style);
        let fasta = dir.join(format!("ref{case}.fa"));
        let text = common::fasta(&mut rng, &records);
        // Jellyfish 2.2.10 ends a window at a carriage return next to a line feed; 2.3.1
        // ignores it (spec/native-index.md, section 8). Such files are left to 2.3 and later.
        let skipped_by_old = text.contains(&b'\r') && jellyfish_before_2_3(&program);
        std::fs::write(&fasta, text).unwrap();
        if skipped_by_old {
            continue;
        }
        let all: Vec<u8> = records
            .iter()
            .flat_map(|(_, s)| s.iter().map(u8::to_ascii_uppercase))
            .collect();
        for _ in 0..3 {
            let k = [2usize, 3, 5, 8, 13, 16, 20, 21, 31, 32, 33, 35, 48, 63][rng.range(0, 13)];
            let mut kmers: Vec<Vec<u8>> = Vec::new();
            while kmers.len() < 80 {
                let mut kmer = if all.len() >= k && !rng.chance(15) {
                    let at = rng.range(0, all.len() - k);
                    all[at..at + k].to_vec()
                } else {
                    rng.bases(k)
                };
                if rng.chance(10) {
                    let at = rng.range(0, k - 1);
                    kmer[at] = rng.pick(b"ACGT");
                }
                if rng.chance(30) {
                    kmer = reverse_complement(&kmer);
                }
                if kmer.iter().all(|b| b"ACGT".contains(b)) {
                    kmers.push(kmer);
                }
                if all.len() < k && kmers.is_empty() {
                    kmers.push(rng.bases(k));
                }
            }
            let queries: Vec<&[u8]> = kmers.iter().map(|m| &m[..]).collect();
            for canonical in [false, true] {
                let got1 = upl_index::kmer::max_counts(&fasta, k, canonical, &queries, 1).unwrap();
                let got4 = upl_index::kmer::max_counts(&fasta, k, canonical, &queries, 4).unwrap();
                assert_eq!(got1, got4, "the counts depend on the thread count");
                for listed in [false, true] {
                    let Some(want) =
                        jellyfish(&program, &dir, &fasta, k, canonical, listed, &kmers)
                    else {
                        failed += 1;
                        continue;
                    };
                    for (i, kmer) in kmers.iter().enumerate() {
                        assert_eq!(
                            got1[i],
                            Some(want[i]),
                            "reference {case} ({}), k {k}, canonical {canonical}, --if {listed}, {}",
                            fasta.display(),
                            String::from_utf8_lossy(kmer)
                        );
                        compared += 1;
                        present += u64::from(want[i] > 0);
                    }
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    let line = format!(
        "upl-index == jellyfish: {references} references, {compared} counts compared (k-mer, k, \
         canonical or stranded, genome-wide or --if), {present} of them above zero; {failed} \
         jellyfish count runs failed and were not compared"
    );
    println!("{line}");
    let _ = writeln!(std::io::stderr(), "{line}");
    assert!(references < 40 || compared >= 20_000, "{line}");
}

/// Queries as the measurement gives them: longer than k (the highest count of their
/// k-mers), shorter (0), with another letter (undefined).
#[test]
fn queries_of_any_length() {
    let dir = common::scratch("kmer-queries");
    let fasta = dir.join("ref.fa");
    std::fs::write(&fasta, ">a\nACGTACGTAAAAAC\nGTTTTNACGT\n>b\nacgtacg\n").unwrap();
    let queries: [&[u8]; 6] = [
        b"ACGTACG",
        b"AAAACGTTTT",
        b"ACG",
        b"ACGTNACGT",
        b"",
        b"GGGGGGG",
    ];
    let count = |canonical| upl_index::kmer::max_counts(&fasta, 4, canonical, &queries, 2).unwrap();
    // The definition, on the two records as runs of bases.
    let runs: [&[u8]; 3] = [b"ACGTACGTAAAAACGTTTT", b"ACGT", b"ACGTACG"];
    let naive = |query: &[u8], canonical: bool| -> Option<u64> {
        if query.len() >= 4 && query.contains(&b'N') {
            return None;
        }
        let mut best = 0;
        for kmer in query.windows(4) {
            let rc = reverse_complement(kmer);
            let n = runs
                .iter()
                .flat_map(|r| r.windows(4))
                .filter(|w| *w == kmer || (canonical && *w == &rc[..]))
                .count() as u64;
            best = best.max(n);
        }
        Some(best)
    };
    for canonical in [false, true] {
        let want: Vec<Option<u64>> = queries.iter().map(|q| naive(q, canonical)).collect();
        assert_eq!(count(canonical), want, "canonical {canonical}");
    }
    assert_eq!(count(false)[0], Some(5));
    assert_eq!(count(false)[5], Some(0));
    assert_eq!(count(false)[3], None);
    assert!(upl_index::kmer::max_counts(&fasta, 64, true, &queries, 1).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Whether the program is a Jellyfish older than 2.3.
fn jellyfish_before_2_3(program: &Path) -> bool {
    let out = match Command::new(program).arg("--version").output() {
        Ok(o) => String::from_utf8_lossy(&o.stdout).into_owned(),
        Err(_) => return false,
    };
    let version = out.split_whitespace().last().unwrap_or("");
    let mut parts = version.split('.').map(|p| p.parse::<u32>().unwrap_or(0));
    let (major, minor) = (parts.next().unwrap_or(0), parts.next().unwrap_or(0));
    major > 0 && (major, minor) < (2, 3)
}
