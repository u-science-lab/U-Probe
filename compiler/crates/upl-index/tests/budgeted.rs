//! The budgeted local search (`LocalSearch::Budgeted`, `spec/native-local.md` 6):
//!
//! - the same loci for any number of threads, with and without a cap;
//! - every locus is a real alignment: its CIGAR, rescored on the reference with Bowtie 2's
//!   local scoring, gives its score, which reaches the minimum of the read length;
//! - every locus overlaps a locus of the exhaustive search on the same record and strand with
//!   a score at least as high;
//! - what it guarantees: a read that matches the reference end to end without a change, and
//!   whose first `min(32, length)` bases occur at most `BUDGET_PER_SEED` times, has that
//!   alignment among its loci;
//! - the fraction of the exhaustive loci it finds, on standard error.
//!
//! References with many copies of a unit, so that the seeds of reads in them occur more often
//! than the budget and the sampled repeats are searched.

mod common;

use common::{reverse_complement, Rng, Style};
use std::io::Write;
use upl_index::local::{min_score, LocalOptions, LocalSearch, BUDGET_PER_SEED};
use upl_index::{BuildOptions, Index, LocalHit, Strands};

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
    // A unit copied hundreds of times with changes: more seed occurrences than the budget.
    let unit_length = rng.range(60, 140);
    let unit = rng.bases(unit_length);
    let mut seq = Vec::new();
    for _ in 0..rng.range(150, 400) {
        let mut copy = unit.clone();
        for _ in 0..rng.range(0, 10) {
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
    records.push(("repeat".to_string(), seq));
    records.push(("unique".to_string(), rng.bases(3000)));
    records
}

/// Reads of 22 to 130 bases from the reference, with substitutions, indels and flanks, some
/// reverse-complemented; some random.
fn reads(rng: &mut Rng, records: &[(String, Vec<u8>)], count: usize) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    while out.len() < count {
        let length = rng.range(22, 130);
        let (_, seq) = &records[rng.range(0, records.len() - 1)];
        let mut read: Vec<u8> = if rng.chance(90) && seq.len() >= 22 {
            let length = length.min(seq.len());
            let at = rng.range(0, seq.len() - length);
            seq[at..at + length]
                .iter()
                .map(|b| match b.to_ascii_uppercase() {
                    b @ (b'A' | b'C' | b'G' | b'T') => b,
                    _ => b'N',
                })
                .collect()
        } else {
            rng.bases(length)
        };
        if rng.chance(60) {
            for _ in 0..rng.range(1, 5) {
                let at = rng.range(1, read.len() - 2);
                match rng.range(0, 7) {
                    0..=4 => read[at] = rng.pick(b"ACGT"),
                    5 => read.insert(at, rng.pick(b"ACGT")),
                    _ => {
                        read.remove(at);
                    }
                }
            }
        }
        if rng.chance(20) {
            let n = rng.range(1, 20);
            read.extend(rng.bases(n));
        }
        if rng.chance(45) {
            read = reverse_complement(&read);
        }
        out.push(read);
    }
    out
}

fn options(search: LocalSearch, max_loci: Option<usize>) -> LocalOptions {
    LocalOptions {
        max_loci,
        search,
        ..LocalOptions::default()
    }
}

/// The score of `hit` recomputed from its CIGAR on the reference: +2 a match, -6 a mismatch,
/// -1 an `N` on either side, -(5 + 3k) a gap of k.
fn rescore(records: &[(String, Vec<u8>)], read: &[u8], hit: &LocalHit) -> i32 {
    let reference: Vec<u8> = records[hit.record as usize]
        .1
        .iter()
        .map(|b| match b.to_ascii_uppercase() {
            b @ (b'A' | b'C' | b'G' | b'T') => b,
            _ => b'N',
        })
        .collect();
    let read = if hit.forward {
        read.to_vec()
    } else {
        reverse_complement(read)
    };
    let (mut r, mut q, mut score) = (hit.start as usize, 0usize, 0i32);
    let mut number = 0usize;
    for c in hit.cigar.bytes() {
        if c.is_ascii_digit() {
            number = number * 10 + (c - b'0') as usize;
            continue;
        }
        match c {
            b'S' => {
                assert!(q == 0 || q + number == read.len(), "{}", hit.cigar);
                if q == 0 {
                    assert_eq!(number, hit.read_start as usize);
                }
                q += number;
            }
            b'M' => {
                for _ in 0..number {
                    let (a, b) = (reference[r], read[q]);
                    score += if a == b'N' || b == b'N' {
                        -1
                    } else if a == b {
                        2
                    } else {
                        -6
                    };
                    r += 1;
                    q += 1;
                }
            }
            b'I' => {
                score -= 5 + 3 * number as i32;
                q += number;
            }
            b'D' => {
                score -= 5 + 3 * number as i32;
                r += number;
            }
            _ => panic!("CIGAR {}", hit.cigar),
        }
        number = 0;
    }
    assert_eq!(q, read.len(), "{}", hit.cigar);
    assert_eq!(r as u64, hit.end, "{}", hit.cigar);
    score
}

/// Occurrences of `window` in the reference, on both strands.
fn occurrences(records: &[(String, Vec<u8>)], window: &[u8]) -> usize {
    let rc = reverse_complement(window);
    records
        .iter()
        .map(|(_, s)| {
            let s: Vec<u8> = s.iter().map(u8::to_ascii_uppercase).collect();
            s.windows(window.len())
                .filter(|w| *w == window || *w == &rc[..])
                .count()
        })
        .sum()
}

#[test]
fn budgeted_search_is_deterministic_real_and_finds_what_it_guarantees() {
    let dir = common::scratch("local-budgeted");
    let mut rng = Rng(2026);
    let (mut exhaustive_loci, mut overlapped, mut guaranteed, mut capped) = (0, 0, 0, 0);
    for case in 0..4 {
        let records = reference(&mut rng);
        let fasta = dir.join("ref.fa");
        std::fs::write(&fasta, common::fasta(&mut rng, &records)).unwrap();
        let path = dir.join("ref.fmi");
        upl_index::build(&fasta, &path, &BuildOptions::default()).unwrap();
        let index = Index::open(&path).unwrap();
        let reads = reads(&mut rng, &records, 150);
        let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
        let strands = [Strands::Both, Strands::Forward, Strands::Reverse][case % 3];
        let all = index
            .local_search_with(
                &queries,
                strands,
                2,
                &options(LocalSearch::Exhaustive, None),
            )
            .unwrap();
        for cap in [None, Some(100), Some(3)] {
            let budgeted = options(LocalSearch::BUDGETED, cap);
            let one = index
                .local_search_with(&queries, strands, 1, &budgeted)
                .unwrap();
            for threads in [3, 8] {
                assert_eq!(
                    one,
                    index
                        .local_search_with(&queries, strands, threads, &budgeted)
                        .unwrap(),
                    "case {case}, cap {cap:?}, {threads} threads"
                );
            }
            for ((read, found), every) in reads.iter().zip(&one).zip(&all) {
                if let Some(cap) = cap {
                    assert!(found.len() <= cap);
                    capped += usize::from(every.len() > cap);
                }
                for h in found {
                    assert_eq!(rescore(&records, read, h), h.score, "{h:?}");
                    assert!(h.score >= min_score(read.len()), "{h:?}");
                    assert!(
                        every.iter().any(|a| a.record == h.record
                            && a.forward == h.forward
                            && a.start < h.end
                            && h.start < a.end
                            && a.score >= h.score),
                        "case {case}: {h:?} overlaps no exhaustive locus"
                    );
                }
                if cap.is_some() {
                    continue;
                }
                exhaustive_loci += every.len();
                overlapped += every
                    .iter()
                    .filter(|a| {
                        found.iter().any(|h| {
                            a.record == h.record
                                && a.forward == h.forward
                                && a.start < h.end
                                && h.start < a.end
                        })
                    })
                    .count();
                // The guarantee for an exact end-to-end match with a seed within the budget.
                let length = read.len();
                let first = &read[..length.min(32)];
                if first.contains(&b'N') || occurrences(&records, first) > BUDGET_PER_SEED as usize
                {
                    continue;
                }
                for a in every
                    .iter()
                    .filter(|a| a.score == 2 * length as i32 && a.cigar == format!("{length}M"))
                {
                    guaranteed += 1;
                    assert!(
                        found.iter().any(|h| h.record == a.record
                            && h.forward == a.forward
                            && h.start == a.start
                            && h.score == a.score),
                        "case {case}: the exact match {a:?} of {} is missing",
                        String::from_utf8_lossy(read)
                    );
                }
            }
        }
    }
    let _ = writeln!(
        std::io::stderr(),
        "budgeted: {overlapped} of {exhaustive_loci} exhaustive loci overlapped; {guaranteed} \
         exact matches within the budget found; {capped} capped searches"
    );
    assert!(guaranteed > 100, "{guaranteed}");
    assert!(capped > 50, "{capped}");
    assert!(
        overlapped * 10 >= exhaustive_loci * 5,
        "{overlapped} / {exhaustive_loci}"
    );
}
