//! The seeds of the thermodynamic recall (`spec/thermo.md` 12.4): `Index::exact_runs` and
//! `Index::mismatch_runs` return exactly the diagonals on which a scan of every record finds
//! a stretch of `s` bases, inside one stretch without gaps, differing from the query at no
//! more than the allowed number of positions.

mod common;

use common::{records, reverse_complement, scratch, Rng, Style};
use std::collections::BTreeSet;

/// The diagonals of `query` on `record` (gaps as `N`) with a window of `s` bases and at most
/// `k` differing positions inside one gap-free stretch.
fn scan(record: &[u8], query: &[u8], s: usize, k: usize) -> Vec<i64> {
    let q: Vec<u8> = query.iter().map(|b| b.to_ascii_uppercase()).collect();
    let mut out = Vec::new();
    if q.len() < s {
        return out;
    }
    let n = q.len() as i64;
    for d in -n..record.len() as i64 {
        let hit = (0..=q.len() - s).any(|i| {
            let (a, b) = (d + i as i64, d + (i + s) as i64);
            if a < 0 || b > record.len() as i64 {
                return false;
            }
            let text = &record[a as usize..b as usize];
            !text.contains(&b'N')
                && text
                    .iter()
                    .zip(&q[i..i + s])
                    .filter(|(t, q)| t != q)
                    .count()
                    <= k
        });
        if hit {
            out.push(d);
        }
    }
    out
}

#[test]
fn seeds_equal_a_scan() {
    let dir = scratch("seeds");
    let mut rng = Rng(77);
    let (mut compared, mut exact, mut one) = (0usize, 0usize, 0usize);
    for case in 0..12 {
        let recs = records(
            &mut rng,
            Style {
                gaps: b"N",
                odd: b"",
                lower_case: false,
            },
        );
        let fasta = dir.join(format!("r{case}.fa"));
        std::fs::write(&fasta, common::fasta(&mut rng, &recs)).unwrap();
        let path = dir.join(format!("r{case}.uplidx"));
        upl_index::build(&fasta, &path, &upl_index::BuildOptions::default()).unwrap();
        let index = upl_index::Index::open(&path).unwrap();
        let count = index.info().records as u32;
        let texts: Vec<Vec<u8>> = (0..count)
            .map(|r| index.sequence(r, 0, index.record_length(r)))
            .collect();
        for _ in 0..25 {
            // A query from a record (mutated, maybe reverse-complemented), or random.
            let r = rng.range(0, count as usize - 1);
            let text = &texts[r];
            let mut query = if text.len() >= 8 && rng.chance(80) {
                let len = rng.range(8, text.len().min(40));
                let at = rng.range(0, text.len() - len);
                text[at..at + len].to_vec()
            } else {
                let n = rng.range(4, 30);
                rng.bases(n)
            };
            for _ in 0..rng.range(0, 4) {
                let at = rng.range(0, query.len() - 1);
                query[at] = rng.pick(b"ACGTN");
            }
            if rng.chance(20) {
                query = reverse_complement(&query);
            }
            for s in [2usize, 3, 5, 8, 12] {
                for k in [0usize, 1] {
                    let got: BTreeSet<(u32, i64)> =
                        index.mismatch_runs(&query, s, k).into_iter().collect();
                    let mut want: BTreeSet<(u32, i64)> = BTreeSet::new();
                    for (r, t) in texts.iter().enumerate() {
                        for d in scan(t, &query, s, k) {
                            want.insert((r as u32, d));
                        }
                    }
                    if k == 0 {
                        exact += want.len();
                    } else {
                        one += want.len();
                    }
                    assert_eq!(
                        got,
                        want,
                        "case {case} query {} s {s} k {k}",
                        String::from_utf8_lossy(&query)
                    );
                    compared += 1;
                }
            }
        }
    }
    eprintln!("seeds: {compared} searches, {exact} exact and {one} one-mismatch diagonals");
    assert!(compared > 2000, "{compared}");
    assert!(one > exact, "{one} {exact}");
    std::fs::remove_dir_all(&dir).ok();
}
