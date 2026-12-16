//! The in-process `cross_hybridization` search finds every conflict `blastn -task
//! blastn-short` finds (`compiler/spec/cross-hybridization.md`): on random and designed oligo
//! sets, every opposite-strand HSP of BLAST that passes the optimiser's filter lies within a
//! span the native search reports for the same pair. The native search finds more (pairs
//! BLAST's seeds and X-drop miss); the test prints how many.
//!
//! Without `blastn` the comparison says so on standard error and passes. `UPL_XHYB_SETS=N`
//! compares N sets instead of 3; `cargo test --release -p upl-align --test xhyb -- --ignored
//! --nocapture speed` times the native search on 200, 1000 and 5000 oligos of 20-60 nt
//! (`UPL_XHYB_COUNTS=a,b`: other sizes; `UPL_XHYB_LONG=1`: 80-120 nt; `UPL_XHYB_THREADS`).

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::Write as _;
use std::time::Instant;
use upl_align::blast::{Blastn, Hsp};
use upl_align::tools::Tools;
use upl_align::xhyb::{all_against_all, Filter};

struct Rng(u64);

impl Rng {
    fn next(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) % n as u64) as usize
    }
    fn chance(&mut self, percent: usize) -> bool {
        self.next(100) < percent
    }
    fn seq(&mut self, length: usize) -> Vec<u8> {
        (0..length).map(|_| b"ACGT"[self.next(4)]).collect()
    }
}

fn rc(s: &[u8]) -> Vec<u8> {
    upl_align::reverse_complement(s)
}

/// Oligos of 20 to 120 nt: random ones, and ones holding a complement of a piece of an
/// earlier one with substitutions and indels, low-complexity runs, repeats and `N`.
fn oligo_set(rng: &mut Rng, count: usize) -> Vec<Vec<u8>> {
    let mut out: Vec<Vec<u8>> = Vec::new();
    for _ in 0..count {
        let length = [20, 25, 30, 40, 60, 90, 120][rng.next(7)];
        let mut s = rng.seq(length);
        if !out.is_empty() && rng.chance(35) {
            let other = rc(&out[rng.next(out.len())]);
            let a = rng.next(other.len());
            let b = (a + 8 + rng.next(40)).min(other.len());
            let mut piece = other[a..b].to_vec();
            for _ in 0..rng.next(5) {
                let p = rng.next(piece.len());
                match rng.next(4) {
                    0 | 1 => piece[p] = b"ACGT"[rng.next(4)],
                    2 => piece.insert(p, b"ACGT"[rng.next(4)]),
                    _ if piece.len() > 1 => {
                        piece.remove(p);
                    }
                    _ => {}
                }
            }
            let at = rng.next(s.len());
            s.splice(at..at, piece);
            s.truncate(length.max(b - a));
        }
        if rng.chance(8) {
            let run = [b'A', b'T', b'C', b'G'][rng.next(4)];
            let at = rng.next(s.len());
            let n = 6 + rng.next(20);
            s.splice(at..at, std::iter::repeat_n(run, n));
        }
        if rng.chance(5) {
            let k = 2 + rng.next(2);
            let unit = rng.seq(k);
            let at = rng.next(s.len());
            let rep: Vec<u8> = unit
                .iter()
                .cycle()
                .take(12 + rng.next(12))
                .copied()
                .collect();
            s.splice(at..at, rep);
        }
        if rng.chance(4) {
            let p = rng.next(s.len());
            s[p] = b'N';
        }
        if rng.chance(5) {
            // A hairpin: the oligo holds its own complement.
            let k = 10 + rng.next(8);
            let stem = rng.seq(k);
            s.extend_from_slice(&rng.seq(4));
            s.extend_from_slice(&rc(&stem));
            s.splice(0..0, stem);
        }
        out.push(s);
    }
    out
}

/// The opposite-strand HSPs of `hits` passing `filter`, as (pair, query range, subject
/// range) with the pair ordered `i <= j` (both orientations for `i == j`).
/// A pair `i <= j` and the ranges of an HSP on `i` and on `j` (1-based, inclusive).
type Placed = ((usize, usize), (i64, i64), (i64, i64));

fn passing(hits: &[Hsp], filter: Filter) -> Vec<Placed> {
    let mut out = Vec::new();
    for h in hits {
        if h.identity < filter.identity
            || h.length < filter.min_length
            || (h.qend - h.qstart) * (h.send - h.sstart) >= 0
        {
            continue;
        }
        let q = (h.qstart.min(h.qend), h.qstart.max(h.qend));
        let s = (h.sstart.min(h.send), h.sstart.max(h.send));
        if h.query <= h.subject {
            out.push(((h.query, h.subject), q, s));
        }
        if h.query >= h.subject {
            out.push(((h.subject, h.query), s, q));
        }
    }
    out
}

fn within(inner: (i64, i64), outer: (i64, i64)) -> bool {
    outer.0 <= inner.0 && inner.1 <= outer.1
}

#[test]
fn native_conflicts_include_every_blastn_conflict() {
    let tools = Tools::from_env();
    let blastn = match Blastn::new(&tools) {
        Ok(b) => b,
        Err(_) => {
            let _ = writeln!(
                std::io::stderr(),
                "\nSKIPPED: upl-align tests/xhyb.rs did not compare with BLAST: blastn not found \
                 in UPL_TOOLS_DIR or on PATH.\n"
            );
            return;
        }
    };
    let sets: usize = std::env::var("UPL_XHYB_SETS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(3);
    let filters = [
        Filter {
            identity: 80.0,
            min_length: 10,
        },
        Filter {
            identity: 100.0,
            min_length: 6,
        },
        Filter {
            identity: 90.0,
            min_length: 12,
        },
        Filter {
            identity: 70.0,
            min_length: 8,
        },
    ];
    let mut report = String::new();
    let (mut blast_pairs, mut native_pairs, mut blast_hsps) = (0usize, 0usize, 0usize);
    for set in 0..sets {
        let mut rng = Rng(1000 + set as u64);
        let seqs = oligo_set(&mut rng, 90);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let hits = blastn.all_against_all(&refs).unwrap();
        for filter in filters {
            let theirs = passing(&hits, filter);
            let native = all_against_all(&refs, filter, 4);
            let ours = passing(&native, filter);
            for h in &native {
                assert_eq!(
                    passing(&[*h], filter).len(),
                    1 + (h.query == h.subject) as usize
                );
            }
            let mut missed = Vec::new();
            for (pair, q, s) in &theirs {
                let covered = ours
                    .iter()
                    .any(|(p, oq, os)| p == pair && within(*q, *oq) && within(*s, *os));
                if !covered {
                    missed.push(format!(
                        "set {set} {filter:?}: pair {pair:?} query {q:?} subject {s:?} ({} / {})",
                        String::from_utf8_lossy(&seqs[pair.0]),
                        String::from_utf8_lossy(&seqs[pair.1])
                    ));
                }
            }
            assert!(missed.is_empty(), "{}", missed.join("\n"));
            let pairs = |v: &[Placed]| v.iter().map(|x| x.0).collect::<BTreeSet<_>>();
            let (b, n) = (pairs(&theirs), pairs(&ours));
            assert!(b.is_subset(&n));
            blast_pairs += b.len();
            native_pairs += n.len();
            blast_hsps += theirs.len();
            let _ = writeln!(
                report,
                "set {set}, identity {} %, min_length {}: {} pairs, blastn {} pairs ({} HSPs), \
                 native {} pairs ({} extra)",
                filter.identity,
                filter.min_length,
                refs.len() * (refs.len() + 1) / 2,
                b.len(),
                theirs.len(),
                n.len(),
                n.len() - b.len()
            );
        }
    }
    let _ = writeln!(
        std::io::stderr(),
        "\n{report}cross_hybridization: every one of {blast_hsps} passing blastn HSPs \
         ({blast_pairs} pairs) lies within a native span; native {native_pairs} pairs\n"
    );
    assert!(blast_pairs > 50, "{blast_pairs}");
}

/// Times the native search on random oligos of 20-60 nt (`--ignored`).
#[test]
#[ignore]
fn speed() {
    let threads = std::env::var("UPL_XHYB_THREADS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(4, |n| n.get()));
    let filter = Filter {
        identity: 80.0,
        min_length: 10,
    };
    let counts: Vec<usize> = std::env::var("UPL_XHYB_COUNTS")
        .ok()
        .map(|v| v.split(',').filter_map(|c| c.parse().ok()).collect())
        .unwrap_or(vec![200, 1000, 5000]);
    let long = std::env::var("UPL_XHYB_LONG").is_ok();
    let (lengths, label): (&[usize], &str) = if long {
        (&[80, 100, 120], "80-120 nt")
    } else {
        (&[20, 25, 30, 40, 60], "20-60 nt")
    };
    for count in counts {
        let mut rng = Rng(77);
        let seqs: Vec<Vec<u8>> = (0..count)
            .map(|_| {
                let length = lengths[rng.next(lengths.len())];
                rng.seq(length)
            })
            .collect();
        let refs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let started = Instant::now();
        let hits = all_against_all(&refs, filter, threads);
        let pairs: BTreeSet<(usize, usize)> = hits.iter().map(|h| (h.query, h.subject)).collect();
        println!(
            "{count} oligos ({label}), {threads} threads: {:.2} s, {} HSPs, {} of {} pairs",
            started.elapsed().as_secs_f64(),
            hits.len(),
            pairs.len(),
            count * (count + 1) / 2
        );
    }
}
