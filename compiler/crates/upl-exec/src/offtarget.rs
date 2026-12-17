//! Thermodynamic candidate recall (`compiler/spec/thermo.md` 12): every site of a reference
//! where a probe forms a duplex at or below a free-energy threshold, found from exact seeds on
//! the native FM-index and scored with the nearest-neighbour engine.
//!
//! The envelope of `upl-thermo` ([`upl_thermo::Envelope`]) gives a seed length `s` and a
//! target gap `g` with: every duplex (as [`upl_thermo::Engine::best_duplex`] scores it) at or
//! below the threshold has `s` consecutive Watson-Crick pairs, i.e. the target holds an exact
//! copy of `s` bases of the probe's reverse complement, and has at most `g` unpaired target
//! bases. Such a duplex therefore lies, with one base of context on each side, inside the
//! window `[d - g - 1, d + n + g + 1)` of the diagonal `d` of its seed. The recall locates
//! every seed diagonal, takes the most stable duplex of each window (widening a window while
//! that duplex touches its edge, so that its dangles are those of the reference), and keeps
//! the distinct duplexes at or below the threshold.
//!
//! **Seed floor.** The proven seed is often short (3 to 8 bases at 1 % occupancy without
//! formamide: GC-rich stretches joined by favourable mismatch terms reach the threshold), and
//! exact seeds that short occur everywhere in a transcriptome. The recall therefore seeds with
//! `max(s, floor)`: complete for every duplex in the envelope that holds a run of `floor`
//! consecutive pairs, and complete without condition for probes whose `s` is at least the
//! floor. [`Work::truncated`] says which case a probe is in.
//!
//! **One-mismatch seeds** ([`Seeds::mismatches`] 1). The envelope also gives a window length
//! `w` ([`upl_thermo::Envelope::window`]): every duplex at or below the threshold has `w`
//! consecutive probe positions paired on one diagonal except for at most one single mismatch,
//! i.e. the target holds a copy of `w` bases of the probe's reverse complement with at most
//! one substitution. Seeding with such copies of `max(w, floor)` bases
//! ([`upl_index::Index::mismatch_runs`]) is complete for every duplex in the envelope that
//! holds a one-mismatch window of `floor` positions (a run of `floor` pairs, or two runs
//! joined by one mismatch with `r1 + 1 + r2 >= floor`), and without condition when
//! `w >= floor`. A seed with a substitution still lies on one diagonal (the duplex's runs on
//! both sides of the mismatch share it), so the window and its proof are those above.

use upl_index::Index;
use upl_thermo::{Engine, Envelope};

/// One recalled site.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    /// The record, in the order of the indexed FASTA.
    pub record: u32,
    /// The target strand is the record's forward strand (always, for an RNA target).
    pub forward: bool,
    /// The paired target span in forward record coordinates, `[start, end)`.
    pub start: u64,
    pub end: u64,
    /// The free energy of the most stable duplex of the site (kcal/mol), at each engine
    /// given to [`recall`], in order.
    pub dg: Vec<f64>,
    /// The duplex (at the first engine) pairs every probe base with no mismatch or loop: a
    /// perfect full-length site, such as the designed one.
    pub perfect: bool,
}

/// How the recall seeds: the shortest seed, and the substitutions a seed may have.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Seeds {
    /// The shortest seed (module documentation, "Seed floor"; 0: the envelope's).
    pub floor: usize,
    /// 0: exact seeds; 1: seeds with at most one substitution.
    pub mismatches: usize,
}

impl Seeds {
    pub fn exact(floor: usize) -> Seeds {
        Seeds {
            floor,
            mismatches: 0,
        }
    }

    pub fn one_mismatch(floor: usize) -> Seeds {
        Seeds {
            floor,
            mismatches: 1,
        }
    }
}

/// What a recall did, for reports.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Work {
    /// The seed length used: the envelope's (its seed, or its window with one-mismatch
    /// seeds), raised to the floor.
    pub seed: usize,
    /// The envelope's seed was below the floor (module documentation).
    pub truncated: bool,
    /// Distinct seed diagonals located.
    pub diagonals: usize,
    /// Duplex searches run (windows, widenings included).
    pub windows: usize,
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| complement(b.to_ascii_uppercase()))
        .collect()
}

/// The sites of `probe` (5'->3', DNA, as synthesised) in `index` whose duplex at
/// `engines[0]` is at or below `envelope.dg_max` (`envelope` computed for this probe on
/// `engines[0]`). With `both`, the reverse strands of the records are targets too (a DNA
/// target); otherwise only the forward strands (transcripts as RNA). The other engines
/// (e.g. the wash) score the same windows. Seeds are at least `seeds.floor` bases, exact or
/// with one substitution (module documentation). Sorted by record, strand (forward first),
/// start.
pub fn recall(
    index: &Index,
    engines: &[&Engine],
    probe: &[u8],
    envelope: &Envelope,
    both: bool,
    seeds: Seeds,
) -> (Vec<Site>, Work) {
    let mut work = Work::default();
    let proven = match seeds.mismatches {
        0 => envelope.seed,
        _ => envelope.window,
    };
    let Some(proven) = proven else {
        return (Vec::new(), work);
    };
    let seed = proven.max(seeds.floor);
    work.seed = seed;
    work.truncated = proven < seeds.floor;
    let probe: Vec<u8> = probe.iter().map(u8::to_ascii_uppercase).collect();
    let n = probe.len();
    if n == 0 || probe.iter().any(|b| !b"ACGT".contains(b)) {
        return (Vec::new(), work);
    }
    let reach = envelope.target_gap as i64 + 1;
    let mut sites: Vec<Site> = Vec::new();
    let site_rc = revcomp(&probe);
    for forward in [true, false] {
        if !forward && !both {
            continue;
        }
        // Forward strand: the target holds the probe's reverse complement. Reverse strand:
        // the forward record holds the probe itself.
        let query = if forward { &site_rc } else { &probe };
        let diagonals = index.mismatch_runs(query, seed, seeds.mismatches.min(1));
        work.diagonals += diagonals.len();
        for (record, d) in diagonals {
            let length = index.record_length(record) as i64;
            let mut lo = (d - reach).max(0);
            let mut hi = (d + n as i64 + reach).min(length);
            loop {
                let text = index.sequence(record, lo as u64, hi as u64);
                // The stretch of bases (no gap) that holds the seed's diagonal: a duplex does
                // not pair across a gap, and a gap gives no dangle.
                let (a, b) = stretch(&text, (d - lo).max(0) as usize, n);
                if b - a < seed {
                    break;
                }
                let part = &text[a..b];
                let target = if forward {
                    part.to_vec()
                } else {
                    revcomp(part)
                };
                work.windows += 1;
                let Ok(Some(best)) = engines[0].best_duplex(&target, &probe) else {
                    break;
                };
                let (t0, t1) = best.target_span;
                // Span in the window, forward coordinates.
                let (s0, s1) = if forward {
                    (a + t0, a + t1)
                } else {
                    (b - t1, b - t0)
                };
                // Widen while the duplex touches an edge the reference continues past.
                let left_open = s0 == a && a == 0 && lo > 0;
                let right_open = s1 == b && b == text.len() && hi < length;
                if left_open || right_open {
                    if left_open {
                        lo = (lo - reach).max(0);
                    }
                    if right_open {
                        hi = (hi + reach).min(length);
                    }
                    continue;
                }
                if best.energy.dg <= envelope.dg_max + 1e-9 {
                    let mut dg = vec![best.energy.dg];
                    for eng in &engines[1..] {
                        let v = eng
                            .best_duplex(&target, &probe)
                            .ok()
                            .flatten()
                            .map_or(f64::INFINITY, |d| d.energy.dg);
                        dg.push(v);
                    }
                    sites.push(Site {
                        record,
                        forward,
                        start: (lo as usize + s0) as u64,
                        end: (lo as usize + s1) as u64,
                        dg,
                        perfect: best.energy.pairs == n && t1 - t0 == n,
                    });
                }
                break;
            }
        }
    }
    sites.sort_by(|x, y| {
        (x.record, !x.forward, x.start, x.end).cmp(&(y.record, !y.forward, y.start, y.end))
    });
    sites.dedup_by(|x, y| {
        (x.record, x.forward, x.start, x.end) == (y.record, y.forward, y.start, y.end)
    });
    (sites, work)
}

/// The free energy (kcal/mol) at which a site is bound to the fraction `theta` with the probe
/// in excess at `probe_m` (mol/L), at the engine's temperature: theta = K[P] / (1 + K[P]),
/// K = exp(-dG / RT) (`thermo.md` 1, without a probe hairpin, which only lowers theta).
pub fn dg_threshold(eng: &Engine, theta: f64, probe_m: f64) -> f64 {
    -eng.rt() * (theta / ((1.0 - theta) * probe_m)).ln()
}

/// The maximal run of `ACGT` in `text` that overlaps `[at, at + n)` most (the first such),
/// as `[a, b)`; empty when there is none.
fn stretch(text: &[u8], at: usize, n: usize) -> (usize, usize) {
    let mut best = (0, 0, 0usize);
    let mut i = 0;
    while i < text.len() {
        if text[i] == b'N' {
            i += 1;
            continue;
        }
        let a = i;
        while i < text.len() && text[i] != b'N' {
            i += 1;
        }
        let overlap = i.min(at + n).saturating_sub(a.max(at));
        if overlap > best.2 {
            best = (a, i, overlap);
        }
    }
    (best.0, best.1)
}
