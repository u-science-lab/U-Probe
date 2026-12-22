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
    /// The target strand is the record's forward strand (always, for an RNA target; never,
    /// for first-strand cDNA).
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
    /// Watson-Crick pairs of the duplex (at the first engine).
    pub pairs: usize,
}

/// Which strands of the records are targets.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strands {
    /// The records as written: transcripts as RNA.
    Forward,
    /// Both strands: double-stranded DNA, a genome.
    Both,
    /// The reverse complements of the records: the first-strand cDNA of transcripts.
    Reverse,
}

impl From<bool> for Strands {
    /// `true`: both strands; `false`: the forward strands.
    fn from(both: bool) -> Strands {
        if both {
            Strands::Both
        } else {
            Strands::Forward
        }
    }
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
/// `engines[0]`). `strands` (or `true` for both, `false` for forward): with both, the
/// reverse strands of the records are targets too (a DNA target); forward, only the
/// forward strands (transcripts as RNA); reverse, only the reverse strands (the
/// first-strand cDNA of transcripts). The other engines
/// (e.g. the wash) score the same windows. Seeds are at least `seeds.floor` bases, exact or
/// with one substitution (module documentation). Sorted by record, strand (forward first),
/// start.
pub fn recall(
    index: &Index,
    engines: &[&Engine],
    probe: &[u8],
    envelope: &Envelope,
    strands: impl Into<Strands>,
    seeds: Seeds,
) -> (Vec<Site>, Work) {
    let proven = match seeds.mismatches {
        0 => envelope.seed,
        _ => envelope.window,
    };
    let Some(proven) = proven else {
        return (Vec::new(), Work::default());
    };
    let set = RecallSet {
        engines,
        dg_max: envelope.dg_max,
        proven,
        target_gap: envelope.target_gap,
    };
    let (mut sets, work) = recall_sets(index, &[set], probe, strands, seeds);
    (sets.pop().unwrap_or_default(), work)
}

/// One set of [`recall_sets`]: the engines (the first searches, the others score the same
/// windows), the threshold, and the proven seed and target gap of the set's envelope.
#[derive(Clone, Copy)]
pub struct RecallSet<'a, 'm> {
    pub engines: &'a [&'a Engine<'m>],
    pub dg_max: f64,
    /// The envelope's seed (its window with one-mismatch seeds), before the floor.
    pub proven: usize,
    pub target_gap: usize,
}

/// Several recalls of one probe at once (the condition sweep, `compiler/spec/conditions.md`
/// 4): the seed diagonals are located once per distinct seed length (`proven` raised to
/// `seeds.floor`), and each set searches the windows of its own seed's diagonals with its own
/// target gap, exactly as [`recall`] with an envelope of that seed, gap and threshold. One
/// list of sites per set, each sorted as [`recall`]'s. [`Work`] sums over the sets; its
/// `seed` is the shortest, `truncated` whether any set is.
pub fn recall_sets(
    index: &Index,
    sets: &[RecallSet],
    probe: &[u8],
    strands: impl Into<Strands>,
    seeds: Seeds,
) -> (Vec<Vec<Site>>, Work) {
    let strands = strands.into();
    let mut work = Work::default();
    let mut out: Vec<Vec<Site>> = vec![Vec::new(); sets.len()];
    let seed_of = |s: &RecallSet| s.proven.max(seeds.floor);
    let mut lengths: Vec<usize> = sets.iter().map(seed_of).collect();
    lengths.sort_unstable();
    lengths.dedup();
    work.seed = lengths.first().copied().unwrap_or(seeds.floor);
    work.truncated = sets.iter().any(|s| s.proven < seeds.floor);
    let probe: Vec<u8> = probe.iter().map(u8::to_ascii_uppercase).collect();
    let n = probe.len();
    if n == 0 || probe.iter().any(|b| !b"ACGT".contains(b)) {
        return (out, work);
    }
    let site_rc = revcomp(&probe);
    for forward in [true, false] {
        let searched = match strands {
            Strands::Both => true,
            Strands::Forward => forward,
            Strands::Reverse => !forward,
        };
        if !searched {
            continue;
        }
        // Forward strand: the target holds the probe's reverse complement. Reverse strand:
        // the forward record holds the probe itself.
        let query = if forward { &site_rc } else { &probe };
        for &seed in &lengths {
            let diagonals = index.mismatch_runs(query, seed, seeds.mismatches.min(1));
            work.diagonals += diagonals.len();
            for (record, d) in diagonals {
                for (set, sites) in sets.iter().zip(out.iter_mut()) {
                    if seed_of(set) != seed {
                        continue;
                    }
                    let w = Window {
                        index,
                        record,
                        forward,
                        d,
                        reach: set.target_gap as i64 + 1,
                        seed,
                    };
                    if let Some(site) = w.search(set.engines, &probe, set.dg_max, &mut work) {
                        sites.push(site);
                    }
                }
            }
        }
    }
    for sites in &mut out {
        sites.sort_by(|x, y| {
            (x.record, !x.forward, x.start, x.end).cmp(&(y.record, !y.forward, y.start, y.end))
        });
        sites.dedup_by(|x, y| {
            (x.record, x.forward, x.start, x.end) == (y.record, y.forward, y.start, y.end)
        });
    }
    (out, work)
}

/// The window of one seed diagonal (module documentation).
struct Window<'i> {
    index: &'i Index,
    record: u32,
    forward: bool,
    d: i64,
    reach: i64,
    seed: usize,
}

impl Window<'_> {
    /// The most stable duplex of the window at `engines[0]` (widened while it touches an edge
    /// the reference continues past) when it is at or below `dg_max`, with the energies of
    /// the other engines on the same text.
    fn search(
        &self,
        engines: &[&Engine],
        probe: &[u8],
        dg_max: f64,
        work: &mut Work,
    ) -> Option<Site> {
        let (index, record, forward, d, reach) =
            (self.index, self.record, self.forward, self.d, self.reach);
        let n = probe.len();
        let length = index.record_length(record) as i64;
        let mut lo = (d - reach).max(0);
        let mut hi = (d + n as i64 + reach).min(length);
        loop {
            let text = index.sequence(record, lo as u64, hi as u64);
            // The stretch of bases (no gap) that holds the seed's diagonal: a duplex does
            // not pair across a gap, and a gap gives no dangle.
            let (a, b) = stretch(&text, (d - lo).max(0) as usize, n);
            if b - a < self.seed {
                return None;
            }
            let part = &text[a..b];
            let target = if forward {
                part.to_vec()
            } else {
                revcomp(part)
            };
            work.windows += 1;
            let Ok(Some(best)) = engines[0].best_duplex(&target, probe) else {
                return None;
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
            if best.energy.dg > dg_max + 1e-9 {
                return None;
            }
            let mut dg = vec![best.energy.dg];
            for eng in &engines[1..] {
                let v = eng
                    .best_duplex(&target, probe)
                    .ok()
                    .flatten()
                    .map_or(f64::INFINITY, |d| d.energy.dg);
                dg.push(v);
            }
            return Some(Site {
                record,
                forward,
                start: (lo as usize + s0) as u64,
                end: (lo as usize + s1) as u64,
                dg,
                perfect: best.energy.pairs == n && t1 - t0 == n,
                pairs: best.energy.pairs,
            });
        }
    }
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

/// The most stable duplex of a probe on one given strand ([`scan`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Placed {
    /// The paired span on the text, `[start, end)`.
    pub start: usize,
    pub end: usize,
    /// The free energy (kcal/mol) at each engine given to [`scan`], in order: the first is
    /// that of the duplex, the others score the same site (below).
    pub dg: Vec<f64>,
    /// Watson-Crick pairs of the duplex (at the first engine).
    pub pairs: usize,
    /// Every probe base is paired, with no mismatch or loop.
    pub perfect: bool,
}

/// The longest text [`scan`] gives the duplex search in one piece (its memory is
/// proportional to text length times probe length).
const SCAN_CHUNK: usize = 8192;

/// The most stable duplex of `probe` (5'->3', DNA, as synthesised) anywhere on `text` (one
/// strand, 5'->3', upper case), at `engines[0]`: what [`recall`] reports for a record, without
/// an index, a seed or a threshold. `None` when no base of the probe can pair.
///
/// A letter outside `ACGT` ends a duplex and gives no dangle, as in the recall. A stretch
/// longer than [`SCAN_CHUNK`] is searched in overlapping pieces; a piece whose best duplex
/// touches an end that the text continues past is widened until it does not (the rule of the
/// recall's windows), so the energy is that of a duplex in its context on the text. Of two
/// equally stable duplexes the 5'-most on the text is kept.
///
/// The other engines (the wash) score the same site: the stretch of the text within one
/// probe length of the duplex, as the recall scores the wash on the window of the site.
pub fn scan(engines: &[&Engine], text: &[u8], probe: &[u8]) -> Option<Placed> {
    let n = probe.len();
    if n == 0 || probe.iter().any(|b| !b"ACGT".contains(b)) {
        return None;
    }
    let max_loop = engines[0].model.spec.max_loop;
    // No duplex pairs target bases further apart than this (every join of two pairs holds at
    // most `max_loop` unpaired target bases), plus a base of context on each side.
    let overlap = n * (max_loop + 1) + 2;
    let chunk = SCAN_CHUNK.max(4 * overlap);
    let reach = n + max_loop + 2;
    // The best duplex so far, and the stretch of `ACGT` it lies in.
    let mut best: Option<(Placed, (usize, usize))> = None;
    let mut i = 0;
    while i < text.len() {
        if !b"ACGT".contains(&text[i]) {
            i += 1;
            continue;
        }
        let a = i;
        while i < text.len() && b"ACGT".contains(&text[i]) {
            i += 1;
        }
        let b = i;
        let mut from = a;
        loop {
            let (mut lo, mut hi) = (from, (from + chunk).min(b));
            let found = loop {
                let Ok(Some(d)) = engines[0].best_duplex(&text[lo..hi], probe) else {
                    break None;
                };
                let (t0, t1) = d.target_span;
                let left_open = t0 == 0 && lo > a;
                let right_open = t1 == hi - lo && hi < b;
                if !left_open && !right_open {
                    break Some((lo + t0, lo + t1, d));
                }
                if left_open {
                    lo = lo.saturating_sub(reach).max(a);
                }
                if right_open {
                    hi = (hi + reach).min(b);
                }
            };
            if let Some((s0, s1, d)) = found {
                if best.as_ref().is_none_or(|(x, _)| d.energy.dg < x.dg[0]) {
                    let placed = Placed {
                        start: s0,
                        end: s1,
                        dg: vec![d.energy.dg],
                        pairs: d.energy.pairs,
                        perfect: d.energy.pairs == n && s1 - s0 == n,
                    };
                    best = Some((placed, (a, b)));
                }
            }
            if from + chunk >= b {
                break;
            }
            from += chunk - overlap;
        }
    }
    let (mut placed, (a, b)) = best?;
    if engines.len() > 1 {
        let from = placed.start.saturating_sub(n + 1).max(a);
        let site = &text[from..(placed.end + n + 1).min(b)];
        for eng in &engines[1..] {
            placed.dg.push(
                eng.best_duplex(site, probe)
                    .ok()
                    .flatten()
                    .map_or(f64::INFINITY, |d| d.energy.dg),
            );
        }
    }
    Some(placed)
}

#[cfg(test)]
mod scan_tests {
    use super::scan;
    use crate::align::recall::model_spec;
    use upl_thermo::{Conditions, Model, Target};

    /// A reproducible sequence (a linear congruential generator).
    fn random(n: usize, mut state: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect()
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    /// A text longer than one piece is searched in overlapping pieces: the site found, and
    /// its energy, are those of one search of the whole text, wherever the site lies
    /// relative to the pieces.
    #[test]
    fn a_long_text_is_scanned_as_the_whole_text_is() {
        let cond = Conditions {
            temperature_c: 37.0,
            monovalent_m: 0.39,
            magnesium_m: 0.0,
            dntp_m: 0.0,
            formamide_pct: 10.0,
            strand_m: 2.6e-9,
        };
        let model = Model::new(model_spec(Target::Rna));
        let engine = model.at(cond).unwrap();
        let text = random(20_000, 7);
        // Sites inside a piece, across the end of the first piece, in the overlap of two
        // pieces, and at both ends of the text.
        for at in [0, 5_000, 7_950, 8_000, 8_180, 8_192, 15_900, 16_100, 19_976] {
            let mut site = text[at..at + 24].to_vec();
            // One mismatch, so that the context of the duplex matters.
            site[11] = if site[11] == b'A' { b'C' } else { b'A' };
            let probe = revcomp(&site);
            let whole = engine.best_duplex(&text, &probe).unwrap().unwrap();
            let placed = scan(&[&engine], &text, &probe).unwrap();
            assert_eq!(
                (placed.start, placed.end),
                whole.target_span,
                "site at {at}"
            );
            assert!(
                (placed.dg[0] - whole.energy.dg).abs() < 1e-9,
                "site at {at}"
            );
            assert!(placed.start >= at && placed.end <= at + 24, "site at {at}");
        }
        // A letter outside ACGT ends a duplex: the site is found on either side only.
        let mut broken = text.clone();
        broken[5_012] = b'N';
        let probe = revcomp(&text[5_000..5_024]);
        let placed = scan(&[&engine], &broken, &probe).unwrap();
        let whole = scan(&[&engine], &text, &probe).unwrap();
        assert!(whole.perfect && !placed.perfect);
        assert!(placed.dg[0] > whole.dg[0]);
        // A probe with a letter outside ACGT has no value.
        assert!(scan(&[&engine], &text, b"ACGTNACGTACGT").is_none());
    }
}
