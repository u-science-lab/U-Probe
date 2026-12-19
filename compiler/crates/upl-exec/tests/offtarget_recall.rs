//! Completeness of the thermodynamic recall (`spec/thermo.md` 12.4): on random references
//! with planted sites (mismatches, bulges, partial overlaps, both strands), the indexed recall
//! finds, on every record and strand, a site whose free energy equals the most stable duplex
//! of the probe with the whole record (`best_duplex` over the record: every alignment shape
//! the engine has, every window) whenever that duplex is in the envelope, and reports no site
//! below it. Seeds of every length the envelope produces are exercised.
//!
//! The same with a floor of 10 bases: exact seeds find every duplex in the envelope with a run
//! of 10 pairs; one-mismatch seeds every duplex with a one-mismatch window of 10 positions
//! (a run, or two runs joined by a single mismatch, `r1 + 1 + r2 >= 10`; `thermo.md` 12.4),
//! and without a floor, when the envelope's window is at least 8, every duplex in it.
//!
//! `UPL_RECALL_CASES` sets the number of references (default 6).

use std::collections::BTreeMap;
use upl_exec::align::recall::model_spec;
use upl_exec::offtarget::{dg_threshold, recall, Seeds};
use upl_thermo::{Conditions, Model, SeedShape, Target};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + (self.next() % (hi - lo + 1) as u64) as usize
    }
    fn bases(&mut self, n: usize, gc: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                let strong = self.next() % 100 < gc;
                let pick = self.next().is_multiple_of(2);
                match (strong, pick) {
                    (true, true) => b'G',
                    (true, false) => b'C',
                    (false, true) => b'A',
                    (false, false) => b'T',
                }
            })
            .collect()
    }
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

/// A copy of `site` with random substitutions, insertions and deletions, possibly cut.
fn mutate(rng: &mut Rng, site: &[u8]) -> Vec<u8> {
    let mut s = site.to_vec();
    if rng.next().is_multiple_of(3) {
        let len = rng.range(6.min(s.len()), s.len());
        let from = rng.range(0, s.len() - len);
        s = s[from..from + len].to_vec();
    }
    for _ in 0..rng.range(0, 5) {
        if s.len() < 4 {
            break;
        }
        let at = rng.range(0, s.len() - 1);
        match rng.next() % 4 {
            0 | 1 => s[at] = b"ACGT"[rng.range(0, 3)],
            2 => s.insert(at, b"ACGT"[rng.range(0, 3)]),
            _ => {
                s.remove(at);
            }
        }
    }
    s
}

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("upl-recall-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

const FLOOR: usize = 10;

#[test]
fn recall_equals_brute_force() {
    let cases: u64 = std::env::var("UPL_RECALL_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(6);
    let dir = scratch("complete");
    let mut rng = Rng(2026);
    let (mut compared, mut in_envelope, mut sites_total) = (0usize, 0usize, 0usize);
    let (mut mg_compared, mut mg_in) = (0, 0);
    let mut floor_checked = 0usize;
    // One-mismatch seeds: duplexes with a window of FLOOR checked, those of them without a
    // run of FLOOR, and whole envelopes checked without a floor.
    let (mut mm_checked, mut mm_beyond_exact, mut mm_unfloored) = (0usize, 0usize, 0usize);
    let mut seeds: BTreeMap<usize, usize> = BTreeMap::new();
    for case in 0..cases {
        let probes: Vec<Vec<u8>> = (0..4)
            .map(|_| {
                let n = rng.range(18, 32);
                let gc = rng.range(30, 70) as u64;
                rng.bases(n, gc)
            })
            .collect();
        // Records: random, with planted mutated sites of the probes on either strand.
        let mut records: Vec<Vec<u8>> = Vec::new();
        for _ in 0..rng.range(30, 60) {
            let len = rng.range(20, 160);
            let mut r = rng.bases(len, 50);
            for _ in 0..rng.range(0, 3) {
                let p = &probes[rng.range(0, probes.len() - 1)];
                let mut site = mutate(&mut rng, &revcomp(p));
                if rng.next().is_multiple_of(3) {
                    site = revcomp(&site);
                }
                let at = rng.range(0, r.len());
                r.splice(at..at, site);
            }
            records.push(r);
        }
        let fasta = dir.join(format!("ref{case}.fa"));
        let mut text = String::new();
        for (i, r) in records.iter().enumerate() {
            text.push_str(&format!(">r{i}\n{}\n", String::from_utf8_lossy(r)));
        }
        std::fs::write(&fasta, text).unwrap();
        let path = dir.join(format!("ref{case}.uplidx"));
        upl_index::build(&fasta, &path, &upl_index::BuildOptions::default()).unwrap();
        let index = upl_index::Index::open(&path).unwrap();
        for (target_type, both) in [(Target::Rna, false), (Target::Dna, true)] {
            let model = Model::new(model_spec(target_type));
            for (temp, na, fa, theta, mg) in [
                (37.0, 0.39, 0.0, 0.01, 0.0),
                (37.0, 0.39, 10.0, 0.1, 0.0),
                (46.0, 0.3, 30.0, 0.01, 0.0),
                (37.0, 0.05, 0.0, 0.01, 0.002),
            ] {
                if mg > 0.0 && !both {
                    continue;
                }
                let eng = model
                    .at(Conditions {
                        temperature_c: temp,
                        monovalent_m: na,
                        magnesium_m: mg,
                        formamide_pct: fa,
                        strand_m: 2.6e-9,
                        ..Conditions::default()
                    })
                    .unwrap();
                for probe in &probes {
                    // The 1 % or 10 % floor, and two stricter thresholds near the perfect
                    // duplex, so that long seeds are tested too.
                    let perfect = eng
                        .best_duplex(&revcomp(probe), probe)
                        .unwrap()
                        .unwrap()
                        .energy
                        .dg;
                    for dg_max in [
                        dg_threshold(&eng, theta, 2.6e-9),
                        perfect * 0.6,
                        perfect * 0.85,
                    ] {
                        let env = eng.envelope(probe, dg_max, None).unwrap();
                        assert!(env.exact);
                        if let Some(s) = env.seed {
                            *seeds.entry(s).or_default() += 1;
                        }
                        let (sites, _) =
                            recall(&index, &[&eng], probe, &env, both, Seeds::exact(0));
                        // With a floor of 10 bases: complete for duplexes with such a run.
                        let (floored, work) =
                            recall(&index, &[&eng], probe, &env, both, Seeds::exact(FLOOR));
                        assert_eq!(work.truncated, env.seed.is_some_and(|s| s < FLOOR));
                        // One-mismatch seeds of 10: complete for duplexes with such a window.
                        let (mm, work) = recall(
                            &index,
                            &[&eng],
                            probe,
                            &env,
                            both,
                            Seeds::one_mismatch(FLOOR),
                        );
                        assert_eq!(work.truncated, env.window.is_some_and(|w| w < FLOOR));
                        assert!(env.window >= env.seed);
                        // Without a floor (the window's own length), when it is long enough
                        // for the seeds not to cover the whole small reference.
                        let mm_free = env.window.filter(|&w| w >= 8).map(|_| {
                            recall(&index, &[&eng], probe, &env, both, Seeds::one_mismatch(0)).0
                        });
                        sites_total += sites.len();
                        for (r, seq) in records.iter().enumerate() {
                            for forward in [true, false] {
                                if !forward && !both {
                                    continue;
                                }
                                let target = if forward { seq.clone() } else { revcomp(seq) };
                                let best = eng.best_duplex(&target, probe).unwrap();
                                let brute = best.as_ref().map_or(f64::INFINITY, |d| d.energy.dg);
                                let shape = best.as_ref().map(SeedShape::of).unwrap_or_default();
                                let run = shape.run;
                                let lowest = |sites: &[upl_exec::offtarget::Site]| {
                                    sites
                                        .iter()
                                        .filter(|s| s.record == r as u32 && s.forward == forward)
                                        .map(|s| s.dg[0])
                                        .fold(f64::INFINITY, f64::min)
                                };
                                let with_floor = lowest(&floored);
                                let with_mm = lowest(&mm);
                                if brute <= dg_max + 1e-9 && shape.mismatch >= FLOOR {
                                    mm_checked += 1;
                                    mm_beyond_exact += usize::from(run < FLOOR);
                                    assert!(
                                        (with_mm - brute).abs() < 1e-9,
                                        "one-mismatch seeds, case {case} record {r} forward \
                                         {forward} probe {} {shape:?}: recall {with_mm}, brute \
                                         force {brute}",
                                        String::from_utf8_lossy(probe)
                                    );
                                } else {
                                    assert!(with_mm >= brute - 1e-9);
                                }
                                if let Some(free) = &mm_free {
                                    let got = lowest(free);
                                    if brute <= dg_max + 1e-9 {
                                        mm_unfloored += 1;
                                        assert!((got - brute).abs() < 1e-9, "{env:?} {shape:?}");
                                    } else {
                                        assert_eq!(got, f64::INFINITY);
                                    }
                                }
                                if brute <= dg_max + 1e-9 && run >= FLOOR {
                                    floor_checked += 1;
                                    assert!((with_floor - brute).abs() < 1e-9);
                                } else {
                                    assert!(with_floor >= brute - 1e-9);
                                }
                                let found = sites
                                    .iter()
                                    .filter(|s| s.record == r as u32 && s.forward == forward)
                                    .map(|s| s.dg[0])
                                    .fold(f64::INFINITY, f64::min);
                                if mg > 0.0 {
                                    mg_compared += 1;
                                    mg_in += usize::from(brute <= dg_max + 1e-9);
                                }
                                compared += 1;
                                if brute <= dg_max + 1e-9 {
                                    in_envelope += 1;
                                    assert!(
                                        (found - brute).abs() < 1e-9,
                                        "case {case} record {r} forward {forward} probe {} \
                                         dg_max {dg_max} {env:?}: recall {found}, brute force \
                                         {brute}",
                                        String::from_utf8_lossy(probe)
                                    );
                                } else {
                                    assert_eq!(
                                        found,
                                        f64::INFINITY,
                                        "a site above the threshold: case {case} record {r} \
                                         forward {forward} probe {} dg_max {dg_max}, brute force \
                                         {brute}",
                                        String::from_utf8_lossy(probe)
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(mg_in > 0);
    eprintln!("DNA with Mg: {mg_compared} record strands compared, {mg_in} in envelope");
    eprintln!(
        "recall: {compared} record strands compared, {in_envelope} with a duplex in the \
         envelope, {sites_total} sites; seed lengths {seeds:?}; with a floor of {FLOOR}: \
         {floor_checked} duplexes with such a run found; one-mismatch seeds of {FLOOR}: \
         {mm_checked} duplexes with such a window found ({mm_beyond_exact} without a run of \
         {FLOOR}), {mm_unfloored} without a floor"
    );
    assert!(mm_checked > floor_checked, "{mm_checked} {floor_checked}");
    assert!(mm_beyond_exact > 20, "{mm_beyond_exact}");
    assert!(mm_unfloored > 50, "{mm_unfloored}");
    assert!(floor_checked > 200, "{floor_checked}");
    assert!(in_envelope > 500, "{in_envelope}");
    std::fs::remove_dir_all(&dir).ok();
}
