//! Timing of the thermodynamic recall (`compiler/spec/thermo.md` 12) on a native index:
//!
//! ```text
//! recall-bench INDEX COUNT LENGTH SEED [--both] [-p THREADS] [--floor N] [--min-bound F] [--brute R]
//!              [--seeds MODES] [--conditions T:FA,...]
//! ```
//!
//! `--seeds` lists the seed modes to run, comma-separated: `exact:N` (exact seeds, floor N) or
//! `mm:N` (seeds with at most one substitution, floor N); default `exact:FLOOR`.
//! `--conditions` lists the conditions as `temperature:formamide` (default: the four below for
//! timing, `37:0,46:30` for `--brute`). `--min-bound` takes a comma-separated list too.
//!
//! Draws COUNT probes of LENGTH bases (the reverse complements of random windows of the
//! reference without `N`, 35-65 % GC; SEED seeds the generator), and recalls the sites of each
//! at four conditions (37 C without formamide, with 10 % and 30 %, 46 C with 30 %; 390 mM
//! Na+, 2.6 nM probe), RNA targets on the forward strands, or DNA targets on both strands with
//! `--both`. Prints per condition the wall time, the time per probe (mean, median, 95th
//! percentile, maximum, on one thread each), the seed lengths, how many envelopes the floor
//! truncates, and the mean numbers of seed diagonals, duplex searches and sites.
//!
//! With `--brute R` (RNA targets only) it checks the recall instead of timing it: for every
//! probe and two conditions (37 C without formamide, 46 C with 30 %), the most stable duplex
//! of the probe with every forward strand of R random records (drawn once) and of every record
//! the recall returned is computed by `best_duplex` over the whole record (each stretch without
//! `N`), and compared with the minimum over the recalled sites of that record. A record whose
//! brute-force duplex is at or below dG* with a run of at least `floor` pairs must have been
//! recalled at that energy (a violation is printed and counted); one with a shorter longest run
//! is outside the floored envelope and counted as missed, with its energy and bound fraction.
//! With one-mismatch seeds, the same with "one-mismatch window of `floor` positions" for "run
//! of `floor` pairs" (`upl_thermo::SeedShape`). The brute force is computed once per record and
//! probe and compared with every seed mode; the recall time per probe is reported per mode.

use std::collections::BTreeMap;
use std::time::Instant;
use upl_exec::offtarget::{dg_threshold, recall, Seeds};
use upl_thermo::{Conditions, Model, SeedShape, Spec};

struct Row {
    seed: usize,
    truncated: bool,
    diagonals: usize,
    windows: usize,
    sites: usize,
    seconds: f64,
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let flag = |name: &str| {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    if args.len() < 4 {
        eprintln!(
            "recall-bench INDEX COUNT LENGTH SEED [--both] [-p THREADS] [--floor N] [--min-bound F]"
        );
        std::process::exit(2);
    }
    let index = upl_index::Index::open(std::path::Path::new(&args[0])).expect("index");
    let count: usize = args[1].parse().expect("COUNT");
    let length: usize = args[2].parse().expect("LENGTH");
    let mut state: u64 = args[3].parse().expect("SEED");
    let both = args.iter().any(|a| a == "--both");
    let threads: usize = flag("-p").and_then(|v| v.parse().ok()).unwrap_or(1);
    let floor: usize = flag("--floor").and_then(|v| v.parse().ok()).unwrap_or(12);
    let thetas: Vec<f64> = flag("--min-bound")
        .map(|v| {
            v.split(',')
                .map(|x| x.parse().expect("--min-bound"))
                .collect()
        })
        .unwrap_or_else(|| vec![0.01]);
    let modes: Vec<Seeds> = flag("--seeds")
        .map(|v| {
            v.split(',')
                .map(|m| {
                    let (kind, n) = m.split_once(':').expect("--seeds exact:N,mm:N");
                    let n: usize = n.parse().expect("--seeds floor");
                    match kind {
                        "exact" => Seeds::exact(n),
                        "mm" => Seeds::one_mismatch(n),
                        _ => panic!("--seeds: exact:N or mm:N"),
                    }
                })
                .collect()
        })
        .unwrap_or_else(|| vec![Seeds::exact(floor)]);
    let conditions: Option<Vec<(f64, f64)>> = flag("--conditions").map(|v| {
        v.split(',')
            .map(|c| {
                let (t, fa) = c.split_once(':').expect("--conditions T:FA");
                (t.parse().expect("T"), fa.parse().expect("FA"))
            })
            .collect()
    });
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        state >> 33
    };
    let records = index.info().records;
    let mut probes: Vec<Vec<u8>> = Vec::new();
    while probes.len() < count {
        let r = (next() % records) as u32;
        let len = index.record_length(r);
        if len < length as u64 + 10 {
            continue;
        }
        let at = next() % (len - length as u64);
        let w = index.sequence(r, at, at + length as u64);
        if w.contains(&b'N') {
            continue;
        }
        let gc = w.iter().filter(|b| matches!(b, b'G' | b'C')).count() as f64 / length as f64;
        if !(0.35..=0.65).contains(&gc) {
            continue;
        }
        probes.push(
            w.iter()
                .rev()
                .map(|b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect(),
        );
    }
    if let Some(r) = flag("--brute").and_then(|v| v.parse::<usize>().ok()) {
        assert!(!both, "--brute checks RNA targets (forward strands)");
        let mut sample: Vec<u32> = Vec::new();
        while sample.len() < r {
            let rec = (next() % records) as u32;
            if !sample.contains(&rec) {
                sample.push(rec);
            }
        }
        let conds = conditions.unwrap_or_else(|| vec![(37.0, 0.0), (46.0, 30.0)]);
        for &theta in &thetas {
            brute(&index, &probes, &sample, &modes, theta, threads, &conds);
        }
        return;
    }
    let conds =
        conditions.unwrap_or_else(|| vec![(37.0, 0.0), (37.0, 10.0), (37.0, 30.0), (46.0, 30.0)]);
    let spec = if both { Spec::dna() } else { Spec::rna() };
    let model = Model::new(Spec {
        max_loop: 6,
        ..spec
    });
    for (&(temp, fa), &theta, &mode) in conds
        .iter()
        .flat_map(|c| thetas.iter().map(move |t| (c, t)))
        .flat_map(|(c, t)| modes.iter().map(move |m| (c, t, m)))
    {
        let floor = mode.floor;
        let kind = if mode.mismatches == 0 {
            "exact"
        } else {
            "one-mismatch"
        };
        let eng = model
            .at(Conditions {
                temperature_c: temp,
                monovalent_m: 0.39,
                formamide_pct: fa,
                strand_m: 2.6e-9,
                ..Conditions::default()
            })
            .expect("conditions");
        let dg_max = dg_threshold(&eng, theta, 2.6e-9);
        let started = Instant::now();
        let next_probe = std::sync::atomic::AtomicUsize::new(0);
        let rows: Vec<Row> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..threads.max(1))
                .map(|_| {
                    s.spawn(|| {
                        let mut out = Vec::new();
                        loop {
                            let i = next_probe.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(p) = probes.get(i) else {
                                return out;
                            };
                            let t = Instant::now();
                            let env = eng.envelope(p, dg_max, None).expect("envelope");
                            let (sites, work) = recall(&index, &[&eng], p, &env, both, mode);
                            out.push(Row {
                                seed: work.seed,
                                truncated: work.truncated,
                                diagonals: work.diagonals,
                                windows: work.windows,
                                sites: sites.len(),
                                seconds: t.elapsed().as_secs_f64(),
                            });
                        }
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|h| h.join().expect("thread"))
                .collect()
        });
        let wall = started.elapsed().as_secs_f64();
        let n = rows.len() as f64;
        let mut times: Vec<f64> = rows.iter().map(|r| r.seconds).collect();
        times.sort_by(f64::total_cmp);
        let mut seeds: Vec<usize> = rows.iter().map(|r| r.seed).collect();
        seeds.sort_unstable();
        let mean = |f: fn(&Row) -> f64| rows.iter().map(f).sum::<f64>() / n;
        println!(
            "T={temp} C FA={fa} % min_bound={theta} dG*={dg_max:.2} {kind} seeds floor={floor} {}: {count} \
             probes x {length} nt, {threads} threads: wall {wall:.2} s; per probe mean {:.1} ms, \
             median {:.1} ms, p95 {:.1} ms, max {:.1} ms; seed {}-{} (median {}), truncated \
             {}; diagonals {:.0}, searches {:.0}, sites {:.1}",
            if both { "both strands" } else { "forward" },
            mean(|r| r.seconds) * 1e3,
            times[times.len() / 2] * 1e3,
            times[times.len() * 95 / 100] * 1e3,
            times[times.len() - 1] * 1e3,
            seeds[0],
            seeds[seeds.len() - 1],
            seeds[seeds.len() / 2],
            rows.iter().filter(|r| r.truncated).count(),
            mean(|r| r.diagonals as f64),
            mean(|r| r.windows as f64),
            mean(|r| r.sites as f64),
        );
    }
}

/// The most stable duplex of `probe` with the forward strand of a whole record (every stretch
/// without `N`): (dG, its seed shape), or (infinity, nothing).
fn brute_record(
    eng: &upl_thermo::Engine,
    index: &upl_index::Index,
    r: u32,
    probe: &[u8],
) -> (f64, SeedShape) {
    let seq = index.sequence(r, 0, index.record_length(r));
    let mut best = (f64::INFINITY, SeedShape::default());
    for stretch in seq.split(|b| !b"ACGT".contains(b)) {
        if stretch.is_empty() {
            continue;
        }
        if let Ok(Some(d)) = eng.best_duplex(stretch, probe) {
            if d.energy.dg < best.0 {
                best = (d.energy.dg, SeedShape::of(&d));
            }
        }
    }
    best
}

/// A missed pair: dG, theta, record recalled at another site, random record, shape, record,
/// probe.
type Missed = (f64, f64, bool, bool, SeedShape, u32, usize);

/// One seed mode's results.
#[derive(Default, Clone)]
struct Tally {
    /// Pairs in the floored envelope whose recalled minimum differs from brute force.
    violations: usize,
    /// Recalled sites below the brute-force minimum (impossible: a recalled site is a duplex).
    below: usize,
    /// Pairs in the envelope outside the floored envelope and not found.
    missed: Vec<Missed>,
    /// Pairs in the envelope outside the floored envelope found anyway (a seed of the window).
    short_found: usize,
    /// Random-record pairs in the envelope whose record was recalled.
    random_found: usize,
    /// Recall time per probe (seconds), seed diagonals, sites, truncated envelopes.
    times: Vec<f64>,
    diagonals: usize,
    sites: usize,
    truncated: usize,
}

/// Per condition, over all modes.
#[derive(Default)]
struct Pairs {
    /// (record, probe) pairs compared: random records, recalled records.
    random: usize,
    recalled: usize,
    /// Pairs with a brute-force duplex at or below dG*, by longest run (random records).
    envelope_random: BTreeMap<usize, usize>,
    /// The same by longest one-mismatch window.
    window_random: BTreeMap<usize, usize>,
    /// By longest run, among the recalled records not in the random sample.
    envelope_recalled: BTreeMap<usize, usize>,
    modes: Vec<Tally>,
}

/// The shape length a seed mode needs.
fn reach(mode: &Seeds, shape: &SeedShape) -> usize {
    if mode.mismatches == 0 {
        shape.run
    } else {
        shape.mismatch
    }
}

fn brute(
    index: &upl_index::Index,
    probes: &[Vec<u8>],
    sample: &[u32],
    modes: &[Seeds],
    theta: f64,
    threads: usize,
    conds: &[(f64, f64)],
) {
    let sample_bases: u64 = sample.iter().map(|&r| index.record_length(r)).sum();
    let records = index.info().records;
    let total_bases = index.info().bases;
    let model = Model::new(Spec {
        max_loop: 6,
        ..Spec::rna()
    });
    for &(temp, fa) in conds {
        let eng = model
            .at(Conditions {
                temperature_c: temp,
                monovalent_m: 0.39,
                formamide_pct: fa,
                strand_m: 2.6e-9,
                ..Conditions::default()
            })
            .expect("conditions");
        let dg_max = dg_threshold(&eng, theta, 2.6e-9);
        let started = Instant::now();
        let next_probe = std::sync::atomic::AtomicUsize::new(0);
        let parts: Vec<Pairs> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..threads.max(1))
                .map(|_| {
                    s.spawn(|| {
                        let mut t = Pairs {
                            modes: vec![Tally::default(); modes.len()],
                            ..Pairs::default()
                        };
                        loop {
                            let i = next_probe.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(p) = probes.get(i) else {
                                return t;
                            };
                            let env = eng.envelope(p, dg_max, None).expect("envelope");
                            // Per mode, the lowest recalled energy per record.
                            let mut found: Vec<BTreeMap<u32, f64>> = Vec::new();
                            for (k, mode) in modes.iter().enumerate() {
                                let clock = Instant::now();
                                let (sites, work) = recall(index, &[&eng], p, &env, false, *mode);
                                let tally = &mut t.modes[k];
                                tally.times.push(clock.elapsed().as_secs_f64());
                                tally.diagonals += work.diagonals;
                                tally.sites += sites.len();
                                tally.truncated += usize::from(work.truncated);
                                let mut map: BTreeMap<u32, f64> = BTreeMap::new();
                                for site in &sites {
                                    let e = map.entry(site.record).or_insert(f64::INFINITY);
                                    *e = e.min(site.dg[0]);
                                }
                                found.push(map);
                            }
                            let mut check: Vec<(u32, bool)> =
                                sample.iter().map(|&r| (r, true)).collect();
                            let others: std::collections::BTreeSet<u32> = found
                                .iter()
                                .flat_map(|m| m.keys().copied())
                                .filter(|r| !sample.contains(r))
                                .collect();
                            check.extend(others.into_iter().map(|r| (r, false)));
                            for (r, random) in check {
                                let (dg, shape) = brute_record(&eng, index, r, p);
                                if random {
                                    t.random += 1;
                                } else {
                                    t.recalled += 1;
                                }
                                let inside = dg <= dg_max + 1e-9;
                                if inside {
                                    if random {
                                        *t.envelope_random.entry(shape.run).or_default() += 1;
                                        *t.window_random.entry(shape.mismatch).or_default() += 1;
                                    } else {
                                        *t.envelope_recalled.entry(shape.run).or_default() += 1;
                                    }
                                }
                                for (k, mode) in modes.iter().enumerate() {
                                    let tally = &mut t.modes[k];
                                    let got = found[k].get(&r).copied().unwrap_or(f64::INFINITY);
                                    if got < dg - 1e-9 {
                                        tally.below += 1;
                                    }
                                    if !inside {
                                        continue;
                                    }
                                    if random && got.is_finite() {
                                        tally.random_found += 1;
                                    }
                                    if reach(mode, &shape) >= mode.floor {
                                        if (got - dg).abs() > 1e-9 {
                                            tally.violations += 1;
                                            eprintln!(
                                                "VIOLATION {mode:?} probe {} record {r}: brute \
                                                 {dg:.3} {shape:?}, recall {got:.3}",
                                                String::from_utf8_lossy(p)
                                            );
                                        }
                                    } else if (got - dg).abs() <= 1e-9 {
                                        tally.short_found += 1;
                                    } else {
                                        let k = (-dg / eng.rt()).exp() * 2.6e-9;
                                        tally.missed.push((
                                            dg,
                                            k / (1.0 + k),
                                            got.is_finite(),
                                            random,
                                            shape,
                                            r,
                                            i,
                                        ));
                                    }
                                }
                            }
                        }
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("thread"))
                .collect()
        });
        let seconds = started.elapsed().as_secs_f64();
        let mut all = Pairs {
            modes: vec![Tally::default(); modes.len()],
            ..Pairs::default()
        };
        for t in parts {
            all.random += t.random;
            all.recalled += t.recalled;
            for (k, v) in t.envelope_random {
                *all.envelope_random.entry(k).or_default() += v;
            }
            for (k, v) in t.window_random {
                *all.window_random.entry(k).or_default() += v;
            }
            for (k, v) in t.envelope_recalled {
                *all.envelope_recalled.entry(k).or_default() += v;
            }
            for (a, b) in all.modes.iter_mut().zip(t.modes) {
                a.violations += b.violations;
                a.below += b.below;
                a.missed.extend(b.missed);
                a.short_found += b.short_found;
                a.random_found += b.random_found;
                a.times.extend(b.times);
                a.diagonals += b.diagonals;
                a.sites += b.sites;
                a.truncated += b.truncated;
            }
        }
        let in_random: usize = all.envelope_random.values().sum();
        let in_recalled: usize = all.envelope_recalled.values().sum();
        println!(
            "T={temp} C FA={fa} % min_bound={theta} dG*={dg_max:.2}: {} probes; {} random \
             records ({sample_bases} of {total_bases} bases, {records} records) and {} other \
             recalled records compared ({seconds:.1} s)",
            probes.len(),
            sample.len(),
            all.recalled,
        );
        println!(
            "  random records: {} pairs, {in_random} in the envelope; longest run: {:?}; \
             longest one-mismatch window: {:?}",
            all.random, all.envelope_random, all.window_random
        );
        println!(
            "  recalled records (not sampled): {} pairs, {in_recalled} in the envelope (longest \
             run: {:?})",
            all.recalled, all.envelope_recalled
        );
        let n = probes.len() as f64;
        for (mode, tally) in modes.iter().zip(all.modes.iter_mut()) {
            let floor = mode.floor;
            let (kind, shape_name) = if mode.mismatches == 0 {
                ("exact", "run")
            } else {
                ("one-mismatch", "window")
            };
            tally.times.sort_by(f64::total_cmp);
            let times = &tally.times;
            let by_shape = if mode.mismatches == 0 {
                &all.envelope_random
            } else {
                &all.window_random
            };
            let floored_random: usize = by_shape
                .iter()
                .filter(|(k, _)| **k >= floor)
                .map(|(_, v)| v)
                .sum();
            tally.missed.sort_by(|a, b| a.0.total_cmp(&b.0));
            let missed = &tally.missed;
            let missed_random = missed.iter().filter(|m| m.3).count();
            let max_theta = missed.iter().map(|m| m.1).fold(0.0, f64::max);
            let over10 = missed.iter().filter(|m| m.1 >= 0.1).count();
            let over50 = missed.iter().filter(|m| m.1 >= 0.5).count();
            // Missed pairs that a one-bulge window of `floor` pairs would have caught.
            let bulge = missed.iter().filter(|m| m.4.bulge >= floor).count();
            let bulge_random = missed.iter().filter(|m| m.3 && m.4.bulge >= floor).count();
            println!(
                "  [{kind} seeds, floor {floor}] recall per probe (1 thread): mean {:.1} ms, \
                 median {:.1}, p95 {:.1}, max {:.1}; diagonals {:.0}, sites {:.1}; truncated {}",
                times.iter().sum::<f64>() / n * 1e3,
                times[times.len() / 2] * 1e3,
                times[times.len() * 95 / 100] * 1e3,
                times[times.len() - 1] * 1e3,
                tally.diagonals as f64 / n,
                tally.sites as f64 / n,
                tally.truncated,
            );
            println!(
                "    random records: {floored_random} of {in_random} in the envelope with a \
                 {shape_name} >= {floor}, {missed_random} below it and not found; {} of the \
                 {in_random} on a recalled record; short {shape_name}s found anyway (all \
                 records): {}",
                tally.random_found, tally.short_found
            );
            println!(
                "    violations (floored envelope, recall != brute force): {}; recalled sites \
                 below brute force: {}",
                tally.violations, tally.below
            );
            println!(
                "    missed ({shape_name} < floor): {} (random-sample estimate for the whole \
                 reference: {:.0} record pairs per probe); theta max {max_theta:.3}, >= 10 %: \
                 {over10}, >= 50 %: {over50}; record recalled anyway (another site): {}; with a \
                 one-bulge window >= {floor}: {bulge} ({bulge_random} random); lowest dG {:?}",
                missed.len(),
                missed_random as f64 / n / sample.len() as f64 * records as f64,
                missed.iter().filter(|m| m.2).count(),
                missed
                    .iter()
                    .take(5)
                    .map(|m| (m.0 * 100.0).round() / 100.0)
                    .collect::<Vec<_>>()
            );
            for m in missed.iter().take(2) {
                let rec = index.sequence(m.5, 0, index.record_length(m.5));
                let eng_d = eng.best_duplex(
                    &rec.iter()
                        .copied()
                        .filter(|b| b"ACGT".contains(b))
                        .collect::<Vec<u8>>(),
                    &probes[m.6],
                );
                if let Ok(Some(d)) = eng_d {
                    let show = |v: &[u8]| {
                        v.iter()
                            .map(|&c| b"ACGU-"[c.min(4) as usize] as char)
                            .collect::<String>()
                    };
                    println!(
                        "    missed: probe {} record {} dG {:.2} {:?}: {} / {}",
                        String::from_utf8_lossy(&probes[m.6]),
                        m.5,
                        m.0,
                        m.4,
                        show(&d.alignment.top),
                        show(&d.alignment.bottom)
                    );
                }
            }
        }
    }
}
