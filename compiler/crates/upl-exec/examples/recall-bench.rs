//! Timing of the thermodynamic recall (`compiler/spec/thermo.md` 12) on a native index:
//!
//! ```text
//! recall-bench INDEX COUNT LENGTH SEED [--both] [-p THREADS] [--floor N] [--min-bound F] [--brute R]
//! ```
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

use std::collections::BTreeMap;
use std::time::Instant;
use upl_exec::offtarget::{dg_threshold, recall};
use upl_thermo::{Conditions, Model, Spec};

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
    let theta: f64 = flag("--min-bound")
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.01);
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
        brute(&index, &probes, &sample, floor, theta, threads);
        return;
    }
    let spec = if both { Spec::dna() } else { Spec::rna() };
    let model = Model::new(Spec {
        max_loop: 6,
        ..spec
    });
    for (temp, fa) in [(37.0, 0.0), (37.0, 10.0), (37.0, 30.0), (46.0, 30.0)] {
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
                            let (sites, work) = recall(&index, &[&eng], p, &env, both, floor);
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
            "T={temp} C FA={fa} % min_bound={theta} dG*={dg_max:.2} floor={floor} {}: {count} \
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

/// The longest run of Watson-Crick columns of a duplex's alignment.
fn longest_run(d: &upl_thermo::Duplex) -> usize {
    let (t, b) = (&d.alignment.top, &d.alignment.bottom);
    let (mut run, mut best) = (0, 0);
    for c in 0..t.len() {
        if t[c] < 4 && b[c] < 4 && t[c] + b[c] == 3 {
            run += 1;
            best = best.max(run);
        } else {
            run = 0;
        }
    }
    best
}

/// The most stable duplex of `probe` with the forward strand of a whole record (every stretch
/// without `N`): (dG, longest run of pairs), or (infinity, 0).
fn brute_record(
    eng: &upl_thermo::Engine,
    index: &upl_index::Index,
    r: u32,
    probe: &[u8],
) -> (f64, usize) {
    let seq = index.sequence(r, 0, index.record_length(r));
    let mut best = (f64::INFINITY, 0);
    for stretch in seq.split(|b| !b"ACGT".contains(b)) {
        if stretch.is_empty() {
            continue;
        }
        if let Ok(Some(d)) = eng.best_duplex(stretch, probe) {
            if d.energy.dg < best.0 {
                best = (d.energy.dg, longest_run(&d));
            }
        }
    }
    best
}

type Missed = (f64, f64, bool, bool, usize, u32, usize);

#[derive(Default)]
struct Tally {
    /// (record, probe) pairs compared: random records, recalled records.
    random: usize,
    recalled: usize,
    /// Pairs with a brute-force duplex at or below dG*, by longest run (random records).
    envelope_random: BTreeMap<usize, usize>,
    /// The same among the recalled records not in the random sample.
    envelope_recalled: BTreeMap<usize, usize>,
    /// Pairs in the floored envelope whose recalled minimum differs from brute force.
    violations: usize,
    /// Recalled sites below the brute-force minimum (impossible: a recalled site is a duplex).
    below: usize,
    /// Pairs in the envelope with a run below the floor not found: (dG, theta, record
    /// recalled at another site, random record, longest run, record, probe).
    missed: Vec<Missed>,
    /// Pairs in the envelope with a run below the floor found anyway (a seed of the window).
    short_found: usize,
    /// Random-record pairs in the envelope whose record was recalled.
    random_found: usize,
    seconds: f64,
}

fn brute(
    index: &upl_index::Index,
    probes: &[Vec<u8>],
    sample: &[u32],
    floor: usize,
    theta: f64,
    threads: usize,
) {
    let sample_bases: u64 = sample.iter().map(|&r| index.record_length(r)).sum();
    let records = index.info().records;
    let total_bases = index.info().bases;
    let model = Model::new(Spec {
        max_loop: 6,
        ..Spec::rna()
    });
    for (temp, fa) in [(37.0, 0.0), (46.0, 30.0)] {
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
        let tallies: Vec<Tally> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..threads.max(1))
                .map(|_| {
                    s.spawn(|| {
                        let mut t = Tally::default();
                        loop {
                            let i = next_probe.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(p) = probes.get(i) else {
                                return t;
                            };
                            let env = eng.envelope(p, dg_max, None).expect("envelope");
                            let (sites, _) = recall(index, &[&eng], p, &env, false, floor);
                            let mut found: BTreeMap<u32, f64> = BTreeMap::new();
                            for site in &sites {
                                let e = found.entry(site.record).or_insert(f64::INFINITY);
                                *e = e.min(site.dg[0]);
                            }
                            let mut check: Vec<(u32, bool)> =
                                sample.iter().map(|&r| (r, true)).collect();
                            check.extend(
                                found
                                    .keys()
                                    .filter(|r| !sample.contains(r))
                                    .map(|&r| (r, false)),
                            );
                            for (r, random) in check {
                                let (dg, run) = brute_record(&eng, index, r, p);
                                let got = found.get(&r).copied().unwrap_or(f64::INFINITY);
                                if random {
                                    t.random += 1;
                                } else {
                                    t.recalled += 1;
                                }
                                if got < dg - 1e-9 {
                                    t.below += 1;
                                }
                                if dg > dg_max {
                                    continue;
                                }
                                let map = if random {
                                    &mut t.envelope_random
                                } else {
                                    &mut t.envelope_recalled
                                };
                                *map.entry(run).or_default() += 1;
                                if random && got.is_finite() {
                                    t.random_found += 1;
                                }
                                if run >= floor {
                                    if (got - dg).abs() > 1e-9 {
                                        t.violations += 1;
                                        eprintln!(
                                            "VIOLATION probe {} record {r}: brute {dg:.3} run {run}, recall {got:.3}",
                                            String::from_utf8_lossy(p)
                                        );
                                    }
                                } else if (got - dg).abs() <= 1e-9 {
                                    t.short_found += 1;
                                } else {
                                    let k = (-dg / eng.rt()).exp() * 2.6e-9;
                                    t.missed.push((dg, k / (1.0 + k), got.is_finite(), random, run, r, i));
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
        let mut all = Tally {
            seconds: started.elapsed().as_secs_f64(),
            ..Tally::default()
        };
        for t in tallies {
            all.random += t.random;
            all.recalled += t.recalled;
            for (k, v) in t.envelope_random {
                *all.envelope_random.entry(k).or_default() += v;
            }
            for (k, v) in t.envelope_recalled {
                *all.envelope_recalled.entry(k).or_default() += v;
            }
            all.violations += t.violations;
            all.below += t.below;
            all.missed.extend(t.missed);
            all.random_found += t.random_found;
            all.short_found += t.short_found;
        }
        let in_random: usize = all.envelope_random.values().sum();
        let floored_random: usize = all
            .envelope_random
            .iter()
            .filter(|(k, _)| **k >= floor)
            .map(|(_, v)| v)
            .sum();
        let in_recalled: usize = all.envelope_recalled.values().sum();
        all.missed.sort_by(|a, b| a.0.total_cmp(&b.0));
        let missed_random = all.missed.iter().filter(|m| m.3).count();
        let max_theta = all.missed.iter().map(|m| m.1).fold(0.0, f64::max);
        let over10 = all.missed.iter().filter(|m| m.1 >= 0.1).count();
        let over50 = all.missed.iter().filter(|m| m.1 >= 0.5).count();
        println!(
            "T={temp} C FA={fa} % min_bound={theta} dG*={dg_max:.2} floor={floor}: {} probes; \
             {} random records ({sample_bases} of {total_bases} bases, {records} records) and \
             {} other recalled records compared ({:.1} s)",
            probes.len(),
            sample.len(),
            all.recalled,
            all.seconds
        );
        println!(
            "  random records: {} pairs, {in_random} in the envelope (longest run: {:?}), \
             {floored_random} with a run >= {floor}, {missed_random} below it and not found; {} \
             of the {in_random} on a recalled record; short runs found anyway (all records): {}",
            all.random, all.envelope_random, all.random_found, all.short_found
        );
        println!(
            "  recalled records (not sampled): {} pairs, {in_recalled} in the envelope (longest \
             run: {:?})",
            all.recalled, all.envelope_recalled
        );
        println!(
            "  violations (floored envelope, recall != brute force): {}; recalled sites below \
             brute force: {}",
            all.violations, all.below
        );
        println!(
            "  missed (run < floor): {} (random-sample estimate for the whole reference: {:.0} \
             record pairs per probe); theta max {max_theta:.3}, >= 10 %: {over10}, >= 50 %: \
             {over50}; record recalled anyway (another site): {}; lowest dG {:?}",
            all.missed.len(),
            missed_random as f64 / probes.len() as f64 / sample.len() as f64 * records as f64,
            all.missed.iter().filter(|m| m.2).count(),
            all.missed
                .iter()
                .take(5)
                .map(|m| (m.0 * 100.0).round() / 100.0)
                .collect::<Vec<_>>()
        );
        for m in all.missed.iter().take(3) {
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
                    "  missed: probe {} record {} dG {:.2} run {}: {} / {}",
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
