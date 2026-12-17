//! Timing of the thermodynamic recall (`compiler/spec/thermo.md` 12) on a native index:
//!
//! ```text
//! recall-bench INDEX COUNT LENGTH SEED [--both] [-p THREADS] [--floor N] [--min-bound F]
//! ```
//!
//! Draws COUNT probes of LENGTH bases (the reverse complements of random windows of the
//! reference without `N`, 35-65 % GC; SEED seeds the generator), and recalls the sites of each
//! at four conditions (37 C without formamide, with 10 % and 30 %, 46 C with 30 %; 390 mM
//! Na+, 2.6 nM probe), RNA targets on the forward strands, or DNA targets on both strands with
//! `--both`. Prints per condition the wall time, the time per probe (mean, median, 95th
//! percentile, maximum, on one thread each), the seed lengths, how many envelopes the floor
//! truncates, and the mean numbers of seed diagonals, duplex searches and sites.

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
