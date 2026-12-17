//! Seed lengths of the recall envelope (`thermo.md` 12) for random probes:
//! `cargo run --release -p upl-thermo --example envelope [rna|dna] [length]`.
use upl_thermo::{Conditions, Model, Spec};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let rna = args.get(1).is_none_or(|t| t == "rna");
    let n: usize = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(30);
    let spec = if rna { Spec::rna() } else { Spec::dna() };
    let model = Model::new(Spec {
        max_loop: 6,
        ..spec
    });
    let breaks: Option<usize> = args.get(3).and_then(|v| v.parse().ok());
    let mut state = 7u64;
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as usize
    };
    let probes: Vec<Vec<u8>> = (0..200)
        .map(|_| (0..n).map(|_| b"ACGT"[next() % 4]).collect())
        .collect();
    for (temp, fa) in [(37.0, 0.0), (37.0, 10.0), (37.0, 30.0), (46.0, 30.0)] {
        for theta in [0.01f64, 0.1] {
            let eng = model
                .at(Conditions {
                    temperature_c: temp,
                    monovalent_m: 0.39,
                    formamide_pct: fa,
                    strand_m: 2.6e-9,
                    ..Conditions::default()
                })
                .unwrap();
            let dg_max = -eng.rt() * (theta / ((1.0 - theta) * 2.6e-9)).ln();
            let mut seeds = std::collections::BTreeMap::<String, usize>::new();
            let mut windows = std::collections::BTreeMap::<String, usize>::new();
            let mut gaps = 0usize;
            let started = std::time::Instant::now();
            for p in &probes {
                let e = eng.envelope(p, dg_max, breaks).unwrap();
                let key = e.seed.map_or("none".into(), |s| format!("{s:02}"));
                *seeds.entry(key).or_default() += 1;
                let key = e.window.map_or("none".into(), |s| format!("{s:02}"));
                *windows.entry(key).or_default() += 1;
                gaps = gaps.max(e.target_gap);
            }
            println!(
                "{} n={n} T={temp} FA={fa}% theta={theta}: dG*={dg_max:.2} seeds {seeds:?} \
                 one-mismatch windows {windows:?} max gap {gaps} ({:.2} ms per envelope)",
                if rna { "rna" } else { "dna" },
                started.elapsed().as_secs_f64() * 1e3 / probes.len() as f64
            );
        }
    }
    let eng = model
        .at(Conditions {
            temperature_c: 37.0,
            monovalent_m: 0.39,
            strand_m: 2.6e-9,
            ..Conditions::default()
        })
        .unwrap();
    let p = &probes[0];
    let curve: Vec<String> = (1..=n)
        .map(|r| format!("{:.1}", eng.run_bound(p, r, breaks).unwrap()))
        .collect();
    println!(
        "run bound of {}: {}",
        String::from_utf8_lossy(p),
        curve.join(" ")
    );
}
