//! Timing of the evaluator and the searches (`thermo.md` 9).
//!
//!     cargo run --release -p upl-thermo --example thermo-bench

use std::time::Instant;

use upl_thermo::{Alignment, Conditions, Model, Spec};

struct Lcg(u64);
impl Lcg {
    fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| {
                self.0 = self
                    .0
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((self.0 >> 33) % 4) as usize]
            })
            .collect()
    }
}

fn time<F: FnMut() -> f64>(label: &str, reps: usize, mut f: F) {
    let mut sink = 0.0;
    let t = Instant::now();
    for _ in 0..reps {
        sink += f();
    }
    let per = t.elapsed().as_secs_f64() / reps as f64;
    let (v, unit) = if per < 1e-3 {
        (per * 1e6, "us")
    } else {
        (per * 1e3, "ms")
    };
    println!("{label}: {v:.2} {unit} per call ({reps} calls, checksum {sink:.1})");
}

fn main() {
    let mut rng = Lcg(42);
    let probes: Vec<Vec<u8>> = (0..64).map(|i| rng.seq(30 + i % 11)).collect();
    let targets: Vec<Vec<u8>> = (0..64).map(|_| rng.seq(40)).collect();
    let cond = Conditions {
        monovalent_m: 0.3,
        formamide_pct: 30.0,
        ..Conditions::default()
    };
    let model = Model::new(Spec::dna());
    let eng = model.at(cond).unwrap();
    // A 30-40 bp alignment with two mismatches.
    let aligns: Vec<Alignment> = probes
        .iter()
        .map(|p| {
            let mut a = Alignment::perfect(p).unwrap();
            let n = a.top.len();
            a.bottom[n / 3] = (a.bottom[n / 3] + 1) % 4;
            a.bottom[2 * n / 3] = (a.bottom[2 * n / 3] + 2) % 4;
            a
        })
        .collect();
    let mut k = 0;
    time("evaluate_dg, 30-40 bp, 2 mismatches", 200_000, || {
        k += 1;
        eng.evaluate_dg(&aligns[k % 64]).unwrap().dg
    });
    time("evaluate with term list, 30-40 bp", 200_000, || {
        k += 1;
        eng.evaluate(&aligns[k % 64]).unwrap().dg
    });
    for (label, spec) in [
        ("best_duplex 40 x 30-40 nt, DNA, max_loop 30", Spec::dna()),
        (
            "best_duplex 40 x 30-40 nt, DNA, max_loop 8",
            Spec {
                max_loop: 8,
                ..Spec::dna()
            },
        ),
        ("best_duplex 40 x 30-40 nt, RNA/DNA", Spec::rna()),
    ] {
        let model = Model::new(spec);
        let eng = model.at(cond).unwrap();
        time(label, 2_000, || {
            k += 1;
            eng.best_duplex(&targets[k % 64], &probes[k % 64])
                .unwrap()
                .map_or(0.0, |d| d.energy.dg)
        });
    }
    time("hairpin, 30-40 nt", 2_000, || {
        k += 1;
        eng.hairpin(&probes[k % 64]).unwrap().energy.dg
    });
}
