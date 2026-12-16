//! `Model::mfe` equals the minimum free energy of `RNAfold --noPS -T TEMP` (ViennaRNA 2.8.0)
//! on random sequences, to the 0.01 kcal/mol: probe-like lengths (20-200 nt) and longer ones
//! (up to 500), GC contents from 10 to 90 %, low-complexity sequences (homopolymer runs,
//! short tandem repeats), palindromes and hairpin-forming sequences, at temperatures from
//! 0 to 72.25 C. `Model::eval` of the structure `RNAfold` reports equals its energy too, which
//! checks the loop energies apart from the recursion.
//!
//! Seeded: the same cases every run. `UPL_FOLD_CASES` sets the number of sequences per
//! temperature (default 600). Without `RNAfold` (looked up in `UPL_TOOLS_DIR`, then on
//! `PATH`) the tests say so on standard error and pass.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use upl_fold::Model;

/// splitmix64.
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
    fn chance(&mut self, percent: u64) -> bool {
        self.next() % 100 < percent
    }
    fn base(&mut self, gc_percent: u64) -> u8 {
        if self.chance(gc_percent) {
            if self.chance(50) {
                b'G'
            } else {
                b'C'
            }
        } else if self.chance(50) {
            b'A'
        } else {
            b'U'
        }
    }
    fn bases(&mut self, n: usize, gc: u64) -> Vec<u8> {
        (0..n).map(|_| self.base(gc)).collect()
    }
    /// Between `lo` and `hi` bases.
    fn some_bases(&mut self, lo: usize, hi: usize, gc: u64) -> Vec<u8> {
        let n = self.range(lo, hi);
        self.bases(n, gc)
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'U',
        b'U' => b'A',
        b'G' => b'C',
        _ => b'G',
    }
}

fn reverse_complement(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|b| complement(*b)).collect()
}

/// A sequence of `ACGU` of one of the kinds the module documentation lists.
fn sequence(rng: &mut Rng) -> Vec<u8> {
    let long = rng.chance(4);
    let n = if long {
        rng.range(200, 500)
    } else {
        rng.range(20, 200)
    };
    let gc = [10, 25, 40, 50, 60, 75, 90][rng.range(0, 6)];
    let mut s = match rng.range(0, 9) {
        // Low complexity: runs and short tandem repeats.
        0 | 1 => {
            let mut s = Vec::new();
            while s.len() < n {
                if rng.chance(40) {
                    let b = rng.base(gc);
                    let run = rng.range(1, 12);
                    s.extend(std::iter::repeat_n(b, run));
                } else {
                    let unit = rng.some_bases(1, 6, gc);
                    let total = rng.range(2, 40);
                    s.extend(unit.iter().copied().cycle().take(total));
                }
            }
            s
        }
        // Palindromes (a perfect hairpin), with a loop and some mismatches.
        2 | 3 => {
            let half = rng.bases(n / 2, gc);
            let mut s = half.clone();
            s.extend(rng.some_bases(0, 8, gc));
            s.extend(reverse_complement(&half));
            for _ in 0..rng.range(0, 4) {
                let at = rng.range(0, s.len() - 1);
                s[at] = rng.base(gc);
            }
            s
        }
        // Several hairpins in a row: multibranch loops when they fold together.
        4 => {
            let mut s = rng.some_bases(0, 5, gc);
            while s.len() < n {
                let stem = rng.some_bases(3, 9, gc);
                s.extend(&stem);
                s.extend(rng.some_bases(3, 8, gc));
                s.extend(reverse_complement(&stem));
                s.extend(rng.some_bases(0, 4, gc));
            }
            s
        }
        _ => rng.bases(n, gc),
    };
    s.truncate(n.max(1));
    s
}

fn tool(name: &str) -> Option<PathBuf> {
    let mut dirs: Vec<PathBuf> = std::env::var_os("UPL_TOOLS_DIR")
        .map(PathBuf::from)
        .into_iter()
        .collect();
    if let Some(path) = std::env::var_os("PATH") {
        dirs.extend(std::env::split_paths(&path));
    }
    dirs.into_iter().map(|d| d.join(name)).find(|p| p.is_file())
}

fn skipped(test: &str) {
    let _ = writeln!(
        std::io::stderr(),
        "\nSKIPPED: {test} did not run: RNAfold not found in UPL_TOOLS_DIR or on PATH.\n"
    );
}

/// (structure, energy in 0.01 kcal/mol) of every sequence, from one `RNAfold` call.
fn rnafold(program: &Path, seqs: &[Vec<u8>], temperature: f64) -> Vec<(String, i32)> {
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut child = Command::new(program)
        .arg("--noPS")
        .arg(format!("--jobs={threads}"))
        .arg("-T")
        .arg(format!("{temperature:?}"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let mut input = Vec::new();
    for s in seqs {
        input.extend_from_slice(s);
        input.push(b'\n');
    }
    let writer = std::thread::spawn(move || stdin.write_all(&input));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(output.status.success(), "RNAfold failed");
    let text = String::from_utf8(output.stdout).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 2 * seqs.len(), "two lines per sequence");
    lines
        .chunks(2)
        .zip(seqs)
        .map(|(pair, s)| {
            assert_eq!(pair[0].as_bytes(), &s[..]);
            let (structure, energy) = pair[1].split_at(s.len());
            let energy: f64 = energy
                .trim()
                .trim_start_matches('(')
                .trim_end_matches(')')
                .trim()
                .parse()
                .unwrap();
            (structure.to_string(), (energy * 100.0).round() as i32)
        })
        .collect()
}

const TEMPERATURES: [f64; 10] = [0.0, 25.0, 30.0, 37.0, 37.5, 42.0, 47.0, 60.0, 65.0, 72.25];

#[test]
fn mfe_equals_rnafold() {
    let Some(program) = tool("RNAfold") else {
        skipped("mfe_equals_rnafold");
        return;
    };
    let cases: usize = std::env::var("UPL_FOLD_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(600);
    let mut failures = Vec::new();
    let mut compared = 0;
    for (t, &temperature) in TEMPERATURES.iter().enumerate() {
        let mut rng = Rng(0xF01D + t as u64);
        let seqs: Vec<Vec<u8>> = (0..cases).map(|_| sequence(&mut rng)).collect();
        let expected = rnafold(&program, &seqs, temperature);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let got = upl_fold::mfe_many(&refs, temperature, threads);
        let model = Model::new(temperature);
        for ((s, (structure, energy)), mine) in seqs.iter().zip(&expected).zip(&got) {
            compared += 1;
            let evaluated = model.eval(s, structure.as_bytes());
            if *mine != *energy || evaluated != Ok(*energy) {
                failures.push(format!(
                    "T={temperature} {} {structure} RNAfold {energy} mfe {mine} eval {evaluated:?}",
                    String::from_utf8_lossy(s)
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {compared} differ; first:\n{}",
        failures.len(),
        failures[..failures.len().min(20)].join("\n")
    );
    let _ = writeln!(
        std::io::stderr(),
        "mfe_equals_rnafold: {compared} sequences x temperatures, all equal"
    );
}

/// Sequences of every length from 1 to 40 of one letter, two letters and runs: the edges
/// of the recursion (too short to pair, one hairpin, no pair possible).
#[test]
fn short_and_degenerate_sequences_equal_rnafold() {
    let Some(program) = tool("RNAfold") else {
        skipped("short_and_degenerate_sequences_equal_rnafold");
        return;
    };
    let mut seqs = Vec::new();
    for n in 1..=40 {
        for unit in [
            &b"A"[..],
            b"G",
            b"GC",
            b"AU",
            b"GU",
            b"GGAAACC",
            b"CCCCGGGG",
        ] {
            seqs.push(unit.iter().copied().cycle().take(n).collect::<Vec<u8>>());
        }
    }
    for temperature in [37.0, 60.0] {
        let expected = rnafold(&program, &seqs, temperature);
        let model = Model::new(temperature);
        for (s, (structure, energy)) in seqs.iter().zip(&expected) {
            assert_eq!(
                model.mfe(s),
                *energy,
                "T={temperature} {} {structure}",
                String::from_utf8_lossy(s)
            );
        }
    }
}
