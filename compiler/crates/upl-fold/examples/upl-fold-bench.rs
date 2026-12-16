//! Speed of the in-process folder against `RNAfold` on one batch, and the equality of the
//! energies (`native-fold.md` 6).
//!
//!     cargo run --release -p upl-fold --example upl-fold-bench -- [COUNT [MIN MAX [TEMP]]]
//!
//! COUNT random sequences (default 20,000) of MIN to MAX nt (default 40 to 120), GC 50 %,
//! seeded; folded at TEMP (default 37) on 1 thread and on every core, by `upl-fold` and by
//! `RNAfold --noPS --jobs=N` (found in `UPL_TOOLS_DIR`, then on `PATH`; skipped when absent).

use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::time::Instant;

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

fn rnafold(program: &PathBuf, seqs: &[Vec<u8>], temperature: f64, jobs: usize) -> Vec<i32> {
    let mut child = Command::new(program)
        .arg("--noPS")
        .arg(format!("--jobs={jobs}"))
        .arg("-T")
        .arg(format!("{temperature:?}"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .expect("RNAfold starts");
    let mut stdin = child.stdin.take().unwrap();
    let mut input = Vec::new();
    for s in seqs {
        input.extend_from_slice(s);
        input.push(b'\n');
    }
    let writer = std::thread::spawn(move || stdin.write_all(&input));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .skip(1)
        .step_by(2)
        .map(|line| {
            let e = &line[line.rfind('(').unwrap() + 1..line.len() - 1];
            (e.trim().parse::<f64>().unwrap() * 100.0).round() as i32
        })
        .collect()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let arg = |i: usize, default: f64| args.get(i).map_or(default, |a| a.parse().unwrap());
    let count = arg(0, 20_000.0) as usize;
    let (lo, hi) = (arg(1, 40.0) as u64, arg(2, 120.0) as u64);
    let temperature = arg(3, 37.0);
    let mut state = 0x5EED_u64;
    let mut next = || {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };
    let seqs: Vec<Vec<u8>> = (0..count)
        .map(|_| {
            let n = lo + next() % (hi - lo + 1);
            (0..n).map(|_| b"ACGU"[(next() % 4) as usize]).collect()
        })
        .collect();
    let refs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    let bases: usize = seqs.iter().map(Vec::len).sum();
    println!("{count} sequences of {lo}-{hi} nt ({bases} nt), {temperature} C, {cores} cores");
    let mut native = Vec::new();
    for threads in [1, cores] {
        let started = Instant::now();
        native = upl_fold::mfe_many(&refs, temperature, threads);
        println!(
            "upl-fold, {threads:>2} thread(s): {:>8.3} s",
            started.elapsed().as_secs_f64()
        );
    }
    let Some(program) = tool("RNAfold") else {
        println!("RNAfold not found: not compared");
        return;
    };
    for jobs in [1, cores] {
        let started = Instant::now();
        let theirs = rnafold(&program, &seqs, temperature, jobs);
        println!(
            "RNAfold --jobs={jobs:<2}:      {:>8.3} s",
            started.elapsed().as_secs_f64()
        );
        let differ = theirs.iter().zip(&native).filter(|(a, b)| a != b).count();
        assert_eq!(theirs.len(), count);
        println!("  energies that differ from upl-fold: {differ}");
    }
}
