//! The hit set of `Index::search` equals the hit set of Bowtie 1 (`bowtie -f -v N -a
//! [--norc|--nofw]`) on random references and reads, as sets of (record, offset, strand,
//! mismatches), for N = 0..3 and the three strand options.
//!
//! Seeded: the same cases every run. `UPL_INDEX_CASES` sets the number of references
//! (default 40; each with about 70 reads, searched 12 ways). Without `bowtie` and
//! `bowtie-build` the tests say so on standard error and pass.

mod common;

use common::{reverse_complement, Rng, Style};
use std::collections::BTreeSet;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use upl_index::{BuildOptions, Index, Strands};

type HitSet = BTreeSet<(String, u64, bool, u8)>;

/// Runs Bowtie on the reads; `Err` with its message when it exits with an error.
fn bowtie(
    program: &Path,
    index: &Path,
    reads: &[Vec<u8>],
    mismatches: u8,
    strands: Strands,
    threads: usize,
) -> Result<Vec<HitSet>, String> {
    let mut command = Command::new(program);
    command
        .args(["-f", "-v", &mismatches.to_string(), "-a", "-p"])
        .arg(threads.to_string())
        .args(["--suppress", "5,6,7"]);
    match strands {
        Strands::Both => {}
        Strands::Forward => {
            command.arg("--norc");
        }
        Strands::Reverse => {
            command.arg("--nofw");
        }
    }
    let mut child = command
        .arg(index)
        .arg("-")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let mut input = Vec::new();
    for (i, read) in reads.iter().enumerate() {
        if !read.is_empty() {
            writeln!(input, ">{i}").unwrap();
            input.extend_from_slice(read);
            input.push(b'\n');
        }
    }
    let writer = std::thread::spawn(move || {
        let _ = stdin.write_all(&input);
    });
    let out = child.wait_with_output().unwrap();
    writer.join().unwrap();
    if !out.status.success() {
        return Err(String::from_utf8_lossy(&out.stderr).into_owned());
    }
    let mut hits = vec![HitSet::new(); reads.len()];
    for line in String::from_utf8_lossy(&out.stdout).lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let found = match f.get(4) {
            Some(d) if !d.is_empty() => d.split(',').count() as u8,
            _ => 0,
        };
        let new = hits[f[0].parse::<usize>().unwrap()].insert((
            f[2].to_string(),
            f[3].parse().unwrap(),
            f[1] == "+",
            found,
        ));
        assert!(new, "bowtie wrote a hit twice: {line}");
    }
    Ok(hits)
}

fn native(
    index: &Index,
    reads: &[Vec<u8>],
    mismatches: u8,
    strands: Strands,
    threads: usize,
) -> Result<Vec<HitSet>, upl_index::Error> {
    let queries: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
    let found = index.search(&queries, mismatches, strands, threads)?;
    Ok(found
        .into_iter()
        .map(|hits| {
            let count = hits.len();
            let set: HitSet = hits
                .into_iter()
                .map(|h| {
                    (
                        index.record_name(h.record).into_owned(),
                        h.start,
                        h.forward,
                        h.mismatches,
                    )
                })
                .collect();
            assert_eq!(set.len(), count, "the native search wrote a hit twice");
            set
        })
        .collect())
}

/// Reads drawn from the reference (with substitutions, `N`, reverse complements, across
/// record and gap boundaries), palindromes, homopolymers and random ones.
fn reads(rng: &mut Rng, records: &[(String, Vec<u8>)], count: usize) -> Vec<Vec<u8>> {
    let all: Vec<u8> = records
        .iter()
        .flat_map(|(_, s)| s.iter().copied())
        .collect();
    let mut out = Vec::new();
    while out.len() < count {
        let length = match rng.range(0, 19) {
            0 => rng.range(4, 14),
            1 => rng.range(51, 300),
            _ => rng.range(15, 50),
        };
        let mut read: Vec<u8> = match rng.range(0, 11) {
            0 => rng.bases(length),
            1 => vec![rng.pick(b"ACGT"); length],
            2 => {
                let half = rng.bases(length / 2);
                let mut p = half.clone();
                p.extend(reverse_complement(&half));
                p
            }
            _ if all.len() >= length => {
                let at = rng.range(0, all.len() - length);
                all[at..at + length]
                    .iter()
                    .map(|b| {
                        if b"ACGT".contains(&b.to_ascii_uppercase()) {
                            b.to_ascii_uppercase()
                        } else {
                            b'N'
                        }
                    })
                    .collect()
            }
            _ => rng.bases(length),
        };
        if read.len() < 4 {
            continue;
        }
        for _ in 0..rng.range(0, 3) {
            let at = rng.range(0, read.len() - 1);
            read[at] = rng.pick(b"ACGT");
        }
        if rng.chance(15) {
            for _ in 0..rng.range(1, 3) {
                let at = rng.range(0, read.len() - 1);
                read[at] = rng.pick(b"NNNRYK.");
            }
        }
        if rng.chance(40) {
            read = reverse_complement(&read);
        }
        if rng.chance(5) {
            read.make_ascii_lowercase();
        }
        if rng.chance(3) {
            // Bytes Bowtie drops from a read.
            let at = rng.range(0, read.len());
            read.insert(at, rng.pick(b"-5*_"));
        }
        out.push(read);
    }
    out
}

fn programs(test: &str) -> Option<(std::path::PathBuf, std::path::PathBuf)> {
    match (common::tool("bowtie"), common::tool("bowtie-build")) {
        (Some(a), Some(b)) => Some((a, b)),
        _ => {
            common::skipped(test, "bowtie or bowtie-build");
            None
        }
    }
}

fn bowtie_build(program: &Path, fasta: &Path, prefix: &Path) -> bool {
    Command::new(program)
        .arg("-q")
        .arg(fasta)
        .arg(prefix)
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .unwrap()
        .success()
}

#[test]
fn hits_equal_bowtie_on_random_references() {
    let Some((bowtie_program, build_program)) = programs("upl-index tests/bowtie.rs") else {
        return;
    };
    let old_bowtie = bowtie_before_1_3(&bowtie_program);
    let references: usize = std::env::var("UPL_INDEX_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40);
    let dir = common::scratch("bowtie");
    let mut rng = Rng(20261215);
    let (mut searched, mut compared, mut with_hits, mut unbuildable) = (0u64, 0u64, 0u64, 0u64);
    for case in 0..references {
        let style = Style {
            gaps: if case % 4 == 0 {
                b""
            } else {
                b"NNNNnRYKMSWBDHVX-"
            },
            odd: if case % 5 == 0 { b"e*5.Z" } else { b"" },
            lower_case: case % 3 == 0,
        };
        let records = common::records(&mut rng, style);
        let fasta = dir.join(format!("ref{case}.fa"));
        std::fs::write(&fasta, common::fasta(&mut rng, &records)).unwrap();
        let prefix = dir.join(format!("ref{case}"));
        let bases = records
            .iter()
            .flat_map(|(_, s)| s)
            .filter(|b| b"ACGTacgt".contains(b))
            .count();
        if bases == 0 || !bowtie_build(&build_program, &fasta, &prefix) {
            // bowtie-build refuses a reference without a base.
            unbuildable += 1;
            continue;
        }
        let native_path = dir.join(format!("ref{case}.fmi"));
        let options = BuildOptions {
            sa_rate: [1, 2, 7, 16, 32][case % 5],
            threads: 1 + case % 3,
            force_64bit: case % 4 == 1,
            ..BuildOptions::default()
        };
        let report = upl_index::build(&fasta, &native_path, &options).unwrap();
        assert_eq!(report.bases, bases as u64);
        if case % 8 == 1 {
            // The 64-bit suffix arrays give the same file as the 32-bit ones.
            let narrow = dir.join("narrow.fmi");
            let options = BuildOptions {
                force_64bit: false,
                ..options.clone()
            };
            upl_index::build(&fasta, &narrow, &options).unwrap();
            assert_eq!(
                std::fs::read(&narrow).unwrap(),
                std::fs::read(&native_path).unwrap()
            );
        }
        if case % 8 == 3 {
            // A memory budget too small for libsais: the suffixes sorted in parts.
            let parts = dir.join("parts.fmi");
            let options = BuildOptions {
                memory: Some(1),
                ..options.clone()
            };
            assert!(upl_index::build(&fasta, &parts, &options).unwrap().parts);
            assert!(std::fs::read(&parts).unwrap() == std::fs::read(&native_path).unwrap());
        }
        let index = Index::open(&native_path).unwrap();
        let mut reads = reads(&mut rng, &records, 70);
        if old_bowtie {
            // Bowtie before 1.3 reads a letter other than A, C, G, T, N in a read as `A`;
            // 1.3 and this crate read it as `N`. Those letters are left out for old versions.
            for read in &mut reads {
                for b in read.iter_mut() {
                    if b.is_ascii_alphabetic() && !b"ACGTNacgtn".contains(b) {
                        *b = b'N';
                    }
                }
            }
        }
        for mismatches in 0..=3u8 {
            for strands in [Strands::Both, Strands::Forward, Strands::Reverse] {
                let want = bowtie(&bowtie_program, &prefix, &reads, mismatches, strands, 2)
                    .unwrap_or_else(|e| panic!("reference {case}: bowtie failed: {e}"));
                let got = native(&index, &reads, mismatches, strands, 1).unwrap();
                for (i, read) in reads.iter().enumerate() {
                    assert_eq!(
                        got[i],
                        want[i],
                        "reference {case} ({}), read {} with -v {mismatches} {strands:?}",
                        fasta.display(),
                        String::from_utf8_lossy(read)
                    );
                    searched += 1;
                    compared += want[i].len() as u64;
                    with_hits += u64::from(!want[i].is_empty());
                }
                // The result does not depend on the thread count.
                assert_eq!(native(&index, &reads, mismatches, strands, 4).unwrap(), got);
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    let line = format!(
        "upl-index == bowtie: {references} references ({unbuildable} without a base, not \
         compared), {searched} searches (read, -v, strands), {with_hits} of them with hits, \
         {compared} hits compared"
    );
    println!("{line}");
    let _ = writeln!(std::io::stderr(), "{line}");
    assert!(references < 40 || searched >= 20_000, "{line}");
}

/// Reads Bowtie does not search: it exits with an error on a read of fewer than 2 bases with
/// `-v 1` and of fewer than 4 with `-v 2`, and writes no hit for fewer than 4 with `-v 3`.
#[test]
fn short_reads_as_bowtie() {
    let Some((bowtie_program, build_program)) = programs("upl-index tests/bowtie.rs") else {
        return;
    };
    let dir = common::scratch("bowtie-short");
    let mut rng = Rng(7);
    let fasta = dir.join("ref.fa");
    let mut text = b">a\n".to_vec();
    text.extend(rng.bases(300));
    text.extend_from_slice(b"\n>b\nACG\n>c\nNNNN\n");
    std::fs::write(&fasta, text).unwrap();
    assert!(bowtie_build(&build_program, &fasta, &dir.join("ref")));
    upl_index::build(&fasta, &dir.join("ref.fmi"), &BuildOptions::default()).unwrap();
    let index = Index::open(&dir.join("ref.fmi")).unwrap();
    for mismatches in 0..=3u8 {
        for length in 1..=6usize {
            let reads = vec![rng.bases(length), b"ACGTTGCATTGACA".to_vec()];
            let want = bowtie(
                &bowtie_program,
                &dir.join("ref"),
                &reads,
                mismatches,
                Strands::Both,
                1,
            );
            let got = native(&index, &reads, mismatches, Strands::Both, 1);
            match (want, got) {
                (Ok(want), Ok(got)) => assert_eq!(got, want, "-v {mismatches}, {length} bases"),
                (Err(_), Err(_)) => assert!(
                    (mismatches == 1 && length < 2) || (mismatches == 2 && length < 4),
                    "-v {mismatches}, {length} bases: both refuse"
                ),
                (want, got) => panic!(
                    "-v {mismatches}, {length} bases: bowtie {:?}, native {:?}",
                    want.map(|h| h[0].len()),
                    got.map(|h| h[0].len())
                ),
            }
        }
    }
    assert!(index.search(&[b"ACGT"], 4, Strands::Both, 1).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Long reads, up to the 1,024 bases Bowtie handles reliably.
#[test]
fn long_reads_as_bowtie() {
    let Some((bowtie_program, build_program)) = programs("upl-index tests/bowtie.rs") else {
        return;
    };
    let dir = common::scratch("bowtie-long");
    let mut rng = Rng(11);
    let genome = rng.bases(6000);
    let fasta = dir.join("ref.fa");
    let mut text = b">a\n".to_vec();
    text.extend_from_slice(&genome[..3000]);
    text.extend_from_slice(b"\n>b\n");
    text.extend_from_slice(&genome[3000..]);
    // A copy of a stretch of `a` with a few substitutions, on the other strand.
    let mut copy = genome[500..1800].to_vec();
    for at in [100, 400, 900, 1100] {
        copy[at] = b"ACGT"[(b"ACGT".iter().position(|b| *b == copy[at]).unwrap() + 1) % 4];
    }
    text.extend(reverse_complement(&copy));
    text.push(b'\n');
    std::fs::write(&fasta, text).unwrap();
    assert!(bowtie_build(&build_program, &fasta, &dir.join("ref")));
    upl_index::build(&fasta, &dir.join("ref.fmi"), &BuildOptions::default()).unwrap();
    let index = Index::open(&dir.join("ref.fmi")).unwrap();
    let mut reads = Vec::new();
    for length in [301usize, 500, 777, 1000, 1023, 1024] {
        for start in [0usize, 510, 700] {
            let mut read = genome[start..start + length].to_vec();
            if start == 700 {
                read[length / 2] = b'N';
            }
            reads.push(read);
        }
    }
    let mut hits = 0;
    for mismatches in 0..=3u8 {
        let want = bowtie(
            &bowtie_program,
            &dir.join("ref"),
            &reads,
            mismatches,
            Strands::Both,
            2,
        )
        .unwrap();
        let got = native(&index, &reads, mismatches, Strands::Both, 2).unwrap();
        assert_eq!(got, want, "-v {mismatches}");
        hits += want.iter().map(BTreeSet::len).sum::<usize>();
    }
    assert!(hits > 40, "{hits} hits compared");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Whether the program is a Bowtie older than 1.3 (see the note where it is used).
fn bowtie_before_1_3(program: &std::path::Path) -> bool {
    let out = match std::process::Command::new(program)
        .arg("--version")
        .output()
    {
        Ok(o) => String::from_utf8_lossy(&o.stdout).into_owned(),
        Err(_) => return false,
    };
    let version = out
        .split_whitespace()
        .skip_while(|w| *w != "version")
        .nth(1)
        .unwrap_or("");
    let mut parts = version.split('.').map(|p| p.parse::<u32>().unwrap_or(0));
    let (major, minor) = (parts.next().unwrap_or(0), parts.next().unwrap_or(0));
    (major, minor) < (1, 3) && major > 0
}
