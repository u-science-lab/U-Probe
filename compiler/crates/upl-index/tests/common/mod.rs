//! Shared by the equality tests: a seeded generator, random references with the structure
//! that makes searches hard, and the lookup of the external programs.
#![allow(dead_code)]

use std::path::PathBuf;

/// splitmix64: the tests are reproducible from their seed.
pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// A number in `lo..=hi`.
    pub fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + (self.next() % (hi - lo + 1) as u64) as usize
    }
    pub fn chance(&mut self, percent: u64) -> bool {
        self.next() % 100 < percent
    }
    pub fn pick(&mut self, from: &[u8]) -> u8 {
        from[self.range(0, from.len() - 1)]
    }
    pub fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| self.pick(b"ACGT")).collect()
    }
}

pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// A program in `UPL_TOOLS_DIR`, then on `PATH`.
pub fn tool(name: &str) -> Option<PathBuf> {
    let mut dirs: Vec<PathBuf> = std::env::var_os("UPL_TOOLS_DIR")
        .map(PathBuf::from)
        .into_iter()
        .collect();
    if let Some(path) = std::env::var_os("PATH") {
        dirs.extend(std::env::split_paths(&path));
    }
    dirs.into_iter().map(|d| d.join(name)).find(|p| p.is_file())
}

/// Says on standard error (not captured) that a test did not run.
pub fn skipped(test: &str, missing: &str) {
    use std::io::Write;
    let _ = writeln!(
        std::io::stderr(),
        "\nSKIPPED: {test} did not run: {missing} not found in UPL_TOOLS_DIR or on PATH.\n"
    );
}

pub fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("upl-index-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// What a random reference may contain besides bases.
#[derive(Clone, Copy)]
pub struct Style {
    /// Bytes that are gaps for Bowtie and end a k-mer for Jellyfish (`N`, IUPAC codes).
    pub gaps: &'static [u8],
    /// Bytes scattered inside sequence lines one at a time.
    pub odd: &'static [u8],
    pub lower_case: bool,
}

/// The sequences of a random reference: (name, sequence as written). Structure: random
/// stretches, homopolymers, tandem repeats, copies of earlier stretches (exact, mutated,
/// reverse-complemented), gap runs, many short records.
pub fn records(rng: &mut Rng, style: Style) -> Vec<(String, Vec<u8>)> {
    let count = if rng.chance(30) {
        rng.range(20, 120)
    } else {
        rng.range(1, 8)
    };
    let mut pool: Vec<Vec<u8>> = Vec::new();
    let mut out = Vec::new();
    for i in 0..count {
        let mut seq: Vec<u8> = Vec::new();
        let pieces = if count > 8 {
            rng.range(0, 3)
        } else {
            rng.range(1, 14)
        };
        for _ in 0..pieces {
            let piece: Vec<u8> = match rng.range(0, 9) {
                0 => vec![rng.pick(b"ACGT"); rng.range(1, 70)],
                1 => {
                    let unit_len = rng.range(1, 6);
                    let unit = rng.bases(unit_len);
                    let total = rng.range(2, 90);
                    unit.iter().copied().cycle().take(total).collect()
                }
                2 | 3 if !pool.is_empty() => {
                    let mut copy = pool[rng.range(0, pool.len() - 1)].clone();
                    for _ in 0..rng.range(0, 4) {
                        if !copy.is_empty() {
                            let at = rng.range(0, copy.len() - 1);
                            copy[at] = rng.pick(b"ACGT");
                        }
                    }
                    if rng.chance(40) {
                        copy = reverse_complement(&copy);
                    }
                    copy
                }
                4 if !style.gaps.is_empty() => {
                    let gap = rng.pick(style.gaps);
                    vec![gap; if rng.chance(50) { 1 } else { rng.range(2, 40) }]
                }
                5 => {
                    // A palindrome: equal to its reverse complement.
                    let n = rng.range(2, 20);
                    let half = rng.bases(n);
                    let mut p = half.clone();
                    p.extend(reverse_complement(&half));
                    p
                }
                _ => {
                    let n = rng.range(1, 160);
                    rng.bases(n)
                }
            };
            if piece.iter().all(|b| b"ACGT".contains(b)) && piece.len() >= 8 {
                pool.push(piece.clone());
            }
            seq.extend(piece);
        }
        if style.lower_case && rng.chance(30) {
            let (a, b) = (rng.range(0, seq.len()), rng.range(0, seq.len()));
            for b in &mut seq[a.min(b)..a.max(b)] {
                *b = b.to_ascii_lowercase();
            }
        }
        if !style.odd.is_empty() && rng.chance(25) {
            for _ in 0..rng.range(1, 3) {
                let at = rng.range(0, seq.len());
                seq.insert(at, rng.pick(style.odd));
            }
        }
        let name = if rng.chance(30) {
            format!("r{i} description {}", rng.range(0, 99))
        } else {
            format!("r{i}")
        };
        out.push((name, seq));
    }
    out
}

/// The records as a FASTA file with lines of random width (some records on one line, some
/// with empty lines).
pub fn fasta(rng: &mut Rng, records: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut text = Vec::new();
    for (name, seq) in records {
        text.push(b'>');
        text.extend_from_slice(name.as_bytes());
        text.push(b'\n');
        let width = if rng.chance(30) {
            usize::MAX
        } else {
            rng.range(1, 80)
        };
        for line in seq.chunks(width.min(seq.len().max(1))) {
            text.extend_from_slice(line);
            text.push(b'\n');
            if rng.chance(2) {
                text.push(b'\n');
            }
        }
    }
    text
}
