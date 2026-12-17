//! Minimum free energies from `RNAfold` (ViennaRNA), as U-Probe 0.7.0 computes `fold_score`
//! (`uprobe/core/attributes/_attributes.py`, `cal_target_fold_score`).
//!
//! 0.7.0 calls the ViennaRNA library: `RNA.fold_compound(seq, md).mfe()` with the default
//! model details (RNA parameters of Turner 2004, `dangles = 2`, lonely pairs allowed, no
//! G-quadruplexes, linear molecule) and `md.temperature` set to the hybridisation temperature
//! (37 C when the protocol declares none). `RNAfold --noPS -T TEMP` runs the same function
//! (`vrna_mfe`) on the same defaults: every setting 0.7.0 uses is reachable from the command
//! line, so no library binding is needed. Energies are integers of 0.01 kcal/mol inside
//! ViennaRNA; `RNAfold` prints them with two decimals and 0.7.0 rounds to two decimals, so
//! the values are equal, not merely close.
//!
//! One child process per call and temperature; sequences go to its standard input one per
//! line and the two output lines per sequence (sequence, structure and energy) are read back
//! in input order (`--jobs` keeps the order).
//!
//! [`NativeFold`] gives the same energies in process (`upl-fold`, `compiler/spec/
//! native-fold.md`); [`Folder`] is either.

use crate::search::{stream, Clock};
use crate::tools::Tools;
use crate::AlignError;
use std::path::PathBuf;
use std::time::Instant;

/// The program that folds.
pub const PROGRAM: &str = "RNAfold";

pub struct RnaFold {
    tools: Tools,
    path: PathBuf,
    clock: Clock,
}

/// The sequence as 0.7.0 gives it to ViennaRNA: upper case, `T` read as `U`, every letter
/// other than `AUGC` replaced by `A`.
pub fn rna_text(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|b| match b.to_ascii_uppercase() {
            b'T' | b'U' => b'U',
            b @ (b'A' | b'G' | b'C') => b,
            _ => b'A',
        })
        .collect()
}

/// The energy of an output line `STRUCTURE ( -1.20)` for a sequence of `length` letters.
fn energy(line: &[u8], length: usize) -> Option<f64> {
    let rest = std::str::from_utf8(line.get(length..)?).ok()?.trim();
    rest.strip_prefix('(')?
        .strip_suffix(')')?
        .trim()
        .parse()
        .ok()
}

impl RnaFold {
    pub fn new(tools: &Tools) -> Result<RnaFold, AlignError> {
        Ok(RnaFold {
            path: tools.require(PROGRAM, "`fold`")?,
            tools: tools.clone(),
            clock: Clock::default(),
        })
    }

    pub fn clock(&self) -> &Clock {
        &self.clock
    }

    /// The minimum free energy (kcal/mol, at most 0) of every sequence folded as RNA at
    /// `temperature_c`; NaN for an empty sequence (0.7.0 returns NaN there).
    pub fn mfe(
        &self,
        seqs: &[&[u8]],
        temperature_c: f64,
        threads: usize,
    ) -> Result<Vec<f64>, AlignError> {
        let asked: Vec<Vec<u8>> = seqs.iter().map(|s| rna_text(s)).collect();
        let mut out = vec![f64::NAN; seqs.len()];
        let todo: Vec<usize> = (0..asked.len()).filter(|i| !asked[*i].is_empty()).collect();
        if todo.is_empty() {
            return Ok(out);
        }
        let mut command = self.tools.command(&self.path);
        command
            .arg("--noPS")
            .arg(format!("--jobs={}", threads.max(1)))
            .arg("-T")
            .arg(format!("{temperature_c:?}"));
        let mut lines = 0usize;
        let started = Instant::now();
        let result = stream(
            command,
            PROGRAM,
            |input| {
                for i in &todo {
                    input.write_all(&asked[*i])?;
                    input.write_all(b"\n")?;
                }
                Ok(())
            },
            |line| {
                // Two lines per sequence: the sequence, then structure and energy.
                let item = lines / 2;
                let second = lines % 2 == 1;
                lines += 1;
                let Some(&i) = todo.get(item) else {
                    return Err(AlignError::failed(
                        "RNAfold wrote more lines than sequences were given",
                    ));
                };
                if !second {
                    return if line == &asked[i][..] {
                        Ok(())
                    } else {
                        Err(AlignError::failed(format!(
                            "unexpected RNAfold output: {}",
                            String::from_utf8_lossy(line)
                        )))
                    };
                }
                out[i] = energy(line, asked[i].len()).ok_or_else(|| {
                    AlignError::failed(format!(
                        "unexpected RNAfold output: {}",
                        String::from_utf8_lossy(line)
                    ))
                })?;
                Ok(())
            },
        );
        self.clock.add(started);
        result?;
        if lines != 2 * todo.len() {
            return Err(AlignError::failed(format!(
                "RNAfold answered {} of {} sequences",
                lines / 2,
                todo.len()
            )));
        }
        Ok(out)
    }
}

/// What the lock file records as the program of the in-process folder.
pub const NATIVE_PROGRAM: &str = "upl-fold";

/// What the lock file records as the version of the in-process folder: the crate and the
/// model it reproduces.
pub fn native_version() -> String {
    format!(
        "{} (model of RNAfold 2.8.0: Turner 2004, dangles 2)",
        env!("CARGO_PKG_VERSION")
    )
}

/// The minimum free energies of `RNAfold`, computed in process by `upl-fold`.
#[derive(Default)]
pub struct NativeFold {
    clock: Clock,
}

impl NativeFold {
    pub fn clock(&self) -> &Clock {
        &self.clock
    }

    /// As [`RnaFold::mfe`]: the same sequences, the same values.
    pub fn mfe(
        &self,
        seqs: &[&[u8]],
        temperature_c: f64,
        threads: usize,
    ) -> Result<Vec<f64>, AlignError> {
        let asked: Vec<Vec<u8>> = seqs.iter().map(|s| rna_text(s)).collect();
        let refs: Vec<&[u8]> = asked.iter().map(|s| &s[..]).collect();
        let started = Instant::now();
        let energies = upl_fold::mfe_many(&refs, temperature_c, threads);
        self.clock.add(started);
        Ok(asked
            .iter()
            .zip(energies)
            .map(|(s, e)| {
                if s.is_empty() {
                    f64::NAN
                } else {
                    // Integers of 0.01 kcal/mol, as RNAfold prints them.
                    f64::from(e) / 100.0
                }
            })
            .collect())
    }
}

/// The folding back end of a run: the program or the in-process folder.
pub enum Folder {
    External(RnaFold),
    Native(NativeFold),
}

impl Folder {
    pub fn mfe(
        &self,
        seqs: &[&[u8]],
        temperature_c: f64,
        threads: usize,
    ) -> Result<Vec<f64>, AlignError> {
        match self {
            Folder::External(f) => f.mfe(seqs, temperature_c, threads),
            Folder::Native(f) => f.mfe(seqs, temperature_c, threads),
        }
    }

    pub fn clock(&self) -> &Clock {
        match self {
            Folder::External(f) => f.clock(),
            Folder::Native(f) => f.clock(),
        }
    }

    /// The program the lock file names.
    pub fn program(&self) -> &'static str {
        match self {
            Folder::External(_) => PROGRAM,
            Folder::Native(_) => NATIVE_PROGRAM,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequences_are_cleaned_as_in_0_7_0() {
        assert_eq!(rna_text(b"ACGTNacgu-"), b"ACGUAACGUA");
        assert_eq!(rna_text(b""), b"");
    }

    #[test]
    fn native_energies_are_those_rnafold_prints() {
        let f = NativeFold::default();
        let seqs: [&[u8]; 3] = [b"", b"GGGAAACCCAGGGAAACCCAUUUCCC", b"ggggaaaaccccNT"];
        let e = f.mfe(&seqs, 37.0, 2).unwrap();
        assert!(e[0].is_nan());
        // RNAfold 2.8.0 --noPS: ( -8.40); the third is GGGGAAAACCCCAU: ( -7.10).
        assert_eq!(&e[1..], &[-8.4, -7.1]);
        assert_eq!(f.clock().calls(), 1);
    }

    #[test]
    fn energies_are_read_after_the_structure() {
        assert_eq!(energy(b"((((....)))) ( -1.20)", 12), Some(-1.2));
        assert_eq!(energy(b". (  0.00)", 1), Some(0.0));
        assert_eq!(energy(b"((((....)))) (-11.25)", 12), Some(-11.25));
        assert_eq!(energy(b"((((....))))", 12), None);
    }
}
