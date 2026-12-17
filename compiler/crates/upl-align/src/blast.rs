//! `blastn-short` of a set of oligos against itself: the search behind the 0.7.0 probe-set
//! optimiser `cross_hybridization` (`uprobe/core/process/cross_hybridization.py`,
//! `_blastn_hits`).
//!
//! The command line is that of 0.7.0:
//!
//! ```text
//! blastn -task blastn-short -word_size 4 -query FA -subject FA -dust no -soft_masking false
//!        -evalue 1000000 -max_target_seqs N -outfmt "6 qseqid sseqid pident length qstart
//!        qend sstart send"
//! ```
//!
//! with the records `>o0`, `>o1`, ... in the order given, and `N` the number of sequences.
//! `-subject` has to be a file (BLAST reads it more than once), so the sequences are written
//! to one temporary FASTA, removed after the call; 0.7.0 does the same. The hits are read
//! from standard output instead of `-out FILE`. BLAST+ is deterministic for a given input;
//! with `-subject` it runs on one thread.
//!
//! This is `--backend external`; with `native` and `auto` the exhaustive in-process search of
//! [`crate::xhyb`] answers instead (`compiler/spec/cross-hybridization.md`).

use crate::search::{stream, Clock};
use crate::tools::Tools;
use crate::AlignError;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

pub const PROGRAM: &str = "blastn";

/// One high-scoring pair. Coordinates are 1-based and inclusive as BLAST writes them; on
/// the opposite strand the subject runs backwards (`sstart > send`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hsp {
    pub query: usize,
    pub subject: usize,
    /// Percent identity as printed (three decimals).
    pub identity: f64,
    /// Alignment length, gap columns included.
    pub length: i64,
    pub qstart: i64,
    pub qend: i64,
    pub sstart: i64,
    pub send: i64,
}

pub struct Blastn {
    tools: Tools,
    path: PathBuf,
    clock: Clock,
}

fn parse(line: &[u8]) -> Option<Hsp> {
    let text = std::str::from_utf8(line).ok()?;
    let mut f = text.split_whitespace();
    let query = f.next()?.strip_prefix('o')?.parse().ok()?;
    let subject = f.next()?.strip_prefix('o')?.parse().ok()?;
    let identity = f.next()?.parse().ok()?;
    let mut int = || f.next()?.parse::<i64>().ok();
    Some(Hsp {
        query,
        subject,
        identity,
        length: int()?,
        qstart: int()?,
        qend: int()?,
        sstart: int()?,
        send: int()?,
    })
}

impl Blastn {
    pub fn new(tools: &Tools) -> Result<Blastn, AlignError> {
        Ok(Blastn {
            path: tools.require(PROGRAM, "`cross_hybridization`")?,
            tools: tools.clone(),
            clock: Clock::default(),
        })
    }

    pub fn clock(&self) -> &Clock {
        &self.clock
    }

    /// Every HSP of the sequences against each other, both strands, in the order BLAST
    /// writes them. Sequences are upper-case DNA and not empty.
    pub fn all_against_all(&self, seqs: &[&[u8]]) -> Result<Vec<Hsp>, AlignError> {
        if seqs.is_empty() {
            return Ok(Vec::new());
        }
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let dir = std::env::temp_dir().join(format!(
            "upl-cross-hybridization-{}-{}",
            std::process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).map_err(|e| AlignError::io(&dir, e))?;
        let fasta = dir.join("oligos.fa");
        let mut text = Vec::new();
        for (i, s) in seqs.iter().enumerate() {
            text.extend_from_slice(format!(">o{i}\n").as_bytes());
            text.extend_from_slice(s);
            text.push(b'\n');
        }
        let written = std::fs::write(&fasta, &text).map_err(|e| AlignError::io(&fasta, e));
        let result = written.and_then(|()| {
            let mut command = self.tools.command(&self.path);
            command
                .args(["-task", "blastn-short", "-word_size", "4", "-query"])
                .arg(&fasta)
                .arg("-subject")
                .arg(&fasta)
                .args(["-dust", "no", "-soft_masking", "false"])
                .args(["-evalue", "1000000", "-max_target_seqs"])
                .arg(seqs.len().to_string())
                .args([
                    "-outfmt",
                    "6 qseqid sseqid pident length qstart qend sstart send",
                ]);
            let mut hits = Vec::new();
            let started = Instant::now();
            let done = stream(
                command,
                PROGRAM,
                |_| Ok(()),
                |line| {
                    if line.is_empty() {
                        return Ok(());
                    }
                    hits.push(parse(line).ok_or_else(|| {
                        AlignError::failed(format!(
                            "unexpected blastn output: {}",
                            String::from_utf8_lossy(line)
                        ))
                    })?);
                    Ok(())
                },
            );
            self.clock.add(started);
            done.map(|()| hits)
        });
        let _ = std::fs::remove_dir_all(&dir);
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tabular_lines_are_parsed() {
        let h = parse(b"o3\to12\t92.308\t13\t2\t14\t30\t18").unwrap();
        assert_eq!((h.query, h.subject, h.length), (3, 12, 13));
        assert_eq!((h.qstart, h.qend, h.sstart, h.send), (2, 14, 30, 18));
        assert!((h.identity - 92.308).abs() < 1e-12);
        assert!(parse(b"# comment").is_none());
    }
}
