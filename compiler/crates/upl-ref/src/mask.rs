//! Masked bases given apart from the genome (0.7.0 `utils.RepeatMask`).
//!
//! A BED file (`chrom start end`, 0-based, end exclusive, in the coordinates of the genome
//! FASTA; lines starting with `#`, `track` or `browser` are skipped), or a soft-masked FASTA
//! of loci whose record names are regions `chrom:start-end` (1-based, inclusive) with the
//! masked bases in lower case or `N`. Either may be gzipped (`.gz`).

use crate::{open_text, parse_region, RefError};
use std::collections::{BTreeSet, HashMap};
use std::io::BufRead;
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Default, PartialEq)]
pub struct RepeatMask {
    pub path: PathBuf,
    /// chrom -> BED intervals `(start, end)`.
    intervals: HashMap<String, Vec<(u64, u64)>>,
    /// chrom -> `(1-based start, masked flags)` of each locus of a soft-masked FASTA.
    loci: HashMap<String, Vec<(u64, Vec<bool>)>>,
}

fn is_masked(base: u8) -> bool {
    base.is_ascii_lowercase() || base == b'N'
}

impl RepeatMask {
    pub fn open(path: &Path) -> Result<RepeatMask, RefError> {
        let mut mask = RepeatMask {
            path: path.to_path_buf(),
            ..RepeatMask::default()
        };
        let mut lines: Vec<String> = Vec::new();
        for line in open_text(path)?.lines() {
            lines.push(line.map_err(|e| RefError::io(path, e))?);
        }
        let fasta = lines
            .iter()
            .find(|l| !l.trim().is_empty())
            .is_some_and(|l| l.starts_with('>'));
        if fasta {
            let mut current: Option<(String, u64, u64, Vec<bool>)> = None;
            let finish = |record: Option<(String, u64, u64, Vec<bool>)>,
                          mask: &mut RepeatMask|
             -> Result<(), RefError> {
                let Some((chrom, start, end, flags)) = record else {
                    return Ok(());
                };
                if flags.len() as u64 != end - start + 1 {
                    return Err(RefError::format(
                        path,
                        format!(
                            "record `{chrom}:{start}-{end}` has {} bases, its name says {}",
                            flags.len(),
                            end - start + 1
                        ),
                    ));
                }
                mask.loci.entry(chrom).or_default().push((start, flags));
                Ok(())
            };
            for line in &lines {
                if let Some(header) = line.strip_prefix('>') {
                    finish(current.take(), &mut mask)?;
                    let name = header.split_whitespace().next().unwrap_or("");
                    let (chrom, start, end) =
                        parse_region(name).map_err(|e| RefError::format(path, e))?;
                    current = Some((chrom, start, end, Vec::new()));
                } else if let Some(record) = &mut current {
                    record.3.extend(line.trim_end().bytes().map(is_masked));
                }
            }
            finish(current.take(), &mut mask)?;
        } else {
            for (number, line) in lines.iter().enumerate() {
                if line.trim().is_empty()
                    || line.starts_with('#')
                    || line.starts_with("track")
                    || line.starts_with("browser")
                {
                    continue;
                }
                let fields: Vec<&str> = line.split_whitespace().collect();
                let parsed = (fields.len() >= 3)
                    .then(|| {
                        Some((
                            fields[1].parse::<i64>().ok()?,
                            fields[2].parse::<i64>().ok()?,
                        ))
                    })
                    .flatten();
                let Some((start, end)) = parsed else {
                    return Err(RefError::format(
                        path,
                        format!(
                            "line {}: expected a BED line `chrom start end`, got `{}`",
                            number + 1,
                            line.trim().chars().take(60).collect::<String>()
                        ),
                    ));
                };
                if start < 0 || end < start {
                    return Err(RefError::format(
                        path,
                        format!("line {}: invalid interval {start}-{end}", number + 1),
                    ));
                }
                mask.intervals
                    .entry(fields[0].to_string())
                    .or_default()
                    .push((start as u64, end as u64));
            }
        }
        Ok(mask)
    }

    /// The chromosomes the mask names, sorted.
    pub fn chromosomes(&self) -> Vec<&str> {
        let set: BTreeSet<&str> = self
            .intervals
            .keys()
            .chain(self.loci.keys())
            .map(String::as_str)
            .collect();
        set.into_iter().collect()
    }

    /// One flag per base of `chrom:start-end` (1-based, inclusive): masked or not.
    pub fn flags(&self, chrom: &str, start: u64, end: u64) -> Vec<bool> {
        let mut flags = vec![false; (end + 1).saturating_sub(start) as usize];
        for &(a, b) in self.intervals.get(chrom).into_iter().flatten() {
            // BED a..b is 1-based a+1..=b; 0.7.0 selects intervals with b >= start, a < end.
            if b >= start && a < end {
                let (low, high) = ((a + 1).max(start), b.min(end));
                for p in low..=high {
                    flags[(p - start) as usize] = true;
                }
            }
        }
        for (locus_start, locus) in self.loci.get(chrom).into_iter().flatten() {
            let low = (*locus_start).max(start);
            let high = (locus_start + locus.len() as u64 - 1).min(end);
            if low <= high {
                for p in low..=high {
                    flags[(p - start) as usize] |= locus[(p - locus_start) as usize];
                }
            }
        }
        flags
    }
}
