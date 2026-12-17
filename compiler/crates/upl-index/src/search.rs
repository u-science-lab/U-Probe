//! Exhaustive search with a bound on substitutions: the hit set of `bowtie -v N -a`.
//!
//! **Definition.** A read of `L` bases has a hit at offset `p` of a record, on the forward
//! strand, when the `L` positions from `p` are all bases of the record (no gap, not past its
//! end) and differ from the read at no more than `N` positions; on the reverse strand, the
//! same for the reverse complement of the read. A read base other than `ACGT` differs from
//! every base. The mismatch count of the hit is the number of differing positions. A read
//! that equals its reverse complement has both hits at each place.
//!
//! How Bowtie 1.3.1 reads a FASTA read (checked against the program, `tests/bowtie.rs`):
//! `ACGT` in either case are bases, any other letter and `.` is `N`, every other byte is
//! dropped. A read of at most `N` bases has no hit; Bowtie stops with an error on a read of
//! fewer than 2 bases with `-v 1` and of fewer than 4 with `-v 2`, and so does
//! [`Index::search`].
//!
//! **Algorithm.** The read is cut into `N + 1` parts of near-equal length. By the pigeonhole
//! principle a hit matches one part exactly; it is assigned to its leftmost such part `j`,
//! which means every part left of `j` holds a mismatch. For each `j` the search matches part
//! `j` exactly, extends to the right end with at most `N - j` mismatches, then to the left
//! with at least one mismatch in each part and at most `N` in total, branching over the four
//! bases at each position in a bidirectional FM-index (`fm.rs`). Every hit is reached by
//! exactly one `j` and one path, so no set of seen hits is kept, and the result is the
//! defined set: the search prunes only branches that cannot lead to a hit.
//!
//! The rows found are located through the sampled suffix array and kept when they lie
//! inside one fragment of the reference. Queries are independent: threads take them from a
//! shared counter and every query's hits are sorted, so the result does not depend on the
//! thread count.

use crate::file::Index;
use crate::fm::{extend, Fm, Interval};
use crate::{Error, MAX_MISMATCHES};
use std::sync::atomic::{AtomicUsize, Ordering};

/// One placement of a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Hit {
    /// The record, in the order of the FASTA file ([`Index::record_name`]).
    pub record: u32,
    /// 0-based offset of the leftmost base in the record.
    pub start: u64,
    /// The read itself lies there, not its reverse complement.
    pub forward: bool,
    pub mismatches: u8,
}

/// The strands searched.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Strands {
    Both,
    /// The read itself (`--norc`).
    Forward,
    /// Its reverse complement (`--nofw`).
    Reverse,
}

impl Strands {
    /// The strand is searched: the read itself (`forward`) or its reverse complement.
    pub(crate) fn wants(self, forward: bool) -> bool {
        match self {
            Strands::Both => true,
            Strands::Forward => forward,
            Strands::Reverse => !forward,
        }
    }
}

pub(crate) const N: u8 = 4;

/// A read as Bowtie holds it: 0-3 for `ACGT`, 4 for `N`; other bytes dropped.
pub(crate) fn encode(read: &[u8]) -> Vec<u8> {
    read.iter()
        .filter_map(|b| match b.to_ascii_uppercase() {
            b'A' => Some(0),
            b'C' => Some(1),
            b'G' => Some(2),
            b'T' => Some(3),
            b'.' => Some(N),
            c if c.is_ascii_uppercase() => Some(N),
            _ => None,
        })
        .collect()
}

struct Search<'a> {
    forward: Fm<'a>,
    reverse: Fm<'a>,
    read: &'a [u8],
    /// Part `j` is `read[bounds[j]..bounds[j + 1]]`.
    bounds: [usize; MAX_MISMATCHES as usize + 2],
    max: usize,
    seed: usize,
    /// (first row, rows, mismatches)
    found: Vec<(u64, u64, u8)>,
}

impl Search<'_> {
    #[inline]
    fn left(&self, i: Interval) -> [Interval; 4] {
        extend(&self.forward, i.lo, i.lo_r, i.size).map(|(lo, lo_r, size)| Interval {
            lo,
            lo_r,
            size,
        })
    }

    #[inline]
    fn right(&self, i: Interval) -> [Interval; 4] {
        extend(&self.reverse, i.lo_r, i.lo, i.size).map(|(lo_r, lo, size)| Interval {
            lo,
            lo_r,
            size,
        })
    }

    fn run(&mut self, rows: u64) {
        for seed in 0..=self.max {
            let part = &self.read[self.bounds[seed]..self.bounds[seed + 1]];
            if part.contains(&N) {
                continue;
            }
            let mut interval = Interval {
                lo: 0,
                lo_r: 0,
                size: rows,
            };
            for &c in part {
                interval = self.right(interval)[c as usize];
                if interval.size == 0 {
                    break;
                }
            }
            if interval.size > 0 {
                self.seed = seed;
                self.go_right(interval, self.bounds[seed + 1], 0);
            }
        }
    }

    /// Extends to the right end; the parts left of the seed need one mismatch each.
    fn go_right(&mut self, interval: Interval, at: usize, mismatches: usize) {
        if at == self.read.len() {
            if self.seed == 0 {
                self.found
                    .push((interval.lo, interval.size, mismatches as u8));
            } else {
                self.go_left(
                    interval,
                    self.bounds[self.seed] - 1,
                    mismatches,
                    self.seed - 1,
                    false,
                );
            }
            return;
        }
        let want = self.read[at] as usize;
        let children = self.right(interval);
        for (c, child) in children.into_iter().enumerate() {
            let total = mismatches + usize::from(c != want);
            if child.size > 0 && total + self.seed <= self.max {
                self.go_right(child, at + 1, total);
            }
        }
    }

    /// Extends to the left through `part` and the parts before it; `differs`: the part
    /// already holds a mismatch.
    fn go_left(
        &mut self,
        interval: Interval,
        at: usize,
        mismatches: usize,
        part: usize,
        differs: bool,
    ) {
        let want = self.read[at] as usize;
        let last_of_part = at == self.bounds[part];
        let children = self.left(interval);
        for (c, child) in children.into_iter().enumerate() {
            if child.size == 0 {
                continue;
            }
            let total = mismatches + usize::from(c != want);
            let differs = differs || c != want;
            // Mismatches still owed: one per part before this one, and one here.
            if total + part + usize::from(!differs) > self.max {
                continue;
            }
            if !last_of_part {
                self.go_left(child, at - 1, total, part, differs);
            } else if differs {
                if part == 0 {
                    self.found.push((child.lo, child.size, total as u8));
                } else {
                    self.go_left(child, at - 1, total, part - 1, false);
                }
            }
        }
    }
}

impl Index {
    /// Every hit of every query with at most `mismatches` substitutions (module
    /// documentation), per query in the order given, each list sorted by record, offset and
    /// strand (reverse first). An empty query has no hit.
    pub fn search(
        &self,
        queries: &[&[u8]],
        mismatches: u8,
        strands: Strands,
        threads: usize,
    ) -> Result<Vec<Vec<Hit>>, Error> {
        if mismatches > MAX_MISMATCHES {
            return Err(Error::Query(format!(
                "at most {MAX_MISMATCHES} mismatches are searched (the range of bowtie -v), not \
                 {mismatches}"
            )));
        }
        let reads: Vec<Vec<u8>> = queries.iter().map(|q| encode(q)).collect();
        // Bowtie 1.3.1 stops with an error on a read of fewer than 2 bases with `-v 1` and of
        // fewer than 4 with `-v 2` ("Reads must be at least 2 characters long in 1-mismatch
        // mode", "Read (NAME) is less than 4 characters long"); with `-v 3` a read of fewer
        // than 4 bases has no hit and no error.
        let least = match mismatches {
            1 => 2,
            2 => 4,
            _ => 0,
        };
        if let Some(i) = reads.iter().position(|r| !r.is_empty() && r.len() < least) {
            return Err(Error::Query(format!(
                "the read `{}` has {} base(s): a search with {mismatches} mismatch(es) needs at \
                 least {least} (Bowtie stops on such a read)",
                String::from_utf8_lossy(queries[i]),
                reads[i].len()
            )));
        }
        let next = AtomicUsize::new(0);
        let threads = threads.clamp(1, queries.len().max(1));
        const BATCH: usize = 32;
        let work = || {
            let mut done: Vec<(usize, Vec<Hit>)> = Vec::new();
            loop {
                let start = next.fetch_add(BATCH, Ordering::Relaxed);
                if start >= reads.len() {
                    return done;
                }
                for (i, read) in reads.iter().enumerate().skip(start).take(BATCH) {
                    done.push((i, self.search_one(read, mismatches as usize, strands)));
                }
            }
        };
        let mut hits: Vec<Vec<Hit>> = vec![Vec::new(); queries.len()];
        let parts: Vec<Vec<(usize, Vec<Hit>)>> = if threads == 1 {
            vec![work()]
        } else {
            std::thread::scope(|scope| {
                let handles: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
                handles
                    .into_iter()
                    .map(|h| h.join().expect("search thread"))
                    .collect()
            })
        };
        for (i, found) in parts.into_iter().flatten() {
            hits[i] = found;
        }
        Ok(hits)
    }

    pub(crate) fn search_one(&self, read: &[u8], max: usize, strands: Strands) -> Vec<Hit> {
        let mut hits = Vec::new();
        if read.len() <= max || read.is_empty() {
            return hits;
        }
        let complement: Vec<u8> = read
            .iter()
            .rev()
            .map(|c| if *c == N { N } else { 3 - c })
            .collect();
        let forward = self.forward();
        let mut bounds = [0usize; MAX_MISMATCHES as usize + 2];
        for (j, bound) in bounds.iter_mut().enumerate().take(max + 2) {
            *bound = j * read.len() / (max + 1);
        }
        for (pattern, is_forward) in [(read, true), (&complement[..], false)] {
            if strands
                == (if is_forward {
                    Strands::Reverse
                } else {
                    Strands::Forward
                })
            {
                continue;
            }
            let mut search = Search {
                forward,
                reverse: self.reverse(),
                read: pattern,
                bounds,
                max,
                seed: 0,
                found: Vec::new(),
            };
            search.run(self.info().bases + 1);
            for (lo, size, mismatches) in search.found {
                for row in lo..lo + size {
                    let position = self.locate(&forward, row);
                    if let Some((record, start)) = self.place(position, read.len() as u64) {
                        hits.push(Hit {
                            record,
                            start,
                            forward: is_forward,
                            mismatches,
                        });
                    }
                }
            }
        }
        hits.sort_unstable();
        hits
    }
}
