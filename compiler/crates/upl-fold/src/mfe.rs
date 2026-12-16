//! The minimum free energy: a Zuker-style dynamic programme over the loop decomposition of
//! `native-fold.md` 2, O(n^3) time (interior loops of at most 30 unpaired bases) and O(n^2)
//! memory.
//!
//! - `c[i][j]`: the lowest energy of the part `i..=j` when `(i, j)` pair;
//! - `m[i][j]`: the lowest energy of `i..=j` as part of a multibranch loop holding at least
//!   one branch (each branch with its multibranch terms; unpaired bases cost nothing);
//! - `f[j]`: the lowest energy of the prefix of `j` bases (exterior loop).

use crate::energy::{pair, Model};
use crate::INF;

/// The longest interior loop (unpaired bases on both sides together).
const MAXLOOP: usize = 30;
/// The fewest unpaired bases of a hairpin.
const MIN_HAIRPIN: usize = 3;

/// Buffers reused between sequences.
#[derive(Default)]
pub(crate) struct Work {
    s: Vec<u8>,
    pt: Vec<i8>,
    c: Vec<i32>,
    m: Vec<i32>,
    f: Vec<i32>,
}

impl Model {
    /// The minimum free energy of `seq` (letters as [`crate::encode`] reads them) in 0.01
    /// kcal/mol; 0 when no structure is better than the open chain.
    pub fn mfe(&self, seq: &[u8]) -> i32 {
        self.mfe_with(seq, &mut Work::default())
    }

    pub(crate) fn mfe_with(&self, seq: &[u8], w: &mut Work) -> i32 {
        let n = seq.len();
        if n < MIN_HAIRPIN + 2 {
            return 0;
        }
        w.s.clear();
        w.s.extend(crate::encode(seq));
        let s = &w.s[..];
        let at = |i: usize, j: usize| i * n + j;
        w.pt.clear();
        w.pt.resize(n * n, -1);
        for i in 0..n {
            for j in i + MIN_HAIRPIN + 1..n {
                if let Some(t) = pair(s[i], s[j]) {
                    w.pt[at(i, j)] = t as i8;
                }
            }
        }
        w.c.clear();
        w.c.resize(n * n, INF);
        w.m.clear();
        w.m.resize(n * n, INF);
        let (pt, c, m) = (&w.pt, &mut w.c, &mut w.m);
        for i in (0..n).rev() {
            for j in i + MIN_HAIRPIN + 1..n {
                let tij = pt[at(i, j)];
                if tij >= 0 {
                    let t = tij as usize;
                    let mut best = self.hairpin(s, i, j, t);
                    // Interior loops: inner pair (k, l), at most MAXLOOP unpaired bases.
                    for k in i + 1..=(i + MAXLOOP + 1).min(j.saturating_sub(MIN_HAIRPIN + 2)) {
                        let u1 = k - i - 1;
                        let lowest_l =
                            (k + MIN_HAIRPIN + 1).max((j - 1).saturating_sub(MAXLOOP - u1));
                        for l in (lowest_l..j).rev() {
                            let t2 = pt[at(k, l)];
                            if t2 < 0 {
                                continue;
                            }
                            let inner = c[at(k, l)];
                            if inner >= INF {
                                continue;
                            }
                            let e = inner + self.interior(s, i, j, k, l, t, t2 as usize);
                            best = best.min(e);
                        }
                    }
                    // Multibranch loops: at least two branches inside (i, j).
                    if j - i > 2 * (MIN_HAIRPIN + 2) {
                        let mut split = INF;
                        for u in i + MIN_HAIRPIN + 3..j - MIN_HAIRPIN - 1 {
                            let left = m[at(i + 1, u - 1)];
                            let right = m[at(u, j - 1)];
                            if left < INF && right < INF {
                                split = split.min(left + right);
                            }
                        }
                        if split < INF {
                            best = best.min(split + self.ml_closing(s, i, j, t));
                        }
                    }
                    c[at(i, j)] = best;
                }
                // m[i][j]: only inside a closing pair, so both neighbours exist.
                if i == 0 || j + 1 == n {
                    continue;
                }
                let mut best = m[at(i + 1, j)].min(m[at(i, j - 1)]);
                if tij >= 0 && c[at(i, j)] < INF {
                    best = best.min(c[at(i, j)] + self.ml_stem(s, i, j));
                }
                for k in i + MIN_HAIRPIN + 2..j - MIN_HAIRPIN {
                    let left = m[at(i, k - 1)];
                    let right = m[at(k, j)];
                    if left < INF && right < INF {
                        best = best.min(left + right);
                    }
                }
                m[at(i, j)] = best;
            }
        }
        // Exterior loop.
        w.f.clear();
        w.f.resize(n + 1, 0);
        let f = &mut w.f;
        for j in 0..n {
            let mut best = f[j];
            for k in 0..j.saturating_sub(MIN_HAIRPIN) {
                if pt[at(k, j)] >= 0 && c[at(k, j)] < INF {
                    best = best.min(f[k] + c[at(k, j)] + self.exterior_stem(s, k, j, n));
                }
            }
            f[j + 1] = best;
        }
        f[n]
    }
}
