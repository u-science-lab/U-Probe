//! The recall envelope of a probe (`thermo.md` 12): lower bounds on the free energy that any
//! target can reach with a probe, used to choose exact seeds that every sufficiently stable
//! duplex must contain.
//!
//! [`Engine::best_duplex`] scores a chain of Watson-Crick pairs: stacks between adjacent
//! pairs, and between two pairs that are not adjacent a single mismatch, a tandem G.T, a bulge
//! or an internal loop (at most `max_loop` unpaired bases), plus the two ends and the
//! initiation. Each term depends only on the two pairs it joins and on the target bases next
//! to them. A pair of the chain holds the complement of its probe base, so with the probe
//! fixed the only free choices of a target are the loop lengths on the target side and the
//! unpaired target bases. The programmes below run over the probe alone and take every term
//! at its most favourable value over those choices. Their results are therefore lower bounds
//! of the energy `best_duplex` gives to any chain of the given shape on any target:
//!
//! - [`Engine::run_bound`]`(p, r)`: no chain whose consecutive Watson-Crick pairs (stacks
//!   only) never number more than `r` reaches a lower energy;
//! - [`Engine::window_bound`]`(p, w)`: no chain whose one-mismatch windows never span more
//!   than `w` probe positions reaches a lower energy. A one-mismatch window is a run of
//!   consecutive pairs, or two runs joined by a single mismatch (one unpaired base on each
//!   strand: the join `(1, 1)`), counted as `r1 + 1 + r2` positions. On both strands it is a
//!   stretch of consecutive bases, so the target holds a copy of that many bases of the
//!   probe's reverse complement with at most one substitution;
//! - the target-gap bound: no chain with more than `g` unpaired target bases (in its loops)
//!   reaches the threshold.
//!
//! The energy bounded is the one `best_duplex` ranks by: SantaLucia salt per stack, plus the
//! formamide term (a constant per duplex). Under the Owczarzy salt model the reported energy
//! differs from the ranked one, and [`Envelope::exact`] is false.

use crate::energy::Acc;
use crate::model::{Engine, Init};
use crate::{wc, SaltModel, Target, ThermoError};

const INF: f64 = f64::INFINITY;

/// The recall envelope of one probe at one threshold.
#[derive(Debug, Clone, PartialEq)]
pub struct Envelope {
    /// The threshold: free energies at or below it are in the envelope (kcal/mol, with the
    /// formamide term).
    pub dg_max: f64,
    /// A lower bound of the free energy of any duplex of the probe (no shape restriction).
    pub dg_min: f64,
    /// The seed length: every duplex at or below `dg_max` has at least this many consecutive
    /// Watson-Crick pairs, i.e. holds an exact copy of that many bases of the probe's
    /// reverse complement. `None`: no duplex of the probe reaches `dg_max`.
    pub seed: Option<usize>,
    /// The one-mismatch seed length: every duplex at or below `dg_max` has a window of at
    /// least this many consecutive probe positions paired on one diagonal with at most one
    /// single mismatch (two runs joined by a 1 x 1 join, or one run; module documentation),
    /// i.e. holds a copy of that many bases of the probe's reverse complement with at most
    /// one substitution. At least `seed`; `None` with `seed`.
    pub window: Option<usize>,
    /// The most unpaired target bases (summed over all loops) of a duplex at or below
    /// `dg_max`: the target span of such a duplex is at most `probe length + target_gap`.
    pub target_gap: usize,
    /// The most joins that are not stacks (mismatches, tandem G.T, bulges, internal loops)
    /// of the duplexes the envelope covers; `None`: all.
    pub max_breaks: Option<usize>,
    /// False when the salt model is not the per-stack SantaLucia term, under which the bound
    /// is proven (the reported energy then is not the ranked one).
    pub exact: bool,
}

/// The seed shapes a duplex holds, from its alignment: the lengths (in probe positions) of
/// its longest run of consecutive pairs, its longest one-mismatch window (a run, or two runs
/// joined by a single mismatch: `r1 + 1 + r2`), and its longest one-bulge window (two runs
/// joined by one unpaired base on one strand only: `r1 + r2` pairs, the probe span
/// `r1 + r2 + 1` when the bulged base is the probe's). For reports and tests of the recall
/// (`thermo.md` 12): a duplex is found by exact seeds of `s` when `run >= s`, by
/// one-mismatch seeds of `s` when `mismatch >= s`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SeedShape {
    pub run: usize,
    pub mismatch: usize,
    pub bulge: usize,
}

impl SeedShape {
    pub fn of(d: &crate::Duplex) -> SeedShape {
        let (t, b) = (&d.alignment.top, &d.alignment.bottom);
        // Runs of pair columns, with the unpaired bases (top, bottom) before each.
        let mut runs: Vec<(usize, usize, usize)> = Vec::new();
        let (mut ut, mut ub) = (0usize, 0usize);
        let mut c = 0;
        while c < t.len() {
            if wc(t[c], b[c]) {
                let start = c;
                while c < t.len() && wc(t[c], b[c]) {
                    c += 1;
                }
                runs.push((c - start, ut, ub));
                (ut, ub) = (0, 0);
            } else {
                ut += usize::from(t[c] != crate::GAP);
                ub += usize::from(b[c] != crate::GAP);
                c += 1;
            }
        }
        let mut shape = SeedShape::default();
        for (i, &(r, _, _)) in runs.iter().enumerate() {
            shape.run = shape.run.max(r);
            shape.mismatch = shape.mismatch.max(r);
            shape.bulge = shape.bulge.max(r);
            if i > 0 {
                let (q, ut, ub) = (runs[i - 1].0, runs[i].1, runs[i].2);
                if (ut, ub) == (1, 1) {
                    shape.mismatch = shape.mismatch.max(q + 1 + r);
                }
                if ut + ub == 1 {
                    shape.bulge = shape.bulge.max(q + r);
                }
            }
        }
        shape
    }
}

/// Per pair of probe positions (l < j, reversed probe), the cheapest join over the free
/// target choices, by the number of unpaired target bases.
struct Joins {
    n: usize,
    max_loop: usize,
    /// `stack[j]`: the stack from pair j-1 to pair j.
    stack: Vec<f64>,
    /// `loops[(l * n + j) * (max_loop + 1) + u1]`: any other join with u1 target bases.
    loops: Vec<f64>,
    /// `start[c * n + j]`: the left end and left initiation of a chain starting at pair j,
    /// class c (the left terminal pair's A-T-ness for Banerjee 2020).
    start: Vec<f64>,
    /// `end[c * n + j]`: the right end and initiation for a chain of class c ending at j.
    end: Vec<f64>,
    nclass: usize,
}

#[inline]
fn is_at(a: u8) -> bool {
    a == 0 || a == 3
}

impl Engine<'_> {
    /// The formamide term of a duplex at these conditions (kcal/mol).
    pub fn formamide_dg(&self) -> f64 {
        if self.cond.formamide_pct > 0.0 {
            self.model.formamide_m.dg * self.cond.formamide_pct
        } else {
            0.0
        }
    }

    fn internal_cost(&self, u1: usize, u2: usize) -> f64 {
        let mut acc = Acc::new(false);
        let (p, _) = self.model.loop_init(&self.model.internal_loop, u1 + u2);
        acc.add(crate::TermKind::InternalLoop, &p, 0, false);
        let asym = u1.abs_diff(u2) as f64;
        acc.dg += self.model.asymmetry.dg * asym;
        acc.dh += self.model.asymmetry.dh * asym;
        self.cost(&acc)
    }

    fn joins(&self, b: &[u8]) -> Joins {
        let n = b.len();
        let max_loop = self.model.spec.max_loop;
        let w = max_loop + 1;
        let hybrid = self.model.spec.target == Target::Rna;
        let nclass = if matches!(self.model.init, Init::ByTerminals { .. }) {
            2
        } else {
            1
        };
        let comp = |x: u8| 3 - x;
        let gt_partner = |y: u8| match y {
            2 => Some(3),
            3 => Some(2),
            _ => None,
        };
        let cost = |f: &dyn Fn(&mut Acc)| {
            let mut acc = Acc::new(false);
            f(&mut acc);
            self.cost(&acc)
        };
        let mut stack = vec![INF; n];
        for j in 1..n {
            let (ak, ai) = (comp(b[j - 1]), comp(b[j]));
            stack[j] = cost(&|acc| self.stack(acc, ak, ai, b[j - 1], b[j]));
        }
        // Terminal mismatches inside loops, at their most favourable target base.
        let mut tm_r = vec![INF; n];
        let mut tm_l = vec![INF; n];
        for j in 0..n {
            let a = comp(b[j]);
            for x in 0..4u8 {
                if j + 1 < n {
                    let v = cost(&|acc| self.mismatch_right(acc, a, b[j], x, b[j + 1]));
                    tm_r[j] = tm_r[j].min(v);
                }
                if j > 0 {
                    let v = cost(&|acc| self.mismatch_left(acc, a, b[j], x, b[j - 1]));
                    tm_l[j] = tm_l[j].min(v);
                }
            }
        }
        let mut lc = vec![INF; w * w];
        for u1 in 1..=max_loop {
            for u2 in 1..=max_loop - u1 {
                if (u1, u2) != (1, 1) {
                    lc[u1 * w + u2] = self.internal_cost(u1, u2);
                }
            }
        }
        let mut loops = vec![INF; n * n * w];
        for j in 1..n {
            let ai = comp(b[j]);
            for l in j.saturating_sub(max_loop + 1)..j {
                let u2 = j - l - 1;
                let ak = comp(b[l]);
                for u1 in 0..=max_loop - u2 {
                    let v = match (u1, u2) {
                        (0, 0) => continue,
                        (1, 1) => (0..4u8)
                            .filter(|&x| !wc(x, b[l + 1]))
                            .map(|x| {
                                cost(&|acc| self.mismatch(acc, ak, x, ai, b[l], b[l + 1], b[j]))
                            })
                            .fold(INF, f64::min),
                        (u, 0) => (0..4u8)
                            .map(|x| {
                                cost(&|acc| self.bulge(acc, u, ak, b[l], ai, b[j], Some((x, true))))
                            })
                            .fold(INF, f64::min),
                        (0, u) => cost(&|acc| {
                            self.bulge(acc, u, ak, b[l], ai, b[j], Some((b[l + 1], false)))
                        }),
                        (u1, u2) => {
                            let mut v = lc[u1 * w + u2] + tm_r[l] + tm_l[j];
                            if (u1, u2) == (2, 2) && !hybrid {
                                if let (Some(x1), Some(x2)) =
                                    (gt_partner(b[l + 1]), gt_partner(b[l + 2]))
                                {
                                    let mut acc = Acc::new(false);
                                    if self.tandem_gt(
                                        &mut acc,
                                        ak,
                                        x1,
                                        x2,
                                        ai,
                                        b[l],
                                        b[l + 1],
                                        b[l + 2],
                                        b[j],
                                    ) {
                                        v = v.min(self.cost(&acc));
                                    }
                                }
                            }
                            v
                        }
                    };
                    loops[(l * n + j) * w + u1] = v;
                }
            }
        }
        let mut start = vec![INF; nclass * n];
        let mut end = vec![INF; nclass * n];
        let sides: [Option<u8>; 5] = [None, Some(0), Some(1), Some(2), Some(3)];
        for j in 0..n {
            let a = comp(b[j]);
            let y_left = (j > 0).then(|| b[j - 1]);
            let y_right = (j + 1 < n).then(|| b[j + 1]);
            let left = sides
                .iter()
                .map(|&x| cost(&|acc| self.left_end(acc, a, b[j], x, y_left)))
                .fold(INF, f64::min);
            let right = sides
                .iter()
                .map(|&x| cost(&|acc| self.right_end(acc, a, b[j], x, y_right)))
                .fold(INF, f64::min);
            let class = usize::from(nclass == 2 && is_at(a));
            start[class * n + j] = left + self.init_left(a);
            for c in 0..nclass {
                end[c * n + j] = right + self.init_right(nclass == 2 && c == 1, a);
            }
        }
        Joins {
            n,
            max_loop,
            stack,
            loops,
            start,
            end,
            nclass,
        }
    }

    /// A lower bound of the free energy (kcal/mol, formamide included) that
    /// [`Engine::best_duplex`] gives to any duplex of `probe` (5'->3', DNA) with any target in
    /// which no run of consecutive Watson-Crick pairs is longer than `max_run` and, with
    /// `max_breaks`, at most that many joins are not stacks (single mismatches, tandem G.T,
    /// bulges, internal loops). Infinite when `max_run` is 0 or the probe is empty.
    pub fn run_bound(
        &self,
        probe: &[u8],
        max_run: usize,
        max_breaks: Option<usize>,
    ) -> Result<f64, ThermoError> {
        let mut b = crate::encode(probe)?;
        b.reverse();
        if b.is_empty() || max_run == 0 {
            return Ok(INF);
        }
        let j = self.joins(&b);
        let breaks = breaks_cap(max_breaks, b.len());
        Ok(run_bound(&j, max_run.min(b.len()), breaks) + self.formamide_dg())
    }

    /// A lower bound of the free energy (kcal/mol, formamide included) that
    /// [`Engine::best_duplex`] gives to any duplex of `probe` (5'->3', DNA) with any target in
    /// which no one-mismatch window (a run of consecutive pairs, or two runs joined by a
    /// single mismatch, `r1 + 1 + r2` positions; module documentation) spans more than
    /// `max_window` probe positions and, with `max_breaks`, at most that many joins are not
    /// stacks. Infinite when `max_window` is 0 or the probe is empty.
    pub fn window_bound(
        &self,
        probe: &[u8],
        max_window: usize,
        max_breaks: Option<usize>,
    ) -> Result<f64, ThermoError> {
        let mut b = crate::encode(probe)?;
        b.reverse();
        if b.is_empty() || max_window == 0 {
            return Ok(INF);
        }
        let j = self.joins(&b);
        let breaks = max_breaks.map(|k| breaks_cap(Some(k), b.len()));
        Ok(window_bound(&j, max_window.min(b.len()), breaks) + self.formamide_dg())
    }

    /// The envelope of `probe` (5'->3', DNA) at the threshold `dg_max` (kcal/mol, with the
    /// formamide term), over the duplexes with at most `max_breaks` joins that are not stacks
    /// (all duplexes when `None`): the seed length and target gap of the module
    /// documentation.
    pub fn envelope(
        &self,
        probe: &[u8],
        dg_max: f64,
        max_breaks: Option<usize>,
    ) -> Result<Envelope, ThermoError> {
        let mut b = crate::encode(probe)?;
        b.reverse();
        let exact = self.model.spec.duplex_salt(self.cond.magnesium_m) == SaltModel::SantaLucia1998;
        let fa = self.formamide_dg();
        let mut env = Envelope {
            dg_max,
            dg_min: INF,
            seed: None,
            window: None,
            target_gap: 0,
            max_breaks,
            exact,
        };
        if b.is_empty() {
            return Ok(env);
        }
        let j = self.joins(&b);
        let n = b.len();
        let breaks = breaks_cap(max_breaks, n);
        // A tolerance for rounding: a duplex exactly at the bound stays inside.
        let limit = dg_max - fa + 1e-9;
        let dg_min = run_bound(&j, n, breaks);
        env.dg_min = dg_min + fa;
        if dg_min <= limit {
            // The bound falls as runs may grow: the first run length that reaches the
            // threshold is the longest exact run every duplex in the envelope must contain.
            env.seed = (1..=n).find(|&r| run_bound(&j, r, breaks) <= limit);
            // The window bound falls as windows may grow, is at least the run bound at the
            // same length (a run is a window), and is `dg_min` at n: the least window that
            // reaches the threshold lies in [seed, n].
            if let Some(s) = env.seed {
                let capped = max_breaks.map(|_| breaks);
                let (mut lo, mut hi) = (s, n);
                while lo < hi {
                    let mid = (lo + hi) / 2;
                    if window_bound(&j, mid, capped) <= limit {
                        hi = mid;
                    } else {
                        lo = mid + 1;
                    }
                }
                env.window = Some(lo);
            }
            env.target_gap = target_gap(&j, limit, breaks);
        }
        Ok(env)
    }
}

/// At most n - 1 joins of any kind in a chain of a probe of n bases.
fn breaks_cap(max_breaks: Option<usize>, n: usize) -> usize {
    max_breaks.unwrap_or(n).min(n.saturating_sub(1))
}

/// The run-capped chain programme (module documentation), with at most `breaks` joins that
/// are not stacks, without the formamide term.
fn run_bound(j: &Joins, cap: usize, breaks: usize) -> f64 {
    let (n, nc, w, nb) = (j.n, j.nclass, j.max_loop + 1, breaks + 1);
    // f[((c * n + p) * nb + e) * (cap + 1) + r]: lowest energy of a chain ending at pair p
    // with e breaks whose last run has r pairs; `any[(c * n + p) * nb + e]` the lowest over r.
    let idx = |c: usize, p: usize, e: usize, r: usize| ((c * n + p) * nb + e) * (cap + 1) + r;
    let mut f = vec![INF; nc * n * nb * (cap + 1)];
    let mut any = vec![INF; nc * n * nb];
    let mut best = INF;
    for p in 0..n {
        for c in 0..nc {
            for e in 0..nb {
                let mut one = if e == 0 { j.start[c * n + p] } else { INF };
                if e > 0 {
                    for l in p.saturating_sub(j.max_loop + 1)..p {
                        let u2 = p - l - 1;
                        let prev = any[(c * n + l) * nb + e - 1];
                        if prev == INF {
                            continue;
                        }
                        for u1 in 0..=j.max_loop - u2 {
                            let v = j.loops[(l * n + p) * w + u1];
                            if v < INF {
                                one = one.min(prev + v);
                            }
                        }
                    }
                }
                f[idx(c, p, e, 1)] = one;
                if p > 0 {
                    for r in 2..=cap {
                        let prev = f[idx(c, p - 1, e, r - 1)];
                        if prev < INF {
                            f[idx(c, p, e, r)] = prev + j.stack[p];
                        }
                    }
                }
                let low = (1..=cap).map(|r| f[idx(c, p, e, r)]).fold(INF, f64::min);
                any[(c * n + p) * nb + e] = low;
                if low < INF {
                    best = best.min(low + j.end[c * n + p]);
                }
            }
        }
    }
    best
}

/// The window-capped chain programme ([`Engine::window_bound`]), with at most `breaks` joins
/// that are not stacks (`None`: any number), without the formamide term. The state of a chain
/// ending at pair p: its class, its breaks (only when they are capped), the length r of its
/// last run and q, the length of the run before it when the two are joined by a single
/// mismatch (0 otherwise). A window is then r, or q + 1 + r, and both stay within `cap`.
fn window_bound(j: &Joins, cap: usize, breaks: Option<usize>) -> f64 {
    let (n, nc, w) = (j.n, j.nclass, j.max_loop + 1);
    let nb = breaks.map_or(1, |b| b + 1);
    let side = cap + 1;
    let idx = |c: usize, p: usize, e: usize, r: usize, q: usize| {
        (((c * n + p) * nb + e) * side + r) * side + q
    };
    // `by_run[((c * n + p) * nb + e) * side + r]`: the lowest over q; `any`: over r and q.
    let mut f = vec![INF; nc * n * nb * side * side];
    let mut by_run = vec![INF; nc * n * nb * side];
    let mut any = vec![INF; nc * n * nb];
    let mut best = INF;
    for p in 0..n {
        for c in 0..nc {
            for e in 0..nb {
                // A new run starts at p: the chain's first pair, or a join that is not a stack
                // from a chain with one break fewer (the same state when breaks are not capped).
                let from_e = match breaks {
                    None => Some(0),
                    Some(_) => e.checked_sub(1),
                };
                let mut one = if e == 0 { j.start[c * n + p] } else { INF };
                if let Some(pe) = from_e {
                    for l in p.saturating_sub(j.max_loop + 1)..p {
                        let u2 = p - l - 1;
                        let prev = any[(c * n + l) * nb + pe];
                        if prev == INF {
                            continue;
                        }
                        for u1 in 0..=j.max_loop - u2 {
                            if (u1, u2) == (1, 1) {
                                continue;
                            }
                            let v = j.loops[(l * n + p) * w + u1];
                            if v < INF {
                                one = one.min(prev + v);
                            }
                        }
                    }
                    // A single mismatch: the run before it is remembered.
                    if p >= 2 && j.max_loop >= 2 {
                        let l = p - 2;
                        let v = j.loops[(l * n + p) * w + 1];
                        if v < INF {
                            for q in 1..=cap.saturating_sub(2) {
                                let prev = by_run[((c * n + l) * nb + pe) * side + q];
                                if prev < INF {
                                    let at = idx(c, p, e, 1, q);
                                    f[at] = f[at].min(prev + v);
                                }
                            }
                        }
                    }
                }
                let at = idx(c, p, e, 1, 0);
                f[at] = f[at].min(one);
                if p > 0 {
                    for r in 2..=cap {
                        for q in 0..=cap.saturating_sub(r + 1) {
                            let prev = f[idx(c, p - 1, e, r - 1, q)];
                            if prev < INF {
                                f[idx(c, p, e, r, q)] = prev + j.stack[p];
                            }
                        }
                    }
                }
                let mut low = INF;
                for r in 1..=cap {
                    let m = (0..side).map(|q| f[idx(c, p, e, r, q)]).fold(INF, f64::min);
                    by_run[((c * n + p) * nb + e) * side + r] = m;
                    low = low.min(m);
                }
                any[(c * n + p) * nb + e] = low;
                if low < INF {
                    best = best.min(low + j.end[c * n + p]);
                }
            }
        }
    }
    best
}

/// The most unpaired target bases of a chain with at most `breaks` breaks whose bound is at
/// most `limit` (no formamide).
fn target_gap(j: &Joins, limit: f64, breaks: usize) -> usize {
    let (n, nc, w, nb) = (j.n, j.nclass, j.max_loop + 1, breaks + 1);
    // Each break has at most max_loop unpaired target bases.
    let width = j.max_loop * breaks + 1;
    // g[((c * n + p) * nb + e) * width + k]: lowest energy of a chain ending at pair p with e
    // breaks and k unpaired target bases so far.
    let idx = |c: usize, p: usize, e: usize| ((c * n + p) * nb + e) * width;
    let mut g = vec![INF; nc * n * nb * width];
    let mut reach = vec![INF; width];
    for p in 0..n {
        for c in 0..nc {
            for e in 0..nb {
                let base = idx(c, p, e);
                if e == 0 {
                    g[base] = j.start[c * n + p];
                }
                if p > 0 {
                    let from = idx(c, p - 1, e);
                    for k in 0..width {
                        let prev = g[from + k];
                        if prev < INF {
                            g[base + k] = g[base + k].min(prev + j.stack[p]);
                        }
                    }
                }
                if e > 0 {
                    for l in p.saturating_sub(j.max_loop + 1)..p {
                        let u2 = p - l - 1;
                        let from = idx(c, l, e - 1);
                        for u1 in 0..=j.max_loop - u2 {
                            let v = j.loops[(l * n + p) * w + u1];
                            if v == INF {
                                continue;
                            }
                            for k in 0..width - u1 {
                                let prev = g[from + k];
                                if prev < INF && prev + v < g[base + k + u1] {
                                    g[base + k + u1] = prev + v;
                                }
                            }
                        }
                    }
                }
                let end = j.end[c * n + p];
                for k in 0..width {
                    if g[base + k] < INF {
                        reach[k] = reach[k].min(g[base + k] + end);
                    }
                }
            }
        }
    }
    (0..width).rev().find(|k| reach[*k] <= limit).unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::tests::Lcg;
    use crate::{Conditions, HybridSet, Model, Spec};

    /// The longest run of consecutive Watson-Crick columns of a duplex's alignment that are
    /// joined by stacks (a pair column next to a pair column).
    fn longest_run(d: &crate::Duplex) -> usize {
        let (t, b) = (&d.alignment.top, &d.alignment.bottom);
        let (mut run, mut best) = (0, 0);
        for c in 0..t.len() {
            if wc(t[c], b[c]) {
                run += 1;
                best = best.max(run);
            } else {
                run = 0;
            }
        }
        best
    }

    /// Joins between consecutive pairs that are not stacks.
    fn breaks(d: &crate::Duplex) -> usize {
        let (t, b) = (&d.alignment.top, &d.alignment.bottom);
        let cols: Vec<usize> = (0..t.len()).filter(|&c| wc(t[c], b[c])).collect();
        cols.windows(2).filter(|w| w[1] != w[0] + 1).count()
    }

    fn unpaired_target(d: &crate::Duplex) -> usize {
        // Target bases inside the paired span that are not in a pair.
        let (t, b) = (&d.alignment.top, &d.alignment.bottom);
        let cols: Vec<usize> = (0..t.len()).filter(|&c| wc(t[c], b[c])).collect();
        let (first, last) = (cols[0], *cols.last().unwrap());
        (first..=last)
            .filter(|&c| t[c] != crate::GAP && !wc(t[c], b[c]))
            .count()
    }

    /// The bounds hold for the best duplex of random targets (planted sites with mismatches
    /// and indels, random flanks), for every parameter choice that changes the terms.
    #[test]
    fn bounds_hold_on_random_duplexes() {
        let mut rng = Lcg(11);
        let specs = [
            Spec {
                max_loop: 6,
                ..Spec::dna()
            },
            Spec {
                max_loop: 6,
                ..Spec::rna()
            },
            Spec {
                max_loop: 6,
                hybrid: HybridSet::Banerjee2020,
                ..Spec::rna()
            },
            Spec::dna(),
            Spec {
                max_loop: 6,
                salt: SaltModel::SantaLucia1998,
                ..Spec::dna()
            },
        ];
        let mut checked = 0;
        let mut windows = 0;
        for spec in specs {
            let model = Model::new(spec);
            let rna = spec.target == Target::Rna;
            let recall_mg = !rna && spec.salt == SaltModel::SantaLucia1998;
            for (temp, na, fa) in [(37.0, 0.39, 0.0), (46.0, 0.3, 20.0)] {
                let eng = model
                    .at(Conditions {
                        temperature_c: temp,
                        monovalent_m: na,
                        magnesium_m: if recall_mg { 0.002 } else { 0.0 },
                        formamide_pct: fa,
                        ..Conditions::default()
                    })
                    .unwrap();
                for _ in 0..60 {
                    let n = 8 + (rng.next() % 20) as usize;
                    let probe = rng.seq(n, false);
                    let mut site: Vec<u8> = crate::revcomp(&probe).unwrap();
                    // Mutate: substitutions, insertions, deletions.
                    for _ in 0..(rng.next() % 6) {
                        let at = (rng.next() as usize) % site.len();
                        match rng.next() % 3 {
                            0 => site[at] = b"ACGT"[(rng.next() % 4) as usize],
                            1 => site.insert(at, b"ACGT"[(rng.next() % 4) as usize]),
                            _ if site.len() > 4 => {
                                site.remove(at);
                            }
                            _ => {}
                        }
                    }
                    let (left, right) = ((rng.next() % 6) as usize, (rng.next() % 6) as usize);
                    let mut target = rng.seq(left, false);
                    target.extend(&site);
                    target.extend(rng.seq(right, false));
                    if rna {
                        for c in target.iter_mut() {
                            if *c == b'T' {
                                *c = b'U';
                            }
                        }
                    }
                    let Some(d) = eng.best_duplex(&target, &probe).unwrap() else {
                        continue;
                    };
                    let run = longest_run(&d);
                    let shape = SeedShape::of(&d);
                    assert_eq!(shape.run, run);
                    let window = shape.mismatch;
                    let k = breaks(&d);
                    for cap in [None, Some(k)] {
                        let bound = eng.run_bound(&probe, run, cap).unwrap();
                        assert!(
                            bound <= d.energy.dg + 1e-9,
                            "{spec:?}: run {run}, bound {bound} > {}",
                            d.energy.dg
                        );
                        let wb = eng.window_bound(&probe, window, cap).unwrap();
                        assert!(
                            wb <= d.energy.dg + 1e-9,
                            "{spec:?}: window {window}, bound {wb} > {}",
                            d.energy.dg
                        );
                        // A run is a window: capping windows is the stronger restriction.
                        let rb = eng.run_bound(&probe, window, cap).unwrap();
                        assert!(wb >= rb - 1e-9, "{wb} < {rb}");
                        // The envelope at this duplex's energy: its seeds fit, its gap covers.
                        let env = eng.envelope(&probe, d.energy.dg, cap).unwrap();
                        assert!(env.exact);
                        assert!(env.seed.is_some_and(|s| s <= run), "{env:?} run {run}");
                        assert!(
                            env.window
                                .is_some_and(|w| w <= window && w >= env.seed.unwrap()),
                            "{env:?} window {window}"
                        );
                        if window > run {
                            windows += 1;
                        }
                        assert!(env.target_gap >= unpaired_target(&d), "{env:?}");
                        assert!(env.dg_min <= d.energy.dg + 1e-9);
                    }
                    checked += 1;
                }
            }
        }
        assert_eq!(checked, 600);
        // Duplexes whose one-mismatch window is longer than their longest run.
        assert!(windows > 50, "{windows}");
    }

    /// Exhaustively: every target of up to 7 bases with a 6-base probe.
    #[test]
    fn bounds_hold_for_every_short_target() {
        let model = Model::new(Spec {
            max_loop: 4,
            ..Spec::dna()
        });
        let eng = model
            .at(Conditions {
                temperature_c: 25.0,
                monovalent_m: 1.0,
                ..Conditions::default()
            })
            .unwrap();
        for probe in [&b"GCGCAT"[..], b"ATGCCG", b"GGTTCA"] {
            let bounds: Vec<f64> = (0..=6)
                .map(|r| eng.run_bound(probe, r, None).unwrap())
                .collect();
            let wbounds: Vec<f64> = (0..=6)
                .map(|r| eng.window_bound(probe, r, None).unwrap())
                .collect();
            for len in 1..=7usize {
                for code in 0..4usize.pow(len as u32) {
                    let target: Vec<u8> =
                        (0..len).map(|i| b"ACGT"[(code >> (2 * i)) & 3]).collect();
                    if let Some(d) = eng.best_duplex(&target, probe).unwrap() {
                        let run = longest_run(&d);
                        assert!(bounds[run] <= d.energy.dg + 1e-9);
                        let w = SeedShape::of(&d).mismatch.min(6);
                        assert!(wbounds[w] <= d.energy.dg + 1e-9);
                    }
                }
            }
            // The bound falls as runs may grow, and the unconstrained one is reached by the
            // perfect complement within the sampling above.
            assert!(bounds.windows(2).all(|w| w[1] <= w[0] + 1e-12));
            assert!(wbounds.windows(2).all(|w| w[1] <= w[0] + 1e-12));
            assert!(wbounds.iter().zip(&bounds).all(|(w, r)| w >= &(r - 1e-12)));
            assert!((wbounds[6] - bounds[6]).abs() < 1e-9);
        }
    }

    // A seed bound alone cannot keep the minimum-energy guarantee when the
    // additive ranking and the reported score order the sites differently.
    #[test]
    fn rescoring_the_window_winner_can_miss_a_qualifying_site() {
        let probe = b"ACGTTGCAGTCCATGGCATCGATCGGATCC";
        let left = b"TTTTGCCATGGACAAA";
        let right = b"TTTATCCGATCGATAAA";
        let record = [&left[..], &[b'A'; 300], &right[..]].concat();
        let c = Conditions {
            monovalent_m: 0.05,
            magnesium_m: 0.002,
            ..Conditions::default()
        };
        let score = |salt, target: &[u8]| {
            let m = Model::new(Spec {
                salt,
                max_loop: 6,
                ..Spec::dna()
            });
            m.at(c)
                .unwrap()
                .best_duplex(target, probe)
                .unwrap()
                .unwrap()
                .energy
                .dg
        };
        let l = SaltModel::SantaLucia1998;
        assert!(score(l, left) < score(l, right));
        assert!(score(SaltModel::Auto, right) < -11.85);
        assert!(score(SaltModel::Auto, &record) > -11.85);
        assert_eq!(
            score(SaltModel::Auto, &record),
            score(SaltModel::Auto, left)
        );
    }

    #[test]
    fn gc_rich_probes_need_shorter_seeds() {
        let model = Model::new(Spec {
            max_loop: 6,
            ..Spec::dna()
        });
        let eng = model
            .at(Conditions {
                temperature_c: 37.0,
                monovalent_m: 0.39,
                ..Conditions::default()
            })
            .unwrap();
        let gc = eng
            .envelope(b"GCGGCCGCGGCCGCGCCGGCGCGG", -9.35, Some(3))
            .unwrap();
        let at = eng
            .envelope(b"ATTAAATTATTAATTTAAATATTA", -9.35, Some(3))
            .unwrap();
        assert!(
            gc.seed.unwrap() < at.seed.unwrap_or(usize::MAX),
            "{gc:?} {at:?}"
        );
        assert!(gc.exact);
    }
}
