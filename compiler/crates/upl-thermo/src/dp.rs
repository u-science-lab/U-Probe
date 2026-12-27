//! The most stable duplex of two strands (`thermo.md` 4): a dynamic programme over the pairs
//! of the two strands with no intramolecular pairs, the loop decomposition of
//! [`crate::Engine::evaluate`] (stacks, single and tandem G.T mismatches, bulges, internal
//! loops up to `max_loop` unpaired bases, dangling ends and terminal mismatches at the ends).
//!
//! The target (5'->3') runs along `a`; the probe is read 3'->5' along `b`, so that a helix goes
//! up and to the right. `f[c][i][j]` is the lowest free energy of a duplex whose rightmost pair
//! is (a[i], b[j]), with `c` the class of its leftmost pair when the initiation depends on both
//! ends (Banerjee 2020), and the left-end terms included.

use crate::energy::{Acc, Alignment, Energy};
use crate::lna::LnaColumns;
use crate::model::{Engine, Init};
use crate::{wc, ThermoError, GAP};

const INF: f64 = f64::INFINITY;

/// The most stable duplex of two strands.
#[derive(Debug, Clone)]
pub struct Duplex {
    /// Both strands in full (target on top 5'->3', probe 3'->5' below).
    pub alignment: Alignment,
    pub energy: Energy,
    /// The paired span on the target, `[start, end)` (0-based, 5'->3').
    pub target_span: (usize, usize),
    /// The paired span on the probe, `[start, end)` (0-based, 5'->3').
    pub probe_span: (usize, usize),
    /// The LNA nucleotides of `alignment`, for a search with masks
    /// ([`Engine::best_duplex_lna`]); `None` for a search without.
    pub lna: Option<LnaColumns>,
}

#[inline]
fn is_at(a: u8) -> bool {
    a == 0 || a == 3
}

#[derive(Clone, Copy)]
enum Back {
    Start,
    From(u32, u32),
}

impl Engine<'_> {
    /// The cost at T of an accumulated decomposition (SantaLucia salt per stack).
    #[inline]
    pub(crate) fn cost(&self, acc: &Acc) -> f64 {
        acc.dh - self.ratio * (acc.dh - acc.dg) + acc.stacks * self.salt_g_per_stack
    }

    pub(crate) fn init_left(&self, a: u8) -> f64 {
        match &self.model.init {
            Init::PerEnd { gc, at } => self.g(if is_at(a) { at } else { gc }),
            Init::PlusTerminalAt { at, .. } => {
                if is_at(a) {
                    self.g(at)
                } else {
                    0.0
                }
            }
            Init::Single(_) | Init::ByTerminals { .. } => 0.0,
        }
    }

    pub(crate) fn init_right(&self, left_at: bool, b: u8) -> f64 {
        match &self.model.init {
            Init::PerEnd { gc, at } => self.g(if is_at(b) { at } else { gc }),
            Init::PlusTerminalAt { init, at } => {
                self.g(init) + if is_at(b) { self.g(at) } else { 0.0 }
            }
            Init::Single(p) => self.g(p),
            Init::ByTerminals { gc, at } => self.g(if left_at && is_at(b) { at } else { gc }),
        }
    }

    /// The most stable duplex of `target` (5'->3') with `probe` (5'->3'), or `None` when no
    /// base of one can pair with a base of the other. The energy is that of
    /// [`Engine::evaluate`] on the returned alignment. The search ranks structures with the
    /// SantaLucia salt term (additive per stack); the returned energy uses the model's salt
    /// equation, and the symmetry term when the two strands are identical and the duplex
    /// symmetric.
    pub fn best_duplex(&self, target: &[u8], probe: &[u8]) -> Result<Option<Duplex>, ThermoError> {
        self.best_duplex_with(target, probe, None)
    }

    /// [`Engine::best_duplex`] of strands with LNA nucleotides (`thermo.md` 18):
    /// `target_lna` and `probe_lna` mark them, 5'->3' like the strands. The search ranks with
    /// the terms of [`Engine::evaluate_lna`] and the energy returned is the one it gives to
    /// the alignment returned (with [`Duplex::lna`]). With no LNA marked the result is that
    /// of [`Engine::best_duplex`].
    pub fn best_duplex_lna(
        &self,
        target: &[u8],
        probe: &[u8],
        target_lna: &[bool],
        probe_lna: &[bool],
    ) -> Result<Option<Duplex>, ThermoError> {
        for (name, seq, mask) in [("target", target, target_lna), ("probe", probe, probe_lna)] {
            if seq.len() != mask.len() {
                return Err(ThermoError::LnaMask(format!(
                    "the {name} has {} nucleotides and its mask {}",
                    seq.len(),
                    mask.len()
                )));
            }
        }
        let bottom: Vec<bool> = probe_lna.iter().rev().copied().collect();
        self.best_duplex_with(target, probe, Some((target_lna, &bottom)))
    }

    /// `lna`: the marks along `target` (5'->3') and along the probe read 3'->5'.
    fn best_duplex_with(
        &self,
        target: &[u8],
        probe: &[u8],
        lna: Option<(&[bool], &[bool])>,
    ) -> Result<Option<Duplex>, ThermoError> {
        let a = crate::encode(target)?;
        let mut b = crate::encode(probe)?;
        b.reverse();
        let (m, n) = (a.len(), b.len());
        if m == 0 || n == 0 {
            return Ok(None);
        }
        // LNA marks as bits, 0 without masks: target position i, probe position j (3'->5').
        let la = |i: usize| lna.is_some_and(|l| l.0[i]) as u8;
        let lb = |j: usize| lna.is_some_and(|l| l.1[j]) as u8;
        let nclass = if matches!(self.model.init, Init::ByTerminals { .. }) {
            2
        } else {
            1
        };
        let max_loop = self.model.spec.max_loop;
        let at = |i: usize, j: usize| i * n + j;
        let mut f = vec![INF; nclass * m * n];
        let mut back = vec![Back::Start; nclass * m * n];
        // Terminal mismatch looking right from (k, l), and left from (i, j).
        let mut tm_r = vec![INF; m * n];
        let mut tm_l = vec![INF; m * n];
        for i in 0..m {
            for j in 0..n {
                if !wc(a[i], b[j]) {
                    continue;
                }
                if i + 1 < m && j + 1 < n {
                    let mut acc = Acc::new(false);
                    self.mismatch_right(&mut acc, a[i], b[j], a[i + 1], b[j + 1]);
                    tm_r[at(i, j)] = self.cost(&acc);
                }
                if i > 0 && j > 0 {
                    let mut acc = Acc::new(false);
                    self.mismatch_left(&mut acc, a[i], b[j], a[i - 1], b[j - 1]);
                    tm_l[at(i, j)] = self.cost(&acc);
                }
            }
        }
        // Internal-loop initiation + asymmetry by (u1, u2).
        let w = max_loop + 1;
        let mut lc = vec![INF; w * w];
        for u1 in 1..=max_loop {
            for u2 in 1..=max_loop - u1 {
                if u1 == 1 && u2 == 1 {
                    continue;
                }
                let mut acc = Acc::new(false);
                let (p, _) = self.model.loop_init(&self.model.internal_loop, u1 + u2);
                acc.add(crate::TermKind::InternalLoop, &p, 0, false);
                let asym = u1.abs_diff(u2) as f64;
                acc.dg += self.model.asymmetry.dg * asym;
                acc.dh += self.model.asymmetry.dh * asym;
                lc[u1 * w + u2] = self.cost(&acc);
            }
        }
        let gt = |x: u8, y: u8| (x == 2 && y == 3) || (x == 3 && y == 2);
        let hybrid = self.model.spec.target == crate::Target::Rna;
        for i in 0..m {
            for j in 0..n {
                if !wc(a[i], b[j]) {
                    continue;
                }
                // Start a helix here.
                let mut acc = Acc::new(false);
                let x = if i > 0 { Some(a[i - 1]) } else { None };
                let y = if j > 0 { Some(b[j - 1]) } else { None };
                self.left_end(&mut acc, a[i], b[j], x, y);
                let start = self.cost(&acc) + self.init_left(a[i]);
                let class = if nclass == 2 && is_at(a[i]) { 1 } else { 0 };
                let cell = class * m * n + at(i, j);
                f[cell] = start;
                back[cell] = Back::Start;
                if i == 0 || j == 0 {
                    continue;
                }
                let tml = tm_l[at(i, j)];
                for c in 0..nclass {
                    let base = c * m * n;
                    let mut best = f[base + at(i, j)];
                    let mut from = back[base + at(i, j)];
                    let kmin = i.saturating_sub(max_loop + 1);
                    for k in (kmin..i).rev() {
                        let u1 = i - k - 1;
                        let lmin = (j + u1).saturating_sub(max_loop + 1);
                        for l in (lmin..j).rev() {
                            let u2 = j - l - 1;
                            let prev = f[base + at(k, l)];
                            if prev == INF {
                                continue;
                            }
                            let e = match (u1, u2) {
                                (0, 0) => {
                                    let mut acc = Acc::new(false);
                                    let bits = la(k) | la(i) << 1 | lb(l) << 2 | lb(j) << 3;
                                    self.stack_lna(&mut acc, a[k], a[i], b[l], b[j], bits);
                                    self.cost(&acc)
                                }
                                (1, 1) => {
                                    if wc(a[k + 1], b[l + 1]) {
                                        continue;
                                    }
                                    let mut acc = Acc::new(false);
                                    let bits = la(k)
                                        | la(k + 1) << 1
                                        | la(i) << 2
                                        | lb(l) << 3
                                        | lb(l + 1) << 4
                                        | lb(j) << 5;
                                    self.mismatch_lna(
                                        &mut acc,
                                        a[k],
                                        a[k + 1],
                                        a[i],
                                        b[l],
                                        b[l + 1],
                                        b[j],
                                        bits,
                                    );
                                    self.cost(&acc)
                                }
                                (u, 0) | (0, u) => {
                                    let bulged = if u2 == 0 {
                                        (a[k + 1], true)
                                    } else {
                                        (b[l + 1], false)
                                    };
                                    let mut acc = Acc::new(false);
                                    self.bulge(&mut acc, u, a[k], b[l], a[i], b[j], Some(bulged));
                                    self.cost(&acc)
                                }
                                (2, 2)
                                    if !hybrid
                                        && gt(a[k + 1], b[l + 1])
                                        && gt(a[k + 2], b[l + 2]) =>
                                {
                                    let mut acc = Acc::new(false);
                                    if !self.tandem_gt(
                                        &mut acc,
                                        a[k],
                                        a[k + 1],
                                        a[k + 2],
                                        a[i],
                                        b[l],
                                        b[l + 1],
                                        b[l + 2],
                                        b[j],
                                    ) {
                                        continue;
                                    }
                                    self.cost(&acc)
                                }
                                (u1, u2) => lc[u1 * w + u2] + tm_r[at(k, l)] + tml,
                            };
                            let v = prev + e;
                            if v < best {
                                best = v;
                                from = Back::From(k as u32, l as u32);
                            }
                        }
                    }
                    f[base + at(i, j)] = best;
                    back[base + at(i, j)] = from;
                }
            }
        }
        // Close the helix on the right.
        let mut best = (INF, 0usize, 0usize, 0usize);
        for c in 0..nclass {
            for i in 0..m {
                for j in 0..n {
                    let v = f[c * m * n + at(i, j)];
                    if v == INF {
                        continue;
                    }
                    let mut acc = Acc::new(false);
                    let x = if i + 1 < m { Some(a[i + 1]) } else { None };
                    let y = if j + 1 < n { Some(b[j + 1]) } else { None };
                    self.right_end(&mut acc, a[i], b[j], x, y);
                    let left_at = nclass == 2 && c == 1;
                    let total = v + self.cost(&acc) + self.init_right(left_at, a[i]);
                    if total < best.0 {
                        best = (total, c, i, j);
                    }
                }
            }
        }
        if best.0 == INF {
            return Ok(None);
        }
        // Trace back the pairs.
        let (_, c, mut i, mut j) = best;
        let mut pairs = vec![(i, j)];
        while let Back::From(k, l) = back[c * m * n + at(i, j)] {
            i = k as usize;
            j = l as usize;
            pairs.push((i, j));
        }
        pairs.reverse();
        let alignment = layout(&a, &b, &pairs);
        let (energy, lna) = match lna {
            None => (self.evaluate(&alignment)?, None),
            Some((top, bottom)) => {
                let columns = LnaColumns::along(&alignment, top, bottom)?;
                (self.evaluate_lna(&alignment, &columns)?, Some(columns))
            }
        };
        let (i0, j0) = pairs[0];
        let (i1, j1) = *pairs.last().unwrap();
        Ok(Some(Duplex {
            alignment,
            energy,
            target_span: (i0, i1 + 1),
            probe_span: (n - 1 - j1, n - j0),
            lna,
        }))
    }
}

/// Both strands in full around the chain of pairs. Unpaired stretches (the overhangs, each
/// loop) share columns as mismatches, with the bases next to the helix in one column, unless a
/// shared column would hold two complementary bases (it would read as a pair): then the two
/// stretches are laid out one after the other against gaps.
pub(crate) fn layout(a: &[u8], b: &[u8], pairs: &[(usize, usize)]) -> Alignment {
    let (mut top, mut bot) = (Vec::new(), Vec::new());
    // `x`, `y` in order; `right` aligns them to the right (the left overhang).
    fn stretch(top: &mut Vec<u8>, bot: &mut Vec<u8>, x: &[u8], y: &[u8], right: bool) {
        let w = x.len().max(y.len());
        let pad = |s: &[u8], c: usize| -> u8 {
            let off = if right { w - s.len() } else { 0 };
            if c >= off && c - off < s.len() {
                s[c - off]
            } else {
                GAP
            }
        };
        let shared = (0..w).all(|c| !wc(pad(x, c), pad(y, c)));
        if shared {
            for c in 0..w {
                top.push(pad(x, c));
                bot.push(pad(y, c));
            }
        } else {
            top.extend(x.iter().copied().chain(y.iter().map(|_| GAP)));
            bot.extend(x.iter().map(|_| GAP).chain(y.iter().copied()));
        }
    }
    let (i0, j0) = pairs[0];
    stretch(&mut top, &mut bot, &a[..i0], &b[..j0], true);
    let mut seg = Vec::new();
    for (p, &(i, j)) in pairs.iter().enumerate() {
        if p > 0 {
            let (k, l) = pairs[p - 1];
            seg.push((a[k + 1..i].to_vec(), b[l + 1..j].to_vec()));
        }
        seg.push((vec![a[i]], vec![b[j]]));
    }
    for (p, (x, y)) in seg.iter().enumerate() {
        if p % 2 == 0 {
            top.push(x[0]);
            bot.push(y[0]);
        } else {
            stretch(&mut top, &mut bot, x, y, false);
        }
    }
    let (i1, j1) = *pairs.last().unwrap();
    stretch(&mut top, &mut bot, &a[i1 + 1..], &b[j1 + 1..], false);
    Alignment { top, bottom: bot }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::{Bulge1, Conditions, DnaSet, HybridSet, Model, Spec};

    pub(crate) struct Lcg(pub u64);
    impl Lcg {
        pub fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
        pub fn seq(&mut self, n: usize, rna: bool) -> Vec<u8> {
            let alpha = if rna { b"ACGU" } else { b"ACGT" };
            (0..n).map(|_| alpha[(self.next() % 4) as usize]).collect()
        }
    }

    /// Every chain of pairs (i, j) increasing in both, with the loop rules of the search.
    fn chains(a: &[u8], b: &[u8], max_loop: usize) -> Vec<Vec<(usize, usize)>> {
        fn extend(
            a: &[u8],
            b: &[u8],
            max_loop: usize,
            cur: &mut Vec<(usize, usize)>,
            out: &mut Vec<Vec<(usize, usize)>>,
        ) {
            out.push(cur.clone());
            let (k, l) = *cur.last().unwrap();
            for i in k + 1..a.len() {
                for j in l + 1..b.len() {
                    let (u1, u2) = (i - k - 1, j - l - 1);
                    if !wc(a[i], b[j]) || u1 + u2 > max_loop {
                        continue;
                    }
                    if (u1, u2) == (1, 1) && wc(a[k + 1], b[l + 1]) {
                        continue;
                    }
                    cur.push((i, j));
                    extend(a, b, max_loop, cur, out);
                    cur.pop();
                }
            }
        }
        let mut out = vec![];
        for i in 0..a.len() {
            for j in 0..b.len() {
                if wc(a[i], b[j]) {
                    extend(a, b, max_loop, &mut vec![(i, j)], &mut out);
                }
            }
        }
        out
    }

    #[test]
    fn search_equals_exhaustive_enumeration() {
        let mut rng = Lcg(7);
        let specs = [
            Spec::dna(),
            Spec {
                dna: DnaSet::SantaLucia1998,
                bulge1: Bulge1::LoopRule,
                ..Spec::dna()
            },
            Spec::rna(),
            Spec {
                hybrid: HybridSet::Banerjee2020,
                ..Spec::rna()
            },
            Spec {
                max_loop: 4,
                ..Spec::dna()
            },
        ];
        let mut compared = 0;
        for spec in specs {
            let model = Model::new(spec);
            let rna = spec.target == crate::Target::Rna;
            for (temp, na) in [(37.0, 1.0), (60.0, 0.2), (25.0, 0.39)] {
                let eng = model
                    .at(Conditions {
                        temperature_c: temp,
                        monovalent_m: na,
                        ..Conditions::default()
                    })
                    .unwrap();
                for _ in 0..40 {
                    let m = 4 + (rng.next() % 5) as usize;
                    let n = 4 + (rng.next() % 5) as usize;
                    let t = rng.seq(m, rna);
                    let p = rng.seq(n, false);
                    if t == p {
                        continue;
                    }
                    let a = crate::encode(&t).unwrap();
                    let mut b = crate::encode(&p).unwrap();
                    b.reverse();
                    let mut best = f64::INFINITY;
                    for ch in chains(&a, &b, spec.max_loop) {
                        let e = eng.evaluate_dg(&layout(&a, &b, &ch)).unwrap();
                        best = best.min(e.dg);
                    }
                    match eng.best_duplex(&t, &p).unwrap() {
                        None => assert_eq!(best, f64::INFINITY),
                        Some(d) => {
                            compared += 1;
                            assert!(
                                (d.energy.dg - best).abs() < 1e-9,
                                "{spec:?} {temp} {na} {} {}: search {} vs enumeration {best}",
                                String::from_utf8_lossy(&t),
                                String::from_utf8_lossy(&p),
                                d.energy.dg
                            );
                        }
                    }
                }
            }
        }
        assert!(compared > 500, "{compared}");
    }

    #[test]
    fn search_with_lna_equals_exhaustive_enumeration() {
        // As above with LNA masks on one strand or both: the search ranks with the terms of
        // `evaluate_lna`. Dense masks, so that LNA doublets, mismatches inside three LNAs,
        // LNA.LNA pairs and LNAs in loops and at the ends all occur.
        let mut rng = Lcg(23);
        let specs = [
            Spec::dna(),
            Spec {
                dna: DnaSet::SantaLucia1998,
                bulge1: Bulge1::LoopRule,
                ..Spec::dna()
            },
            Spec::rna(),
            Spec {
                max_loop: 4,
                ..Spec::dna()
            },
        ];
        let (mut compared, mut lna_scored, mut mismatch_scored, mut moved) = (0, 0, 0, 0);
        for spec in specs {
            let model = Model::new(spec);
            let rna = spec.target == crate::Target::Rna;
            for (temp, na) in [(37.0, 1.0), (60.0, 0.2)] {
                let eng = model
                    .at(Conditions {
                        temperature_c: temp,
                        monovalent_m: na,
                        ..Conditions::default()
                    })
                    .unwrap();
                for round in 0..60 {
                    let m = 4 + (rng.next() % 5) as usize;
                    let n = 4 + (rng.next() % 5) as usize;
                    let t = rng.seq(m, rna);
                    let p = rng.seq(n, false);
                    if t == p {
                        continue;
                    }
                    // Both strands, the probe only, the target only.
                    let mut mask = |k: usize, on: bool| -> Vec<bool> {
                        (0..k).map(|_| on && rng.next() % 5 < 3).collect()
                    };
                    let tl = mask(m, round % 3 != 1);
                    let pl = mask(n, round % 3 != 2);
                    let a = crate::encode(&t).unwrap();
                    let mut b = crate::encode(&p).unwrap();
                    b.reverse();
                    let bl: Vec<bool> = pl.iter().rev().copied().collect();
                    let mut best = f64::INFINITY;
                    for ch in chains(&a, &b, spec.max_loop) {
                        let aln = layout(&a, &b, &ch);
                        let cols = LnaColumns::along(&aln, &tl, &bl).unwrap();
                        best = best.min(eng.evaluate_dg_lna(&aln, &cols).unwrap().dg);
                    }
                    match eng.best_duplex_lna(&t, &p, &tl, &pl).unwrap() {
                        None => assert_eq!(best, f64::INFINITY),
                        Some(d) => {
                            compared += 1;
                            assert!(
                                (d.energy.dg - best).abs() < 1e-9,
                                "{spec:?} {temp} {na} {} {} {tl:?} {pl:?}: search {} vs \
                                 enumeration {best}",
                                String::from_utf8_lossy(&t),
                                String::from_utf8_lossy(&p),
                                d.energy.dg
                            );
                            let sets: Vec<_> = d.energy.terms.iter().map(|t| t.set).collect();
                            lna_scored += sets.contains(&crate::LNA_NN_SET) as usize;
                            mismatch_scored += sets.contains(&crate::LNA_MISMATCH_SET) as usize;
                            let plain = eng.best_duplex(&t, &p).unwrap().unwrap();
                            moved += (plain.alignment != d.alignment) as usize;
                        }
                    }
                }
            }
        }
        assert!(compared > 350, "{compared}");
        // The LNA terms were in play, and they changed which duplex is the most stable.
        assert!(lna_scored > 100 && moved > 5, "{lna_scored} {moved}");
        eprintln!(
            "{compared} searches with masks: {lna_scored} best duplexes with an LNA doublet, \
             {mismatch_scored} with a mismatch inside three LNAs, {moved} differ from the DNA one"
        );
    }

    #[test]
    fn perfect_duplex_is_found_with_its_spans() {
        let model = Model::new(Spec::dna());
        let eng = model.at(Conditions::default()).unwrap();
        let probe = b"ACGTTGCAGGTACCATGGCAATCG";
        let site = crate::revcomp(probe).unwrap();
        let mut target = b"TTTTTTTT".to_vec();
        target.extend(&site);
        target.extend(b"AAAAAAA");
        let d = eng.best_duplex(&target, probe).unwrap().unwrap();
        assert_eq!(d.target_span, (8, 8 + probe.len()));
        assert_eq!(d.probe_span, (0, probe.len()));
        assert_eq!(d.energy.pairs, probe.len());
        let alone = eng.evaluate(&Alignment::perfect(probe).unwrap()).unwrap();
        // Dangles make the embedded site more stable than the bare duplex.
        assert!(d.energy.dg < alone.dg);
    }
}
