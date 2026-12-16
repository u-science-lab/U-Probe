//! DNA secondary structure of one strand without multibranch loops (`thermo.md` 5): helices
//! side by side in the exterior loop, each closed by a hairpin loop, with stacks, single and
//! tandem G.T mismatches, bulges and internal loops inside.
//!
//! - `c[i][j]`: the lowest energy of `i..=j` when (i, j) pair;
//! - `f[j]`: the lowest energy of the first `j` bases (exterior loop).
//!
//! A helix closed by (i, j) is the duplex of `s[i..]` (top, 5'->3') with `s[..=j]` read
//! 3'->5' (bottom), so the loop terms are those of [`crate::Engine::evaluate`].

use crate::energy::{Acc, Energy};
use crate::model::{Engine, Target};
use crate::{wc, ThermoError};

const INF: f64 = f64::INFINITY;
/// The fewest unpaired bases of a hairpin loop (SantaLucia & Hicks 2004 Table 4).
const MIN_HAIRPIN: usize = 3;

/// The minimum free energy structure of one DNA strand.
#[derive(Debug, Clone)]
pub struct Hairpin {
    /// Dot-bracket; all dots when no structure beats the open chain.
    pub structure: String,
    /// Energy of the structure (0 for the open chain), with its terms.
    pub energy: Energy,
}

#[inline]
fn is_at(a: u8) -> bool {
    a == 0 || a == 3
}

#[derive(Clone, Copy)]
enum CBack {
    Hairpin,
    Inner(u32, u32),
}

impl Engine<'_> {
    /// The hairpin loop closed by (i, j): initiation by length, triloop bonus and closing AT
    /// penalty (3 unpaired), tetraloop bonus (4), terminal mismatch (4 and more).
    fn hairpin_loop(&self, acc: &mut Acc, s: &[u8], i: usize, j: usize) {
        let m = self.model;
        let u = j - i - 1;
        let (p, extrapolated) = m.loop_init(&m.hairpin_loop, u);
        if extrapolated {
            acc.flags |= crate::Flags::LOOP_EXTRAPOLATED;
        }
        acc.add(crate::TermKind::HairpinLoop, &p, u, false);
        if u == 3 {
            if let Some(b) = m.triloop.get(&s[i..=j]) {
                acc.add(crate::TermKind::LoopBonus, b, u, false);
            }
            if is_at(s[i]) {
                acc.add(crate::TermKind::ClosingAt, &m.closing_at, 0, false);
            }
        } else {
            if u == 4 {
                if let Some(b) = m.tetraloop.get(&s[i..=j]) {
                    acc.add(crate::TermKind::LoopBonus, b, u, false);
                }
            }
            self.mismatch_right(acc, s[i], s[j], s[i + 1], s[j - 1]);
        }
    }

    /// The loop between the outer pair (i, j) and the inner pair (k, l); false when not
    /// allowed (a 1 x 1 loop of complementary bases).
    fn inner_loop(&self, acc: &mut Acc, s: &[u8], i: usize, j: usize, k: usize, l: usize) -> bool {
        let (u1, u2) = (k - i - 1, j - l - 1);
        let (a, c, b, d) = (s[i], s[j], s[k], s[l]);
        match (u1, u2) {
            (0, 0) => self.stack(acc, a, b, c, d),
            (1, 1) => {
                if wc(s[i + 1], s[j - 1]) {
                    return false;
                }
                self.mismatch(acc, a, s[i + 1], b, c, s[j - 1], d);
            }
            (2, 2) if self.tandem_gt(acc, a, s[i + 1], s[i + 2], b, c, s[j - 1], s[j - 2], d) => {}
            (u, 0) => self.bulge(acc, u, a, c, b, d, Some((s[i + 1], true))),
            (0, u) => self.bulge(acc, u, a, c, b, d, Some((s[j - 1], false))),
            (u1, u2) => self.internal(
                acc,
                u1,
                u2,
                a,
                c,
                s[i + 1],
                s[j - 1],
                s[k - 1],
                s[l + 1],
                b,
                d,
            ),
        }
        true
    }

    /// A helix (k, l) in the exterior loop: terminal AT penalty, dangling ends or terminal
    /// mismatch with the neighbours that exist.
    fn exterior_stem(&self, acc: &mut Acc, s: &[u8], k: usize, l: usize) {
        if is_at(s[k]) {
            acc.add(
                crate::TermKind::TerminalAt,
                &self.model.terminal_at,
                0,
                false,
            );
        }
        let x = if k > 0 { Some(s[k - 1]) } else { None };
        let y = s.get(l + 1).copied();
        self.left_end(acc, s[k], s[l], x, y);
    }

    /// The DNA minimum free energy structure of `seq` (5'->3') at the conditions, without
    /// multibranch loops. Salt: the SantaLucia term per stack; formamide is not applied
    /// (flagged).
    pub fn hairpin(&self, seq: &[u8]) -> Result<Hairpin, ThermoError> {
        if self.model.spec.target != Target::Dna {
            return Err(ThermoError::NotDna);
        }
        let s = crate::encode(seq)?;
        let n = s.len();
        let max_loop = self.model.spec.max_loop;
        let at = |i: usize, j: usize| i * n + j;
        let mut c = vec![INF; n * n];
        let mut cb = vec![CBack::Hairpin; n * n];
        for i in (0..n).rev() {
            for j in i + MIN_HAIRPIN + 1..n {
                if !wc(s[i], s[j]) {
                    continue;
                }
                let mut acc = Acc::new(false);
                self.hairpin_loop(&mut acc, &s, i, j);
                let mut best = self.cost(&acc);
                let mut from = CBack::Hairpin;
                for k in i + 1..=(i + max_loop + 1).min(j.saturating_sub(MIN_HAIRPIN + 2)) {
                    let u1 = k - i - 1;
                    let lmin = (k + MIN_HAIRPIN + 1).max((j - 1).saturating_sub(max_loop - u1));
                    for l in (lmin..j).rev() {
                        let inner = c[at(k, l)];
                        if inner == INF {
                            continue;
                        }
                        let mut acc = Acc::new(false);
                        if !self.inner_loop(&mut acc, &s, i, j, k, l) {
                            continue;
                        }
                        let v = inner + self.cost(&acc);
                        if v < best {
                            best = v;
                            from = CBack::Inner(k as u32, l as u32);
                        }
                    }
                }
                c[at(i, j)] = best;
                cb[at(i, j)] = from;
            }
        }
        // Exterior loop: f[j] over the first j bases; fb[j] = start of the helix ending at j-1.
        let mut f = vec![0.0; n + 1];
        let mut fb: Vec<Option<usize>> = vec![None; n + 1];
        for j in 0..n {
            f[j + 1] = f[j];
            for k in 0..j.saturating_sub(MIN_HAIRPIN) {
                let v = c[at(k, j)];
                if v == INF {
                    continue;
                }
                let mut acc = Acc::new(false);
                self.exterior_stem(&mut acc, &s, k, j);
                let e = f[k] + v + self.cost(&acc);
                if e < f[j + 1] {
                    f[j + 1] = e;
                    fb[j + 1] = Some(k);
                }
            }
        }
        // Trace back.
        let mut pairs = vec![None; n];
        let mut j = n;
        while j > 0 {
            match fb[j] {
                None => j -= 1,
                Some(k) => {
                    let (mut i, mut l) = (k, j - 1);
                    loop {
                        pairs[i] = Some(l);
                        pairs[l] = Some(i);
                        match cb[at(i, l)] {
                            CBack::Hairpin => break,
                            CBack::Inner(k2, l2) => {
                                i = k2 as usize;
                                l = l2 as usize;
                            }
                        }
                    }
                    j = k;
                }
            }
        }
        let structure: String = (0..n)
            .map(|i| match pairs[i] {
                None => '.',
                Some(p) if p > i => '(',
                Some(_) => ')',
            })
            .collect();
        let energy = self.eval_structure(seq, &structure)?;
        Ok(Hairpin { structure, energy })
    }

    /// The energy of a given dot-bracket structure of one DNA strand (no multibranch loops),
    /// with its terms.
    pub fn eval_structure(&self, seq: &[u8], structure: &str) -> Result<Energy, ThermoError> {
        if self.model.spec.target != Target::Dna {
            return Err(ThermoError::NotDna);
        }
        let s = crate::encode(seq)?;
        let n = s.len();
        let bad = |m: &str| Err(ThermoError::BadConditions(format!("structure: {m}")));
        if structure.len() != n {
            return bad("length differs from the sequence");
        }
        let mut pt = vec![usize::MAX; n];
        let mut stack = vec![];
        for (i, ch) in structure.bytes().enumerate() {
            match ch {
                b'(' => stack.push(i),
                b')' => {
                    let Some(o) = stack.pop() else {
                        return bad("unbalanced");
                    };
                    if !wc(s[o], s[i]) {
                        return bad("a pair is not Watson-Crick");
                    }
                    pt[o] = i;
                    pt[i] = o;
                }
                b'.' => {}
                _ => return bad("only ( ) ."),
            }
        }
        if !stack.is_empty() {
            return bad("unbalanced");
        }
        let mut acc = Acc::new(true);
        let (mut pairs, mut gc) = (0usize, 0usize);
        let mut i = 0;
        while i < n {
            let l = pt[i];
            if l == usize::MAX {
                i += 1;
                continue;
            }
            self.exterior_stem(&mut acc, &s, i, l);
            let (mut p, mut q) = (i, l);
            loop {
                pairs += 1;
                if s[p] == 1 || s[p] == 2 {
                    gc += 1;
                }
                // The next pair inside (p, q), if any, and no second branch.
                let inner: Vec<usize> = (p + 1..q).filter(|&x| pt[x] != usize::MAX).collect();
                if inner.is_empty() {
                    if q - p - 1 < MIN_HAIRPIN {
                        return bad("hairpin loop shorter than 3");
                    }
                    self.hairpin_loop(&mut acc, &s, p, q);
                    break;
                }
                let (k, l2) = (inner[0], pt[inner[0]]);
                if inner.iter().any(|&x| x > l2 && x < q) || l2 < k {
                    return bad("multibranch loops are not in the model");
                }
                if (k - p - 1) + (q - l2 - 1) > self.model.spec.max_loop {
                    return bad("loop longer than max_loop");
                }
                if !self.inner_loop(&mut acc, &s, p, q, k, l2) {
                    return bad("complementary bases unpaired as a single mismatch");
                }
                p = k;
                q = l2;
            }
            i = l + 1;
        }
        let salt = crate::conditions::SaltInput {
            stacks: acc.stacks,
            pairs: pairs as f64,
            fgc: if pairs > 0 {
                gc as f64 / pairs as f64
            } else {
                0.0
            },
            nbp: pairs as f64,
        };
        Ok(self.finish(acc, salt, false, false))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::tests::Lcg;
    use crate::{Conditions, Model, Spec};

    /// Every structure without multibranch loops, as pair lists.
    fn structures(s: &[u8], max_loop: usize) -> Vec<Vec<(usize, usize)>> {
        let n = s.len();
        // Helices starting with (i, j), inner pairs included.
        fn helices(s: &[u8], i: usize, j: usize, max_loop: usize) -> Vec<Vec<(usize, usize)>> {
            let mut out = vec![vec![(i, j)]];
            for k in i + 1..j {
                for l in k + MIN_HAIRPIN + 1..j {
                    let (u1, u2) = (k - i - 1, j - l - 1);
                    if !wc(s[k], s[l]) || u1 + u2 > max_loop {
                        continue;
                    }
                    if (u1, u2) == (1, 1) && wc(s[i + 1], s[j - 1]) {
                        continue;
                    }
                    for mut h in helices(s, k, l, max_loop) {
                        h.insert(0, (i, j));
                        out.push(h);
                    }
                }
            }
            out
        }
        fn exterior(
            s: &[u8],
            pos: usize,
            max_loop: usize,
            cur: &mut Vec<(usize, usize)>,
            out: &mut Vec<Vec<(usize, usize)>>,
        ) {
            if pos >= s.len() {
                out.push(cur.clone());
                return;
            }
            exterior(s, pos + 1, max_loop, cur, out);
            for j in pos + MIN_HAIRPIN + 1..s.len() {
                if !wc(s[pos], s[j]) {
                    continue;
                }
                for h in helices(s, pos, j, max_loop) {
                    let len = cur.len();
                    cur.extend(h);
                    exterior(s, j + 1, max_loop, cur, out);
                    cur.truncate(len);
                }
            }
        }
        let mut out = vec![];
        exterior(s, 0, max_loop, &mut vec![], &mut out);
        let _ = n;
        out
    }

    #[test]
    fn search_equals_exhaustive_enumeration() {
        let mut rng = Lcg(11);
        let model = Model::new(Spec {
            max_loop: 6,
            ..Spec::dna()
        });
        let mut structured = 0;
        for (temp, na) in [(37.0, 1.0), (55.0, 0.3)] {
            let eng = model
                .at(Conditions {
                    temperature_c: temp,
                    monovalent_m: na,
                    ..Conditions::default()
                })
                .unwrap();
            for _ in 0..60 {
                let n = 8 + (rng.next() % 9) as usize;
                // Palindromic halves make structures likely.
                let mut seq = rng.seq(n / 2, false);
                let lp = 3 + (rng.next() % 3) as usize;
                let loop_: Vec<u8> = rng.seq(lp, false);
                let back = crate::revcomp(&seq).unwrap();
                seq.extend(loop_);
                seq.extend(back);
                if rng.next().is_multiple_of(3) {
                    let i = (rng.next() as usize) % seq.len();
                    seq[i] = b"ACGT"[(rng.next() % 4) as usize];
                }
                let s = crate::encode(&seq).unwrap();
                let mut best = 0.0f64;
                for st in structures(&s, 6) {
                    let mut db = vec![b'.'; s.len()];
                    for (i, j) in st {
                        db[i] = b'(';
                        db[j] = b')';
                    }
                    let e = eng
                        .eval_structure(&seq, std::str::from_utf8(&db).unwrap())
                        .unwrap();
                    best = best.min(e.dg);
                }
                let h = eng.hairpin(&seq).unwrap();
                if h.structure.contains('(') {
                    structured += 1;
                }
                assert!(
                    (h.energy.dg - best).abs() < 1e-9,
                    "{} {temp}: search {} {} vs enumeration {best}",
                    String::from_utf8_lossy(&seq),
                    h.structure,
                    h.energy.dg
                );
            }
        }
        assert!(structured > 20, "{structured}");
    }
}
