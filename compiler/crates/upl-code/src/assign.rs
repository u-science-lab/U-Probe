//! Genes to code words, and blanks (`spec/encoding.md` 4.3).
//!
//! **Balance objective.** With expression `e_g` of gene `g` (any non-negative unit: counts,
//! TPM, a sample's mean), the load of slot `s` is `L_s = sum of e_g over the genes whose word
//! has s`. The assignment minimises `sum_s L_s^2`. Every word has the same number of slots
//! (weight `w` for binary codes, rounds for pseudocolour codes), so `sum_s L_s = w * sum_g e_g`
//! is fixed and minimising `sum L_s^2` is minimising the variance of the slot loads: every bit
//! (or round and colour) gets as nearly as possible the same expected signal.
//!
//! **Algorithm** (deterministic, no seed): genes by decreasing expression (ties: declaration
//! order) take, one at a time, the free word whose slots have the smallest current summed load
//! (ties: the first word in code order). Then pair swaps, gene with gene and gene with free word,
//! are applied while one lowers the objective by more than 1e-9 of its value, in a fixed scan
//! order, for at most 100 passes. The result is a local optimum of the objective, not a
//! global one; `Assignment::objective` reports its value.
//!
//! Without expression the genes take words in declaration order (gene `i` -> word `i`). `Seeded`
//! shuffles the words with SplitMix64 (Fisher-Yates from the last word down) and then assigns in
//! declaration order: the stand-in for a paper whose assignment was random and is not given.
//! Assignment ignores probe counts (decision 2026-12-16); `check::under_probed` flags genes
//! with too few probes after the design.

use crate::code::Code;
use crate::rng::SplitMix64;

/// How genes are matched to words.
#[derive(Debug, Clone, Copy)]
pub enum Order<'a> {
    /// Gene `i` takes word `i`.
    Declaration,
    /// Balanced by these expression values, one per gene in declaration order.
    Expression(&'a [f64]),
    /// Words shuffled by this seed, then in declaration order.
    Seeded(u64),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Assignment {
    /// Word index of each gene, in declaration order.
    pub word_of_gene: Vec<usize>,
    /// The words no gene has, in code order: the blanks before `select_blanks`.
    pub unused: Vec<usize>,
    /// `sum_s L_s^2` for `Order::Expression`, else `None`.
    pub objective: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum AssignError {
    /// More genes than words.
    TooFewWords { genes: usize, words: usize },
    /// The expression list does not have one value per gene.
    ExpressionLength { genes: usize, values: usize },
    /// An expression value is negative or not finite.
    Expression { gene: usize, value: f64 },
}

impl std::fmt::Display for AssignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            AssignError::TooFewWords { genes, words } => write!(
                f,
                "{genes} genes but the code has {words} words; use more bits, a higher weight or a smaller distance"
            ),
            AssignError::ExpressionLength { genes, values } => {
                write!(f, "{values} expression values for {genes} genes")
            }
            AssignError::Expression { gene, value } => write!(
                f,
                "expression of gene {} is {value}: values must be finite and not negative",
                gene + 1
            ),
        }
    }
}

impl std::error::Error for AssignError {}

/// Assign `genes` genes to words of `code`.
pub fn assign(code: &Code, genes: usize, order: Order<'_>) -> Result<Assignment, AssignError> {
    let words = code.len();
    if genes > words {
        return Err(AssignError::TooFewWords { genes, words });
    }
    let word_of_gene: Vec<usize>;
    let mut objective = None;
    match order {
        Order::Declaration => word_of_gene = (0..genes).collect(),
        Order::Seeded(seed) => {
            let mut perm: Vec<usize> = (0..words).collect();
            SplitMix64::new(seed).shuffle(&mut perm);
            word_of_gene = perm[..genes].to_vec();
        }
        Order::Expression(e) => {
            if e.len() != genes {
                return Err(AssignError::ExpressionLength {
                    genes,
                    values: e.len(),
                });
            }
            if let Some((gene, &value)) = e
                .iter()
                .enumerate()
                .find(|(_, v)| !v.is_finite() || **v < 0.0)
            {
                return Err(AssignError::Expression { gene, value });
            }
            word_of_gene = balanced(code, e);
            objective = Some(sum_squares(&loads(code, &word_of_gene, e)));
        }
    }
    let mut used = vec![false; words];
    for &w in &word_of_gene {
        used[w] = true;
    }
    let unused = (0..words).filter(|&w| !used[w]).collect();
    Ok(Assignment {
        word_of_gene,
        unused,
        objective,
    })
}

fn loads(code: &Code, word_of_gene: &[usize], e: &[f64]) -> Vec<f64> {
    let mut l = vec![0.0; code.slots()];
    for (g, &w) in word_of_gene.iter().enumerate() {
        for &s in &code.words[w] {
            l[s as usize] += e[g];
        }
    }
    l
}

fn sum_squares(l: &[f64]) -> f64 {
    l.iter().map(|x| x * x).sum()
}

fn balanced(code: &Code, e: &[f64]) -> Vec<usize> {
    let genes = e.len();
    let mut order: Vec<usize> = (0..genes).collect();
    order.sort_by(|&a, &b| e[b].total_cmp(&e[a]).then(a.cmp(&b)));
    let mut load = vec![0.0f64; code.slots()];
    let mut owner: Vec<Option<usize>> = vec![None; code.len()];
    let mut word_of_gene = vec![usize::MAX; genes];
    for &g in &order {
        let mut best: Option<(f64, usize)> = None;
        for (w, o) in owner.iter().enumerate() {
            if o.is_some() {
                continue;
            }
            let s: f64 = code.words[w].iter().map(|&s| load[s as usize]).sum();
            if best.is_none_or(|(b, _)| s < b) {
                best = Some((s, w));
            }
        }
        let (_, w) = best.expect("at least as many words as genes");
        owner[w] = Some(g);
        word_of_gene[g] = w;
        for &s in &code.words[w] {
            load[s as usize] += e[g];
        }
    }
    // Pair swaps. Moving expression x off slots A and onto slots B (and y the other way)
    // changes sum L^2 by the sum over the affected slots; computed directly on a copy.
    let delta = |load: &[f64], a: &[u32], b: &[u32], x: f64, y: f64| -> f64 {
        // Gene with x moves a -> b; gene with y (0 for a free word) moves b -> a.
        let mut changed: Vec<(u32, f64)> = Vec::new();
        let mut add = |s: u32, v: f64| {
            if let Some(c) = changed.iter_mut().find(|c| c.0 == s) {
                c.1 += v;
            } else {
                changed.push((s, v));
            }
        };
        for &s in a {
            add(s, y - x);
        }
        for &s in b {
            add(s, x - y);
        }
        changed
            .iter()
            .map(|&(s, d)| {
                let l = load[s as usize];
                (l + d) * (l + d) - l * l
            })
            .sum()
    };
    for _ in 0..100 {
        let mut improved = false;
        for g in 0..genes {
            for w in 0..code.len() {
                let a = word_of_gene[g];
                if w == a {
                    continue;
                }
                let other = owner[w];
                let y = other.map_or(0.0, |h| e[h]);
                let d = delta(&load, &code.words[a], &code.words[w], e[g], y);
                let total = sum_squares(&load);
                if d < -1e-9 * total.max(1.0) {
                    for &s in &code.words[a] {
                        load[s as usize] += y - e[g];
                    }
                    for &s in &code.words[w] {
                        load[s as usize] += e[g] - y;
                    }
                    owner[a] = other;
                    owner[w] = Some(g);
                    word_of_gene[g] = w;
                    if let Some(h) = other {
                        word_of_gene[h] = a;
                    }
                    improved = true;
                }
            }
        }
        if !improved {
            break;
        }
    }
    word_of_gene
}

/// Choose `count` blanks among the unused words (all of them when `count` is `None` or not
/// smaller): each pick is the unused word whose slots are used least so far by the gene words
/// and the blanks already picked (ties: code order), so that every slot appears in about the
/// same number of words of the final codebook. Returned in code order.
pub fn select_blanks(code: &Code, assignment: &Assignment, count: Option<usize>) -> Vec<usize> {
    let pool = &assignment.unused;
    let count = count.unwrap_or(pool.len()).min(pool.len());
    if count == pool.len() {
        return pool.clone();
    }
    let mut use_count = vec![0u64; code.slots()];
    for &w in &assignment.word_of_gene {
        for &s in &code.words[w] {
            use_count[s as usize] += 1;
        }
    }
    let mut taken = vec![false; pool.len()];
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let (i, _) = pool
            .iter()
            .enumerate()
            .filter(|(i, _)| !taken[*i])
            .min_by_key(|(i, &w)| {
                (
                    code.words[w]
                        .iter()
                        .map(|&s| use_count[s as usize])
                        .sum::<u64>(),
                    *i,
                )
            })
            .expect("count <= pool");
        taken[i] = true;
        for &s in &code.words[pool[i]] {
            use_count[s as usize] += 1;
        }
        out.push(pool[i]);
    }
    out.sort_unstable();
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary::{constant_weight, Search};
    use crate::check::slot_loads;

    fn mhd4() -> Code {
        constant_weight(16, 4, 4, Search::default()).unwrap().code
    }

    /// Log-normal-like expression without a random crate: a deterministic spread over four
    /// orders of magnitude.
    fn expression(n: usize) -> Vec<f64> {
        (0..n)
            .map(|i| 10f64.powf(((i * 37) % 101) as f64 / 25.0))
            .collect()
    }

    fn cv(l: &[f64]) -> f64 {
        let m = l.iter().sum::<f64>() / l.len() as f64;
        (l.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / l.len() as f64).sqrt() / m
    }

    #[test]
    fn declaration_order() {
        let c = mhd4();
        let a = assign(&c, 3, Order::Declaration).unwrap();
        assert_eq!(a.word_of_gene, vec![0, 1, 2]);
        assert_eq!(a.unused.len(), 137);
        assert_eq!(a.objective, None);
    }

    #[test]
    fn too_many_genes() {
        let c = mhd4();
        assert_eq!(
            assign(&c, 141, Order::Declaration),
            Err(AssignError::TooFewWords {
                genes: 141,
                words: 140
            })
        );
    }

    #[test]
    fn bad_expression() {
        let c = mhd4();
        assert!(assign(&c, 2, Order::Expression(&[1.0])).is_err());
        assert!(assign(&c, 2, Order::Expression(&[1.0, f64::NAN])).is_err());
        assert!(assign(&c, 2, Order::Expression(&[1.0, -1.0])).is_err());
    }

    #[test]
    fn balanced_beats_declaration_order() {
        let c = mhd4();
        let e = expression(130);
        let bal = assign(&c, 130, Order::Expression(&e)).unwrap();
        let dec = assign(&c, 130, Order::Declaration).unwrap();
        let lb = slot_loads(&c, &bal.word_of_gene, &e);
        let ld = slot_loads(&c, &dec.word_of_gene, &e);
        assert!(cv(&lb) < cv(&ld), "{} vs {}", cv(&lb), cv(&ld));
        assert!(cv(&lb) < 0.05, "cv {}", cv(&lb));
        // Words are distinct.
        let mut w = bal.word_of_gene.clone();
        w.sort_unstable();
        w.dedup();
        assert_eq!(w.len(), 130);
        assert_eq!(bal.unused.len(), 10);
        // Deterministic.
        assert_eq!(assign(&c, 130, Order::Expression(&e)).unwrap(), bal);
    }

    /// Properties over many shapes: distinct words, loads summing to weight x total
    /// expression, the swap pass never worse than the greedy start, blanks = the rest.
    #[test]
    fn properties() {
        use crate::pseudocolour::pseudocolour;
        let codes = vec![
            mhd4(),
            constant_weight(12, 4, 4, Search::default()).unwrap().code,
            constant_weight(10, 3, 2, Search::default()).unwrap().code,
            pseudocolour(3, 5, true).unwrap(),
        ];
        for c in &codes {
            let per_word = c.words[0].len() as f64;
            for genes in [1, c.len() / 3, c.len() - 1, c.len()] {
                let e: Vec<f64> = expression(genes + 7)[7..].to_vec();
                for order in [
                    Order::Declaration,
                    Order::Seeded(genes as u64),
                    Order::Expression(&e),
                ] {
                    let a = assign(c, genes, order).unwrap();
                    let mut w = a.word_of_gene.clone();
                    w.sort_unstable();
                    w.dedup();
                    assert_eq!(w.len(), genes);
                    assert_eq!(a.unused.len(), c.len() - genes);
                    assert!(a.unused.iter().all(|u| !a.word_of_gene.contains(u)));
                    let l = slot_loads(c, &a.word_of_gene, &e);
                    let total: f64 = l.iter().sum();
                    let want = per_word * e.iter().sum::<f64>();
                    assert!((total - want).abs() <= 1e-9 * want.max(1.0));
                }
                let bal = assign(c, genes, Order::Expression(&e)).unwrap();
                let dec = assign(c, genes, Order::Declaration).unwrap();
                let ss = |w: &[usize]| sum_squares(&slot_loads(c, w, &e));
                if genes > 1 {
                    assert!(ss(&bal.word_of_gene) <= ss(&dec.word_of_gene) * (1.0 + 1e-12));
                }
            }
        }
    }

    #[test]
    fn seeded_is_reproducible() {
        let c = mhd4();
        let a = assign(&c, 20, Order::Seeded(7)).unwrap();
        let b = assign(&c, 20, Order::Seeded(7)).unwrap();
        let d = assign(&c, 20, Order::Seeded(8)).unwrap();
        assert_eq!(a, b);
        assert_ne!(a.word_of_gene, d.word_of_gene);
    }

    #[test]
    fn blanks_even_out_the_bits() {
        let c = mhd4();
        let a = assign(&c, 100, Order::Declaration).unwrap();
        assert_eq!(select_blanks(&c, &a, None).len(), 40);
        let b = select_blanks(&c, &a, Some(10));
        assert_eq!(b.len(), 10);
        assert!(b.iter().all(|w| a.unused.contains(w)));
        let mut per_bit = [0i64; 16];
        for &w in a.word_of_gene.iter().chain(&b) {
            for &s in &c.words[w] {
                per_bit[s as usize] += 1;
            }
        }
        let (lo, hi) = (per_bit.iter().min().unwrap(), per_bit.iter().max().unwrap());
        // Declaration order alone leaves bit loads uneven; the blanks pull them together.
        let mut genes_only = [0i64; 16];
        for &w in &a.word_of_gene {
            for &s in &c.words[w] {
                genes_only[s as usize] += 1;
            }
        }
        let spread0 = genes_only.iter().max().unwrap() - genes_only.iter().min().unwrap();
        assert!(hi - lo <= spread0, "{lo}..{hi} vs {spread0}");
    }
}
