//! Constant-weight binary codes with a minimum Hamming distance (`spec/encoding.md` 4.1).
//!
//! `constant_weight(n, w, d)` returns a code of length `n`, weight `w`, in which any two words
//! differ in at least `d` bits (an odd `d` counts as `d + 1`: constant-weight words are at even
//! distances). It tries the following and keeps the largest (ties: the earlier one):
//!
//! 1. `d <= 2`: every weight-`w` word (optimal: `C(n, w)`). `d > 2w`: one word.
//! 2. The **lexicode**: the weight-`w` words in lexicographic order of their on-bits, each kept
//!    when it is at distance >= `d` from every word kept so far. For `n = 16, w = 4, d = 4` it is
//!    the set of weight-4 words of the extended Hamming code [16, 11, 4], 140 words: the MHD4
//!    code of MERFISH (Chen et al. 2015), a Steiner quadruple system, optimal.
//! 3. `d = 4`, the **syndrome classes**: label bit `i` with `i` as an element of `GF(2)^m`
//!    (`2^m >= n`); words whose labels XOR to the same syndrome are at distance >= 4 (two words
//!    at distance 2 differ by one label, so their syndromes differ). The largest class, then
//!    extended greedily.
//! 4. `d = 4`, the **sum classes** (Graham and Sloane 1980): words whose on-bit positions sum
//!    to the same residue modulo `n`; at least `C(n, w) / n` words. The largest class, extended
//!    greedily.
//! 5. When there are at most [`Search::exact_limit`] candidate words, an **exact** maximum-clique
//!    search (branch and bound with a greedy-colouring bound, Tomita and Seki 2003) starting from
//!    the best code so far, within [`Search::node_budget`] nodes.
//!
//! The result is optimal when the exact search finished, or when its size reaches the Johnson
//! bound ([`johnson_bound`]). Every code is verified before it is returned.

use crate::code::{Code, Kind};

/// Limits of the exact search.
#[derive(Debug, Clone, Copy)]
pub struct Search {
    /// Largest number of candidate words (`C(n, w)`) for which the exact search runs.
    pub exact_limit: usize,
    /// Branch-and-bound nodes before the exact search gives up (the best code found is kept).
    pub node_budget: u64,
}

impl Default for Search {
    fn default() -> Self {
        Search {
            exact_limit: 256,
            node_budget: 1_000_000,
        }
    }
}

/// Which construction gave the code.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Construction {
    AllWords,
    Syndrome {
        syndrome: u32,
    },
    SumMod {
        residue: u32,
    },
    Lexicode,
    Exact,
    /// `d > 2w`: one word.
    Single,
    /// A code of the standard library (`stdlib/encoding/codes.tsv`): `row` is its row, 0-based.
    Shipped {
        row: u32,
    },
}

/// The shipped codes, compiled in (`spec/encoding.md` 4.1).
pub const SHIPPED_CODES_TSV: &str = include_str!("../../../stdlib/encoding/codes.tsv");

/// A code of the shipped table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ShippedCode {
    pub bits: u32,
    pub weight: u32,
    pub distance: u32,
    pub source: String,
    /// Sorted 0-based on-bits of each word.
    pub words: Vec<Vec<u32>>,
}

/// Parses a table of shipped codes (the format of `codes.tsv`); every code is verified.
pub fn parse_shipped(text: &str) -> Result<Vec<ShippedCode>, String> {
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.starts_with('#') && !l.trim().is_empty());
    let (_, header) = lines.next().ok_or("empty table")?;
    if header != "bits\tweight\tdistance\tsource\twords" {
        return Err(format!("unexpected header: {header}"));
    }
    let mut out = Vec::new();
    for (i, l) in lines {
        let line = i + 1;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 5 {
            return Err(format!("line {line}: {} fields, expected 5", f.len()));
        }
        let num = |s: &str| {
            s.trim()
                .parse::<u32>()
                .map_err(|_| format!("line {line}: `{s}` is not a number"))
        };
        let (bits, weight, distance) = (num(f[0])?, num(f[1])?, num(f[2])?);
        if !(1..=64).contains(&bits) || !(1..=bits).contains(&weight) || distance == 0 {
            return Err(format!("line {line}: invalid binary shape"));
        }
        if f[3].trim().is_empty() {
            return Err(format!("line {line}: no source"));
        }
        let mut words = Vec::new();
        for w in f[4].split(';') {
            let mut slots = Vec::new();
            for b in w.split(',') {
                let b = num(b)?;
                if b == 0 || b > bits {
                    return Err(format!("line {line}: bit {b} outside 1..{bits}"));
                }
                slots.push(b - 1);
            }
            slots.sort_unstable();
            if slots.windows(2).any(|pair| pair[0] == pair[1]) {
                return Err(format!("line {line}: repeated bit"));
            }
            if slots.len() != weight as usize {
                return Err(format!(
                    "line {line}: a word of weight {}, expected {weight}",
                    slots.len()
                ));
            }
            words.push(slots);
        }
        // The largest rows have thousands of words. Check every pair with
        // one XOR and popcount instead of walking two slot lists per pair.
        let masks: Vec<u64> = words
            .iter()
            .map(|word| word.iter().fold(0, |mask, bit| mask | (1_u64 << bit)))
            .collect();
        for (a, &mask) in masks.iter().enumerate() {
            for (b, &other) in masks[..a].iter().enumerate() {
                let got = dist(mask, other);
                if got < distance {
                    return Err(format!(
                        "line {line}: words {} and {} are at distance {got} < {distance}",
                        b + 1,
                        a + 1
                    ));
                }
            }
        }
        out.push(ShippedCode {
            bits,
            weight,
            distance,
            source: f[3].trim().to_string(),
            words,
        });
    }
    Ok(out)
}

/// The compiled-in shipped codes.
pub fn shipped_codes() -> &'static [ShippedCode] {
    static CODES: std::sync::OnceLock<Vec<ShippedCode>> = std::sync::OnceLock::new();
    CODES.get_or_init(|| parse_shipped(SHIPPED_CODES_TSV).expect("the shipped code table parses"))
}

/// The largest shipped code of this shape, with its row, if any.
pub fn shipped(bits: u32, weight: u32, distance: u32) -> Option<(usize, &'static ShippedCode)> {
    shipped_in(shipped_codes(), bits, weight, distance)
}

fn shipped_in(
    table: &[ShippedCode],
    bits: u32,
    weight: u32,
    distance: u32,
) -> Option<(usize, &ShippedCode)> {
    table
        .iter()
        .enumerate()
        .filter(|(_, c)| c.bits == bits && c.weight == weight && c.distance == distance)
        .max_by_key(|(i, c)| (c.words.len(), std::cmp::Reverse(*i)))
}

/// [`constant_weight`], or the shipped code of the same shape when it has more words
/// (`spec/encoding.md` 4.1): what `binary(...)` of a protocol uses.
pub fn best_constant_weight(
    bits: u32,
    weight: u32,
    distance: u32,
    search: Search,
) -> Result<BinaryCode, BinaryError> {
    Ok(prefer_shipped(
        constant_weight(bits, weight, distance, search)?,
        shipped(bits, weight, distance),
    ))
}

fn prefer_shipped(built: BinaryCode, shipped: Option<(usize, &ShippedCode)>) -> BinaryCode {
    match shipped {
        Some((row, s)) if s.words.len() > built.code.len() => BinaryCode {
            optimal: s.words.len() as u64 >= built.upper_bound,
            upper_bound: built.upper_bound,
            construction: Construction::Shipped { row: row as u32 },
            code: Code {
                kind: built.code.kind,
                words: s.words.clone(),
                distance: built.code.distance,
            },
        },
        _ => built,
    }
}

/// A constant-weight code and how it was built.
#[derive(Debug, Clone)]
pub struct BinaryCode {
    pub code: Code,
    pub construction: Construction,
    /// The size is proven maximal: `A(n, d, w)`.
    pub optimal: bool,
    /// The Johnson upper bound on `A(n, d, w)`.
    pub upper_bound: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinaryError {
    /// `n` must be 1..=64 and `w` 1..=n.
    Shape { bits: u32, weight: u32 },
    /// The distance must be at least 1.
    Distance,
    /// More than 2^22 candidate words: the code would not fit a codebook.
    TooLarge { candidates: u64 },
}

impl std::fmt::Display for BinaryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BinaryError::Shape { bits, weight } => write!(
                f,
                "a constant-weight code needs 1 to 64 bits and a weight from 1 to the bits; got {bits} bits, weight {weight}"
            ),
            BinaryError::Distance => write!(f, "the minimum distance must be at least 1"),
            BinaryError::TooLarge { candidates } => write!(
                f,
                "{candidates} candidate words: more than 4194304 (2^22); use fewer bits or a smaller weight"
            ),
        }
    }
}

impl std::error::Error for BinaryError {}

/// Binomial coefficient, saturating.
pub fn binomial(n: u64, k: u64) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut r: u128 = 1;
    for i in 0..k {
        r = r * (n - i) as u128 / (i + 1) as u128;
        if r > u64::MAX as u128 {
            return u64::MAX;
        }
    }
    r as u64
}

/// The Johnson bound `A(n, d, w) <= floor(n / w * A(n - 1, d, w - 1))`, with `A(n, d, w) =
/// A(n, d, n - w)`, `A(n, d, w) = 1` for `d > 2w` and `A(n, d, w) = C(n, w)` for `d <= 2`.
/// Distances between constant-weight words are even, so an odd `d` counts as `d + 1`.
pub fn johnson_bound(n: u32, d: u32, w: u32) -> u64 {
    let d = d + d % 2;
    let w = w.min(n - w.min(n));
    if d <= 2 {
        return binomial(n as u64, w as u64);
    }
    if d > 2 * w {
        return 1;
    }
    let inner = johnson_bound(n - 1, d, w - 1);
    ((n as u128 * inner as u128) / w as u128).min(u64::MAX as u128) as u64
}

/// Every weight-`w` mask of `n` bits, in lexicographic order of the on-bit lists
/// (`{0,1,2,3}`, `{0,1,2,4}`, ...).
fn all_words(n: u32, w: u32) -> Vec<u64> {
    let mut out = Vec::with_capacity(binomial(n as u64, w as u64) as usize);
    let mut idx: Vec<u32> = (0..w).collect();
    loop {
        out.push(idx.iter().fold(0u64, |m, &b| m | (1u64 << b)));
        // Next combination in lexicographic order.
        let mut i = w as usize;
        loop {
            if i == 0 {
                return out;
            }
            i -= 1;
            if idx[i] < n - w + i as u32 {
                break;
            }
        }
        idx[i] += 1;
        for j in i + 1..w as usize {
            idx[j] = idx[j - 1] + 1;
        }
    }
}

fn dist(a: u64, b: u64) -> u32 {
    (a ^ b).count_ones()
}

fn lexicode(cands: &[u64], d: u32) -> Vec<usize> {
    let mut kept: Vec<usize> = Vec::new();
    for (i, &c) in cands.iter().enumerate() {
        if kept.iter().all(|&k| dist(cands[k], c) >= d) {
            kept.push(i);
        }
    }
    kept
}

/// The largest syndrome class (`d = 4`); ties go to the smaller syndrome.
fn syndrome_classes(cands: &[u64], n: u32) -> (u32, Vec<usize>) {
    let m = 32 - (n.max(2) - 1).leading_zeros();
    let mut classes: Vec<Vec<usize>> = vec![Vec::new(); 1usize << m];
    for (i, &c) in cands.iter().enumerate() {
        let mut s = 0u32;
        let mut x = c;
        while x != 0 {
            s ^= x.trailing_zeros();
            x &= x - 1;
        }
        classes[s as usize].push(i);
    }
    let (s, best) = classes
        .into_iter()
        .enumerate()
        .max_by(|(sa, a), (sb, b)| a.len().cmp(&b.len()).then(sb.cmp(sa)))
        .expect("at least one class");
    (s as u32, best)
}

/// The largest class of words whose on-bit positions sum to the same residue modulo `n`
/// (`d = 4`; Graham and Sloane 1980): two words at distance 2 differ by one position `x -> y`,
/// which changes the sum by `y - x`, not 0 modulo `n`. Size >= `C(n, w) / n`. Ties go to the
/// smaller residue.
fn sum_classes(cands: &[u64], n: u32) -> (u32, Vec<usize>) {
    let mut classes: Vec<Vec<usize>> = vec![Vec::new(); n as usize];
    for (i, &c) in cands.iter().enumerate() {
        let mut s = 0u32;
        let mut x = c;
        while x != 0 {
            s += x.trailing_zeros();
            x &= x - 1;
        }
        classes[(s % n) as usize].push(i);
    }
    let (r, best) = classes
        .into_iter()
        .enumerate()
        .max_by(|(ra, a), (rb, b)| a.len().cmp(&b.len()).then(rb.cmp(ra)))
        .expect("n >= 1");
    (r as u32, best)
}

/// Add, in candidate order, every word at distance >= `d` from all words of `class`.
fn augment(cands: &[u64], d: u32, mut class: Vec<usize>) -> Vec<usize> {
    let mut member = vec![false; cands.len()];
    for &i in &class {
        member[i] = true;
    }
    for i in 0..cands.len() {
        if !member[i] && class.iter().all(|&k| dist(cands[k], cands[i]) >= d) {
            member[i] = true;
            class.push(i);
        }
    }
    class.sort_unstable();
    class
}

/// Exact maximum clique of the compatibility graph, seeded with `start`. Returns the best
/// clique and whether the search finished within the budget.
fn exact(cands: &[u64], d: u32, start: &[usize], budget: u64) -> (Vec<usize>, bool) {
    let n = cands.len();
    let words = n.div_ceil(64);
    let mut adj = vec![vec![0u64; words]; n];
    for i in 0..n {
        for j in i + 1..n {
            if dist(cands[i], cands[j]) >= d {
                adj[i][j / 64] |= 1 << (j % 64);
                adj[j][i / 64] |= 1 << (i % 64);
            }
        }
    }
    let mut p = vec![0u64; words];
    for i in 0..n {
        p[i / 64] |= 1 << (i % 64);
    }
    let mut st = Clique {
        adj,
        best: start.to_vec(),
        nodes: 0,
        budget,
        aborted: false,
    };
    let mut r = Vec::new();
    st.expand(&mut r, p);
    let mut best = st.best;
    best.sort_unstable();
    (best, !st.aborted)
}

struct Clique {
    adj: Vec<Vec<u64>>,
    best: Vec<usize>,
    nodes: u64,
    budget: u64,
    aborted: bool,
}

fn first(set: &[u64]) -> Option<usize> {
    set.iter()
        .enumerate()
        .find(|(_, w)| **w != 0)
        .map(|(i, w)| i * 64 + w.trailing_zeros() as usize)
}

impl Clique {
    /// Greedy colouring of `p`: vertices in colour order with their colour (1-based).
    fn colour(&self, p: &[u64]) -> Vec<(usize, usize)> {
        let mut uncoloured = p.to_vec();
        let mut out = Vec::new();
        let mut k = 0;
        while first(&uncoloured).is_some() {
            k += 1;
            let mut q = uncoloured.clone();
            while let Some(v) = first(&q) {
                uncoloured[v / 64] &= !(1 << (v % 64));
                q[v / 64] &= !(1 << (v % 64));
                for (qw, aw) in q.iter_mut().zip(&self.adj[v]) {
                    *qw &= !aw;
                }
                out.push((v, k));
            }
        }
        out
    }

    fn expand(&mut self, r: &mut Vec<usize>, mut p: Vec<u64>) {
        self.nodes += 1;
        if self.nodes > self.budget {
            self.aborted = true;
            return;
        }
        let order = self.colour(&p);
        for &(v, c) in order.iter().rev() {
            if r.len() + c <= self.best.len() || self.aborted {
                return;
            }
            r.push(v);
            let np: Vec<u64> = p.iter().zip(&self.adj[v]).map(|(a, b)| a & b).collect();
            if first(&np).is_none() {
                if r.len() > self.best.len() {
                    self.best = r.clone();
                }
            } else {
                self.expand(r, np);
            }
            r.pop();
            p[v / 64] &= !(1 << (v % 64));
        }
    }
}

/// A constant-weight code of `bits` bits, weight `weight`, minimum distance `distance`
/// (module documentation). Deterministic.
pub fn constant_weight(
    bits: u32,
    weight: u32,
    distance: u32,
    search: Search,
) -> Result<BinaryCode, BinaryError> {
    if !(1..=64).contains(&bits) || weight == 0 || weight > bits {
        return Err(BinaryError::Shape { bits, weight });
    }
    if distance == 0 {
        return Err(BinaryError::Distance);
    }
    let candidates = binomial(bits as u64, weight as u64);
    if candidates > 1 << 22 {
        return Err(BinaryError::TooLarge { candidates });
    }
    let d = distance + distance % 2;
    let upper = johnson_bound(bits, d, weight);
    let cands = all_words(bits, weight);

    let (mut chosen, mut how): (Vec<usize>, Construction) = if d <= 2 {
        ((0..cands.len()).collect(), Construction::AllWords)
    } else if d > 2 * weight {
        (vec![0], Construction::Single)
    } else {
        let lex = lexicode(&cands, d);
        let mut best = (lex, Construction::Lexicode);
        if d == 4 {
            let (s, class) = syndrome_classes(&cands, bits);
            let class = augment(&cands, d, class);
            if class.len() > best.0.len() {
                best = (class, Construction::Syndrome { syndrome: s });
            }
            let (r, class) = sum_classes(&cands, bits);
            let class = augment(&cands, d, class);
            if class.len() > best.0.len() {
                best = (class, Construction::SumMod { residue: r });
            }
        }
        best
    };
    let mut optimal = chosen.len() as u64 >= upper;
    if !optimal && cands.len() <= search.exact_limit {
        let (clique, finished) = exact(&cands, d, &chosen, search.node_budget);
        if clique.len() > chosen.len() {
            chosen = clique;
            how = Construction::Exact;
        }
        optimal = finished || chosen.len() as u64 >= upper;
    }
    let code = Code {
        kind: Kind::Binary { bits, weight },
        words: chosen.iter().map(|&i| mask_to_slots(cands[i])).collect(),
        distance: d,
    };
    if let Some((got, i, j)) = code.min_distance() {
        assert!(
            got >= d,
            "internal error: words {i} and {j} are at distance {got} < {d}"
        );
    }
    Ok(BinaryCode {
        code,
        construction: how,
        optimal,
        upper_bound: upper,
    })
}

fn mask_to_slots(mut m: u64) -> Vec<u32> {
    let mut v = Vec::with_capacity(m.count_ones() as usize);
    while m != 0 {
        v.push(m.trailing_zeros());
        m &= m - 1;
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    fn size(n: u32, d: u32, w: u32) -> (usize, bool) {
        let c = constant_weight(n, w, d, Search::default()).unwrap();
        (c.code.len(), c.optimal)
    }

    #[test]
    fn shipped_codes_match_the_bounds_and_are_selected_deterministically() {
        let bounds = include_str!("../../../stdlib/encoding/bounds.tsv");
        let mut shapes = std::collections::BTreeSet::new();
        for line in bounds.lines().filter(|l| !l.starts_with('#')).skip(1) {
            let mut fields = line.split('\t');
            let [n, w, d, before, size, best] =
                std::array::from_fn(|_| fields.next().unwrap().parse::<u32>().unwrap());
            assert!(shapes.insert((n, w, d)));
            let Some((row, entry)) = shipped(n, w, d) else {
                assert_eq!(size, 0);
                continue;
            };
            assert_eq!(size, best);
            assert!(size > before);
            assert_eq!(entry.words.len(), size as usize);
            assert!(entry.words.iter().all(|word| word.len() == w as usize));
            assert!(entry.words.windows(2).all(|pair| pair[0] < pair[1]));
            let chosen = best_constant_weight(n, w, d, Search::default()).unwrap();
            assert_eq!(
                chosen.construction,
                Construction::Shipped { row: row as u32 }
            );
            assert_eq!(chosen.code.words, entry.words);
            assert_eq!(chosen.code.min_distance().unwrap().0, d);
        }
        assert_eq!(
            shipped_codes().len(),
            shapes
                .into_iter()
                .filter(|&(n, w, d)| shipped(n, w, d).is_some())
                .count()
        );
        assert_eq!(parse_shipped(SHIPPED_CODES_TSV).unwrap(), shipped_codes());
    }

    #[test]
    fn merfish_keeps_its_original_word_order() {
        let built = constant_weight(16, 4, 4, Search::default()).unwrap();
        let chosen = best_constant_weight(16, 4, 4, Search::default()).unwrap();
        assert_eq!(chosen.code.len(), 140);
        assert_eq!(chosen.construction, Construction::Lexicode);
        assert_eq!(chosen.code, built.code);
    }

    #[test]
    fn a_larger_shipped_code_is_preferred() {
        assert!(shipped_codes().iter().all(|c| !c.words.is_empty()));
        let header = "bits\tweight\tdistance\tsource\twords\n";
        // A table with the same size as the built code is not preferred.
        let built = constant_weight(6, 2, 4, Search::default()).unwrap();
        assert_eq!(built.code.len(), 3);
        let table = parse_shipped(&format!("{header}6\t2\t4\ttest\t1,2;3,4;5,6\n")).unwrap();
        let kept = prefer_shipped(built.clone(), shipped_in(&table, 6, 2, 4));
        assert_eq!(kept.construction, built.construction);
        // A table whose words are too close is refused.
        assert!(parse_shipped(&format!("{header}6\t2\t4\ttest\t1,2;1,3\n"))
            .unwrap_err()
            .contains("distance 2 < 4"));
        // A shipped code larger than the built one is taken.
        let big = parse_shipped(&format!(
            "{header}6\t2\t2\ttest\t1,2;1,3;1,4;1,5;1,6;2,3;2,4;2,5;2,6;3,4;3,5;3,6;4,5;4,6;5,6\n"
        ))
        .unwrap();
        let mut b = constant_weight(6, 2, 2, Search::default()).unwrap();
        b.code.words.truncate(3);
        let took = prefer_shipped(b, shipped_in(&big, 6, 2, 2));
        assert_eq!(took.construction, Construction::Shipped { row: 0 });
        assert_eq!(took.code.len(), 15);
        assert!(took.optimal);
    }

    #[test]
    fn merfish_mhd4_16_bit_has_140_words() {
        let c = constant_weight(16, 4, 4, Search::default()).unwrap();
        assert_eq!(c.code.len(), 140);
        assert!(c.optimal);
        assert_eq!(c.upper_bound, 140);
        // The lexicode is already optimal here: the weight-4 words of the extended Hamming
        // code [16, 11, 4], which is itself a lexicode. The syndrome-0 class is the same code.
        assert_eq!(c.construction, Construction::Lexicode);
        let cands = all_words(16, 4);
        let (s, class) = syndrome_classes(&cands, 16);
        assert_eq!((s, class.len()), (0, 140));
        let syndrome: Vec<Vec<u32>> = class.iter().map(|&i| mask_to_slots(cands[i])).collect();
        assert_eq!(syndrome, c.code.words);
        assert_eq!(c.code.min_distance().unwrap().0, 4);
        // Every word has weight 4 and every bit is used equally: 140 * 4 / 16 = 35.
        let mut per_bit = [0; 16];
        for w in &c.code.words {
            assert_eq!(w.len(), 4);
            for &b in w {
                per_bit[b as usize] += 1;
            }
        }
        assert!(per_bit.iter().all(|&x| x == 35));
        // A Steiner quadruple system: every 3 bits lie in exactly one word.
        assert_eq!(binomial(16, 3), 140 * 4);
    }

    #[test]
    fn mhd2_codes_are_all_words() {
        // Chen 2015 MHD2 code: 14 bits, weight 4: C(14, 4) = 1001 words.
        let c = constant_weight(14, 4, 2, Search::default()).unwrap();
        assert_eq!(c.code.len(), 1001);
        assert!(c.optimal);
        assert_eq!(c.construction, Construction::AllWords);
    }

    #[test]
    fn known_values_of_a_n_4_w() {
        // A(n, 4, 3): Steiner triple systems and packings (Brouwer's table of A(n, d, w)).
        assert_eq!(size(7, 4, 3), (7, true));
        assert_eq!(size(9, 4, 3), (12, true));
        assert_eq!(size(6, 4, 3), (4, true));
        // A(n, 4, 4): 14, 18, 30, 35, 51, 65, 91, 105, 140 for n = 8 .. 16.
        assert_eq!(size(8, 4, 4).0, 14);
        assert_eq!(size(16, 4, 4).0, 140);
        // A(n, 2w, w) = floor(n / w).
        assert_eq!(size(12, 8, 4), (3, true));
        assert_eq!(size(10, 6, 3), (3, true));
    }

    #[test]
    fn johnson_bound_values() {
        assert_eq!(johnson_bound(16, 4, 4), 140);
        assert_eq!(johnson_bound(7, 4, 3), 7);
        assert_eq!(johnson_bound(14, 2, 4), 1001);
        assert_eq!(johnson_bound(8, 4, 4), 14);
    }

    #[test]
    fn every_code_meets_its_distance() {
        for n in 4..=14u32 {
            for w in 1..=4.min(n) {
                for d in [2, 3, 4, 6] {
                    let c = constant_weight(
                        n,
                        w,
                        d,
                        Search {
                            exact_limit: 64,
                            node_budget: 20_000,
                        },
                    )
                    .unwrap();
                    let need = d + d % 2;
                    if let Some((got, _, _)) = c.code.min_distance() {
                        assert!(got >= need, "n {n} w {w} d {d}: {got}");
                    }
                    assert!(c.code.len() as u64 <= c.upper_bound);
                    assert!(c.code.words.iter().all(|x| x.len() == w as usize));
                }
            }
        }
    }

    #[test]
    fn deterministic() {
        let a = constant_weight(12, 4, 4, Search::default()).unwrap();
        let b = constant_weight(12, 4, 4, Search::default()).unwrap();
        assert_eq!(a.code, b.code);
    }

    #[test]
    fn errors() {
        assert!(constant_weight(65, 4, 4, Search::default()).is_err());
        assert!(constant_weight(16, 0, 4, Search::default()).is_err());
        assert!(constant_weight(16, 4, 0, Search::default()).is_err());
        assert!(matches!(
            constant_weight(64, 32, 4, Search::default()),
            Err(BinaryError::TooLarge { .. })
        ));
    }
}
