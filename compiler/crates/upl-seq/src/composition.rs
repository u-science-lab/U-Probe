//! Composition measurements: `gc`, `length`, `base_fraction`, `max_homopolymer`,
//! `max_window_count`, `self_match`, `spread`.
//!
//! Each function takes the raw bytes of a sequence and reproduces U-Probe 0.7.0 on any input,
//! also on text that is not a UPL sequence (lower case, `U`); see `compiler/spec/kernels.md`.
//! A [`crate::Seq`] is passed as `seq.as_bytes()`.

use crate::seq::reverse_complement_text;
use std::fmt;

/// A non-empty set of the bases A, C, G, T (the `bases:` argument).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Bases(u8);

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BasesError {
    Empty,
    NotABase(char),
}

impl fmt::Display for BasesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BasesError::Empty => write!(f, "bases must name at least one of A, C, G, T"),
            BasesError::NotABase(c) => write!(f, "bases may contain only A, C, G, T, got `{c}`"),
        }
    }
}

impl std::error::Error for BasesError {}

const fn base_bit(base: u8) -> u8 {
    match base {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 0,
    }
}

impl Bases {
    /// `"ACGT"`: the default of `max_homopolymer`.
    pub const ALL: Bases = Bases(15);

    /// Reads a string of bases as 0.7.0 does (`composition._bases`): case-insensitive, `U`
    /// read as `T`, repeated letters ignored. The UPL checker is stricter (distinct upper-case
    /// letters of `ACGT`).
    pub fn parse(text: &str) -> Result<Bases, BasesError> {
        let mut set = 0;
        for c in text.chars() {
            let upper = c.to_ascii_uppercase();
            let bit = match upper {
                'U' => 8,
                'A' | 'C' | 'G' | 'T' => base_bit(upper as u8),
                _ => return Err(BasesError::NotABase(c)),
            };
            set |= bit;
        }
        if set == 0 {
            return Err(BasesError::Empty);
        }
        Ok(Bases(set))
    }

    /// Whether the (upper-case) base is in the set.
    pub fn contains(self, base: u8) -> bool {
        self.0 & base_bit(base) != 0
    }
}

/// The `positions:` argument: two non-zero positions, 1-based from the 5' end, negative from
/// the 3' end, **clipped** to the sequence (unlike a slice, which must lie inside it).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Positions {
    start: i64,
    end: i64,
}

impl Positions {
    /// `None` if a position is 0, or if both have one sign and `start > end`
    /// (`composition._positions`).
    pub fn new(start: i64, end: i64) -> Option<Positions> {
        if start == 0 || end == 0 || ((start > 0) == (end > 0) && start > end) {
            return None;
        }
        Some(Positions { start, end })
    }

    pub fn start(self) -> i64 {
        self.start
    }

    pub fn end(self) -> i64 {
        self.end
    }
}

/// `composition._part`: the sequence in upper case with `U` read as `T`, cut to `positions`.
/// Positions of different signs may select nothing.
fn part(seq: &[u8], positions: Option<Positions>) -> Vec<u8> {
    let n = seq.len() as i64;
    let (from, to) = match positions {
        None => (0, n),
        Some(p) => {
            let resolve = |q: i64| if q > 0 { q } else { n.saturating_add(q) + 1 };
            let (start, end) = (resolve(p.start), resolve(p.end));
            // Python `seq[max(start, 1) - 1 : max(end, 0)]`.
            ((start.max(1) - 1).min(n), end.max(0).min(n))
        }
    };
    if from >= to {
        return Vec::new();
    }
    seq[from as usize..to as usize]
        .iter()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            upper => upper,
        })
        .collect()
}

/// `gc(s)`: (number of `G` + number of `C`) / length, case ignored (`cal_gc_content`); NaN
/// for an empty sequence (U-Probe raises `ZeroDivisionError`).
pub fn gc(seq: &[u8]) -> f64 {
    if seq.is_empty() {
        return f64::NAN;
    }
    let count = seq
        .iter()
        .filter(|b| matches!(b.to_ascii_uppercase(), b'G' | b'C'))
        .count();
    count as f64 / seq.len() as f64
}

/// `length(s)` in nt.
pub fn length(seq: &[u8]) -> usize {
    seq.len()
}

/// `base_fraction(s, bases:, positions:)`: the share of the selected bases that are in
/// `bases`; NaN when `positions` select nothing.
pub fn base_fraction(seq: &[u8], bases: Bases, positions: Option<Positions>) -> f64 {
    let part = part(seq, positions);
    if part.is_empty() {
        return f64::NAN;
    }
    let count = part.iter().filter(|&&b| bases.contains(b)).count();
    count as f64 / part.len() as f64
}

/// `max_homopolymer(s, bases:, positions:)`: the longest run of one base of `bases`; 0 if
/// none. A run is a run of equal letters, whatever they are.
pub fn max_homopolymer(seq: &[u8], bases: Bases, positions: Option<Positions>) -> usize {
    let (mut longest, mut run) = (0, 0);
    let mut previous = None;
    for base in part(seq, positions) {
        run = if Some(base) == previous { run + 1 } else { 1 };
        previous = Some(base);
        if bases.contains(base) && run > longest {
            longest = run;
        }
    }
    longest
}

/// `max_window_count(s, bases:, window:, positions:)`: the highest number of `bases` in any
/// `window` consecutive selected bases; fewer selected bases than the window are counted
/// whole. `window` is at least 1 (the checker guarantees it; 0 is read as 1).
pub fn max_window_count(
    seq: &[u8],
    bases: Bases,
    window: usize,
    positions: Option<Positions>,
) -> usize {
    let window = window.max(1);
    let hits: Vec<bool> = part(seq, positions)
        .iter()
        .map(|&b| bases.contains(b))
        .collect();
    if hits.len() <= window {
        return hits.iter().filter(|&&h| h).count();
    }
    let mut count = hits[..window].iter().filter(|&&h| h).count();
    let mut best = count;
    for i in window..hits.len() {
        count = count + usize::from(hits[i]) - usize::from(hits[i - window]);
        best = best.max(count);
    }
    best
}

/// `self_match(s)`: the number of pairs (i, j) of equal 4-mers, one at offset `i` of `s`, one
/// at offset `j` of its reverse complement, except the pairs with `i + j + 2 == length`
/// (`_attributes.self_match` with `min_match = 4`). Case is ignored; IUPAC codes are
/// complemented and compared as letters (`R` pairs with `Y`).
pub fn self_match(seq: &[u8]) -> usize {
    const K: usize = 4;
    let n = seq.len();
    if n < K {
        return 0;
    }
    let seq = seq.to_ascii_uppercase();
    let rc = reverse_complement_text(&seq);
    let mut pairs = 0;
    for i in 0..=n - K {
        for j in 0..=n - K {
            if i + j + K - 2 != n && seq[i..i + K] == rc[j..j + K] {
                pairs += 1;
            }
        }
    }
    pairs
}

/// `spread(m1, m2, ...)` of numbers: max - min; NaN if a value is NaN.
///
/// 0.7.0 has two forms. `difference` (two values) is `|a - b|` in IEEE arithmetic, so an
/// infinite value gives infinity (or NaN for `inf - inf`). `tm_diff` (two or more) first reads
/// infinite values as NaN. This function follows `difference` for two values and `tm_diff`
/// for three or more; for finite values the two agree. Fewer than two values: NaN.
pub fn spread(values: &[f64]) -> f64 {
    match values {
        [] | [_] => f64::NAN,
        [a, b] => (a - b).abs(),
        _ => {
            if values.iter().any(|v| !v.is_finite()) {
                return f64::NAN;
            }
            let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let min = values.iter().copied().fold(f64::INFINITY, f64::min);
            max - min
        }
    }
}

/// `spread` of integer measurements (`length`, `max_homopolymer`, ...); `None` for fewer than
/// two values.
pub fn spread_int(values: &[i64]) -> Option<i64> {
    if values.len() < 2 {
        return None;
    }
    let max = values.iter().max()?;
    let min = values.iter().min()?;
    max.checked_sub(*min)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bases() {
        assert_eq!(Bases::parse("ACGT"), Ok(Bases::ALL));
        assert_eq!(Bases::parse("gcu"), Bases::parse("CGT"));
        assert_eq!(Bases::parse(""), Err(BasesError::Empty));
        assert_eq!(Bases::parse("AN"), Err(BasesError::NotABase('N')));
    }

    #[test]
    fn positions_are_clipped() {
        let all = Bases::ALL;
        assert!(Positions::new(0, 3).is_none());
        assert!(Positions::new(5, 2).is_none());
        assert_eq!(base_fraction(b"ACGT", all, Positions::new(1, 99)), 1.0);
        assert!(base_fraction(b"ACGT", all, Positions::new(3, -4)).is_nan());
        assert!(base_fraction(b"", all, None).is_nan());
        let c = Bases::parse("C").unwrap();
        assert_eq!(base_fraction(b"CCAA", c, Positions::new(-2, -1)), 0.0);
        assert_eq!(base_fraction(b"CCAA", c, Positions::new(-99, 2)), 1.0);
    }

    #[test]
    fn runs_and_windows() {
        let a = Bases::parse("A").unwrap();
        assert_eq!(max_homopolymer(b"AAACCCCA", Bases::ALL, None), 4);
        assert_eq!(max_homopolymer(b"AAACCCCA", a, None), 3);
        assert_eq!(max_homopolymer(b"NNNN", Bases::ALL, None), 0);
        let c = Bases::parse("C").unwrap();
        assert_eq!(max_window_count(b"ACCACCCA", c, 4, None), 3);
        assert_eq!(max_window_count(b"ACC", c, 6, None), 2);
    }

    #[test]
    fn spreads() {
        assert_eq!(spread(&[3.0, 5.5]), 2.5);
        assert_eq!(spread(&[3.0, 5.5, 1.0]), 4.5);
        assert!(spread(&[3.0, f64::NAN, 1.0]).is_nan());
        assert!(spread(&[3.0]).is_nan());
        assert_eq!(spread_int(&[30, 28, 31]), Some(3));
    }
}
