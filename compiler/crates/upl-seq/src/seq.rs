//! The UPL sequence type: upper-case IUPAC DNA, read 5'->3' (`compiler/spec/upl.md`,
//! sections 1 and 7).

use std::fmt;
use std::ops::Add;
use std::str::FromStr;

/// The letters of a UPL sequence: the IUPAC DNA codes, upper case.
pub const ALPHABET: &[u8; 15] = b"ACGTRYSWKMBDHVN";

/// A nucleotide sequence, 5'->3'. Only the letters of [`ALPHABET`]; may be empty (a site part
/// may be 0 nt long).
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct Seq(Vec<u8>);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeqError {
    /// 0-based byte offset of the first letter that is not allowed.
    pub offset: usize,
    pub byte: u8,
}

impl fmt::Display for SeqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let what = match self.byte {
            b'U' | b'u' => "`U` in a sequence; write `T`".to_string(),
            b if b.is_ascii_lowercase() => {
                format!("lower-case `{}` in a sequence", b as char)
            }
            b if b.is_ascii_graphic() => format!("`{}` is not an IUPAC DNA code", b as char),
            b => format!("byte 0x{b:02X} is not an IUPAC DNA code"),
        };
        write!(f, "{what} (position {})", self.offset + 1)
    }
}

impl std::error::Error for SeqError {}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SliceError {
    /// A position is 0: positions are 1-based, negative ones count from the 3' end.
    Zero,
    /// A position lies outside the sequence.
    OutOfRange { position: i64, length: usize },
    /// After resolving negative positions the first lies after the last.
    Reversed { first: usize, last: usize },
}

impl fmt::Display for SliceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            SliceError::Zero => write!(f, "slice position 0: positions start at 1"),
            SliceError::OutOfRange { position, length } => {
                write!(
                    f,
                    "slice position {position} is outside the {length} nt sequence"
                )
            }
            SliceError::Reversed { first, last } => {
                write!(f, "slice start {first} is after its end {last}")
            }
        }
    }
}

impl std::error::Error for SliceError {}

/// The complement of an IUPAC code; 0 for any other byte.
pub const fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        b'N' => b'N',
        _ => 0,
    }
}

/// Resolves the 1-based inclusive positions `a .. b` (negative: from the 3' end, `-1` the last
/// base) on a sequence of `length` nt to a 0-based half-open range.
pub fn resolve_slice(length: usize, a: i64, b: i64) -> Result<(usize, usize), SliceError> {
    let resolve = |p: i64| -> Result<usize, SliceError> {
        if p == 0 {
            return Err(SliceError::Zero);
        }
        let out = SliceError::OutOfRange {
            position: p,
            length,
        };
        let n = i64::try_from(length).map_err(|_| out)?;
        let q = if p > 0 { p } else { n + p + 1 };
        if q < 1 || q > n {
            return Err(out);
        }
        Ok(q as usize)
    };
    let (first, last) = (resolve(a)?, resolve(b)?);
    if first > last {
        return Err(SliceError::Reversed { first, last });
    }
    Ok((first - 1, last))
}

impl Seq {
    pub fn new(text: &str) -> Result<Seq, SeqError> {
        Seq::from_bytes(text.as_bytes())
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<Seq, SeqError> {
        match bytes.iter().position(|b| !ALPHABET.contains(b)) {
            Some(offset) => Err(SeqError {
                offset,
                byte: bytes[offset],
            }),
            None => Ok(Seq(bytes.to_vec())),
        }
    }

    pub fn as_bytes(&self) -> &[u8] {
        &self.0
    }

    pub fn as_str(&self) -> &str {
        // Only ASCII letters by construction.
        std::str::from_utf8(&self.0).unwrap_or_default()
    }

    /// Length in nt.
    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Reverse complement, IUPAC-aware (`R` <-> `Y`, `K` <-> `M`, `B` <-> `V`, `D` <-> `H`).
    pub fn rc(&self) -> Seq {
        Seq(self.0.iter().rev().map(|&b| complement(b)).collect())
    }

    /// Reversed, not complemented.
    pub fn reverse(&self) -> Seq {
        Seq(self.0.iter().rev().copied().collect())
    }

    /// `s[a .. b]`: bases `a` to `b`, 1-based, both included; negative positions count from
    /// the 3' end. Both positions must lie in the sequence, `a` not after `b`.
    pub fn slice(&self, a: i64, b: i64) -> Result<Seq, SliceError> {
        let (start, end) = resolve_slice(self.0.len(), a, b)?;
        Ok(Seq(self.0[start..end].to_vec()))
    }

    /// `self + other`.
    pub fn concat(&self, other: &Seq) -> Seq {
        let mut bytes = Vec::with_capacity(self.0.len() + other.0.len());
        bytes.extend_from_slice(&self.0);
        bytes.extend_from_slice(&other.0);
        Seq(bytes)
    }

    /// Whether every base is A, C, G or T.
    pub fn is_definite(&self) -> bool {
        self.0.iter().all(|b| b"ACGT".contains(b))
    }
}

impl AsRef<[u8]> for Seq {
    fn as_ref(&self) -> &[u8] {
        &self.0
    }
}

impl fmt::Display for Seq {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for Seq {
    type Err = SeqError;
    fn from_str(text: &str) -> Result<Seq, SeqError> {
        Seq::new(text)
    }
}

impl Add<&Seq> for &Seq {
    type Output = Seq;
    fn add(self, other: &Seq) -> Seq {
        self.concat(other)
    }
}

impl Add<&Seq> for Seq {
    type Output = Seq;
    fn add(mut self, other: &Seq) -> Seq {
        self.0.extend_from_slice(&other.0);
        self
    }
}

/// The reverse complement as U-Probe computes it on raw text (`uprobe/core/utils.py`
/// `reverse_complement`): IUPAC codes and `U` (-> `A`) are complemented with their case kept,
/// every other character is left as it is. [`Seq::rc`] is the UPL operation and agrees with it
/// on every sequence UPL accepts (upper-case IUPAC).
pub fn reverse_complement_text(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| {
            let upper = b.to_ascii_uppercase();
            let c = if upper == b'U' {
                b'A'
            } else {
                complement(upper)
            };
            match c {
                0 => b,
                c if b.is_ascii_lowercase() => c.to_ascii_lowercase(),
                c => c,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alphabet_and_errors() {
        assert!(Seq::new("ACGTRYSWKMBDHVN").is_ok());
        assert!(Seq::new("").is_ok());
        assert_eq!(Seq::new("ACGU").unwrap_err().offset, 3);
        assert_eq!(Seq::new("acgt").unwrap_err().byte, b'a');
        assert!(Seq::new("AC GT").is_err());
        assert!(Seq::new("/5Phos/ACGT").is_err());
        assert!(Seq::new("ACGU")
            .unwrap_err()
            .to_string()
            .contains("write `T`"));
    }

    #[test]
    fn rc_is_iupac_aware() {
        let s = Seq::new("ACGTRYSWKMBDHVN").unwrap();
        assert_eq!(s.rc().as_str(), "NBDHVKMWSRYACGT");
        assert_eq!(s.reverse().as_str(), "NVHDBMKWSYRTGCA");
    }

    #[test]
    fn slices() {
        let s = Seq::new("ACGTACGTAC").unwrap();
        assert_eq!(s.slice(1, 3).unwrap().as_str(), "ACG");
        assert_eq!(s.slice(-3, -1).unwrap().as_str(), "TAC");
        assert_eq!(s.slice(3, -3).unwrap().as_str(), "GTACGT");
        assert_eq!(s.slice(4, 4).unwrap().as_str(), "T");
        assert_eq!(s.slice(0, 3), Err(SliceError::Zero));
        assert!(matches!(s.slice(1, 11), Err(SliceError::OutOfRange { .. })));
        assert!(matches!(
            s.slice(-11, 2),
            Err(SliceError::OutOfRange { .. })
        ));
        assert_eq!(
            s.slice(5, 4),
            Err(SliceError::Reversed { first: 5, last: 4 })
        );
        assert!(Seq::default().slice(1, 1).is_err());
    }

    #[test]
    fn text_reverse_complement() {
        assert_eq!(reverse_complement_text(b"ACGTNacgtn"), b"nacgtNACGT");
        assert_eq!(reverse_complement_text(b"ARU-y"), b"r-AYT");
    }
}
