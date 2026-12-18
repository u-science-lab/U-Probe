//! seqFISH-style pseudocolour codes (`spec/encoding.md` 4.2).
//!
//! A word gives one of `colours` pseudocolours in each of `rounds` barcoding rounds (Eng et al.
//! 2019: 20 pseudocolours per channel, 4 barcoding rounds). With `parity`, one more round
//! carries the sum of the colours modulo `colours` (Eng 2019, Methods: the error-correcting
//! round); any two words then differ in at least 2 rounds, so a word with one round missing is
//! still decoded uniquely. Words are in lexicographic order of their colours, round 1 first.

use crate::code::{Code, Kind};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PseudocolourError {
    /// At least 1 round and 2 colours.
    Shape { rounds: u32, colours: u32 },
    /// More than 2^22 words.
    TooLarge { rounds: u32, colours: u32 },
}

impl std::fmt::Display for PseudocolourError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PseudocolourError::Shape { rounds, colours } => write!(
                f,
                "a pseudocolour code needs at least 1 round and 2 colours; got {rounds} rounds, {colours} colours"
            ),
            PseudocolourError::TooLarge { rounds, colours } => write!(
                f,
                "{colours}^{rounds} words: more than 4194304 (2^22); use fewer rounds or colours"
            ),
        }
    }
}

impl std::error::Error for PseudocolourError {}

/// Every pseudocolour word of `rounds` barcoding rounds over `colours` colours, with a parity
/// round appended when `parity` is set.
pub fn pseudocolour(rounds: u32, colours: u32, parity: bool) -> Result<Code, PseudocolourError> {
    if rounds == 0 || colours < 2 {
        return Err(PseudocolourError::Shape { rounds, colours });
    }
    let count = (colours as u64)
        .checked_pow(rounds)
        .filter(|&c| c <= 1 << 22)
        .ok_or(PseudocolourError::TooLarge { rounds, colours })?;
    let total_rounds = rounds + u32::from(parity);
    let mut words = Vec::with_capacity(count as usize);
    for i in 0..count {
        let mut digits = vec![0u32; rounds as usize];
        let mut x = i;
        for r in (0..rounds as usize).rev() {
            digits[r] = (x % colours as u64) as u32;
            x /= colours as u64;
        }
        if parity {
            digits.push(digits.iter().sum::<u32>() % colours);
        }
        words.push(
            digits
                .iter()
                .enumerate()
                .map(|(r, &c)| r as u32 * colours + c)
                .collect(),
        );
    }
    Ok(Code {
        kind: Kind::Pseudocolour {
            rounds: total_rounds,
            colours,
            parity,
        },
        words,
        distance: if parity { 2 } else { 1 },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_and_distance() {
        let c = pseudocolour(3, 4, false).unwrap();
        assert_eq!(c.len(), 64);
        assert_eq!(c.min_distance().unwrap().0, 1);
        let p = pseudocolour(3, 4, true).unwrap();
        assert_eq!(p.len(), 64);
        assert_eq!(p.min_distance().unwrap().0, 2);
        assert_eq!(p.slots(), 16);
        assert_eq!(p.word_string(0), "1-1-1-1");
        assert_eq!(p.word_string(1), "1-1-2-2");
    }

    #[test]
    fn seqfish_plus_size() {
        // Eng 2019: 20 pseudocolours, 4 barcoding rounds: 160000 words per channel.
        let c = pseudocolour(4, 20, false).unwrap();
        assert_eq!(c.len(), 160_000);
        assert_eq!(c.word_string(159_999), "20-20-20-20");
    }

    #[test]
    fn one_missing_round_still_decodes_with_parity() {
        let p = pseudocolour(2, 5, true).unwrap();
        // Drop each round in turn: the remaining colours identify the word.
        for drop in 0..3u32 {
            let mut seen = std::collections::HashSet::new();
            for w in &p.words {
                let rest: Vec<u32> = w.iter().copied().filter(|s| s / 5 != drop).collect();
                assert!(seen.insert(rest));
            }
        }
    }

    #[test]
    fn errors() {
        assert!(pseudocolour(0, 4, false).is_err());
        assert!(pseudocolour(3, 1, false).is_err());
        assert!(pseudocolour(10, 20, false).is_err());
    }
}
