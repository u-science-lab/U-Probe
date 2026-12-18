//! The code type shared by binary and pseudocolour codes.

/// What the words of a [`Code`] are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// `bits` positions, every word with `weight` on-bits. A slot is a bit (0-based).
    Binary { bits: u32, weight: u32 },
    /// One of `colours` pseudocolours in each of `rounds` rounds (the parity round, when there
    /// is one, is the last of them). A slot is `round * colours + colour`, 0-based.
    Pseudocolour {
        rounds: u32,
        colours: u32,
        parity: bool,
    },
}

/// A code: its kind, its words (each a sorted list of slots) and the minimum distance it was
/// built for. The words are in the canonical order of their construction, which is the order
/// that `Order::Declaration` assigns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Code {
    pub kind: Kind,
    pub words: Vec<Vec<u32>>,
    /// The guaranteed minimum distance (Hamming distance for binary codes, number of rounds
    /// that differ for pseudocolour codes).
    pub distance: u32,
}

impl Code {
    /// Number of slots (bits, or rounds x colours).
    pub fn slots(&self) -> usize {
        match self.kind {
            Kind::Binary { bits, .. } => bits as usize,
            Kind::Pseudocolour {
                rounds, colours, ..
            } => (rounds * colours) as usize,
        }
    }

    pub fn len(&self) -> usize {
        self.words.len()
    }

    pub fn is_empty(&self) -> bool {
        self.words.is_empty()
    }

    /// Distance between two words of this code: the number of bits that differ (binary), or
    /// the number of rounds whose colours differ (pseudocolour).
    pub fn distance_between(&self, a: &[u32], b: &[u32]) -> u32 {
        let sym = symmetric_difference(a, b);
        match self.kind {
            Kind::Binary { .. } => sym,
            Kind::Pseudocolour { .. } => sym / 2,
        }
    }

    /// The smallest distance between two distinct words, with the first pair that has it, or
    /// `None` for fewer than two words. O(words^2).
    pub fn min_distance(&self) -> Option<(u32, usize, usize)> {
        let mut best: Option<(u32, usize, usize)> = None;
        for i in 0..self.words.len() {
            for j in i + 1..self.words.len() {
                let d = self.distance_between(&self.words[i], &self.words[j]);
                if best.is_none_or(|(b, _, _)| d < b) {
                    best = Some((d, i, j));
                }
            }
        }
        best
    }

    /// The word as written in codebooks: `0110...` for binary codes (bit 1 first), the
    /// 1-based colours joined by `-` for pseudocolour codes (round 1 first).
    pub fn word_string(&self, i: usize) -> String {
        let w = &self.words[i];
        match self.kind {
            Kind::Binary { bits, .. } => (0..bits)
                .map(|b| if w.contains(&b) { '1' } else { '0' })
                .collect(),
            Kind::Pseudocolour { colours, .. } => w
                .iter()
                .map(|s| (s % colours + 1).to_string())
                .collect::<Vec<_>>()
                .join("-"),
        }
    }
}

/// |A xor B| of two sorted slot lists.
pub(crate) fn symmetric_difference(a: &[u32], b: &[u32]) -> u32 {
    let (mut i, mut j, mut common) = (0, 0, 0u32);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                common += 1;
                i += 1;
                j += 1;
            }
        }
    }
    (a.len() + b.len()) as u32 - 2 * common
}
