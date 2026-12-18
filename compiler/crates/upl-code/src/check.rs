//! Static checks of a codebook that need no reference (`spec/encoding.md` 7). Each finding
//! carries the diagnostic code that the checker reports for it.

use crate::code::Code;

/// A finding of the encoding checks.
#[derive(Debug, Clone, PartialEq)]
pub enum Finding {
    /// `E0850`: two words closer than the declared minimum distance.
    Distance {
        a: usize,
        b: usize,
        distance: u32,
        required: u32,
    },
    /// `E0851`: two slots of the code imaged in the same round and channel.
    ChannelConflict {
        a: u32,
        b: u32,
        round: u32,
        channel: u32,
    },
    /// `E0852`: a slot the imaging plan does not map.
    UnmappedSlot { slot: u32 },
    /// `E0853`: a slot mapped to a round or channel the imaging plan does not have.
    SlotOutOfRange { slot: u32, round: u32, channel: u32 },
    /// `W0851`: a slot whose expression load exceeds `factor` times the mean slot load.
    LoadImbalance { slot: u32, load: f64, mean: f64 },
    /// `W0852`: expected spots in an imaging round above the declared limit.
    Density { round: u32, spots: f64, limit: f64 },
    /// `W0853`: a gene with fewer probes than declared after the design.
    UnderProbed {
        gene: usize,
        probes: usize,
        min: usize,
    },
}

impl Finding {
    pub fn code(&self) -> &'static str {
        match self {
            Finding::Distance { .. } => "E0850",
            Finding::ChannelConflict { .. } => "E0851",
            Finding::UnmappedSlot { .. } => "E0852",
            Finding::SlotOutOfRange { .. } => "E0853",
            Finding::LoadImbalance { .. } => "W0851",
            Finding::Density { .. } => "W0852",
            Finding::UnderProbed { .. } => "W0853",
        }
    }
}

/// Every pair of words `(i, j)` with `i < j` among `used` (indices into the code) closer than
/// `required`. A codebook written as a table is checked with this; generated codes meet their
/// distance by construction.
pub fn distance_violations(code: &Code, used: &[usize], required: u32) -> Vec<Finding> {
    let mut out = Vec::new();
    for (x, &a) in used.iter().enumerate() {
        for &b in &used[x + 1..] {
            let d = code.distance_between(&code.words[a], &code.words[b]);
            if d < required {
                out.push(Finding::Distance {
                    a,
                    b,
                    distance: d,
                    required,
                });
            }
        }
    }
    out
}

/// Expression load per slot: the sum of `expression[g]` over the genes whose word has the slot.
pub fn slot_loads(code: &Code, word_of_gene: &[usize], expression: &[f64]) -> Vec<f64> {
    let mut l = vec![0.0; code.slots()];
    for (g, &w) in word_of_gene.iter().enumerate() {
        for &s in &code.words[w] {
            l[s as usize] += expression[g];
        }
    }
    l
}

/// Slots whose load is above `factor` times the mean load (`W0851`).
pub fn load_imbalance(loads: &[f64], factor: f64) -> Vec<Finding> {
    if loads.is_empty() {
        return Vec::new();
    }
    let mean = loads.iter().sum::<f64>() / loads.len() as f64;
    loads
        .iter()
        .enumerate()
        .filter(|(_, &l)| mean > 0.0 && l > factor * mean)
        .map(|(s, &l)| Finding::LoadImbalance {
            slot: s as u32,
            load: l,
            mean,
        })
        .collect()
}

/// Genes with fewer than `min` probes (`W0853`); `probes[g]` is the number of probes of gene
/// `g` after selection. The assignment does not take probe counts into account (decision
/// 2026-12-16), so an under-probed gene keeps its word and is reported.
pub fn under_probed(probes: &[usize], min: usize) -> Vec<Finding> {
    probes
        .iter()
        .enumerate()
        .filter(|(_, &p)| p < min)
        .map(|(gene, &p)| Finding::UnderProbed {
            gene,
            probes: p,
            min,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::code::Kind;

    #[test]
    fn distance_in_a_written_table() {
        let code = Code {
            kind: Kind::Binary { bits: 6, weight: 2 },
            words: vec![vec![0, 1], vec![0, 2], vec![3, 4]],
            distance: 4,
        };
        let f = distance_violations(&code, &[0, 1, 2], 4);
        assert_eq!(
            f,
            vec![Finding::Distance {
                a: 0,
                b: 1,
                distance: 2,
                required: 4
            }]
        );
        assert_eq!(f[0].code(), "E0850");
    }

    #[test]
    fn imbalance_and_under_probed() {
        let f = load_imbalance(&[1.0, 1.0, 4.0, 2.0], 1.5);
        assert_eq!(f.len(), 1);
        assert!(matches!(f[0], Finding::LoadImbalance { slot: 2, .. }));
        let u = under_probed(&[48, 12, 30], 24);
        assert_eq!(
            u,
            vec![Finding::UnderProbed {
                gene: 1,
                probes: 12,
                min: 24
            }]
        );
    }
}
