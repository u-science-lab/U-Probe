//! The imaging plan: rounds, channels and which round and channel image each slot of the code
//! (`spec/encoding.md` 5).

use crate::check::Finding;
use crate::code::{Code, Kind};

/// Rounds and channels are numbered from 1. `map[s]` is the (round, channel) of slot `s`, or
/// `None` when the plan does not image it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Imaging {
    pub rounds: u32,
    pub channels: u32,
    pub map: Vec<Option<(u32, u32)>>,
}

impl Imaging {
    /// Slots in order, `channels` per round: slot `s` -> round `s / channels + 1`, channel
    /// `s % channels + 1` (MERFISH: 16 bits, 2 channels -> 8 rounds).
    pub fn sequential(slots: usize, channels: u32) -> Imaging {
        let channels = channels.max(1);
        let rounds = (slots as u32).div_ceil(channels);
        Imaging {
            rounds,
            channels,
            map: (0..slots as u32)
                .map(|s| Some((s / channels + 1, s % channels + 1)))
                .collect(),
        }
    }

    /// The default plan of a code: binary codes `sequential`; a pseudocolour code images each
    /// pseudocolour in its own hybridisation within the barcoding round, all in `channel`
    /// (seqFISH+: each channel carries its own code), so slot `r * C + c` -> round `r * C + c
    /// + 1`.
    pub fn for_code(code: &Code, channels: u32) -> Imaging {
        match code.kind {
            Kind::Binary { .. } => Imaging::sequential(code.slots(), channels),
            Kind::Pseudocolour { .. } => Imaging {
                rounds: code.slots() as u32,
                channels: 1,
                map: (0..code.slots() as u32).map(|s| Some((s + 1, 1))).collect(),
            },
        }
    }

    /// Unmapped slots (`E0852`), slots outside the plan (`E0853`) and two slots in the same
    /// round and channel (`E0851`: their spots could not be told apart). Slots that no word of
    /// the code uses are not required to be mapped.
    pub fn check(&self, code: &Code) -> Vec<Finding> {
        let mut out = Vec::new();
        let mut used = vec![false; code.slots()];
        for w in &code.words {
            for &s in w {
                used[s as usize] = true;
            }
        }
        let mut seen: Vec<((u32, u32), u32)> = Vec::new();
        for s in 0..code.slots() as u32 {
            match self.map.get(s as usize).copied().flatten() {
                None => {
                    if used[s as usize] {
                        out.push(Finding::UnmappedSlot { slot: s });
                    }
                }
                Some((round, channel)) => {
                    if round == 0 || round > self.rounds || channel == 0 || channel > self.channels
                    {
                        out.push(Finding::SlotOutOfRange {
                            slot: s,
                            round,
                            channel,
                        });
                    } else if let Some(&(_, a)) =
                        seen.iter().find(|(rc, _)| *rc == (round, channel))
                    {
                        out.push(Finding::ChannelConflict {
                            a,
                            b: s,
                            round,
                            channel,
                        });
                    } else {
                        seen.push(((round, channel), s));
                    }
                }
            }
        }
        out
    }

    /// Expected spots per imaging round: for each round, the sum over genes of
    /// `expression[g]` times the number of the gene's slots imaged in that round. With
    /// expression in molecules per cell this is spots per cell in the round; index 0 is round 1.
    pub fn round_density(
        &self,
        code: &Code,
        word_of_gene: &[usize],
        expression: &[f64],
    ) -> Vec<f64> {
        let mut d = vec![0.0; self.rounds as usize];
        for (g, &w) in word_of_gene.iter().enumerate() {
            for &s in &code.words[w] {
                if let Some((r, _)) = self.map.get(s as usize).copied().flatten() {
                    if (1..=self.rounds).contains(&r) {
                        d[(r - 1) as usize] += expression[g];
                    }
                }
            }
        }
        d
    }

    /// Rounds whose expected spots exceed `limit` (`W0852`).
    pub fn density_findings(
        &self,
        code: &Code,
        word_of_gene: &[usize],
        expression: &[f64],
        limit: f64,
    ) -> Vec<Finding> {
        self.round_density(code, word_of_gene, expression)
            .into_iter()
            .enumerate()
            .filter(|(_, x)| *x > limit)
            .map(|(r, spots)| Finding::Density {
                round: r as u32 + 1,
                spots,
                limit,
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary::{constant_weight, Search};
    use crate::pseudocolour::pseudocolour;

    #[test]
    fn merfish_two_colour_plan() {
        let c = constant_weight(16, 4, 4, Search::default()).unwrap().code;
        let im = Imaging::sequential(16, 2);
        assert_eq!(im.rounds, 8);
        assert_eq!(im.map[0], Some((1, 1)));
        assert_eq!(im.map[15], Some((8, 2)));
        assert!(im.check(&c).is_empty());
    }

    #[test]
    fn conflicts_and_gaps() {
        let c = constant_weight(6, 2, 2, Search::default()).unwrap().code;
        let mut im = Imaging::sequential(6, 2);
        im.map[3] = Some((1, 1)); // same as slot 0
        im.map[4] = None;
        im.map[5] = Some((9, 1));
        let f = im.check(&c);
        assert_eq!(
            f,
            vec![
                Finding::ChannelConflict {
                    a: 0,
                    b: 3,
                    round: 1,
                    channel: 1
                },
                Finding::UnmappedSlot { slot: 4 },
                Finding::SlotOutOfRange {
                    slot: 5,
                    round: 9,
                    channel: 1
                },
            ]
        );
    }

    #[test]
    fn density_per_round() {
        let c = constant_weight(4, 2, 2, Search::default()).unwrap().code;
        // Words in order: {0,1} {0,2} {0,3} {1,2} {1,3} {2,3}.
        let im = Imaging::sequential(4, 2); // round 1: slots 0, 1; round 2: slots 2, 3
        let d = im.round_density(&c, &[0, 5], &[10.0, 3.0]);
        assert_eq!(d, vec![20.0, 6.0]);
        let f = im.density_findings(&c, &[0, 5], &[10.0, 3.0], 15.0);
        assert_eq!(
            f,
            vec![Finding::Density {
                round: 1,
                spots: 20.0,
                limit: 15.0
            }]
        );
    }

    #[test]
    fn pseudocolour_plan() {
        let c = pseudocolour(2, 3, true).unwrap();
        let im = Imaging::for_code(&c, 1);
        assert_eq!(im.rounds, 9);
        assert!(im.check(&c).is_empty());
    }
}
