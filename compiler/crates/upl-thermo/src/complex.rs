//! Multi-strand complexes as a partition function over declared assembly states
//! (`compiler/spec/thermo.md` 16).
//!
//! Not a structure prediction. The caller declares the strands, the helices between them
//! and which helix ends meet in a junction; a state is a set of strands that holds the
//! anchor and is connected through the declared helices, with every declared helix between
//! two present strands fully formed and nothing else paired. This module sums those states.
//! It reads no parameter table: the helix energies, the one initiation value and the strand
//! folds are computed by the caller with the duplex and hairpin models of this crate, and
//! the junction energy is the caller's number.

use crate::{KELVIN, R};

/// The most strands of one complex: the states are enumerated (at most 2^(n-1)).
pub const MAX_STRANDS: usize = 8;

/// The declared assembly: strands by number, helices as pairs of strands, junctions as the
/// helices that meet in them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Topology {
    pub strands: usize,
    /// The two strands of each helix.
    pub helices: Vec<(usize, usize)>,
    /// Per junction, the helices (indices into `helices`) whose ends meet in it.
    pub junctions: Vec<Vec<usize>>,
}

/// The numbers of one evaluation, kcal/mol at the conditions.
#[derive(Debug, Clone, Copy)]
pub struct Energies<'a> {
    /// The free energy of each helix as a duplex of its own, duplex initiation included.
    pub helix_dg: &'a [f64],
    /// The fold of each strand alone (`<= 0`; 0 when ignored).
    pub strand_fold: &'a [f64],
    /// One duplex initiation: a state of k strands and h helices carries h of them in
    /// `helix_dg` and should carry k - 1, so `(k - 1 - h)` times this value is added.
    pub initiation: f64,
    /// The declared free energy of one complete junction.
    pub junction: f64,
}

impl Topology {
    /// The strand every state holds: the first one, or the second when the first is removed.
    pub fn anchor(&self, without: Option<usize>) -> usize {
        if without == Some(0) {
            1
        } else {
            0
        }
    }

    fn connected(&self, state: u32, anchor: usize) -> bool {
        let mut seen = 1u32 << anchor;
        loop {
            let mut grown = seen;
            for &(a, b) in &self.helices {
                let (ma, mb) = (1u32 << a, 1u32 << b);
                if state & ma != 0 && state & mb != 0 && (seen & ma != 0) != (seen & mb != 0) {
                    grown |= ma | mb;
                }
            }
            if grown == seen {
                return seen == state;
            }
            seen = grown;
        }
    }

    /// The assembly states as bit sets of strands, in increasing order: every set that holds
    /// the anchor, leaves out `without`, and is connected through the helices.
    pub fn states(&self, without: Option<usize>) -> Vec<u32> {
        let anchor = self.anchor(without);
        if self.strands == 0 || self.strands > MAX_STRANDS || anchor >= self.strands {
            return Vec::new();
        }
        let removed = without.map_or(0, |w| 1u32 << w);
        (0..1u32 << self.strands)
            .filter(|s| s & (1 << anchor) != 0 && s & removed == 0)
            .filter(|s| self.connected(*s, anchor))
            .collect()
    }

    /// The state of all strands (but `without`); `None` when the helices do not connect them.
    pub fn full(&self, without: Option<usize>) -> Option<u32> {
        let all = ((1u32 << self.strands) - 1) & !without.map_or(0, |w| 1u32 << w);
        let anchor = self.anchor(without);
        (anchor < self.strands && self.connected(all, anchor)).then_some(all)
    }

    /// The helices of a state: those whose two strands are present.
    pub fn helices_of(&self, state: u32) -> impl Iterator<Item = usize> + '_ {
        self.helices
            .iter()
            .enumerate()
            .filter(move |(_, (a, b))| state & (1 << a) != 0 && state & (1 << b) != 0)
            .map(|(i, _)| i)
    }

    /// The junctions of a state: those whose helices are all present.
    pub fn junctions_of(&self, state: u32) -> usize {
        let present = |h: &usize| {
            let (a, b) = self.helices[*h];
            state & (1 << a) != 0 && state & (1 << b) != 0
        };
        self.junctions
            .iter()
            .filter(|j| j.iter().all(present))
            .count()
    }

    /// The free energy of a state against its free strands at 1 M: the helices, the
    /// initiation count set to one per strand joined, and the complete junctions. Strand
    /// folds and concentrations are not in it.
    pub fn state_dg(&self, state: u32, e: &Energies) -> f64 {
        let mut dg = 0.0;
        let mut helices = 0i64;
        for h in self.helices_of(state) {
            dg += e.helix_dg[h];
            helices += 1;
        }
        let joined = i64::from(state.count_ones()) - 1;
        if joined != helices {
            dg += (joined - helices) as f64 * e.initiation;
        }
        let junctions = self.junctions_of(state);
        if junctions != 0 {
            dg += junctions as f64 * e.junction;
        }
        dg
    }

    /// `state_dg` of the full state; NaN when the helices do not connect the strands.
    pub fn full_dg(&self, e: &Energies, without: Option<usize>) -> f64 {
        self.full(without).map_or(f64::NAN, |s| self.state_dg(s, e))
    }

    /// The exponent of a state relative to the anchor alone: `(dG - folds - RT n ln c) / RT`
    /// with `n` the strands besides the anchor, each at concentration `c` and each set
    /// against its own fold. The weight of the state is `exp(-x)`.
    fn exponent(&self, state: u32, anchor: usize, e: &Energies, rt: f64, ln_c: f64) -> f64 {
        let mut fold = 0.0;
        let mut n = 0.0;
        for s in 0..self.strands {
            if s != anchor && state & (1 << s) != 0 {
                fold += e.strand_fold[s].min(0.0);
                n += 1.0;
            }
        }
        let dg_eff = self.state_dg(state, e) - fold;
        (dg_eff - rt * (n * ln_c)) / rt
    }

    /// The fraction of the anchor that is in the full state: `w_full / sum of w` over the
    /// states, at `temperature_c` with every other strand in excess at `strand_m` mol/L.
    /// 0 when the helices do not connect the strands. For two strands and one helix this is
    /// [`crate::bound_fraction`], operation for operation.
    pub fn fraction(
        &self,
        e: &Energies,
        without: Option<usize>,
        temperature_c: f64,
        strand_m: f64,
    ) -> f64 {
        let Some(full) = self.full(without) else {
            return 0.0;
        };
        let anchor = self.anchor(without);
        let rt = R * (temperature_c + KELVIN);
        let ln_c = strand_m.ln();
        let x_full = self.exponent(full, anchor, e, rt, ln_c);
        // w_S / w_full = exp(x_full - x_S); the full state itself is the 1.
        let mut sum = 1.0;
        for s in self.states(without) {
            if s != full {
                sum += (x_full - self.exponent(s, anchor, e, rt, ln_c)).exp();
            }
        }
        1.0 / sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn three_way() -> Topology {
        // target 0, two probes 1 and 2: each on the target, and a stem between them.
        Topology {
            strands: 3,
            helices: vec![(0, 1), (0, 2), (1, 2)],
            junctions: vec![vec![0, 1, 2]],
        }
    }

    #[test]
    fn two_strands_are_the_bound_fraction() {
        let t = Topology {
            strands: 2,
            helices: vec![(0, 1)],
            junctions: vec![],
        };
        for (dg, fold, temp, c) in [
            (-18.3, -1.2, 37.0, 2.6e-9),
            (-7.01, 0.0, 22.0, 5e-8),
            (-25.5, -3.4, 47.0, 1e-6),
            (3.0, 0.0, 37.0, 1e-9),
        ] {
            let e = Energies {
                helix_dg: &[dg],
                strand_fold: &[0.0, fold],
                initiation: 1.96,
                junction: 5.0,
            };
            assert_eq!(
                t.fraction(&e, None, temp, c),
                crate::bound_fraction(dg, fold, temp, c)
            );
            assert_eq!(t.full_dg(&e, None), dg);
        }
    }

    #[test]
    fn states_of_a_three_way_junction() {
        let t = three_way();
        assert_eq!(t.states(None), vec![0b001, 0b011, 0b101, 0b111]);
        // Without the target the second strand anchors.
        assert_eq!(t.states(Some(0)), vec![0b010, 0b110]);
        assert_eq!(t.full(Some(0)), Some(0b110));
        let e = Energies {
            helix_dg: &[-20.0, -21.0, -9.0],
            strand_fold: &[0.0, 0.0, 0.0],
            initiation: 2.0,
            junction: 1.5,
        };
        // Three helices, two strands joined: one initiation too many is taken out.
        assert_eq!(t.state_dg(0b111, &e), -20.0 - 21.0 - 9.0 - 2.0 + 1.5);
        assert_eq!(t.state_dg(0b011, &e), -20.0);
        assert_eq!(t.full_dg(&e, Some(0)), -9.0);
    }

    /// A second implementation, written from the definition and sharing no code with the
    /// one under test: every subset by recursion, reachability by depth-first search on an
    /// adjacency matrix, weights as plain Boltzmann factors times concentrations.
    fn brute_force(
        t: &Topology,
        e: &Energies,
        without: Option<usize>,
        temperature_c: f64,
        c: f64,
    ) -> (f64, f64, usize) {
        let n = t.strands;
        let rt = R * (temperature_c + KELVIN);
        let present: Vec<usize> = (0..n).filter(|s| Some(*s) != without).collect();
        let anchor = present[0];
        let mut adjacent = vec![vec![false; n]; n];
        for &(a, b) in &t.helices {
            adjacent[a][b] = true;
            adjacent[b][a] = true;
        }
        fn subsets(rest: &[usize], chosen: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
            match rest.split_first() {
                None => out.push(chosen.clone()),
                Some((first, tail)) => {
                    subsets(tail, chosen, out);
                    chosen.push(*first);
                    subsets(tail, chosen, out);
                    chosen.pop();
                }
            }
        }
        let mut all = Vec::new();
        subsets(&present, &mut Vec::new(), &mut all);
        let (mut total, mut full_weight, mut full_dg, mut states) = (0.0, 0.0, f64::NAN, 0);
        for set in all {
            if !set.contains(&anchor) {
                continue;
            }
            let mut reached = vec![anchor];
            let mut stack = vec![anchor];
            while let Some(s) = stack.pop() {
                for &o in &set {
                    if adjacent[s][o] && !reached.contains(&o) {
                        reached.push(o);
                        stack.push(o);
                    }
                }
            }
            if reached.len() != set.len() {
                continue;
            }
            states += 1;
            let formed: Vec<usize> = (0..t.helices.len())
                .filter(|h| set.contains(&t.helices[*h].0) && set.contains(&t.helices[*h].1))
                .collect();
            let mut dg: f64 = formed.iter().map(|h| e.helix_dg[*h]).sum();
            dg += (set.len() as f64 - 1.0 - formed.len() as f64) * e.initiation;
            for j in &t.junctions {
                if j.iter().all(|h| formed.contains(h)) {
                    dg += e.junction;
                }
            }
            let mut weight = (-dg / rt).exp();
            for &s in &set {
                if s != anchor {
                    weight *= c * (e.strand_fold[s].min(0.0) / rt).exp();
                }
            }
            total += weight;
            if set.len() == present.len() {
                full_weight = weight;
                full_dg = dg;
            }
        }
        (full_weight / total, full_dg, states)
    }

    /// A small deterministic generator (no dependency): values in [0, 1).
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn four_strands() -> Topology {
        // The three-way junction with an amplifier (3) docked on both probes: two junctions.
        Topology {
            strands: 4,
            helices: vec![(1, 0), (2, 0), (1, 2), (1, 3), (2, 3)],
            junctions: vec![vec![0, 1, 2], vec![2, 3, 4]],
        }
    }

    #[test]
    fn the_states_are_those_of_a_brute_force_enumeration() {
        let mut rng = Lcg(7);
        // The amplifier (3) is in a state only with a probe it docks on: 7 states, not 8.
        for (t, expected_states) in [(three_way(), 4), (four_strands(), 7)] {
            for _ in 0..200 {
                // Weak helices, so that no state dwarfs the others and all of them count.
                let helix_dg: Vec<f64> = t.helices.iter().map(|_| -12.0 * rng.next()).collect();
                let strand_fold: Vec<f64> = (0..t.strands).map(|_| -3.0 * rng.next()).collect();
                let e = Energies {
                    helix_dg: &helix_dg,
                    strand_fold: &strand_fold,
                    initiation: 1.0 + 2.0 * rng.next(),
                    junction: -3.0 + 6.0 * rng.next(),
                };
                let temp = 20.0 + 40.0 * rng.next();
                let c = 10f64.powf(-9.0 + 4.0 * rng.next());
                let (fraction, dg, states) = brute_force(&t, &e, None, temp, c);
                assert_eq!(states, expected_states);
                assert_eq!(t.states(None).len(), states);
                let got = t.fraction(&e, None, temp, c);
                assert!(
                    (got - fraction).abs() <= 1e-12 * fraction.max(1e-300),
                    "{got} vs {fraction}"
                );
                assert!((t.full_dg(&e, None) - dg).abs() < 1e-12);
                for w in 0..t.strands {
                    let (fraction, dg, states) = brute_force(&t, &e, Some(w), temp, c);
                    assert_eq!(t.states(Some(w)).len(), states);
                    let got = t.fraction(&e, Some(w), temp, c);
                    if fraction.is_nan() || t.full(Some(w)).is_none() {
                        // The rest does not hold together: no full state.
                        assert_eq!(got, 0.0);
                        assert!(t.full_dg(&e, Some(w)).is_nan());
                        continue;
                    }
                    assert!(
                        (got - fraction).abs() <= 1e-12 * fraction.max(1e-300),
                        "without {w}: {got} vs {fraction}"
                    );
                    assert!((t.full_dg(&e, Some(w)) - dg).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn the_fraction_falls_with_the_junction_energy_and_rises_with_the_concentration() {
        let mut rng = Lcg(11);
        for t in [three_way(), four_strands()] {
            for _ in 0..100 {
                let helix_dg: Vec<f64> = t.helices.iter().map(|_| -12.0 * rng.next()).collect();
                let strand_fold: Vec<f64> = (0..t.strands).map(|_| -2.0 * rng.next()).collect();
                let initiation = 1.0 + 2.0 * rng.next();
                let at = |junction: f64, c: f64, without: Option<usize>| {
                    let e = Energies {
                        helix_dg: &helix_dg,
                        strand_fold: &strand_fold,
                        initiation,
                        junction,
                    };
                    t.fraction(&e, without, 37.0, c)
                };
                for without in [None, Some(0)] {
                    let by_junction: Vec<f64> = [-4.0, -2.0, 0.0, 2.0, 4.0]
                        .iter()
                        .map(|j| at(*j, 1e-7, without))
                        .collect();
                    assert!(
                        by_junction.windows(2).all(|w| w[0] >= w[1]),
                        "{by_junction:?}"
                    );
                    // Without the target the three-strand complex is one helix: no junction.
                    if without.is_none() {
                        assert!(by_junction[0] > by_junction[4]);
                    }
                    let by_c: Vec<f64> = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6]
                        .iter()
                        .map(|c| at(0.5, *c, without))
                        .collect();
                    assert!(by_c.windows(2).all(|w| w[0] <= w[1]), "{by_c:?}");
                    assert!(by_c[0] < by_c[4]);
                }
            }
        }
    }

    #[test]
    fn a_chain_cut_in_the_middle_has_no_full_state() {
        let t = Topology {
            strands: 3,
            helices: vec![(0, 1), (1, 2)],
            junctions: vec![],
        };
        assert_eq!(t.full(Some(1)), None);
        let e = Energies {
            helix_dg: &[-10.0, -10.0],
            strand_fold: &[0.0; 3],
            initiation: 2.0,
            junction: 0.0,
        };
        assert_eq!(t.fraction(&e, Some(1), 37.0, 1e-6), 0.0);
        assert!(t.full_dg(&e, Some(1)).is_nan());
        // Strand 2 alone on the anchor is no state: it has no helix with it.
        assert_eq!(t.states(None), vec![0b001, 0b011, 0b111]);
    }
}
