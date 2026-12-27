//! The energy of a given duplex alignment: the loop decomposition (`thermo.md` 3) shared by
//! [`crate::Engine::evaluate`], the duplex search and the hairpin search.

use crate::conditions::SaltInput;
use crate::lna::{slot, LnaColumns};
use crate::model::{ix3, ix4, Bulge1, Engine, HybridMismatches, Init, Target, P};
use crate::{base, wc, ThermoError, GAP, T37};

/// Stand-ins and approximations used by an energy (for the lock file).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Hash)]
pub struct Flags(pub u32);

impl Flags {
    pub const NONE: Flags = Flags(0);
    /// An RNA/DNA mismatch scored with the DNA/DNA value of the same mismatch.
    pub const HYBRID_MISMATCH_STANDIN: Flags = Flags(1);
    /// An RNA/DNA bulge, internal loop or dangling end scored with DNA/DNA values.
    pub const HYBRID_LOOP_STANDIN: Flags = Flags(1 << 1);
    /// An RNA/DNA salt correction away from the set's reference [Na+] (DNA equations).
    pub const HYBRID_SALT_STANDIN: Flags = Flags(1 << 2);
    /// A terminal mismatch (duplex end, internal loop, hairpin loop) scored as the sum of the
    /// two dangling ends: DNA terminal-mismatch parameters are unpublished.
    pub const TERMINAL_MISMATCH_STANDIN: Flags = Flags(1 << 3);
    /// A mismatch next to a terminal pair: the mismatch sets were fitted on internal ones.
    pub const PENULTIMATE_MISMATCH: Flags = Flags(1 << 4);
    /// A loop longer than SantaLucia & Hicks 2004 Table 4 (Jacobson-Stockmayer from 30).
    pub const LOOP_EXTRAPOLATED: Flags = Flags(1 << 5);
    /// Linear formamide approximation (see FormamideModel).
    pub const FORMAMIDE_LINEAR: Flags = Flags(1 << 6);
    /// Mg2+ given but the salt model (SantaLucia) has no Mg2+ term.
    pub const MAGNESIUM_IGNORED: Flags = Flags(1 << 7);
    /// [Na+] outside the range the salt equation was fitted on.
    pub const SALT_OUT_OF_RANGE: Flags = Flags(1 << 8);
    /// Formamide given but not applied (hairpins: no published unimolecular m-value).
    pub const FORMAMIDE_NOT_APPLIED: Flags = Flags(1 << 9);
    /// A complex: only the declared helices, each fully formed or absent; no other pairing,
    /// no partly formed helix, no strand in two places (`complex.rs`).
    pub const COMPLEX_DECLARED_HELICES: Flags = Flags(1 << 10);
    /// A complex: a junction scored with the energy the user declared, not a parameter.
    pub const COMPLEX_JUNCTION_DECLARED: Flags = Flags(1 << 11);
    /// A complex with more helices than strands joined: the surplus duplex initiations are
    /// taken out at the one DNA/DNA value, whichever helix (DNA/DNA or RNA/DNA) closes a ring.
    pub const COMPLEX_INITIATION_SINGLE: Flags = Flags(1 << 12);
    /// A complex: every helix scored as a blunt duplex of its own; no dangling end and no
    /// coaxial stack at a helix end (the junction energy stands for the latter).
    pub const COMPLEX_HELIX_ENDS_BLUNT: Flags = Flags(1 << 13);
    /// A complex fraction: the anchor strand limiting, every other strand in excess at the
    /// one `probe` concentration of the conditions.
    pub const COMPLEX_ONE_CONCENTRATION: Flags = Flags(1 << 14);
    /// A complex of identical sites: every site binds with the two-state constant of its
    /// helix, independently of the others, and both strands are finite (mass balance).
    pub const COMPLEX_INDEPENDENT_SITES: Flags = Flags(1 << 15);
    /// A complex followed through later steps (`then:`): each step is the equilibrium at
    /// the diluted totals and the value is the lowest; no rate, no lifetime.
    pub const COMPLEX_EQUILIBRIUM_STEPS: Flags = Flags(1 << 16);
    /// A complex of identical sites: one partner strand holds one site; a strand that
    /// bridges two carriers, or two sites of one, is not a state.
    pub const COMPLEX_BRIDGING_NOT_MODELLED: Flags = Flags(1 << 17);
    /// An LNA.LNA base pair, or LNAs on both strands of one stack: no parameter (Owczarzy
    /// 2011 has LNA in one strand only). The stack is the DNA one.
    pub const LNA_PAIR_STANDIN: Flags = Flags(1 << 18);
    /// An LNA in a terminal pair of the helix: the initiation and the dangling ends are the
    /// DNA ones (as Owczarzy 2011 assume; their parameters were measured with LNAs at least
    /// five nucleotides from the ends).
    pub const LNA_TERMINAL_STANDIN: Flags = Flags(1 << 19);
    /// An LNA in or next to a mismatch outside three consecutive LNAs, a tandem mismatch, a
    /// bulge, an internal loop or a dangling end: that term is the DNA one.
    pub const LNA_CONTEXT_AS_DNA: Flags = Flags(1 << 20);
    /// An LNA parameter used away from 1 M Na+ (or with Mg2+): the salt term is the one of
    /// DNA duplexes.
    pub const LNA_SALT_STANDIN: Flags = Flags(1 << 21);
    /// An LNA parameter used on a DNA set other than SantaLucia 1998, on which the LNA
    /// increments are defined.
    pub const LNA_BASE_SET_DIFFERS: Flags = Flags(1 << 22);
    /// An LNA in an RNA/DNA duplex: no parameter; scored as the DNA nucleotide.
    pub const LNA_HYBRID_STANDIN: Flags = Flags(1 << 23);
    /// Set by the caller, not by an energy: the hairpin of a strand with LNA was scored as
    /// DNA next to a duplex scored with LNA parameters (the competitor of `bound_fraction`).
    pub const LNA_HAIRPIN_AS_DNA: Flags = Flags(1 << 24);

    const NAMES: [&'static str; 25] = [
        "hybrid_mismatch_standin",
        "hybrid_loop_standin",
        "hybrid_salt_standin",
        "terminal_mismatch_standin",
        "penultimate_mismatch",
        "loop_extrapolated",
        "formamide_linear",
        "magnesium_ignored",
        "salt_out_of_range",
        "formamide_not_applied",
        "complex_declared_helices",
        "complex_junction_declared",
        "complex_initiation_single",
        "complex_helix_ends_blunt",
        "complex_one_concentration",
        "complex_independent_sites",
        "complex_equilibrium_steps",
        "complex_bridging_not_modelled",
        "lna_pair_standin",
        "lna_terminal_standin",
        "lna_context_as_dna",
        "lna_salt_standin",
        "lna_base_set_differs",
        "lna_hybrid_standin",
        "lna_hairpin_as_dna",
    ];

    pub fn contains(self, other: Flags) -> bool {
        self.0 & other.0 == other.0
    }

    pub fn is_empty(self) -> bool {
        self.0 == 0
    }

    /// The names of the flags set, in a fixed order.
    pub fn names(self) -> Vec<&'static str> {
        Self::NAMES
            .iter()
            .enumerate()
            .filter(|(i, _)| self.0 & (1 << i) != 0)
            .map(|(_, n)| *n)
            .collect()
    }
}

impl std::ops::BitOr for Flags {
    type Output = Flags;
    fn bitor(self, o: Flags) -> Flags {
        Flags(self.0 | o.0)
    }
}

impl std::ops::BitOrAssign for Flags {
    fn bitor_assign(&mut self, o: Flags) {
        self.0 |= o.0;
    }
}

/// What a term is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TermKind {
    Init,
    TerminalAt,
    Symmetry,
    Stack,
    MismatchStack,
    Dangle5,
    Dangle3,
    /// A Tanaka single bulge (replaces the stack of its flanking pairs).
    Bulge1,
    BulgeLoop,
    InternalLoop,
    Asymmetry,
    HairpinLoop,
    /// Triloop or tetraloop bonus.
    LoopBonus,
    ClosingAt,
    Salt,
    Formamide,
}

/// One term of an energy: the parameter `set:key`, its enthalpy and free energy at 37 C
/// (kcal/mol; a salt term has dh 0 and dg37 = -310.15 dS).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Term {
    pub kind: TermKind,
    pub set: &'static str,
    pub key: &'static str,
    pub dh: f64,
    pub dg37: f64,
    /// Loop length for loop terms (an untabulated length is extrapolated from `key`).
    pub n: u16,
    /// True when a value of another duplex type or another motif stands in for a missing one.
    pub stand_in: bool,
}

/// The energy of a duplex (or hairpin) at the conditions of the engine.
#[derive(Debug, Clone, PartialEq)]
pub struct Energy {
    /// kcal/mol.
    pub dh: f64,
    /// kcal/(mol K), salt included.
    pub ds: f64,
    /// Temperature-independent formamide term, kcal/mol.
    pub dg_formamide: f64,
    /// dh - T ds + dg_formamide at the temperature of the conditions, kcal/mol.
    pub dg: f64,
    pub temperature_c: f64,
    /// Two identical strands in a symmetric duplex (symmetry term; x = 1 in [`crate::tm`]).
    pub self_complementary: bool,
    /// Watson-Crick pairs.
    pub pairs: usize,
    pub terms: Vec<Term>,
    pub flags: Flags,
}

/// A duplex as two aligned rows: `top` 5'->3' (the target; for RNA/DNA the RNA), `bottom`
/// 3'->5' (the probe, reversed), base codes with [`GAP`] for no nucleotide. A column of two
/// Watson-Crick bases is a pair; columns between pairs form mismatches, bulges and internal
/// loops; columns outside the outermost pairs are overhangs (only the base next to the helix
/// counts, as a dangling end or with its partner as a terminal mismatch).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    pub top: Vec<u8>,
    pub bottom: Vec<u8>,
}

impl Alignment {
    /// From two letter rows (`top` 5'->3', `bottom` 3'->5', `-` for a gap).
    pub fn parse(top: &str, bottom: &str) -> Result<Alignment, ThermoError> {
        let t: Vec<u8> = top.bytes().map(base).collect::<Result<_, _>>()?;
        let b: Vec<u8> = bottom.bytes().map(base).collect::<Result<_, _>>()?;
        Alignment::from_codes(t, b)
    }

    pub fn from_codes(top: Vec<u8>, bottom: Vec<u8>) -> Result<Alignment, ThermoError> {
        if top.len() != bottom.len() {
            return Err(ThermoError::Unaligned);
        }
        if let Some(i) = (0..top.len()).find(|&i| top[i] == GAP && bottom[i] == GAP) {
            return Err(ThermoError::EmptyColumn(i));
        }
        Ok(Alignment { top, bottom })
    }

    /// An ungapped antiparallel duplex of a target (5'->3') and a probe (5'->3') of the same
    /// length: column i pairs target[i] with probe[len - 1 - i].
    pub fn antiparallel(target: &[u8], probe: &[u8]) -> Result<Alignment, ThermoError> {
        if target.len() != probe.len() {
            return Err(ThermoError::Unaligned);
        }
        let mut bottom = crate::encode(probe)?;
        bottom.reverse();
        Alignment::from_codes(crate::encode(target)?, bottom)
    }

    /// The probe (5'->3') with its perfect complement.
    pub fn perfect(probe: &[u8]) -> Result<Alignment, ThermoError> {
        Alignment::antiparallel(&crate::revcomp(probe)?, probe)
    }

    /// The two rows as letters (`U` for T on top when `rna_top`).
    pub fn rows(&self, rna_top: bool) -> (String, String) {
        let l = |c: u8, rna: bool| match c {
            0 => 'A',
            1 => 'C',
            2 => 'G',
            3 if rna => 'U',
            3 => 'T',
            _ => '-',
        };
        (
            self.top.iter().map(|&c| l(c, rna_top)).collect(),
            self.bottom.iter().map(|&c| l(c, false)).collect(),
        )
    }

    /// Same strand sequences and a duplex symmetric under 180-degree rotation.
    pub(crate) fn symmetric(&self) -> bool {
        self.top.iter().eq(self.bottom.iter().rev())
    }
}

/// Sums of a decomposition.
pub(crate) struct Acc {
    pub dh: f64,
    pub dg: f64,
    /// Nearest-neighbour stacks (for the salt term).
    pub stacks: f64,
    pub flags: Flags,
    pub terms: Option<Vec<Term>>,
    /// An LNA parameter was used (for the salt flag).
    pub lna: bool,
}

impl Acc {
    pub fn new(terms: bool) -> Acc {
        Acc {
            dh: 0.0,
            dg: 0.0,
            stacks: 0.0,
            flags: Flags::NONE,
            terms: if terms {
                Some(Vec::with_capacity(48))
            } else {
                None
            },
            lna: false,
        }
    }

    #[inline]
    pub fn add(&mut self, kind: TermKind, p: &P, n: usize, stand_in: bool) {
        self.dh += p.dh;
        self.dg += p.dg;
        if let Some(t) = &mut self.terms {
            t.push(Term {
                kind,
                set: p.set,
                key: p.key,
                dh: p.dh,
                dg37: p.dg,
                n: n as u16,
                stand_in,
            });
        }
    }
}

#[inline]
fn is_at(a: u8) -> bool {
    a == 0 || a == 3
}

impl Engine<'_> {
    #[inline]
    fn hybrid(&self) -> bool {
        self.model.spec.target == Target::Rna
    }

    /// A Watson-Crick stack, top 5'-a b-3' / bottom 3'-c d-5'.
    #[inline]
    pub(crate) fn stack(&self, acc: &mut Acc, a: u8, b: u8, c: u8, d: u8) {
        let t = if self.hybrid() {
            &self.model.hyb
        } else {
            &self.model.dna
        };
        let p = t[ix4(a, b, c, d)].expect("every Watson-Crick stack is tabulated");
        acc.add(TermKind::Stack, &p, 0, false);
        acc.stacks += 1.0;
    }

    /// An LNA that no parameter describes where it is, scored as the DNA nucleotide.
    #[inline]
    fn lna_as_dna(&self, acc: &mut Acc, terminal: bool) {
        acc.flags |= if self.hybrid() {
            Flags::LNA_HYBRID_STANDIN
        } else if terminal {
            Flags::LNA_TERMINAL_STANDIN
        } else {
            Flags::LNA_CONTEXT_AS_DNA
        };
    }

    #[inline]
    fn lna_used(&self, acc: &mut Acc) {
        acc.lna = true;
        if !self.model.spec.lna_on_reference_set() {
            acc.flags |= Flags::LNA_BASE_SET_DIFFERS;
        }
    }

    /// [`Engine::stack`] with LNA marks: bit 0 `a`, bit 1 `b`, bit 2 `c`, bit 3 `d`. With LNA
    /// in one strand only the doublet of Owczarzy 2011 Table 2 (as an increment on the DNA
    /// stack of the model); with LNA in both strands, or in an RNA/DNA duplex, the stack
    /// without LNA and a flag.
    #[inline]
    pub(crate) fn stack_lna(&self, acc: &mut Acc, a: u8, b: u8, c: u8, d: u8, l: u8) {
        if l == 0 {
            return self.stack(acc, a, b, c, d);
        }
        let (top, bottom) = (l & 3, l >> 2);
        if self.hybrid() || (top != 0 && bottom != 0) {
            acc.flags |= if self.hybrid() {
                Flags::LNA_HYBRID_STANDIN
            } else {
                Flags::LNA_PAIR_STANDIN
            };
            return self.stack(acc, a, b, c, d);
        }
        // The LNA strand 5'->3': a b on top, d c on the bottom.
        let k = if top != 0 {
            slot(top & 1 != 0, top & 2 != 0, a, b)
        } else {
            slot(bottom & 2 != 0, bottom & 1 != 0, d, c)
        };
        let p = self.model.lna.stack[k].expect("every LNA doublet is tabulated");
        acc.add(TermKind::Stack, &p, 0, false);
        acc.stacks += 1.0;
        self.lna_used(acc);
    }

    /// [`Engine::mismatch`] with LNA marks: bits 0-2 `a x b`, bits 3-5 `c y d`. Three LNAs in
    /// one strand around the mismatch and none in the other: the two doublets of Owczarzy
    /// 2011 Table 3. Any other LNA among the six: the mismatch without LNA and a flag.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn mismatch_lna(
        &self,
        acc: &mut Acc,
        a: u8,
        x: u8,
        b: u8,
        c: u8,
        y: u8,
        d: u8,
        l: u8,
    ) {
        if l == 0 {
            return self.mismatch(acc, a, x, b, c, y, d);
        }
        let t = &self.model.lna.mismatch;
        let doublets = match (self.hybrid(), l & 7, l >> 3) {
            (false, 7, 0) => Some((t[ix4(a, x, c, y)], t[ix4(x, b, y, d)])),
            // The bottom strand 5'->3' is d y c, over b x a.
            (false, 0, 7) => Some((t[ix4(d, y, b, x)], t[ix4(y, c, x, a)])),
            _ => None,
        };
        let Some((p, q)) = doublets else {
            self.lna_as_dna(acc, false);
            return self.mismatch(acc, a, x, b, c, y, d);
        };
        let p = p.expect("every LNA mismatch doublet is tabulated");
        let q = q.expect("every LNA mismatch doublet is tabulated");
        acc.add(TermKind::MismatchStack, &p, 0, false);
        acc.add(TermKind::MismatchStack, &q, 0, false);
        acc.stacks += 2.0;
        self.lna_used(acc);
    }

    /// A single mismatch x/y between pairs a/c and b/d.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn mismatch(&self, acc: &mut Acc, a: u8, x: u8, b: u8, c: u8, y: u8, d: u8) {
        let m = self.model;
        if self.hybrid() {
            if m.spec.hybrid_mismatches == HybridMismatches::Watkins2011 && x == y {
                if let (Some(p), Some(q)) = (m.hyb[ix4(a, x, c, y)], m.hyb[ix4(x, b, y, d)]) {
                    acc.add(TermKind::MismatchStack, &p, 0, false);
                    acc.add(TermKind::MismatchStack, &q, 0, false);
                    acc.stacks += 2.0;
                    return;
                }
            }
            acc.flags |= Flags::HYBRID_MISMATCH_STANDIN;
        }
        let s = self.hybrid();
        let p = m.dna[ix4(a, x, c, y)].expect("every single DNA mismatch is tabulated");
        let q = m.dna[ix4(x, b, y, d)].expect("every single DNA mismatch is tabulated");
        acc.add(TermKind::MismatchStack, &p, 0, s);
        acc.add(TermKind::MismatchStack, &q, 0, s);
        acc.stacks += 2.0;
    }

    /// Tandem G.T mismatches x1/y1, x2/y2 between a/c and b/d (Allawi 1997); false when not
    /// both G.T or when the duplex is a hybrid.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn tandem_gt(
        &self,
        acc: &mut Acc,
        a: u8,
        x1: u8,
        x2: u8,
        b: u8,
        c: u8,
        y1: u8,
        y2: u8,
        d: u8,
    ) -> bool {
        let gt = |x: u8, y: u8| (x == 2 && y == 3) || (x == 3 && y == 2);
        if self.hybrid() || !gt(x1, y1) || !gt(x2, y2) {
            return false;
        }
        let t = &self.model.dna;
        match (
            t[ix4(a, x1, c, y1)],
            t[ix4(x1, x2, y1, y2)],
            t[ix4(x2, b, y2, d)],
        ) {
            (Some(p), Some(q), Some(r)) => {
                for s in [p, q, r] {
                    acc.add(TermKind::MismatchStack, &s, 0, false);
                }
                acc.stacks += 3.0;
                true
            }
            _ => false,
        }
    }

    fn loop_term(&self, acc: &mut Acc, kind: TermKind, table: &[Option<P>], n: usize) {
        let (p, extrapolated) = self.model.loop_init(table, n);
        if extrapolated {
            acc.flags |= Flags::LOOP_EXTRAPOLATED;
        }
        acc.add(kind, &p, n, self.hybrid());
    }

    fn closing_at(&self, acc: &mut Acc, pair_first: u8) {
        if is_at(pair_first) {
            acc.add(
                TermKind::ClosingAt,
                &self.model.closing_at,
                0,
                self.hybrid(),
            );
        }
    }

    /// A bulge of `u` unpaired bases between pairs a/c and b/d. For u = 1, `bulged` is the
    /// bulged base and whether it is on the top strand.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn bulge(
        &self,
        acc: &mut Acc,
        u: usize,
        a: u8,
        c: u8,
        b: u8,
        d: u8,
        bulged: Option<(u8, bool)>,
    ) {
        let m = self.model;
        if self.hybrid() {
            acc.flags |= Flags::HYBRID_LOOP_STANDIN;
        }
        if u == 1 {
            if !self.hybrid() && m.spec.bulge1 == Bulge1::Tanaka2004 {
                let (x, on_top) = bulged.expect("a single bulge names its base");
                // Bulge on the bottom: rotate, the bottom read 5'->3' becomes the top.
                let k = if on_top { ix3(a, x, b) } else { ix3(d, x, c) };
                if let Some(p) = m.bulge1[k] {
                    acc.add(TermKind::Bulge1, &p, 1, false);
                    acc.stacks += 1.0;
                    return;
                }
            }
            self.loop_term(acc, TermKind::BulgeLoop, &m.bulge_loop, 1);
            self.stack(acc, a, b, c, d);
        } else {
            self.loop_term(acc, TermKind::BulgeLoop, &m.bulge_loop, u);
        }
        self.closing_at(acc, a);
        self.closing_at(acc, b);
    }

    /// The terminal mismatch of pair a/c with x 3' of a (top) and y 5' of c (bottom), i.e.
    /// looking from the pair toward the right of the alignment: the sum of the two dangles.
    #[inline]
    pub(crate) fn mismatch_right(&self, acc: &mut Acc, a: u8, c: u8, x: u8, y: u8) {
        self.dangle3(acc, a, x, c);
        self.dangle5(acc, y, c, a);
        acc.flags |= Flags::TERMINAL_MISMATCH_STANDIN;
    }

    /// The terminal mismatch of pair a/c with x 5' of a (top) and y 3' of c (bottom).
    #[inline]
    pub(crate) fn mismatch_left(&self, acc: &mut Acc, a: u8, c: u8, x: u8, y: u8) {
        self.dangle5(acc, x, a, c);
        self.dangle3(acc, c, y, a);
        acc.flags |= Flags::TERMINAL_MISMATCH_STANDIN;
    }

    /// Top-strand 5' dangle x next to pair a/c.
    #[inline]
    fn dangle5(&self, acc: &mut Acc, x: u8, a: u8, c: u8) {
        let p = self.model.dangle5[ix3(x, a, c)].expect("every dangle is tabulated");
        acc.add(TermKind::Dangle5, &p, 0, self.hybrid());
        if self.hybrid() {
            acc.flags |= Flags::HYBRID_LOOP_STANDIN;
        }
    }

    /// Top-strand 3' dangle x next to pair a/c.
    #[inline]
    fn dangle3(&self, acc: &mut Acc, a: u8, x: u8, c: u8) {
        let p = self.model.dangle3[ix3(a, x, c)].expect("every dangle is tabulated");
        acc.add(TermKind::Dangle3, &p, 0, self.hybrid());
        if self.hybrid() {
            acc.flags |= Flags::HYBRID_LOOP_STANDIN;
        }
    }

    /// An internal loop of u1 (top) x u2 (bottom) unpaired bases closed by a/c (left) and
    /// b/d (right); x, y follow a, c; x2, y2 precede b, d (SantaLucia & Hicks 2004 Eq. 12).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn internal(
        &self,
        acc: &mut Acc,
        u1: usize,
        u2: usize,
        a: u8,
        c: u8,
        x: u8,
        y: u8,
        x2: u8,
        y2: u8,
        b: u8,
        d: u8,
    ) {
        let m = self.model;
        if self.hybrid() {
            acc.flags |= Flags::HYBRID_LOOP_STANDIN;
        }
        self.loop_term(acc, TermKind::InternalLoop, &m.internal_loop, u1 + u2);
        let asym = u1.abs_diff(u2);
        if asym > 0 {
            let p = m.asymmetry;
            let q = P {
                dg: p.dg * asym as f64,
                ..p
            };
            acc.add(TermKind::Asymmetry, &q, asym, self.hybrid());
        }
        self.mismatch_right(acc, a, c, x, y);
        self.mismatch_left(acc, b, d, x2, y2);
    }

    /// The left end of a helix at pair a/c: x the top base 5' of a, y the bottom base 3' of c.
    pub(crate) fn left_end(&self, acc: &mut Acc, a: u8, c: u8, x: Option<u8>, y: Option<u8>) {
        match (x, y) {
            (Some(x), Some(y)) => self.mismatch_left(acc, a, c, x, y),
            (Some(x), None) => self.dangle5(acc, x, a, c),
            (None, Some(y)) => self.dangle3(acc, c, y, a),
            (None, None) => {}
        }
    }

    /// The right end of a helix at pair a/c: x the top base 3' of a, y the bottom base 5' of c.
    pub(crate) fn right_end(&self, acc: &mut Acc, a: u8, c: u8, x: Option<u8>, y: Option<u8>) {
        match (x, y) {
            (Some(x), Some(y)) => self.mismatch_right(acc, a, c, x, y),
            (Some(x), None) => self.dangle3(acc, a, x, c),
            (None, Some(y)) => self.dangle5(acc, y, c, a),
            (None, None) => {}
        }
    }

    /// Duplex initiation for terminal pairs `left` and `right` (the first top base of each).
    pub(crate) fn init(&self, acc: &mut Acc, left: u8, right: u8) {
        match &self.model.init {
            Init::PerEnd { gc, at } => {
                for e in [left, right] {
                    acc.add(TermKind::Init, if is_at(e) { at } else { gc }, 0, false);
                }
            }
            Init::PlusTerminalAt { init, at } => {
                acc.add(TermKind::Init, init, 0, false);
                for e in [left, right] {
                    if is_at(e) {
                        acc.add(TermKind::TerminalAt, at, 0, false);
                    }
                }
            }
            Init::Single(p) => acc.add(TermKind::Init, p, 0, false),
            Init::ByTerminals { gc, at } => {
                let p = if is_at(left) && is_at(right) { at } else { gc };
                acc.add(TermKind::Init, p, 0, false);
            }
        }
    }

    /// The free energy of the one duplex initiation term of the parameter set at the
    /// temperature of the conditions; `None` for a set whose initiation is not one value
    /// (by helix end or by terminal pairs). Used where an association is counted that no
    /// single helix stands for (`complex.rs`).
    pub fn initiation_dg(&self) -> Option<f64> {
        match &self.model.init {
            Init::PlusTerminalAt { init, .. } => Some(self.g(init)),
            Init::Single(p) => Some(self.g(p)),
            Init::PerEnd { .. } | Init::ByTerminals { .. } => None,
        }
    }

    /// The energy of a sum at the conditions: salt and formamide added.
    pub(crate) fn finish(
        &self,
        mut acc: Acc,
        salt: SaltInput,
        self_complementary: bool,
        duplex: bool,
    ) -> Energy {
        if self_complementary {
            acc.add(TermKind::Symmetry, &self.model.symmetry, 0, false);
        }
        let (ds_salt, salt_term, f) = self.model.salt(&self.cond, &salt, acc.dh, duplex);
        acc.flags |= f;
        if acc.lna && ds_salt != 0.0 {
            acc.flags |= Flags::LNA_SALT_STANDIN;
        }
        if let (Some(t), Some(s)) = (&mut acc.terms, salt_term) {
            t.push(s);
        }
        let mut dg_formamide = 0.0;
        if self.cond.formamide_pct > 0.0 {
            if duplex {
                let m = self.model.formamide_m;
                dg_formamide = m.dg * self.cond.formamide_pct;
                acc.flags |= Flags::FORMAMIDE_LINEAR;
                if let Some(t) = &mut acc.terms {
                    t.push(Term {
                        kind: TermKind::Formamide,
                        set: m.set,
                        key: m.key,
                        dh: dg_formamide,
                        dg37: dg_formamide,
                        n: 0,
                        stand_in: self.hybrid(),
                    });
                }
            } else {
                acc.flags |= Flags::FORMAMIDE_NOT_APPLIED;
            }
        }
        let ds = (acc.dh - acc.dg) / T37 + ds_salt;
        Energy {
            dh: acc.dh,
            ds,
            dg_formamide,
            dg: acc.dh - self.t * ds + dg_formamide,
            temperature_c: self.cond.temperature_c,
            self_complementary,
            pairs: salt.pairs as usize,
            terms: acc.terms.unwrap_or_default(),
            flags: acc.flags,
        }
    }

    /// The energy of a given alignment, with its terms.
    pub fn evaluate(&self, aln: &Alignment) -> Result<Energy, ThermoError> {
        self.evaluate_with(aln, true, None)
    }

    /// [`Engine::evaluate`] without the list of terms (faster).
    pub fn evaluate_dg(&self, aln: &Alignment) -> Result<Energy, ThermoError> {
        self.evaluate_with(aln, false, None)
    }

    /// [`Engine::evaluate`] of a duplex with LNA nucleotides (`thermo.md` 18). A matched
    /// stack with LNA in one strand, and a single mismatch in the centre of three LNAs of one
    /// strand, take the parameters of Owczarzy 2011; every other LNA is scored as the DNA
    /// nucleotide and flagged (`LNA_PAIR_STANDIN`, `LNA_TERMINAL_STANDIN`,
    /// `LNA_CONTEXT_AS_DNA`, `LNA_HYBRID_STANDIN`), as are the salt term away from 1 M Na+
    /// (`LNA_SALT_STANDIN`) and a DNA set other than SantaLucia 1998
    /// (`LNA_BASE_SET_DIFFERS`). With no LNA in `lna` the result is that of
    /// [`Engine::evaluate`].
    pub fn evaluate_lna(&self, aln: &Alignment, lna: &LnaColumns) -> Result<Energy, ThermoError> {
        self.evaluate_with(aln, true, Some(lna))
    }

    /// [`Engine::evaluate_lna`] without the list of terms (faster).
    pub fn evaluate_dg_lna(
        &self,
        aln: &Alignment,
        lna: &LnaColumns,
    ) -> Result<Energy, ThermoError> {
        self.evaluate_with(aln, false, Some(lna))
    }

    fn evaluate_with(
        &self,
        aln: &Alignment,
        terms: bool,
        lna: Option<&LnaColumns>,
    ) -> Result<Energy, ThermoError> {
        let (t, b) = (&aln.top, &aln.bottom);
        let n = t.len();
        if b.len() != n {
            return Err(ThermoError::Unaligned);
        }
        if let Some(l) = lna {
            l.check(aln)?;
        }
        // LNA marks by column; all false without masks.
        let lt = |i: usize| lna.is_some_and(|l| l.top[i]);
        let lb = |i: usize| lna.is_some_and(|l| l.bottom[i]);
        // LNA among the unpaired bases since the previous pair, by strand, and of the last
        // unpaired base of each strand.
        let (mut ut_lna, mut ub_lna) = (0u32, 0u32);
        let (mut last_top_lna, mut last_bot_lna) = (false, false);
        let mut acc = Acc::new(terms);
        let mut first = None;
        let mut prev: Option<usize> = None;
        // The pair closing the last single mismatch (penultimate when it ends the helix).
        let mut mismatch_close = None;
        let (mut pairs, mut gc, mut mismatch_cols) = (0usize, 0usize, 0usize);
        let (mut last_top, mut last_bot) = (None, None);
        // Unpaired bases since the previous pair.
        let mut ut: Vec<u8> = Vec::new();
        let mut ub: Vec<u8> = Vec::new();
        for i in 0..n {
            if t[i] == GAP && b[i] == GAP {
                return Err(ThermoError::EmptyColumn(i));
            }
            if !wc(t[i], b[i]) {
                if t[i] != GAP {
                    ut.push(t[i]);
                    last_top = Some(t[i]);
                    last_top_lna = lt(i);
                    ut_lna += last_top_lna as u32;
                }
                if b[i] != GAP {
                    ub.push(b[i]);
                    last_bot = Some(b[i]);
                    last_bot_lna = lb(i);
                    ub_lna += last_bot_lna as u32;
                }
                continue;
            }
            pairs += 1;
            if t[i] == 1 || t[i] == 2 {
                gc += 1;
            }
            match prev {
                None => {
                    first = Some(i);
                    self.left_end(&mut acc, t[i], b[i], last_top, last_bot);
                    if lt(i) || lb(i) {
                        self.lna_as_dna(&mut acc, true);
                    }
                    if last_top_lna || last_bot_lna {
                        self.lna_as_dna(&mut acc, false);
                    }
                }
                Some(p) => {
                    let (a, c, bb, d) = (t[p], b[p], t[i], b[i]);
                    // The LNA marks of the two pairs: a, b on top, c, d below.
                    let l =
                        lt(p) as u8 | (lt(i) as u8) << 1 | (lb(p) as u8) << 2 | (lb(i) as u8) << 3;
                    let unpaired_lna = ut_lna + ub_lna > 0;
                    match (ut.len(), ub.len()) {
                        (0, 0) => self.stack_lna(&mut acc, a, bb, c, d, l),
                        (1, 1) => {
                            if wc(ut[0], ub[0]) {
                                return Err(ThermoError::UnpairedComplement(i));
                            }
                            mismatch_cols += 1;
                            if Some(p) == first {
                                acc.flags |= Flags::PENULTIMATE_MISMATCH;
                            }
                            mismatch_close = Some(i);
                            // a x b on top (bits 0-2), c y d below (bits 3-5).
                            let l6 = (l & 1)
                                | ((ut_lna as u8) << 1)
                                | ((l & 2) << 1)
                                | ((l & 4) << 1)
                                | ((ub_lna as u8) << 4)
                                | ((l & 8) << 2);
                            self.mismatch_lna(&mut acc, a, ut[0], bb, c, ub[0], d, l6);
                        }
                        (2, 2)
                            if self
                                .tandem_gt(&mut acc, a, ut[0], ut[1], bb, c, ub[0], ub[1], d) =>
                        {
                            mismatch_cols += 2;
                            if l != 0 || unpaired_lna {
                                self.lna_as_dna(&mut acc, false);
                            }
                        }
                        (u, 0) | (0, u) => {
                            let bulged = if ub.is_empty() {
                                (ut[0], true)
                            } else {
                                (ub[0], false)
                            };
                            self.bulge(&mut acc, u, a, c, bb, d, Some(bulged));
                            if l != 0 || unpaired_lna {
                                self.lna_as_dna(&mut acc, false);
                            }
                        }
                        (u1, u2) => {
                            if l != 0 || unpaired_lna {
                                self.lna_as_dna(&mut acc, false);
                            }
                            mismatch_cols += u1.min(u2);
                            self.internal(
                                &mut acc,
                                u1,
                                u2,
                                a,
                                c,
                                ut[0],
                                ub[0],
                                ut[u1 - 1],
                                ub[u2 - 1],
                                bb,
                                d,
                            );
                        }
                    }
                }
            }
            prev = Some(i);
            ut.clear();
            ub.clear();
            (ut_lna, ub_lna) = (0, 0);
        }
        let Some(last) = prev else {
            return Err(ThermoError::NoPair);
        };
        let first = first.unwrap();
        if mismatch_close == Some(last) {
            acc.flags |= Flags::PENULTIMATE_MISMATCH;
        }
        let right_top = t[last + 1..].iter().copied().find(|&c| c != GAP);
        let right_bot = b[last + 1..].iter().copied().find(|&c| c != GAP);
        self.right_end(&mut acc, t[last], b[last], right_top, right_bot);
        if lna.is_some() {
            if lt(last) || lb(last) {
                self.lna_as_dna(&mut acc, true);
            }
            // The overhanging base next to the helix on each strand.
            let next = |row: &[u8]| (last + 1..n).find(|&i| row[i] != GAP);
            if next(t).is_some_and(lt) || next(b).is_some_and(lb) {
                self.lna_as_dna(&mut acc, false);
            }
        }
        self.init(&mut acc, t[first], t[last]);
        // Two strands with different LNAs are two different molecules.
        let self_comp = !self.hybrid() && aln.symmetric() && lna.is_none_or(LnaColumns::symmetric);
        let salt = SaltInput {
            stacks: acc.stacks,
            pairs: pairs as f64,
            fgc: gc as f64 / pairs as f64,
            nbp: (pairs + mismatch_cols) as f64,
        };
        Ok(self.finish(acc, salt, self_comp, true))
    }
}
