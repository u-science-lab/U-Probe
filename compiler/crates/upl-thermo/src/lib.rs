//! Nearest-neighbour thermodynamics of the U-Probe compiler (`compiler/spec/thermo.md`).
//!
//! - [`params`]: the parameter tables of `params/`, transcribed from the primary papers with a
//!   source per value, embedded at compile time.
//! - [`Model`]: one choice of parameter sets ([`Spec`]): DNA/DNA (SantaLucia 1998 or
//!   SantaLucia & Hicks 2004) or RNA/DNA (Sugimoto 1995, Banerjee 2020, Banerjee 2020 1 M),
//!   mismatches, dangling ends, bulges, loops, salt and formamide terms.
//! - [`Engine`]: a model at [`Conditions`] (temperature, Na+, Mg2+, dNTP, formamide, strand
//!   concentration). [`Engine::evaluate`] scores a given [`Alignment`];
//!   [`Engine::best_duplex`] finds the most stable duplex of two strands (a two-strand dynamic
//!   programme with mismatches, bulges and internal loops); [`Engine::hairpin`] is the DNA
//!   minimum free energy of one strand without multibranch loops.
//! - [`tm`], [`tm_probe_excess`], [`bound_fraction`]: two-state melting temperature and
//!   occupancy.
//! - LNA nucleotides in one strand of a DNA/DNA duplex (Owczarzy 2011): an optional mask per
//!   strand, [`Engine::evaluate_lna`] with [`LnaColumns`] and [`Engine::best_duplex_lna`].
//!   Without a mask every result is the DNA one.
//!
//! Every [`Energy`] lists its terms (set and key of each parameter, so [`params::db`] gives its
//! source) and [`Flags`] naming every stand-in or approximation used.
//!
//! No code of primer3, ViennaRNA, NUPACK, UNAFold or MELTING was read or translated; they were
//! used only as black boxes for the cross-checks of the specification.

#[cfg(test)]
mod check_tests;
pub mod complex;
mod conditions;
mod dp;
mod energy;
mod envelope;
mod hairpin;
mod lna;
mod model;
pub mod params;
pub mod validation;

pub use conditions::{bound_fraction, free_magnesium, tm, tm_probe_excess, Conditions};
pub use dp::Duplex;
pub use energy::{Alignment, Energy, Flags, Term, TermKind};
pub use envelope::{Envelope, SeedShape};
pub use hairpin::Hairpin;
pub use lna::{parse_lna, LnaColumns, LNA_MISMATCH_SET, LNA_NN_SET};
pub use model::{
    Bulge1, DnaSet, Engine, FormamideModel, HybridMismatches, HybridSet, Model, SaltModel, Spec,
    Target,
};

/// Gas constant, kcal/(mol K).
pub const R: f64 = 1.987_204_258_640_83e-3;
/// 0 C in kelvin.
pub const KELVIN: f64 = 273.15;
/// 37 C in kelvin: the reference temperature of every table.
pub const T37: f64 = 310.15;

/// Errors of the public functions.
#[derive(Debug, Clone, PartialEq)]
pub enum ThermoError {
    /// A letter other than `A C G T U` (either case) or the gap `-`.
    BadBase(char),
    /// The two rows of an alignment differ in length.
    Unaligned,
    /// A column with a gap on both strands.
    EmptyColumn(usize),
    /// No Watson-Crick pair in the alignment.
    NoPair,
    /// A single unpaired base on each strand between two pairs (before the pair in this
    /// column) that are complementary: no parameter describes them unpaired.
    UnpairedComplement(usize),
    /// A hairpin was asked of a model of RNA/DNA duplexes.
    NotDna,
    /// Conditions outside what the equations accept (e.g. no cations at all).
    BadConditions(String),
    /// An LNA mask that does not fit its strand or alignment.
    LnaMask(String),
}

impl std::fmt::Display for ThermoError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ThermoError::BadBase(c) => write!(f, "not a nucleotide: {c:?}"),
            ThermoError::Unaligned => write!(f, "the two rows of the alignment differ in length"),
            ThermoError::EmptyColumn(i) => write!(f, "column {i} has a gap on both strands"),
            ThermoError::NoPair => write!(f, "the alignment has no Watson-Crick pair"),
            ThermoError::UnpairedComplement(i) => write!(
                f,
                "complementary bases left unpaired as a single mismatch before column {i}"
            ),
            ThermoError::NotDna => write!(f, "hairpins need a DNA/DNA model"),
            ThermoError::BadConditions(m) => write!(f, "conditions: {m}"),
            ThermoError::LnaMask(m) => write!(f, "LNA mask: {m}"),
        }
    }
}

impl std::error::Error for ThermoError {}

/// Base codes: A 0, C 1, G 2, T/U 3; [`GAP`] 4.
pub const GAP: u8 = 4;

/// The code of one letter (`-` is [`GAP`]).
pub fn base(b: u8) -> Result<u8, ThermoError> {
    match b.to_ascii_uppercase() {
        b'A' => Ok(0),
        b'C' => Ok(1),
        b'G' => Ok(2),
        b'T' | b'U' => Ok(3),
        b'-' => Ok(GAP),
        _ => Err(ThermoError::BadBase(b as char)),
    }
}

/// The codes of a sequence (no gaps allowed).
pub fn encode(seq: &[u8]) -> Result<Vec<u8>, ThermoError> {
    seq.iter()
        .map(|&b| match base(b)? {
            GAP => Err(ThermoError::BadBase('-')),
            c => Ok(c),
        })
        .collect()
}

/// The reverse complement of a DNA sequence (letters `ACGT`, `U` read as `T`).
pub fn revcomp(seq: &[u8]) -> Result<Vec<u8>, ThermoError> {
    Ok(encode(seq)?
        .iter()
        .rev()
        .map(|&c| b"TGCA"[c as usize])
        .collect())
}

/// Watson-Crick (A-T/U, G-C).
#[inline]
pub(crate) fn wc(a: u8, b: u8) -> bool {
    a < 4 && b < 4 && a + b == 3
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn letters() {
        assert_eq!(
            encode(b"ACGTUacgtu").unwrap(),
            vec![0, 1, 2, 3, 3, 0, 1, 2, 3, 3]
        );
        assert_eq!(encode(b"AN"), Err(ThermoError::BadBase('N')));
        assert_eq!(revcomp(b"AACG").unwrap(), b"CGTT");
        assert!(wc(0, 3) && wc(1, 2) && !wc(2, 3) && !wc(0, 0));
    }
}
