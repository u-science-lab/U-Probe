//! Native sequence kernels of the UPL compiler: the sequence type and every measurement that
//! needs neither reference data nor an external program.
//!
//! The kernels reproduce U-Probe 0.7.0 (`uprobe/core`); `tests/golden.rs` holds them to golden
//! values written by the Python functions themselves (`compiler/tools/gen_seq_golden.py`).
//! Formulas, sources of constants, tolerances and the places where 0.7.0 is surprising are in
//! `compiler/spec/kernels.md`.
//!
//! Kernels take `&[u8]` and are defined on any text, as the Python functions are; a [`Seq`]
//! (upper-case IUPAC DNA, the only thing a UPL protocol can build) is passed with
//! [`Seq::as_bytes`].

pub mod composition;
pub mod pattern;
pub mod seq;
pub mod tm;

pub use composition::{
    base_fraction, gc, length, max_homopolymer, max_tandem_repeat, max_window_count, self_match,
    spread, spread_int, Bases, BasesError, Positions,
};
pub use pattern::{matches, Pattern, PatternError};
pub use seq::{complement, resolve_slice, reverse_complement_text, Seq, SeqError, SliceError};
pub use tm::{
    rna_dna_dg37, tm, tm_merfish_design, tm_multi_padlock_design, tm_oligominer, tm_primer3,
    Conditions, TmMethod,
};

/// Where a measurement of the specification (section 9) is computed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Kernel {
    /// A pure function of this crate.
    Native,
    /// A function of the sequence alone, but not available natively: the executor routes it to
    /// a back end or plugin.
    External(ExternalTool),
    /// Needs reference data (genome, transcriptome, annotation) or the candidate's position:
    /// outside this crate.
    Reference,
}

/// The program or library a sequence-only measurement needs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExternalTool {
    /// ViennaRNA minimum free energy folding (`fold`; 0.7.0 `fold_score`, and the legacy
    /// `blocks`, which UPL removes).
    ViennaRna,
}

impl ExternalTool {
    pub fn name(self) -> &'static str {
        match self {
            ExternalTool::ViennaRna => "ViennaRNA",
        }
    }
}

/// The measurement functions with their kernels, in the order of the specification's table,
/// then `blocks` (0.7.0 only).
pub const MEASUREMENTS: &[(&str, Kernel)] = &[
    ("gc", Kernel::Native),
    ("length", Kernel::Native),
    ("base_fraction", Kernel::Native),
    ("max_homopolymer", Kernel::Native),
    ("max_window_count", Kernel::Native),
    ("max_tandem_repeat", Kernel::Native),
    ("tm", Kernel::Native),
    ("fold", Kernel::External(ExternalTool::ViennaRna)),
    ("rna_dna_dg37", Kernel::Native),
    ("self_match", Kernel::Native),
    ("mapped_genes", Kernel::Reference),
    ("mapped_sites", Kernel::Reference),
    ("kmer_count", Kernel::Reference),
    ("spread", Kernel::Native),
    ("matches", Kernel::Native),
    ("start", Kernel::Reference),
    ("end", Kernel::Reference),
    ("blocks", Kernel::External(ExternalTool::ViennaRna)),
];

/// The kernel of a measurement function; `None` for an unknown name.
pub fn kernel(measurement: &str) -> Option<Kernel> {
    MEASUREMENTS
        .iter()
        .find(|(name, _)| *name == measurement)
        .map(|&(_, kernel)| kernel)
}

/// The answer of this crate to a request for a measurement it does not compute.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NotNative {
    pub measurement: &'static str,
    pub needs: ExternalTool,
}

impl std::fmt::Display for NotNative {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "`{}` is not available natively: it needs {}",
            self.measurement,
            self.needs.name()
        )
    }
}

impl std::error::Error for NotNative {}

/// `fold(s, at:)`: minus the minimum free energy of `s` folded as RNA. Not implemented here.
pub fn fold(_seq: &[u8], _temperature_c: f64) -> Result<f64, NotNative> {
    Err(NotNative {
        measurement: "fold",
        needs: ExternalTool::ViennaRna,
    })
}

/// 0.7.0 `blocks`: paired bases of the folded sequence. Not implemented here (and not in UPL).
pub fn blocks(_seq: &[u8], _offset: usize) -> Result<usize, NotNative> {
    Err(NotNative {
        measurement: "blocks",
        needs: ExternalTool::ViennaRna,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn routing() {
        assert_eq!(kernel("tm"), Some(Kernel::Native));
        assert_eq!(
            kernel("fold"),
            Some(Kernel::External(ExternalTool::ViennaRna))
        );
        assert_eq!(kernel("kmer_count"), Some(Kernel::Reference));
        assert_eq!(kernel("nope"), None);
        assert_eq!(
            fold(b"ACGU", 37.0).unwrap_err().needs,
            ExternalTool::ViennaRna
        );
        assert!(blocks(b"ACGU", 0)
            .unwrap_err()
            .to_string()
            .contains("ViennaRNA"));
    }
}
