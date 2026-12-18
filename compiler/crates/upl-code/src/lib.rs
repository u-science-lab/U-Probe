//! Encoding core of the UPL compiler (`spec/encoding.md`, ROADMAP section 5, phase A).
//!
//! Pure functions, no I/O:
//!
//! - [`binary`]: constant-weight binary codes with a guaranteed minimum Hamming distance
//!   (MERFISH): exact search for small codes, algebraic constructions and lexicodes otherwise;
//!   every returned code is verified.
//! - [`pseudocolour`]: seqFISH-style codes, one pseudocolour per barcoding round, with an
//!   optional parity round.
//! - [`assign`]: genes to code words (expression-balanced, declaration order or seeded random)
//!   and blank selection.
//! - [`imaging`]: rounds, channels and the slot -> (round, channel) map; channel conflicts and
//!   spot density per round.
//! - [`check`]: the static checks that need no reference (distance, per-slot load, under-probed
//!   genes).
//! - [`orthogonal`]: auxiliary sequences that share no k-mer (absorbs `generate-barcodes` of
//!   U-Probe 0.7.0) and the orthogonality check between given sequences.
//! - [`stdlib`]: the encoding standard library (`compiler/stdlib/encoding/components.tsv`):
//!   published components with their sources.
//!
//! A code word is a sorted list of **slots**. For a binary code a slot is an on-bit (0-based
//! bit position); for a pseudocolour code it is `round * colours + colour` (both 0-based). The
//! assignment, the loads and the imaging map work on slots, so they serve both kinds of code.

pub mod assign;
pub mod binary;
pub mod check;
pub mod code;
pub mod imaging;
pub mod orthogonal;
pub mod pseudocolour;
mod rng;
pub mod stdlib;

pub use assign::{assign, select_blanks, AssignError, Assignment, Order};
pub use binary::{
    best_constant_weight, constant_weight, johnson_bound, BinaryError, Construction, Search,
};
pub use check::{distance_violations, slot_loads, under_probed, Finding};
pub use code::{Code, Kind};
pub use imaging::Imaging;
pub use orthogonal::{generate as generate_orthogonal, OrthoError, OrthoOptions};
pub use pseudocolour::{pseudocolour, PseudocolourError};
