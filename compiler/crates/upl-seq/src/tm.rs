//! Melting temperature (`tm`, four methods) and the Oligostan RNA/DNA duplex energy
//! (`rna_dna_dg37`), with the numerics of U-Probe 0.7.0 (`uprobe/core/attributes/_attributes.py`)
//! and, for `primer3`, of libprimer3 `oligotm.c` as primer3-py 2.4.0 calls it.
//! Formulas, constants and tolerances: `compiler/spec/kernels.md`.

use std::fmt;

/// Hybridization conditions in the units of the 0.7.0 formulas. The executor converts from
/// the UPL quantities (`concentration` in mol/l, `formamide` as a fraction).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conditions {
    /// Monovalent cations, mmol/l (`sodium`, 0.7.0 `na_mM`). > 0.
    pub sodium_mm: f64,
    /// Divalent cations, mmol/l (`magnesium`, `mg_mM`). >= 0.
    pub magnesium_mm: f64,
    /// dNTPs, mmol/l (`dntp`, `dntp_mM`). >= 0.
    pub dntp_mm: f64,
    /// Each oligo, nmol/l (`probe`, `probe_nM`). > 0.
    pub probe_nm: f64,
    /// Formamide, % (v/v), 0-100 (`formamide`, `formamide_pct`).
    pub formamide_pct: f64,
}

impl Conditions {
    /// The values 0.7.0 uses for fields a protocol does not declare (`TM_DEFAULTS`): PCR
    /// conditions. UPL has no such defaults for sodium and probe, and 0 for dNTP.
    pub const LEGACY_0_7: Conditions = Conditions {
        sodium_mm: 50.0,
        magnesium_mm: 0.0,
        dntp_mm: 0.6,
        probe_nm: 50.0,
        formamide_pct: 0.0,
    };
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TmMethod {
    Primer3,
    MultiPadlockDesign,
    MerfishDesign,
    Oligominer,
}

impl TmMethod {
    pub const ALL: [TmMethod; 4] = [
        TmMethod::Primer3,
        TmMethod::MultiPadlockDesign,
        TmMethod::MerfishDesign,
        TmMethod::Oligominer,
    ];

    /// The enumeration word of `tm(method:)`.
    pub fn name(self) -> &'static str {
        match self {
            TmMethod::Primer3 => "primer3",
            TmMethod::MultiPadlockDesign => "multi_padlock_design",
            TmMethod::MerfishDesign => "merfish_design",
            TmMethod::Oligominer => "oligominer",
        }
    }

    pub fn from_name(name: &str) -> Option<TmMethod> {
        TmMethod::ALL.into_iter().find(|m| m.name() == name)
    }
}

/// primer3-py refuses the sequence (it raises `ValueError`; 0.7.0 does not catch it and the
/// run stops): a character other than `ACGT`, in either case.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TmError {
    /// 0-based offset of the first such character.
    pub offset: usize,
    pub byte: u8,
}

impl fmt::Display for TmError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "sequence contains non-ACGT base {:?} at position {}",
            self.byte as char, self.offset
        )
    }
}

impl std::error::Error for TmError {}

/// What libprimer3 returns as Tm when it cannot compute one (`OLIGOTM_ERROR`): a sequence
/// shorter than 2 nt, or a negative divalent or dNTP concentration. 0.7.0 passes it on as a
/// number.
pub const PRIMER3_ERROR_TM: f64 = -999999.9999;

/// primer3-py `max_nn_length`: longer sequences get the GC% formula instead of nearest
/// neighbours.
pub const PRIMER3_MAX_NN_LENGTH: usize = 60;

/// mol/l of formamide per % (v/v): density 1.1334 g/ml, molar mass 45.041 g/mol
/// (`hybridization.FORMAMIDE_MOLAR_PER_PCT`).
pub const FORMAMIDE_MOLAR_PER_PCT: f64 = 10.0 * 1.1334 / 45.041;

const T_KELVIN: f64 = 273.15;

const fn base_index(base: u8) -> usize {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

/// Upper-case DNA with `U` read as `T`; `None` if a letter is not A, C, G, T/U.
fn clean_dna(seq: &[u8]) -> Option<Vec<u8>> {
    seq.iter()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => Some(b'T'),
            upper @ (b'A' | b'C' | b'G' | b'T') => Some(upper),
            _ => None,
        })
        .collect()
}

/// Python's built-in `sum` over floats as CPython 3.12 and later compute it: Neumaier
/// compensated summation. 0.7.0 sums nearest-neighbour terms with it in `merfish_design`,
/// `oligominer` and `rna_dna_dg37`; an older Python adds left to right and can differ in the
/// last places (about 1e-12).
fn py_sum(terms: impl Iterator<Item = f64>) -> f64 {
    let (mut total, mut compensation) = (0.0_f64, 0.0_f64);
    for x in terms {
        let t = total + x;
        if total.abs() >= x.abs() {
            compensation += (total - t) + x;
        } else {
            compensation += (x - t) + total;
        }
        total = t;
    }
    if compensation != 0.0 && compensation.is_finite() {
        total + compensation
    } else {
        total
    }
}

/// Sums a nearest-neighbour table over the dinucleotides of `seq` (letters A, C, G, T) as
/// `_nearest_neighbor_sums` does: one `sum` for dH, one for dS.
fn nn_sums(seq: &[u8], table: &[[(f64, f64); 4]; 4]) -> (f64, f64) {
    let term = |pair: &[u8]| table[base_index(pair[0])][base_index(pair[1])];
    (
        py_sum(seq.windows(2).map(|pair| term(pair).0)),
        py_sum(seq.windows(2).map(|pair| term(pair).1)),
    )
}

// ---------------------------------------------------------------------------------------------
// primer3
// ---------------------------------------------------------------------------------------------

/// SantaLucia 1998 as libprimer3 holds it (`oligotm.c`, `DH_x_y`, `DS_x_y`): dH in
/// -100 cal/mol, dS in -0.1 cal/K/mol, rows and columns A, C, G, T.
const P3_DH: [[i32; 4]; 4] = [
    [79, 84, 78, 72],
    [85, 80, 106, 78],
    [82, 98, 80, 84],
    [72, 82, 85, 79],
];
const P3_DS: [[i32; 4]; 4] = [
    [222, 224, 210, 204],
    [227, 199, 272, 210],
    [222, 244, 199, 224],
    [213, 222, 227, 222],
];

/// `oligotm.c` `symmetry`: even length and self-complementary.
fn p3_symmetry(seq: &[u8]) -> bool {
    let n = seq.len();
    n.is_multiple_of(2) && (0..n / 2).all(|i| base_index(seq[i]) + base_index(seq[n - 1 - i]) == 3)
}

/// `oligotm.c` `divalent_to_monovalent`; `None` for the error value.
fn p3_divalent_to_monovalent(divalent: f64, dntp: f64) -> Option<f64> {
    let dntp = if divalent == 0.0 { 0.0 } else { dntp };
    if divalent < 0.0 || dntp < 0.0 {
        return None;
    }
    let divalent = if divalent < dntp { dntp } else { divalent };
    Some(120.0 * (divalent - dntp).sqrt())
}

/// `tm(s, method: primer3)`: what `primer3.calc_tm(seq, mv_conc, dv_conc, dntp_conc, dna_conc,
/// formamide_conc, dmso_conc=0, tm_method="santalucia", salt_corrections_method="santalucia")`
/// returns for 0.7.0's `cal_temp`, with `formamide_conc = formamide_pct *`
/// [`FORMAMIDE_MOLAR_PER_PCT`].
///
/// - A letter other than A, C, G, T (either case): `Err` (primer3-py raises).
/// - Fewer than 2 nt: `Ok(`[`PRIMER3_ERROR_TM`]`)`.
/// - More than [`PRIMER3_MAX_NN_LENGTH`] nt: `81.5 + 16.6 log10[Na+] + 41 GC - 600 / N` plus
///   the formamide term, without the probe concentration.
/// - Otherwise SantaLucia 1998 nearest neighbours with the SantaLucia salt correction.
pub fn tm_primer3(seq: &[u8], conditions: &Conditions) -> Result<f64, TmError> {
    let mut upper = Vec::with_capacity(seq.len());
    for (offset, &byte) in seq.iter().enumerate() {
        match byte.to_ascii_uppercase() {
            b @ (b'A' | b'C' | b'G' | b'T') => upper.push(b),
            _ => return Err(TmError { offset, byte }),
        }
    }
    let seq = upper.as_slice();
    let n = seq.len();
    // primer3-py keeps formamide_conc in a C `float`: the molarity is rounded to single
    // precision before libprimer3 sees it (6e-7 C at 50 %).
    let formamide = f64::from((conditions.formamide_pct * FORMAMIDE_MOLAR_PER_PCT) as f32);
    let Some(divalent_as_mono) =
        p3_divalent_to_monovalent(conditions.magnesium_mm, conditions.dntp_mm)
    else {
        return Ok(PRIMER3_ERROR_TM);
    };
    let salt = conditions.sodium_mm + divalent_as_mono;
    let gc_count = seq.iter().filter(|&&b| b == b'G' || b == b'C').count() as f64;
    let len = n as f64;

    if n > PRIMER3_MAX_NN_LENGTH {
        // long_seq_tm; dmso_conc * dmso_fact is 0.
        return Ok(81.5
            + (0.453 * gc_count / len - 2.88) * formamide
            + 16.6 * (salt / 1000.0).log10()
            + 41.0 * (gc_count / len)
            - 600.0 / len);
    }
    if n < 2 {
        return Ok(PRIMER3_ERROR_TM);
    }

    let symmetric = p3_symmetry(seq);
    let (mut dh, mut ds): (i32, i32) = (0, 0);
    if symmetric {
        ds += 14;
    }
    for end in [seq[0], seq[n - 1]] {
        if end == b'A' || end == b'T' {
            ds += -41;
            dh += -23;
        } else {
            ds += 28;
            dh += -1;
        }
    }
    for pair in seq.windows(2) {
        dh += P3_DH[base_index(pair[0])][base_index(pair[1])];
        ds += P3_DS[base_index(pair[0])][base_index(pair[1])];
    }
    let delta_h = f64::from(dh) * -100.0;
    let mut delta_s = f64::from(ds) * -0.1;
    delta_s += 0.368 * (len - 1.0) * (salt / 1000.0).ln();
    // Equation A for a self-complementary oligo, B otherwise.
    let divisor = if symmetric {
        1_000_000_000.0
    } else {
        4_000_000_000.0
    };
    let mut tm = delta_h / (delta_s + 1.987 * (conditions.probe_nm / divisor).ln()) - T_KELVIN;
    // GC is counted only when there is formamide; without, the term is 0 either way.
    let gc_count = if formamide != 0.0 { gc_count } else { 0.0 };
    tm += (0.453 * gc_count / len - 2.88) * formamide;
    Ok(tm)
}

// ---------------------------------------------------------------------------------------------
// The formulas of published design codes
// ---------------------------------------------------------------------------------------------

/// Sugimoto et al. 1996 DNA/DNA dH (kcal/mol), dS (cal/K/mol) as tabulated in
/// Moldia/multi_padlock_design (`SUGIMOTO_1996_NN`); rows and columns A, C, G, T.
const SUGIMOTO_1996: [[(f64, f64); 4]; 4] = [
    [(-8.0, -21.9), (-9.4, -25.5), (-6.6, -16.4), (-5.6, -15.2)],
    [(-8.2, -21.0), (-10.9, -28.4), (-11.8, -29.0), (-6.6, -16.4)],
    [(-8.8, -23.5), (-10.5, -26.4), (-10.9, -28.4), (-9.4, -25.5)],
    [(-6.6, -18.4), (-8.8, -23.5), (-8.2, -21.0), (-8.0, -21.9)],
];
const SUGIMOTO_1996_INITIATION: (f64, f64) = (0.6, -9.0);

/// SantaLucia 1998 unified parameters, Biopython `DNA_NN3` (`SANTALUCIA_1998_NN`).
const SANTALUCIA_1998: [[(f64, f64); 4]; 4] = [
    [(-7.9, -22.2), (-8.4, -22.4), (-7.8, -21.0), (-7.2, -20.4)],
    [(-8.5, -22.7), (-8.0, -19.9), (-10.6, -27.2), (-7.8, -21.0)],
    [(-8.2, -22.2), (-9.8, -24.4), (-8.0, -19.9), (-8.4, -22.4)],
    [(-7.2, -21.3), (-8.2, -22.2), (-8.5, -22.7), (-7.9, -22.2)],
];
/// Per end base pair: A/T, then G/C (`SANTALUCIA_1998_TERMINAL`).
const SANTALUCIA_1998_TERMINAL_AT: (f64, f64) = (2.3, 4.1);
const SANTALUCIA_1998_TERMINAL_GC: (f64, f64) = (0.1, -2.8);

/// SantaLucia & Hicks 2004 as in the MERFISH design code: the 1998 table with AA/TT
/// (-7.6, -21.3) (`SANTALUCIA_2004_NN`).
const SANTALUCIA_2004: [[(f64, f64); 4]; 4] = {
    let mut table = SANTALUCIA_1998;
    table[0][0] = (-7.6, -21.3);
    table[3][3] = (-7.6, -21.3);
    table
};

/// `tm(s, method: multi_padlock_design)` (`cal_temp_multi_padlock_design`). Reads sodium,
/// magnesium, probe, formamide. NaN for an empty sequence or a letter other than A, C, G, T/U.
pub fn tm_multi_padlock_design(seq: &[u8], conditions: &Conditions) -> f64 {
    let Some(seq) = clean_dna(seq).filter(|s| !s.is_empty()) else {
        return f64::NAN;
    };
    let (mut enthalpy, mut entropy) = SUGIMOTO_1996_INITIATION;
    for pair in seq.windows(2) {
        let (h, s) = SUGIMOTO_1996[base_index(pair[0])][base_index(pair[1])];
        enthalpy += h;
        entropy += s;
    }
    let mut tm =
        enthalpy * 1000.0 / (entropy + 1.9872 * (conditions.probe_nm * 1e-9).ln()) - T_KELVIN;
    tm += 16.6
        * (conditions.sodium_mm / 1000.0 + 3.795 * (conditions.magnesium_mm / 1000.0).sqrt())
            .log10();
    tm - 0.72 * conditions.formamide_pct
}

/// `tm(s, method: oligominer)` (`cal_temp_oligominer`). Reads sodium, probe, formamide. The
/// Tm is rounded to 2 decimals **before** the formamide term is subtracted. NaN for fewer than
/// 2 nt or a letter other than A, C, G, T/U.
pub fn tm_oligominer(seq: &[u8], conditions: &Conditions) -> f64 {
    let Some(seq) = clean_dna(seq).filter(|s| s.len() >= 2) else {
        return f64::NAN;
    };
    let (mut enthalpy, mut entropy) = nn_sums(&seq, &SANTALUCIA_1998);
    for end in [seq[0], seq[seq.len() - 1]] {
        let (h, s) = if end == b'A' || end == b'T' {
            SANTALUCIA_1998_TERMINAL_AT
        } else {
            SANTALUCIA_1998_TERMINAL_GC
        };
        enthalpy += h;
        entropy += s;
    }
    entropy += 0.368 * (seq.len() - 1) as f64 * (conditions.sodium_mm / 1000.0).ln();
    let strand_nm = conditions.probe_nm - conditions.probe_nm / 2.0;
    let tm = enthalpy * 1000.0 / (entropy + 1.987 * (strand_nm * 1e-9).ln()) - T_KELVIN;
    round_half_even(tm, 2) - 0.65 * conditions.formamide_pct
}

/// `tm(s, method: merfish_design)` (`cal_temp_merfish_design`). Reads sodium and probe. NaN
/// for fewer than 2 nt or a letter other than A, C, G, T/U.
pub fn tm_merfish_design(seq: &[u8], conditions: &Conditions) -> f64 {
    let Some(seq) = clean_dna(seq).filter(|s| s.len() >= 2) else {
        return f64::NAN;
    };
    let (mut enthalpy, mut entropy) = nn_sums(&seq, &SANTALUCIA_2004);
    for end in [seq[0], seq[seq.len() - 1]] {
        if end == b'A' || end == b'T' {
            enthalpy += 2.2;
            entropy += 6.9;
        }
    }
    enthalpy += 0.2;
    entropy += -5.7 + 0.368 * (seq.len() - 1) as f64 * (conditions.sodium_mm / 1000.0).ln();
    enthalpy * 1000.0 / (entropy + 1.9872 * (conditions.probe_nm * 1e-9).ln()) - T_KELVIN
}

/// `tm(s, at:, method:)`. Only `primer3` can fail; the other methods give NaN (undefined)
/// where they have no value.
pub fn tm(seq: &[u8], method: TmMethod, conditions: &Conditions) -> Result<f64, TmError> {
    match method {
        TmMethod::Primer3 => tm_primer3(seq, conditions),
        TmMethod::MultiPadlockDesign => Ok(tm_multi_padlock_design(seq, conditions)),
        TmMethod::MerfishDesign => Ok(tm_merfish_design(seq, conditions)),
        TmMethod::Oligominer => Ok(tm_oligominer(seq, conditions)),
    }
}

/// Python `round(x, digits)` for a float: the decimal number with `digits` decimals nearest to
/// the exact binary value of `x`, ties to even. Rust's `{:.N}` formatting rounds the exact
/// value the same way.
pub fn round_half_even(x: f64, digits: usize) -> f64 {
    if !x.is_finite() {
        return x;
    }
    format!("{x:.digits$}").parse().unwrap_or(x)
}

// ---------------------------------------------------------------------------------------------
// RNA/DNA dG37
// ---------------------------------------------------------------------------------------------

/// Oligostan RNA/DNA nearest-neighbour dG37 (kcal/mol), keyed by the dinucleotide of the DNA
/// probe read 5'->3' (`OLIGOSTAN_DG37`); rows and columns A, C, G, T.
const OLIGOSTAN_DG37: [[f64; 4]; 4] = [
    [-0.2, -1.5, -0.9, -1.0],
    [-1.0, -2.2, -1.2, -1.4],
    [-0.8, -2.4, -1.5, -1.0],
    [-0.3, -1.4, -1.0, -0.4],
];
/// mol/l Na+ of the Oligostan salt term (`OLIGOSTAN_SALT_M`).
pub const OLIGOSTAN_SALT_M: f64 = 0.115;

/// `rna_dna_dg37(s)` (`cal_rna_dna_dg37` with `sequence_of='probe'`): the sum of the Oligostan
/// values of the dinucleotides of `s`, read as the DNA probe 5'->3', minus
/// `ln(0.115) * -0.175 - 0.2`. Case-insensitive, `U` read as `T`; a dinucleotide with any
/// other letter adds 0. NaN for fewer than 2 nt. For a sense target pass its reverse
/// complement (0.7.0 `sequence: target`).
pub fn rna_dna_dg37(seq: &[u8]) -> f64 {
    if seq.len() < 2 {
        return f64::NAN;
    }
    let index = |b: u8| match b.to_ascii_uppercase() {
        b'U' => 3,
        upper => base_index(upper),
    };
    let total = py_sum(seq.windows(2).map(|pair| {
        let (i, j) = (index(pair[0]), index(pair[1]));
        if i < 4 && j < 4 {
            OLIGOSTAN_DG37[i][j]
        } else {
            0.0
        }
    }));
    total - (OLIGOSTAN_SALT_M.ln() * -0.175 - 0.2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_round() {
        assert_eq!(round_half_even(0.125, 2), 0.12);
        assert_eq!(round_half_even(0.375, 2), 0.38);
        assert_eq!(round_half_even(2.675, 2), 2.67); // 2.675 is below the tie in binary
        assert_eq!(round_half_even(-1.005, 2), -1.0);
        assert!(round_half_even(f64::NAN, 2).is_nan());
    }

    #[test]
    fn primer3_special_cases() {
        let c = Conditions::LEGACY_0_7;
        assert_eq!(tm_primer3(b"", &c), Ok(PRIMER3_ERROR_TM));
        assert_eq!(tm_primer3(b"A", &c), Ok(PRIMER3_ERROR_TM));
        assert_eq!(
            tm_primer3(b"ACGNT", &c),
            Err(TmError {
                offset: 3,
                byte: b'N'
            })
        );
        assert_eq!(
            tm_primer3(b"acgtacgtacgt", &c),
            tm_primer3(b"ACGTACGTACGT", &c)
        );
        let negative = Conditions {
            magnesium_mm: -1.0,
            ..c
        };
        assert_eq!(tm_primer3(b"ACGTACGTACGT", &negative), Ok(PRIMER3_ERROR_TM));
    }

    #[test]
    fn formulas_are_undefined_off_alphabet() {
        let c = Conditions::LEGACY_0_7;
        assert!(tm_oligominer(b"ACGNT", &c).is_nan());
        assert!(tm_merfish_design(b"A", &c).is_nan());
        assert!(tm_multi_padlock_design(b"", &c).is_nan());
        assert!(tm_multi_padlock_design(b"A", &c).is_finite());
        assert!(rna_dna_dg37(b"A").is_nan());
        assert_eq!(
            TmMethod::from_name("oligominer"),
            Some(TmMethod::Oligominer)
        );
    }
}
