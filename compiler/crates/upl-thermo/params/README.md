# upl-thermo parameter data

Nearest-neighbour (NN) thermodynamic parameters for the `upl-thermo` crate, transcribed by
hand from the primary papers. Nothing here was taken from the parameter files of primer3,
ViennaRNA, NUPACK, UNAFold, MELTING or any other program.

One TOML file per parameter set. Every number carries its source (paper, table, row). Each
file also records how it was transcribed and re-checked, and a `[[checks]]` list of worked
examples from the paper. The checks are plain data: the crate's tests should recompute each
check whose `terms` sum a value field (`dG37`, `dH`, `dS`) and compare with `expected`
within `tolerance`. A check with `status = "fail"` records an inconsistency in the paper
itself and must stay failing (the test should assert the recorded status).
A term may also be a printed number used by the paper's example, `{ literal = -12.19, count = 1 }`
(e.g. a measured duplex value, or a constant quoted only in the text). Checks whose
`quantity` ends in `_vs_measured` compare an equation's prediction with a measured value;
a `fail` there records model error, not a transcription problem. Checks with another
quantity (`Tm_C`, `inv_Tm_correction`) carry no summable terms and are recomputed by hand.

## Files

| File | Content | Duplex | Status |
| --- | --- | --- | --- |
| `dna_nn_santalucia1998.toml` | Watson–Crick stacks, initiation, symmetry, oligomer Na+ correction, Tm equation | DNA/DNA | complete |
| `dna_santaluciahicks2004.toml` | 2004 review main text: WC set (initiation + terminal AT penalty), all 48 internal-mismatch ΔG37, 32 dangling ends, loop initiation by length (internal, bulge, hairpin), salt Eqs. 4–5, loop rules | DNA/DNA | complete |
| `dna_mismatch_gt_allawi1997.toml` | internal G·T mismatch stacks (11 dimers) | DNA/DNA | complete |
| `dna_mismatch_ga_allawi1998a.toml` | internal G·A mismatch stacks (8 dimers) and trimers (16) | DNA/DNA | complete |
| `dna_mismatch_ac_allawi1998b.toml` | internal A·C mismatch stacks (8 dimers) and trimers (16), pH 7 with pH 5 fields | DNA/DNA | complete |
| `dna_mismatch_ct_allawi1998c.toml` | internal C·T mismatch stacks (8 dimers) and trimers (16) | DNA/DNA | complete |
| `dna_mismatch_homo_peyret1999.toml` | internal A·A, C·C, G·G, T·T mismatch stacks (16 dimers) | DNA/DNA | complete |
| `dna_dangle_bommarito2000.toml` | 5′ and 3′ single dangling ends (32) | DNA/DNA | complete |
| `dna_bulge1_tanaka2004.toml` | sequence-dependent single-nucleotide bulges (40 contexts) | DNA/DNA | complete |
| `dna_loops_santaluciahicks2004_supp.toml` | tri/tetraloop bonuses, multiloop increments (review supplement) | DNA/DNA | complete |
| `rnadna_nn_sugimoto1995.toml` | hybrid Watson–Crick stacks + initiation, 1 M NaCl | RNA/DNA | complete |
| `rnadna_nn_banerjee2020.toml` | hybrid Watson–Crick stacks + initiation, 100 mM NaCl, with the 2021 correction | RNA/DNA | complete |
| `rnadna_nn_banerjee2020_1M.toml` | hybrid stacks + initiation for 1 M NaCl re-derived from the 1995 data (Supplementary Table S3) | RNA/DNA | complete |
| `rnadna_mismatch_watkins2011.toml` | rA·dA, rC·dC, rG·dG, rU·dT internal mismatch dimers | RNA/DNA | complete |
| `lna_dna_nn_owczarzy2011.toml` | Watson–Crick doublets with LNA in one strand: 16 of two consecutive LNAs (Table 1 increments and Table 2 full values in one row each) and 32 of an LNA next to a DNA nucleotide (full values, as reprinted from McTigue 2004; not compared with the original) | LNA-DNA/DNA | complete |
| `lna_dna_mismatch_owczarzy2011.toml` | doublets next to an LNA·DNA mismatch in the centre of three consecutive LNAs (96: differential and full) | LNA-DNA/DNA | complete |
| `salt_owczarzy.toml` | monovalent (Owczarzy 2004 Eq. 22) and Mg2+ (2008) Tm corrections | DNA/DNA | complete |
| `formamide_yilmaz2012.toml` | linear formamide free-energy term and the model it was fitted with | DNA/DNA (microarray) | partial |
| `MISSING.md` | sets that could not be transcribed (paper not accessible) and what is needed | | |

The status of each set (complete, partial, missing) is in the file's `[transcription]`
table and summarised in `MISSING.md`.

## Validation data (`../validation/`)

Measured per-duplex data used to test predictions. These are not parameters and must
never be fitted into or mixed with the parameter sets. They use the same `[transcription]`,
`[[references]]` and `[[checks]]` tables as the parameter files, with
`schema = "upl-thermo-validation/1"` and `kind = "duplex_measurements"`.

| File | Content |
| --- | --- |
| `validation/rnadna_mismatch_watkins2011_duplexes.toml` | Watkins 2011 Supplementary Tables S1 (`[[s1]]`: 68 RNA/DNA duplexes, i.e. 11 controls, 54 with one rA·dA, rC·dC, rG·dG or rU·dT mismatch, and 3 non-two-state; ΔG37/ΔH/ΔS with errors from the 1/Tm and curve-fit methods, Tm at 1e-4 M) and S2 (`[[s2]]`: 54 predicted vs experimental ΔG37, ΔH, Tm). 1 M NaCl. Rows marked `from_sugimoto2000` come from Sugimoto et al. 2000. |

The measured duplexes of Owczarzy 2011 (LNA, Supporting Information Tables S2 and S4) are
not here. `tests/data/melting/fetch.py` writes them to the melting cache outside the
checkout (`compiler/spec/thermo.md` 14 and 18.5).

Strand fields: `rna` is 5′→3′. `dna` is as printed, normally 3′→5′ aligned under the RNA.
`mismatch_positions` is computed from the printed strings. Rows whose strands do not pair
as expected carry an `orientation_note`. The `[[checks]]` there recompute the printed
group averages. Their `quantity` (`mean_abs_dev_*`) is not a sum of terms, so the
parameter check runner skips them.

## Format

```toml
schema = "upl-thermo-params/1"
id = "dna_nn_santalucia1998"        # equals the file stem
kind = "nn"                          # nn | mismatch | dangle | salt | formamide | ...
duplex = "dna/dna"                   # dna/dna | rna/dna | lna-dna/dna
conditions = "1 M NaCl, pH 7"        # the conditions the values refer to
reference_temperature_C = 37.0
description = "..."
notation = "..."                     # how keys are written (see below)

[transcription]
date = "2026-12-16"
status = "complete"                  # complete | partial
accessed = [ { ref = "SantaLucia1998", url = "...", form = "PMC HTML, tables as text" } ]
first_pass = "what was transcribed, from where"
second_pass = "independent re-read against the source; result"
notes = [ "..." ]

[[references]]
id = "SantaLucia1998"
citation = "SantaLucia J Jr (1998). ... PNAS 95:1460-1465."
doi = "10.1073/pnas.95.4.1460"

[[values]]
key = "AA/TT"                        # see Notation
type = "stack"                       # stack | init | terminal_at | symmetry | mismatch_stack | dangle3 | dangle5 | ...
dH = -7.9                            # kcal/mol      (only fields the paper gives)
dS = -22.2                           # cal/(mol K)
dG37 = -1.00                         # kcal/mol at 37 C
source = { ref = "SantaLucia1998", table = "Table 2", row = "AA/TT" }
note = "optional"

[[checks]]
id = "..."
description = "..."
source = { ref = "...", location = "Figure 1" }
quantity = "dG37"                    # dG37 | dH | dS | Tm
terms = [ { key = "CG/GC", count = 1 }, { set = "other_file_id", key = "x", count = 1 } ]
expected = -5.35                     # value stated in the paper
tolerance = 0.01
computed = -5.35                     # sum of the terms from this data (recomputed by tests)
status = "pass"                      # pass | fail (with explanation in `note` or `description`)
```

Rules:

- Values are exactly as printed (same number of decimals). Fields the paper does not give
  are omitted, not derived. If a value is derived (e.g. ΔG37 = ΔH − 310.15·ΔS/1000 when the
  paper gives only ΔH, ΔS), it goes in a field with the suffix `_derived` and the note says
  how.
- Units: ΔH and ΔG in kcal/mol, ΔS in cal/(mol·K) (= e.u.), temperatures in °C unless a
  field name says K.
- Published uncertainties, when given per value, are `dH_err`, `dS_err`, `dG37_err`.
- Equations (salt, formamide) are stored as named coefficients with the equation written out
  in `equation` and its source.
- Differential values (a modified doublet minus the unmodified one) are `ddH`, `ddS`,
  `ddG37`, with `ddH_err`, `ddS_err`, `ddG37_err`.
- The model reads a set as (ΔH, ΔG37) and takes ΔS from them, except the two LNA sets,
  which it reads as (ΔH, ΔS): their source sums ΔH and ΔS and prints ΔG37 with fewer digits
  and from a separate fit (the files' `[transcription] notes`).

## Notation

Keys follow the papers' convention `XY/X'Y'`: top strand 5′→3′, a slash, then the bottom
strand 3′→5′, aligned column by column (X pairs with X′, Y with Y′). Example `CA/GT` is
5′-CA-3′ paired with 3′-GT-5′.

- RNA/DNA files: the top strand is the RNA, the bottom strand the DNA, as in Sugimoto et
  al. 1995 and Banerjee et al. 2020 (`rCA/dGT` is written `CA/GT`; the file's `notation`
  field says so). U is written as U in RNA.
- Mismatch stacks: same convention; the mismatched column is the one whose two letters do
  not pair, e.g. `CT/GT` has a T·T mismatch in the second column.
- LNA files: `+` before a base marks an LNA nucleotide of the top strand (`+A+C/TG`,
  `+AC/TG`, `A+C/TG`); the bottom strand is DNA. No rotation symmetry.
- Dangling ends: `.` marks a missing nucleotide, e.g. `AC/T.` is a 3′-dangling C on the
  top strand next to an A·T pair; `CA/.T` is a 5′-dangling C on the top strand next to an
  A·T pair. Each file's `notation` field states its convention.
