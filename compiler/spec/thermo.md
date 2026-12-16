# Thermodynamic model (`upl-thermo`)

Status: library crate only (phase 1 of the thermodynamic specificity work). No UPL language
surface yet; the `audit` command and the language bindings build on this crate.

The crate evaluates nearest-neighbour (NN) free energies of DNA/DNA and RNA/DNA duplexes at
given conditions, finds the most stable duplex of two strands, finds the most stable DNA
hairpin of one strand, and turns these into Tm and bound fractions. Every number it uses comes
from `crates/upl-thermo/params/*.toml` (embedded at compile time, with source, table and page
for every value; `params/README.md`), and every result lists the terms it summed and flags
every stand-in or approximation.

primer3, ViennaRNA, NUPACK, UNAFold and MELTING were used only as black boxes for the
cross-checks of section 8. No code of theirs was read, copied or translated, and none is a
dependency.

## 1. API

```rust
use upl_thermo::{Alignment, Conditions, Model, Spec, tm, bound_fraction};

let model = Model::new(Spec::rna());           // tables built once per parameter choice
let eng = model.at(Conditions { temperature_c: 37.0, monovalent_m: 0.39,
                                formamide_pct: 30.0, strand_m: 1e-6, ..Default::default() })?;
let e = eng.evaluate(&Alignment::parse("GCUGUAAACUCGGAUG", "CGACATTTGAGCCTAC")?)?;
e.dg; e.dh; e.ds; e.terms; e.flags.names();    // dG(T), dH, dS, provenance, stand-ins
let d = eng.best_duplex(target, probe)?;       // Option<Duplex>: alignment, energy, spans
let h = eng.hairpin(probe)?;                   // Hairpin: dot-bracket, energy (DNA only)
tm(&e, 1e-6); bound_fraction(d.energy.dg, h.energy.dg, 37.0, 1e-6);
```

- `Spec` chooses the parameter sets (section 2); `Spec::dna()` and `Spec::rna()` are the
  defaults. `Model::new(spec)` compiles the tables once;
  `Model::at(conditions)` validates the conditions and precomputes the salt terms.
- `Alignment` holds two equal-length rows: top 5'->3' (the RNA for a hybrid), bottom 3'->5',
  `-` for gaps. `Alignment::antiparallel(target, probe)` and `Alignment::perfect(probe)` build
  the usual cases. Columns are pairs, mismatches or loop columns; a column with a gap on one
  side is a bulge base. A 1x1 or longer loop whose bases would pair is rejected
  (`UnpairedComplement`).
- `Engine::evaluate` returns `Energy { dh, ds, dg, dg_formamide, temperature_c,
  self_complementary, pairs, terms, flags }`. `evaluate_dg` is the same without the term list
  (faster).
- `Engine::best_duplex(target, probe)` (both 5'->3', target RNA or DNA per `Spec::target`,
  probe DNA) returns the minimum-dG duplex with its alignment and the spans it covers.
- `Engine::hairpin(seq)` returns the minimum-dG DNA secondary structure without multibranch
  loops (dG 0 if nothing folds); `Engine::eval_structure(seq, dot_bracket)` evaluates one.
- `tm(e, ct)`: Tm for total strand concentration `ct` (`ct/4` for two different strands,
  `ct` for a self-complementary duplex). `tm_probe_excess(e, p)`: Tm with probe in excess at
  `p`. `bound_fraction(dg_duplex, dg_probe_fold, T, p)`: theta = K[P]/(1+K[P]) with
  K = exp(-(dg_duplex - min(dg_fold, 0))/RT).
- `params::db()` gives the parsed parameter files; `db().provenance(set, key)` the citation
  of a value. `validation::watkins2011()` gives the measured duplexes of section 7.

## 2. Parameter sets

| choice | options (default first) |
|---|---|
| DNA/DNA Watson-Crick | SantaLucia & Hicks 2004 (init + terminal AT), SantaLucia 1998 unified (init by terminal pair) |
| RNA/DNA Watson-Crick | Banerjee 2020 S3 (1 M), Sugimoto 1995 (1 M), Banerjee 2020 + 2021 correction (0.1 M, init by terminal pairs) |
| DNA mismatches | Allawi & SantaLucia 1997-1998, Peyret 1999 (incl. tandem G.T) |
| RNA/DNA mismatches | Watkins 2011 for rA.dA, rC.dC, rG.dG, rU.dT; DNA value of the same mismatch for the other eight (flag `HYBRID_MISMATCH_STANDIN`); or DNA values throughout |
| dangling ends | Bommarito 2000 |
| single bulges | Tanaka 2004 (40 contexts; SH2004 Eq. 13 for the rest), or Eq. 13 throughout |
| loops | SantaLucia & Hicks 2004 Table 4 (bulge, internal, hairpin loop initiation; Jacobson-Stockmayer beyond the table), Eq. 12 asymmetry, triloop/tetraloop bonuses |
| salt | SantaLucia 1998 / SH2004 (0.368 ln[Na+] per stack), or Owczarzy 2004 Eq. 22 + 2008 Eq. 16 (Mg2+, free Mg2+ after dNTP chelation) |
| formamide | Yilmaz 2012 m = 0.173 (M3, default) or 0.522 (M1) kcal/mol per % |

The RNA/DNA default is the set that best fits the measured Watkins 2011 duplexes (section 7,
asserted by a test). Hybrid bulges and internal loops use the DNA loop values (flag
`HYBRID_LOOP_STANDIN`); no measured hybrid loop set exists in `params/`.

Each value is stored as (dH, dG37) as published; dS = (dH - dG37)/310.15, so dG37 sums match
the papers exactly and dG(T) = dH - T dS.

## 3. Energy of an alignment

Read left to right over columns:

- Watson-Crick stack: NN table. A stack with one mismatch: the mismatch table (each internal
  mismatch contributes its two flanking stacks). Tandem G.T: Peyret tandem table; other
  adjacent mismatches form a 2x2 internal loop.
- Bulge of 1: the Tanaka value of the context replaces the flanking stacks; else bulge-1
  initiation + the stack of the two closing pairs + 0.5 kcal/mol per closing A-T. Longer
  bulges: initiation by length + 0.5 per closing A-T (SH2004 rule; no intervening stack).
- Internal loop (u1 x u2, not 1x1 single mismatch, not tandem G.T): initiation by u1 + u2 +
  0.3 |u1 - u2| + a terminal mismatch at each closing pair.
- Terminal mismatches (at helix ends and inside loops) are approximated by the sum of the two
  Bommarito dangles, because DNA terminal-mismatch parameters are not published in usable form
  (flag `TERMINAL_MISMATCH_STANDIN`). A mismatch next to the terminal pair is evaluated as an
  internal mismatch and flagged `PENULTIMATE_MISMATCH` (the tables were measured with at least
  one pair beyond).
- Ends: dangles where one strand overhangs by at least one base; initiation by the set's rule;
  symmetry correction for self-complementary DNA duplexes.
- Salt: SantaLucia form adds 0.368e-3 ln([Na+]/Na_ref) to dS per NN stack (Na_ref = 1 M, or
  0.1 M for Banerjee 2020); [Na+] includes 3.3 sqrt([Mg2+]) only under Owczarzy. Owczarzy form
  computes d(1/Tm) for the duplex's GC fraction and length and adds dH d(1/Tm) to dS. Salt
  away from a hybrid set's reference is flagged `HYBRID_SALT_STANDIN`; Mg2+ under the
  SantaLucia form is flagged `MAGNESIUM_IGNORED`.
- Formamide: dG += m [FA] (temperature independent, `dg_formamide`), flag `FORMAMIDE_LINEAR`;
  Yilmaz fitted this on microarray data, so it is a linear stand-in for a hybridisation-phase
  effect, not a measured solution parameter. Tm with formamide uses (dH + dG_FA)/(dS + R ln).

## 4. Duplex search (`best_duplex`)

A two-strand dynamic programme over pair cells (i, j), target position i paired with probe
position j, whose recursion uses the same terms as section 3 (it is tested to equal the
minimum of `evaluate` over all exhaustively enumerated chains for random 4-8 nt strands, five
parameter choices and three conditions). Banerjee 2020 needs the identity of both terminal
pairs for its initiation, so for that set the programme carries two classes per cell.

Limits:

- One contiguous intermolecular helix: no intramolecular structure on either strand in the
  same structure (handled separately: `hairpin`, `bound_fraction`), no pseudoknots.
- Bulges and internal loops up to `Spec::max_loop` unpaired bases (default 30).
- Time O(m n max_loop^2), memory O(m n): about 190 us for 40 x 40 nt (section 9).
- Minimum free energy at the given temperature, not maximum Tm (ntthal) and not a partition
  function (NUPACK); the bound fraction uses the single best duplex.

## 5. Hairpins (`hairpin`)

A model of its own, not upl-fold's recursion. upl-fold implements the Turner 2004 RNA model,
which needs full terminal-mismatch tables, 1x1/1x2/2x2 internal-loop tables and multiloop
parameters; for DNA these are not published (SantaLucia & Hicks 2004 give multiloop values only
as preliminary, and DNA terminal mismatches not at all). The hairpin model is the duplex model
folded back:

- stems: WC stacks, mismatches, bulges and internal loops as in section 3;
- hairpin loop of n >= 3: SH2004 initiation by n; n = 3: triloop bonus + 0.5 per closing A-T;
  n = 4: tetraloop bonus; n >= 4: terminal mismatch (dangle-sum stand-in);
- exterior loop: any number of stems side by side, each with terminal AT penalty and dangles;
- no multibranch loops (not computable without multiloop parameters);
- salt per stack as in section 3; formamide is not applied to hairpins (flag
  `FORMAMIDE_NOT_APPLIED`; Yilmaz measured it on duplexes only).

Tested to equal exhaustive enumeration of all multiloop-free structures (8-17 nt).

Missing parameters, in order of effect: DNA terminal mismatches (hairpin loops and duplex
ends; the dangle-sum stand-in is ~0.6 kcal/mol off for the published CGCAAG example), DNA
multiloop parameters, DNA 1x2 and 2x2 internal-loop tables, a measured RNA/DNA loop set, and a
formamide term for intramolecular structure.

## 6. Parameter checks

Every `[[checks]]` entry of `params/*.toml` (61) is recomputed by
`check_tests::every_parameter_check_reproduces`: sums of table values, Tm, salt corrections,
the Owczarzy worked Tm values and the Yilmaz products. Four reproduce a known error in the
paper and stay failing, with the explanation in the parameter file:
`banerjee2020_s3_reprint_rAA_dS`, `owczarzy2004_table2_ATCAATCATA`,
`sh2004_eq14_intact_duplex`, `watkins_trimer_UAA`. `tests/examples.rs` reproduces the worked
examples of SantaLucia 1998, SantaLucia & Hicks 2004, Allawi & SantaLucia, Peyret, Sugimoto,
Banerjee 2020 (no flags at 0.1 M) and Tanaka through `Engine::evaluate`.

## 7. RNA/DNA validation: Watkins et al. 2011

`validation/rnadna_mismatch_watkins2011_duplexes.toml`, Tables S1 (measured, 1/Tm method) and
S2 (their predictions). 64 two-state duplexes (11 controls, 53 with one internal mismatch;
the 3 non-two-state duplexes and one row whose printed strands do not pair as a single mismatch
are left out; 3 controls are printed with the DNA 5'->3' and are reversed). 1 M NaCl,
Tm at 1e-4 M total strands. Reproduce with
`cargo run --release -p upl-thermo --example thermo-validate`; `tests/watkins.rs` pins the
numbers.

### 7.1 dG37 (kcal/mol) and Tm (C), predicted - measured

| WC set | mismatches | duplexes | dG37 MAE | dG37 RMSE | Tm MAE | Tm RMSE |
|---|---|---|---|---|---|---|
| Banerjee 2020 S3 (1 M) | Watkins 2011 | all 64 | 0.43 | 0.53 | 1.8 | 2.2 |
| Banerjee 2020 S3 (1 M) | Watkins 2011 | 53 mismatched | 0.40 | 0.49 | 1.8 | 2.2 |
| Banerjee 2020 S3 (1 M) | DNA stand-in | 53 mismatched | 0.70 | 0.83 | 3.6 | 4.3 |
| Sugimoto 1995 | Watkins 2011 | all 64 | 0.50 | 0.63 | 2.3 | 2.9 |
| Sugimoto 1995 | Watkins 2011 | 53 mismatched | 0.46 | 0.58 | 2.4 | 2.9 |
| Sugimoto 1995 | DNA stand-in | 53 mismatched | 0.69 | 0.83 | 4.0 | 4.9 |
| Banerjee 2020 (0.1 M, salt-corrected to 1 M) | Watkins 2011 | all 64 | 1.42 | 1.52 | 6.3 | 6.8 |
| Banerjee 2020 (0.1 M, salt-corrected to 1 M) | DNA stand-in | 53 mismatched | 2.03 | 2.14 | 10.1 | 10.5 |
| Watkins 2011 S2 (their own predictions) | | 53 mismatched | 0.36 | 0.46 | 1.4 | 1.9 |

Per mismatch type (Banerjee 2020 S3 + Watkins 2011): rA.dA 0.40 / 0.48, rC.dC 0.33 / 0.42,
rG.dG 0.43 / 0.50, rU.dT 0.44 / 0.54, controls 0.55 / 0.67 (dG37 MAE / RMSE, kcal/mol).
Mismatch ddG37 against the matching control (37 pairs): 0.47 / 0.57 with Watkins, 0.85 / 1.09
with the DNA stand-in.

Reading:

- The measured hybrid mismatches roughly halve the error of the DNA stand-in, for every WC set.
- The 0.1 M Banerjee 2020 set does not transfer to 1 M with the SantaLucia salt term
  (systematically too unstable, ~1.5 kcal/mol); use it at its own salt. The flag
  `HYBRID_SALT_STANDIN` marks such use.
- These duplexes were part of the Watkins fit, so the mismatch errors are in-sample.

### 7.2 Reproducing Watkins' predictions

With Sugimoto 1995 + Watkins 2011 our dG37 differs from the S2 predictions by MAE 0.63
(max 1.7) kcal/mol. The mismatch terms agree (they are the published Watkins values); the
differences come from the Watson-Crick part: a least-squares fit of WC values to the S2
predictions does not resemble any published hybrid set, so S2 was computed with a WC set or
initiation that is not stated in the paper (likely fitted together with the mismatches).
The group averages printed under S2 are recomputed from its rows in
`tests/watkins.rs::validation_file_checks`; three of the twelve disagree with the rows and stay
failing (recorded in the validation file).

## 8. Black-box cross-checks

`tools/crosscheck.py` (needs primer3-py and the ViennaRNA Python module in its environment;
neither is a dependency) runs random duplexes through `examples/thermo-eval.rs`, primer3's
thermodynamic alignment (`calc_heterodimer` / `calc_hairpin`, the ntthal engine) and ViennaRNA
2.7 `duplexfold` (RNAduplex) / `fold` with `dna_mathews2004`. 1200 DNA/DNA cases: probe
20-40 nt (40-60 % GC), target its complement with 0-3 random internal substitutions, half with
8-nt random flanks on the target; 37 C. dG in kcal/mol, ours - reference. Pooled rows combine the per-group rows the script prints (r of pooled rows is the smallest group r, rounded).

| comparison | n | bias | MAE | RMSE | Pearson r |
|---|---|---|---|---|---|
| vs ntthal, 1 M, 0 mismatches | 300 | +0.00 | 0.19 | 0.24 | 0.9996 |
| vs ntthal, 1 M, 1-3 mismatches, no flanks | 432 | -0.20 | 0.38 | 0.98 | 0.994 |
| vs ntthal, 1 M, 1-3 mismatches, flanks | 468 | -0.44 | 0.58 | 1.35 | 0.990 |
| vs ntthal, 1 M, all | 1200 | -0.24 | 0.41 | 1.03 | 0.9946 |
| vs ntthal, 0.39 M, all | 1200 | -0.16 | 0.46 | 1.01 | 0.9939 |
| vs ntthal, 1 M, dH | 1200 | +0.35 | 2.93 | 5.50 | 0.9947 |
| vs ViennaRNA duplexfold, 1 M, all | 1200 | +1.00 | 1.00 | 1.07 | 0.999 |
| ntthal vs ViennaRNA (reference) | 1200 | +1.24 | 1.24 | 1.61 | 0.994 |
| hairpins vs ntthal, random 30-mers | 300 | -0.73 | 0.78 | 0.99 | 0.87 |
| hairpins vs ntthal, designed stem-loops | 300 | -0.81 | 0.99 | 1.43 | 0.89 |
| hairpins vs ViennaRNA fold, random 30-mers | 300 | -0.48 | 0.68 | 0.88 | 0.86 |
| hairpins vs ViennaRNA fold, designed | 300 | -0.35 | 0.59 | 0.77 | 0.97 |

Systematic differences, as far as black-box comparison shows:

- Perfect duplexes agree with ntthal to 0.2 kcal/mol (same SantaLucia stacks; the residual is
  ntthal's dangle/terminal treatment).
- With mismatches, the large outliers (2-6 kcal/mol, a few per cent of cases) are cases where
  ntthal reports a shorter helix that stops at a mismatch or opens a loop, while our search
  keeps pairing through it. ntthal maximises Tm rather than minimising dG at the given
  temperature, and uses its own terminal-mismatch and loop tables; our structure is the
  lower-dG one by our parameters in every inspected case. Bias grows with flanks because
  overhanging target bases give more such alternatives and dangle terms.
- ViennaRNA's DNA set (Mathews 2004 as adapted by ViennaRNA) is offset by a near-constant
  +1 kcal/mol (r 0.999): different initiation and duplex-end terms. It ranks duplexes the same
  way.
- Hairpins: ours are ~0.4-0.8 kcal/mol more stable. Our dangle-sum terminal mismatch on
  hairpin loops is more favourable than the reference tables, and we allow no multiloops
  (rarely relevant at 30 nt).

## 9. Performance

`cargo run --release -p upl-thermo --example thermo-bench` (Apple Silicon, release build):

| operation | time |
|---|---|
| `evaluate_dg`, 30-40 bp alignment with 2 mismatches | 0.12 us |
| `evaluate` with term list | 0.19 us |
| `best_duplex`, 40 nt target x 30-40 nt probe, max_loop 30 | 190 us |
| `best_duplex`, same, max_loop 8 | 55 us |
| `best_duplex`, RNA/DNA, max_loop 30 | 185 us |
| `hairpin`, 30-40 nt | 57 us |

## 10. Open issues

- DNA terminal mismatches (dangle-sum stand-in) and multiloops (section 5).
- RNA/DNA loops, bulges and the eight unmeasured mismatch types use DNA values (flagged).
- No partition function: the bound fraction is a two-state estimate from the best duplex.
- Formamide is a linear microarray-fitted term; no formamide for hairpins.
- Hybrid salt outside each set's reference uses the DNA salt term (flagged); the Owczarzy
  2008 Mg2+ model is DNA-derived.
