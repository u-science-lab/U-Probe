# Thermodynamic model (`upl-thermo`)

Status: library crate (phase 1) with its UPL surface (phase 3a, section 11): the measurements
`duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg`, the select step `dimer_limit` and the
`experiment` block; declared complexes of more than two strands (section 16:
`complex_fraction`, `complex_dg`; an uncalibrated model over declared states, no new
parameter). Off-target energies (`offtarget_dg`, `offtarget_load`, `specificity`,
`offtarget_pool`) and condition recommendation are later phases.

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
- LNA nucleotides: `Engine::evaluate_lna(&alignment, &LnaColumns)`, `evaluate_dg_lna` and
  `Engine::best_duplex_lna(target, probe, target_lna, probe_lna)` take masks (section 18).
  Every call above without a mask is unchanged.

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
| salt | Auto selects Owczarzy 2004 Eq. 22 + 2008 Eq. 16 (O) for DNA/DNA duplexes outside indexed recall with declared Mg2+ > 0, SantaLucia 1998 / SH2004 (L, 0.368 ln[Na+] per stack) otherwise. O uses free Mg2+ after dNTP chelation. |
| LNA in one strand (only with a mask, section 18) | Owczarzy 2011: 48 Watson-Crick doublets, 96 doublets next to a mismatch inside three LNAs, as increments on the DNA/DNA set |
| formamide | Yilmaz 2012 m = 0.173 (M3, default) or 0.522 (M1) kcal/mol per %. Optional `FormamideModel::SolutionTm` uses 0.287232 from the section 14.4 solution Tm-shift fit (US20110117554A1 Table 2 and Sen & Nielsen 2007 Table S5) |

Resolve salt separately at hybridisation and wash, including DNA probe dimers even
when the target is RNA. Hairpins retain L because the O correction describes a
bimolecular duplex. Duplexes with fewer than two Watson-Crick pairs also retain L.
RNA/DNA retains L given the three Mg measurements in section 14.2.
Indexed recall uses L throughout, including both loads in `specificity` (12.3). Set
`experiment { salt_model santalucia }` to use L throughout.

The RNA/DNA default is the set that best fits the measured Watkins 2011 duplexes (section 7,
asserted by a test). Hybrid bulges and internal loops use the DNA loop values (flag
`HYBRID_LOOP_STANDIN`); no measured hybrid loop set exists in `params/`.

Each value is stored as (dH, dG37) as published; dS = (dH - dG37)/310.15, so dG37 sums match
the papers exactly and dG(T) = dH - T dS. The two LNA sets are the exception: they are read as
dH and dS (section 18.2).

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
  0.1 M for Banerjee 2020). Owczarzy form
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

Every `[[checks]]` entry of `params/*.toml` (61 without the LNA sets) is recomputed by
`check_tests::every_parameter_check_reproduces`: sums of table values, Tm, salt corrections,
the Owczarzy worked Tm values and the Yilmaz products. Four reproduce a known error in the
paper and stay failing, with the explanation in the parameter file:
`banerjee2020_s3_reprint_rAA_dS`, `owczarzy2004_table2_ATCAATCATA`,
`sh2004_eq14_intact_duplex`, `watkins_trimer_UAA`. The LNA sets add 34 (section 18.5), 95
in all. `tests/examples.rs` reproduces the worked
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
  (systematically too stable, bias −1.41 kcal/mol); use it at its own salt. The flag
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
  (The complexes of section 16 sum over declared states only; that is not a partition
  function over structures either.)
- No junction or coaxial-stacking parameters (`params/MISSING.md`): the junction energy of
  a complex is supplied by the protocol (section 16).
- Formamide is a linear microarray-fitted term; no formamide for hairpins.
- Hybrid salt outside each set's reference uses the DNA salt term (flagged); the Owczarzy
  2008 Mg2+ model is DNA-derived.
- LNA: parameters for one strand of a DNA/DNA duplex only, and no measurement of the UPL
  surface passes a mask yet (section 18.7).

## 11. UPL surface

Opt-in: a protocol that calls none of these functions runs exactly as before. Language rules
and defaults are in `upl.md` 9, 10 and 18; YAML in `yaml-mapping.md`.

```upl
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
conditions hyb_wash(temperature: 37 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %)
experiment {
  hybridize probe at hyb
  wash at hyb_wash
}
site = windows(mrna(), length: 20 nt, step: 1 nt)
part binding = rc(site)
oligo probe = binding + "TTCCACTAACCATACAACTATT"
measure dg = duplex_dg(binding)               // target rna, from the source
measure hp = hairpin_dg(probe)
measure on = bound_fraction(binding)          // min of theta at hyb and at hyb_wash
measure dimer = dimer_dg(probe)
require on >= 50 % and hp >= -3 kcal/mol
select {
  spacing(2 nt)
  dimer_limit(max_bound: 1 %)                 // oligos: [probe], at: hyb, wash: hyb_wash
  take_evenly(10)
}
emit probe
```

| Function | Value | Engine |
|---|---|---|
| `duplex_dg(s, at:, target:)` | `evaluate_dg(Alignment::perfect(s))` at `at`, set `Spec::rna()` for `target: rna`, `Spec::dna()` for `dna` and `cdna`; dG includes the formamide term | per distinct sequence |
| `hairpin_dg(s, at:)` | `hairpin(s)` with `Spec::dna()` at `at`, `min(dG, 0)`; formamide not applied (section 5) | per distinct sequence |
| `bound_fraction(s, at:, target:, wash:)` | `bound_fraction(duplex_dg, hairpin_dg, T, probe)` (section 1): two-state, perfect target, probe in excess at the `probe` field, the probe's DNA hairpin as competitor. With `wash`: `min(theta(at), theta(wash))` | per distinct sequence |
| `dimer_dg(s, with:, at:)` | `best_duplex(with or s, s)` with `Spec::dna()` at `at`, `min(dG, 0)`; 0 when no duplex | per distinct pair |
| `dimer_limit(oligos:, at:, wash:, max_bound:, ...)` | for every pair of distinct listed sequences of the pool (each with itself included), theta = `bound_fraction(best_duplex dG, 0, T, probe)`; a conflict when theta >= `max_bound`, and with `wash` also theta at the wash >= `max_bound` | pairs in parallel (`--threads`) |

Units: energies in kcal/mol, `bound_fraction` a `float` 0-1, so `require on >= 50 %` and
`require hp >= -3 kcal/mol` check as other measurements (ranges: `upl.md` 10). The fields read
from `conditions`: `temperature`, `sodium`, `magnesium`, `dntp`, `formamide` for all, and
`probe` for `bound_fraction` and `dimer_limit` (`E0501` when one without a default is missing).

**Target type.** `target:` chooses the parameter set of the probe/target duplex: `rna` the
RNA/DNA hybrid set, `dna` the DNA/DNA set, `cdna` (first-strand cDNA, below) the DNA/DNA set
too. Left out, it is the `target` line of `experiment`, else inferred from the source:

| Source | Target type |
|---|---|
| `mrna()`, `cds()`, `utr()` | `rna` |
| `genome()` | `dna` |
| `literal()` | none: write `target:` or `target` in `experiment` (`E0531`) |

Hairpins and dimers are probe strands, always DNA (`target:` on them is `E0532`).

**First-strand cDNA (`target cdna`, `upl.md` 18.1).** The cDNA that reverse transcription
makes from a transcript is one DNA strand, the reverse complement of the transcript. It is
never inferred and needs a spliced source (`E0540`). For the model it is DNA and nothing
else: `target: cdna` reaches the engine as `Target::Dna`, so `duplex_dg` and
`bound_fraction` of a sequence are the numbers `target: dna` gives for it, with the same
`salt_model auto` choice (Owczarzy 2008 with magnesium) and the same flags
(`uprobe-cli/tests/cdna.rs` compares the two columns of one run as text). What differs is
which strand is the target, and that is decided outside the engine:

| | `rna` | `dna` | `cdna` |
|---|---|---|---|
| Parameter set | RNA/DNA | DNA/DNA | DNA/DNA |
| Probe side of a window | `rc(site)` | either strand | `site` (the sense sequence) |
| A transcript as a subject (section 15) | as written | both strands | its reverse complement, one strand |
| Off-target scope, default (section 13) | transcriptome, forward strands | genome, both strands | transcriptome, reverse strands |
| Sense sequence measured | `W0018` | not judged | the right one |
| Antisense sequence measured | the right one | not judged | `W0018` |

Reverse transcription itself is not modelled: every transcript is taken to be copied over
its whole length, and the RNA strand to be gone.

**Wash rule.** With a `wash` (the block's `wash at W`, or `wash:` in the call) a site counts as
bound only when it is bound at the hybridisation and still bound after the wash: the bound
fraction is the smaller of the two, and a dimer pair is a conflict only when it is bound above
`max_bound` under both conditions. The `wash` of the block is not added to a call that writes
its own `at:`, which then measures under its own conditions only. The energies (`duplex_dg`,
`hairpin_dg`, `dimer_dg`) are values at `at`.

**`dimer_limit`.** The successor of `cross_hybridization` with the same removal (`strategy`
`by_degree` or `by_larger_region`, `allow` pairs) and the same report in `summary.json`
(`optimizer.dimer_limit`: units before and after, conflicts, removed), plus `pairs_evaluated`,
`seconds` and `threads`. Where `cross_hybridization` asks blastn for identity and coverage,
`dimer_limit` asks the energy model whether the two strands stay paired. Cost: one
`best_duplex` per pair, n(n+1)/2 for n distinct sequences (section 9: about 50-200 us a pair).

**Lock file.** One `backends` entry `thermo` records the parameter sets, the model choices of
the table above and, per measurement and step, the target types (`rna`, `dna`, or `cdna` as
stated, although it is scored as `dna`) and the approximation flags its values carried
(`lock.md` 1). `uprobe-upl audit` evaluates these measurements on given probes like any other
(`audit.md`).

## 12. Off-target recall

The off-target measurements (`offtarget_dg`, `offtarget_load`, `specificity`; section 13) need
every site of the reference where a probe binds at least the occupancy floor `min_bound`
(theta_min, default 1 %). The recall finds them in two stages: exact seeds on the native
FM-index (`native-index.md`), then the duplex search of section 4 on a window around each
seed. Code: `upl-thermo/src/envelope.rs` (the bounds), `upl-index` `Index::exact_runs` (the
seeds, the anchor search of `native-local.md` 3), `Index::mismatch_runs` (one-mismatch seeds,
12.4), `upl-exec/src/offtarget.rs` (the recall),
`upl-exec/src/align/recall.rs` (the measurements and `offtarget_pool`).

### 12.1 Threshold

With the probe in excess at `[P]` (the `probe` field of the conditions), a site with duplex
free energy dG is bound to theta = K[P] / (1 + K[P]), K = exp(-dG / RT) (section 1), so
theta >= theta_min exactly when dG <= dG* = -RT ln(theta_min / ((1 - theta_min) [P])).
At 37 C and 2.6 nM: dG* = -9.35 kcal/mol for 1 %, -10.83 for 10 %. The probe hairpin only
lowers theta (`bound_fraction` subtracts min(dG_hairpin, 0)), and a wash only removes sites
(theta = min(theta_hyb, theta_wash)), so recalling at dG* of the hybridisation conditions
misses no site that passes the floor; the measurements then keep the sites whose theta, with
the hairpin and the wash, is at least theta_min.

### 12.2 The envelope: a lower bound over all targets

`best_duplex` (section 4) scores a chain of Watson-Crick pairs. Its terms are: the left end
(dangles or terminal mismatch, initiation), a join between consecutive pairs (a stack when the
pairs are adjacent on both strands; otherwise a single mismatch, a tandem G.T, a bulge of u
bases or an internal loop of u1 x u2 bases, u1 + u2 <= `max_loop`), and the right end. Each
term depends only on the bases of the two pairs it touches and on the unpaired bases next to
them. A pair of the chain holds the complement of its probe base, so with the probe fixed the
only free choices of a target are, per join, the number u1 of unpaired target bases and the
unpaired target bases themselves, and the target bases outside each end.

`Engine::run_bound(p, r, b)` is a dynamic programme over the probe positions alone: a chain
ends at probe position j in a state (class of its left terminal pair for Banerjee 2020's
initiation, length of its last run of stacks, number of joins that are not stacks), and every
term is taken at its minimum over the free target choices (the most favourable mismatch partner,
bulged base, terminal-mismatch bases and dangles, each loop length u1 <= `max_loop - u2`). For
any target and any chain whose runs of consecutive pairs are at most r long and which has at
most b non-stack joins, every term of the chain's energy is at least the term the programme
used, so

    dG(chain) >= run_bound(p, r, b)        (formamide term, a constant per duplex, added to both)

Two loose ends make the bound valid but not tight: a target base shared by two terms (the one
unpaired target base of a 1 x 2 loop) is minimised separately for each, and the 2 x 2 tandem
G.T and internal-loop alternatives are both allowed where the engine picks one by the bases.

**Seed length.** run_bound falls as r grows (more chains allowed). Let s be the least r with
run_bound(p, r, b) <= dG*. A duplex at or below dG* has a run of at least s consecutive
pairs: otherwise all its runs are at most s - 1 long and its energy is at least
run_bound(p, s - 1, b) > dG*. A run of s consecutive pairs is an exact copy, in the target, of
s consecutive bases of the probe's reverse complement.

**One-mismatch window.** A one-mismatch window of a chain is a run of r consecutive pairs (r
positions), or two runs of r1 and r2 pairs joined by a single mismatch, the join with exactly
one unpaired base on each strand (r1 + 1 + r2 positions). On both strands its bases are
consecutive, so the target holds a copy of that many bases of the probe's reverse complement
that differs at no more than one position. `Engine::window_bound(p, w, b)` is the programme
above with one more number in the state: when the last join is a single mismatch, the length
of the run before it. It allows a stack only while the last run r and the run q before a
single mismatch keep r <= w and q + 1 + r <= w, and a single mismatch only after a run of at
most w - 2. Every chain whose one-mismatch windows are all at most w positions long is a chain
of the programme, every term again at its minimum over the free target choices, so
dG(chain) >= window_bound(p, w, b). Let s1 be the least w with window_bound(p, w, b) <= dG*
(`Envelope::window`; s1 >= s, since a run is a window): **every duplex at or below dG* has a
one-mismatch window of at least s1 positions**. Both runs of a window lie on one diagonal (a
single mismatch moves neither strand), so the window's diagonal is that of a pair of the
duplex, and the target-gap argument below holds for it unchanged.

**Target gap.** A second programme with the number of unpaired target bases in the state gives
the largest number g of unpaired target bases (summed over the loops) of a chain at or below
dG*. A chain with a run at the probe diagonal d (target offset of the reverse complement's
base 0) has all its pairs at target offsets within [d - g, d + n - 1 + g].

**Recall.** For every diagonal on which the probe's reverse complement (forward strand of the
record) or the probe itself (reverse strand, DNA targets only) has an exact run of s bases
(`Index::exact_runs`), or with one-mismatch seeds a stretch of s1 bases with at most one
substitution (`Index::mismatch_runs`), the most stable duplex of the window [d - g - 1, d + n + g + 1) is
computed; while it touches an end of the window that the record continues past, the window is
widened by g + 1 on that side. The kept sites are the distinct duplexes (record, strand, span)
at or below dG*.

**Claim.** Every duplex D of the probe with a stretch of the reference (any strand the target
type allows) with dG(D) <= dG* (and, with b, at most b non-stack joins) is matched by a recalled
site of the same record and strand with dG <= dG(D), and every recalled site's dG is the energy
of a real duplex in its reference context. Proof: D has a run of s pairs (with one-mismatch
seeds: a one-mismatch window of s1 positions), so its diagonal is found; D lies inside that diagonal's window with one base of context on each side (target
gap), so the window's most stable duplex is at least as stable as D. A duplex that touches a
window end is widened until it does not, or until the end is the record's (or an `N`, where the
reference has no base), so its dangles are those of the reference. In particular the minimum
over the recalled sites of a record and strand equals the minimum free energy of the probe with
that whole record and strand whenever that minimum is at or below dG*.

### 12.3 Limits

- **Relative to the engine.** "Every site" means every duplex as `best_duplex` scores it: one
  contiguous intermolecular helix, no intramolecular structure of probe or target, bulges and
  internal loops of at most 6 unpaired bases (`max_loop` 6 for the recall; the measurements of
  section 11 use 30). Longer loops, two-helix structures, target structure and accessibility
  are not in the model, so not in the envelope.
- **Nearby sites.** One duplex is reported per window: two non-overlapping duplexes closer than
  about n + 2g bases count as the more stable one.
- **Salt model.** Indexed recall uses SantaLucia (L) for the envelope, window ranking
  and reported energy, including DNA with Mg at hybridisation and wash. This applies to
  `offtarget_dg`, `offtarget_load`, both loads in `specificity`, `offtarget_pool` and the
  off-target part of the conditions sweep. The reported salt correction minus the ranking
  correction is exactly zero for every chain, so section 12.2 holds with no threshold
  widening, extra windows or rescoring (`Envelope::exact` is true). The seed floor in
  12.4 still applies. L ignores Mg and can underestimate binding in Mg buffers (14.3).
  Direct DNA binding and probe dimers use O in those buffers by default.

  Widening the threshold alone cannot prove the same guarantee for O. It can include a
  qualifying chain in a window, but the search retains only the L winner. At 37 °C,
  50 mM Na+ and 2 mM Mg2+, probe `ACGTTGCAGTCCATGGCATCGATCGGATCC` against
  `TTTTGCCATGGACAAA` and `TTTATCCGATCGATAAA` gives L energies −10.5747 and −10.3408
  kcal/mol. O reverses the order at −11.7193 and −11.9734. At dG* = −11.85 the
  second passes, yet rescoring the first fails. With 300 A bases between the sites,
  the whole-record winner still fails while the second window passes
  (`rescoring_the_window_winner_can_miss_a_qualifying_site`). An O envelope on
  its own cannot establish equality to the whole-record result.

  For that 30-mer at dG* = −9.35 kcal/mol and `max_loop` 6, the L envelope at
  both 0 and 2 mM Mg2+ has seed 2, one-mismatch window 3 and target gap 28.
  The initial search window spans 88 bases before clipping in either case.
  The default floor of 12 truncates this envelope (12.4).
- **Gaps.** An `N` in the reference ends a duplex and gives no dangle.
- **Complementary strand.** For DNA targets both strands are searched as single strands;
  competition from the complementary genomic strand (reannealing) is a later phase, so theta is
  an upper bound.

### 12.4 How large the envelope is: the seed floor

The bound is short for real probes. With the energy model as it stands, runs of 2 to 4 pairs
joined by the most favourable mismatches, bulges or terminal-mismatch loops already reach
dG* = -9.35 kcal/mol. Proven seed lengths for 200 random 30-mers, RNA targets, 390 mM Na+,
2.6 nM, theta_min 1 % (`cargo run --release -p upl-thermo --example envelope rna 30 [b]`):

| conditions | all duplexes | at most 1 non-stack join | perfect stretches only | one-mismatch window s1, all duplexes |
|---|---|---|---|---|
| 37 C, no formamide | 2-3 nt | 3-6 nt | 5-9 nt | 2-4 nt |
| 37 C, 10 % formamide | 2-3 | 4-6 | 6-10 | 2-4 |
| 37 C, 30 % formamide | 2-4 | 4-8 | 7-15 | 3-5 |
| 46 C, 30 % formamide | 2-6 | 5-11 | 9-21 | 3-9 |

Exact seeds of 3 to 9 bases occur 10^3 to 10^7 times in a transcriptome: the recall would be a
duplex search over the whole reference for every probe. (The stretches of 2-4 pairs with a
mismatch every third base are far outside the duplexes the mismatch parameters were measured
on; the bound reports what the additive model predicts.) The recall therefore seeds with
`max(s, floor)`, floor = 12 bases (`SEED_FLOOR`), as the local search of `native-local.md` 3
seeds with at least 16 bases. It is then:

- complete (12.2) for every duplex in the envelope that contains a run of 12 consecutive
  pairs, at every probe;
- complete without condition for a probe whose proven seed s is at least 12;
- marked `truncated` otherwise, counted per measurement in `summary.json`.

At the default floor every random 30-mer above is truncated at 1 %: sites held only by runs of
fewer than 12 pairs (short GC-rich stretches with mismatches) are not searched.

**One-mismatch seeds** (`seed: one_mismatch`, 13). The recall then seeds with copies of
`max(s1, floor)` bases of the probe's reverse complement with at most one substitution
(`Index::mismatch_runs`: per window of the probe, a backward search on the FM-index that
branches over the three other bases at each position until the substitution is spent; only
the occurrences that start a stretch on their diagonal are located, as for exact seeds). With
`floor = seed_floor` it is:

- complete for **every duplex in the envelope that contains a one-mismatch window of
  `seed_floor` positions**: a run of `seed_floor` consecutive pairs, or two runs joined by a
  single mismatch with r1 + 1 + r2 >= `seed_floor` (12.2; a superset of the exact-seed
  guarantee: a duplex with a run of 12 has such a window);
- complete without condition for a probe whose s1 is at least `seed_floor`;
- marked `truncated` otherwise.

A window of 2L + 1 positions with one mismatch holds a run of L, so the one-mismatch seeds of
L reach what exact seeds of 2L + 1 ... down to L reach and more: e.g. at `seed_floor: 16`
every duplex with two runs of 8 and 7 pairs around one mismatch, which exact seeds of 12 miss.
They do not reach duplexes whose mismatches are closer than every `seed_floor - 1` bases
(two mismatches in every window), nor two runs joined by a bulge or a larger loop. One-bulge
seeds (one indel) are not offered: on the human transcriptome they would add few of the pairs
that one-mismatch seeds miss (12.7) at a cost at least that of one-mismatch seeds (an indel
branches like a substitution, on both strands). `seed_floor` is 10 to 64 nt; with
`seed: one_mismatch` at least 12 (`E0535`: one-mismatch copies of 10 or 11 bases occur
thousands of times per window in a transcriptome).

### 12.5 Evidence

| What | Where | Size |
|---|---|---|
| run_bound <= best_duplex energy, for the longest run and the non-stack joins of the best duplex; seed <= its run; target gap >= its unpaired target bases; five model/buffer configurations (DNA including recall with Mg, RNA/DNA Banerjee 2020 S3 and Banerjee 2020 at 0.1 M, max_loop 6 and 30), two temperatures | `upl-thermo/src/envelope.rs` tests | 600 random probe/target pairs, including 120 DNA recall pairs with 2 mM Mg (planted sites with substitutions, insertions, deletions, flanks) |
| the same for every target of 1-7 bases with three 6-base probes (max_loop 4) | same | 21,844 targets x 3 |
| `window_bound` <= best_duplex energy for the longest one-mismatch window of the best duplex (and >= `run_bound` at the same length); window >= seed; the same exhaustively for every target of 1-7 bases | `upl-thermo/src/envelope.rs` tests | as the two rows above |
| `Index::exact_runs` and `Index::mismatch_runs` (0 and 1 substitutions, seeds of 2-12) = a scan of every diagonal of every record | `upl-index/tests/seeds.rs` | 12 random references with gaps, repeats, mutated copies; 3,000 searches, 2.0 M one-mismatch diagonals |
| recall = brute force: per record and strand, the minimum over the recalled sites equals `best_duplex` over the whole record whenever that is <= dG*, and no site is below it; no floor (seeds of 2-18 bases) and floor 10 (equal when the brute-force duplex has a run of 10, else not below it) | `upl-exec/tests/offtarget_recall.rs` (`UPL_RECALL_CASES`) | default 6 references x 30-60 records, 4 probes each, RNA and DNA targets, 3 conditions plus 50 mM Na+ and 2 mM Mg2+ for DNA, 3 thresholds: 37,620 record strands, 3,907 with a duplex in the envelope, 3,063 of them with a run of 10. DNA with Mg: 6,840 comparisons, 689 in the envelope, 0 violations |
| the same with one-mismatch seeds: floor 10 (equal when the brute-force duplex has a one-mismatch window of 10) and no floor (seeds of s1 >= 8: equal for every duplex in the envelope) | same | default: 3,265 duplexes with such a window (202 without a run of 10), 489 without a floor. Earlier comparison without Mg at `UPL_RECALL_CASES=30`: 14,444 (1,068), 2,204 |

### 12.6 Performance

`cargo run --release -p upl-exec --example recall-bench INDEX COUNT 30 SEED [-p T] [--floor N]`
(Apple M-series laptop, release build; probes are reverse complements of random reference
windows, 35-65 % GC; theta_min 1 %, 390 mM Na+, 2.6 nM; RNA targets, forward strands):

| reference | targets | floor | conditions | per probe, 1 thread each: mean / median / p95 / max | wall, 8 threads | seed diagonals, sites per probe |
|---|---|---|---|---|---|---|
| mouse transcriptome GRCm39 (Ensembl 113 cDNA + ncRNA, 352 Mb) | RNA, forward | 12 | 37 C, 0 % | 156 / 38 / 130 / 6,003 ms (100 probes) | 2.0 s for 200 | 858-2,372; 829 |
| same | same | 12 | 37 C, 30 % | 139 / 34 / 117 / 5,371 ms | 1.7 s for 200 | 588 |
| human transcriptome GRCh38 (Ensembl 113 cDNA + ncRNA, 597 Mb) | RNA, forward | 12 | 37 C, 0 % | 102 / 61 / 425 / 1,233 ms (100 probes) | 3.5 s for 200 | 1,620; 1,580 |
| same | same | 12 | 46 C, 30 % | 91 / 56 / 243 / 1,148 ms | 2.7 s for 200 | 714 |
| same | same | 16 | 37 C, 0 % | 22 / 4 / 37 / 778 ms | 0.8 s for 200 | 218; 218 |
| mouse genome GRCm39 (2.65 Gb) | DNA, both strands | 12 | 37 C, 0 % | 1,543 / 861 / 6,365 / 19,853 ms | 26 s for 100 | 19,532; 17,744 |
| same | same | 12 | 46 C, 30 % | 1,279 / 743 / 5,172 / 16,695 ms | 21 s for 100 | 7,307 |
| same | same | 16 | 37 C, 0 % | 240 / 8 / 2,088 / 6,164 ms | 6.3 s for 100 | 3,557; 2,949 |

Index builds on the same machine (`upl-index-bench build -p 8`): mouse transcriptome 14.6 s
(2.2 GB peak), human transcriptome 24.4 s, mouse genome 128 s (27 GB peak). The time goes to
probes in repeats (thousands of seed diagonals, each a duplex search over a window of about
n + 2g bases); every envelope at 1 % is truncated by the floor (12.4). The human genome and
the one-mismatch seeds on hg38 are in 12.6.1.

#### 12.6.1 hg38 on Sherlock (`tools/thermo_recall.sbatch`)

Jobs 56136929 (exact seeds) and 56208803 (one-mismatch sections), 2026-12-16/18, one Sherlock
node, 8 threads, x86-64-v3 build. Human transcriptome and genome GRCh38 (Ensembl 113), theta_min
1 %, 390 mM Na+, 2.6 nM.

Brute force, 200 probes x 2,000 random transcripts plus every transcript the recall returned:
**0 violations** of the guarantee (12.2, 12.4) for every seed mode, condition and threshold.
Missed record pairs per probe (estimate for the whole transcriptome) and the most stable missed
duplex:

| conditions, theta_min | exact 12 | one-mismatch 12 | one-mismatch 14 | one-mismatch 16 |
|---|---|---|---|---|
| 46 C / 30 %, 1 % | 3,117 (-29.5) | 2,037 (-19.6) | 2,847 (-23.4) | 3,281 (-27.5) |
| 46 C / 30 %, 50 % | 320 (-29.5) | 169 (-19.4) | 244 (-23.4) | 308 (-27.5) |
| 37 C / 10 %, 1 % | 152,442 (-38.7) | 141,168 (-28.9) | 151,516 (-31.7) | 153,213 (-37.4) |
| 37 C / 10 %, 50 % | 51,484 (-38.7) | 45,211 (-28.9) | 50,799 (-31.7) | 52,069 (-37.4) |

Recall time per probe (mean, one thread each) and wall on 8 threads:

| reference, probes | conditions | exact 12 | one-mismatch 14 | one-mismatch 16 |
|---|---|---|---|---|
| transcriptome, RNA, 2,000 | 46 C / 30 % | 326 ms, 85 s | 618 ms, 156 s | 149 ms, 39 s |
| same | 37 C / 10 % | 426 ms, 112 s | 808 ms, 204 s | 192 ms, 51 s |
| genome, DNA both strands, 500 | 46 C / 30 % | 13.8 s, 971 s | 25.9 s, 1,766 s | 12.7 s, 901 s |
| same | 37 C / 10 % | 17.7 s, 1,238 s | 34.4 s, 2,324 s | 17.0 s, 1,190 s |

The laptop's reading holds at 5x the sample: one-mismatch 12 halves the stringent misses and
removes the strong diverged repeats; one-mismatch 14 costs about twice exact 12 for a quarter
fewer misses at 50 %; one-mismatch 16 costs no more than exact 12, misses as many, but its
strongest miss is 2 kcal/mol weaker. (One-mismatch 12 was not timed here; on the laptop it is
16-22 times exact 12.) The genome remains slow for any mode: tens of seconds per probe in
repeats.

In a protocol (12.8, 4 threads, laptop under load, load average 30-40): `offtarget_dg` on the
6,481 candidates of five smFISH targets (20 nt, 37 C, 10 % formamide) took 85 s, on the 5,745
of the MERFISH variant (30 nt, 30 % formamide) 308 s; `offtarget_load` and `specificity` on the
same sequences reuse the recall (2-3 s each). `mapped_genes(end_to_end, mismatches: 2)` on the
same candidates (native back end): 1.5 s and 0.6 s. The thermodynamic measures cost 50-500
times the count, so they belong after the cheap filters (as the planner orders them).

### 12.7 Recall on real sequences: brute force on the human transcriptome

The completeness tests of 12.5 run on random references. On real sequences
`recall-bench INDEX 40 30 11 -p 4 --floor 12 --brute 300` (human transcriptome GRCh38,
Ensembl 113 cDNA + ncRNA, 410,909 records) draws 40 probes of 30 nt (reverse complements of
random transcript windows, 35-65 % GC) and 300 random transcripts, and for every probe computes
`best_duplex` over the whole forward strand of each sampled transcript and of every transcript
the recall returned (66,000 and 34,000 transcript-probe pairs), RNA targets, 390 mM Na+,
2.6 nM probe, theta_min 1 % (and 50 %, `--min-bound 0.5`). 160 s on 4 threads.

**The claim of 12.2 holds on all of them.** For every pair whose most stable duplex is at or
below dG* and has a run of at least 12 pairs, the recall's minimum on that transcript equals
the brute-force energy; no recalled site is below it: 0 violations in 231,000 transcript-probe
pairs (two conditions, two thresholds).

**The floor loses most of the envelope.** Pairs at or below dG* whose duplex has no run of 12
pairs are outside the floored envelope and are missed unless another window of the transcript
holds the same duplex:

| conditions, theta_min | random pairs in the envelope (of 12,000) | with a run >= 12 | missed | estimate per probe, whole transcriptome: missed / recalled transcripts |
|---|---|---|---|---|
| 37 C, 0 % formamide, 1 % (dG* -9.35) | 7,473 | 53 | 7,413 | 254,000 / 1,650 |
| 37 C, 0 %, 50 % (dG* -12.18) | 3,148 | 51 | 3,091 | 106,000 / 1,480 |
| 46 C, 30 %, 1 % (dG* -9.62) | 141 | 38 | 103 | 3,500 / 860 |
| 46 C, 30 %, 50 % (dG* -12.54) | 51 | 28 | 23 | 790 / 590 |

Longest runs of the in-envelope duplexes on random transcripts at 37 C, 1 %: mostly 4 to 9
pairs (3: 43, 4: 754, 5: 1,818, 6: 1,864, 7: 1,449, 8: 868, 9: 398, 10: 166, 11: 60, >= 12: 53).
Read plainly:

- At 37 C without formamide the additive model puts 62 % of all transcripts within 1 %
  occupancy of a random 30-mer (and 26 % within 50 %) through stretches of 4-9 pairs joined by
  mismatches and loops, the shapes outside the measured parameter range (12.4). A
  `min_bound` of 1 % at these conditions is not a useful line, with or without a floor: the
  measures then report the sites of runs of 12 or more, and say so (`truncated`).
- At stringent conditions (46 C, 30 % formamide) the envelope is small, and the floor still
  misses about half of it (23 of 51 at 50 %); 708 of the 731 missed pairs at 50 % are on a
  transcript the recall returned at another, weaker site.
- The most stable missed duplexes (-42.4 kcal/mol at 37 C, -31.1 at 46 C / 30 %) all come
  from one probe, the reverse complement of the Alu consensus (`TGGGAGGCCAAGGTGGGCAGATCATGAGGT`),
  on diverged Alu copies in UTRs: mismatches about every 10 bases, longest run 11. That probe
  already has thousands of recalled Alu sites, so its `offtarget_dg` is extreme either way; its
  `offtarget_load` is underestimated.
- A probe whose off-target partners differ from it by 3 or more spread mismatches (diverged
  paralogs, repeats) is the case the floor misses; `mapped_genes(end_to_end, mismatches: 3)`
  finds exactly these. One-mismatch seeds (12.4) cover those with a mismatch-free stretch
  on each side of one mismatch; measured below.

**One-mismatch seeds** (12.4). `recall-bench INDEX 40 30 11 -p 4 --brute 1000 --conditions
46:30,37:10 --min-bound 0.01,0.5 --seeds exact:12,mm:12,mm:14,mm:16` (laptop, the same human
transcriptome, native index built locally from the Ensembl 113 FASTA in 27 s): 40 probes,
1,000 random transcripts, the brute force computed once per transcript and probe and compared
with all four seed modes (1.35 M transcript-probe pairs per mode, random and recalled; 17 min
on 4 threads). **0 violations** in every mode, condition and threshold: every pair whose brute-
force duplex is at or below dG* and has a run of 12 (exact) or a one-mismatch window of the
floor (one-mismatch seeds) is recalled at that energy, and no recalled site is below it.

Random pairs in the envelope that each mode's guarantee covers and that it misses, the
estimate of missed transcript-probe pairs per probe over the whole transcriptome (random
sample scaled to 410,909 transcripts), the most stable duplex missed (any pair), and the run
time (separate run, `recall-bench INDEX 40 30 7 -p 4`, no brute force: mean per probe on one
thread each, wall for 40 probes on 4 threads):

| conditions, theta_min (random pairs in envelope) | seeds | covered | missed | missed per probe, estimate | most stable missed | ms per probe | wall, 40 probes |
|---|---|---|---|---|---|---|---|
| 46 C, 30 %, 1 % (500) | exact 12 | 101 | 391 | 4,017 | -31.09 | 103 | 1.4 s |
| | one-mismatch 12 | 190 | 264 | 2,712 | -23.08 | 2,228 | 23.2 s |
| | one-mismatch 14 | 116 | 353 | 3,626 | -26.09 | 233 | 3.2 s |
| | one-mismatch 16 | 72 | 420 | 4,315 | -26.97 | 49 | 1.3 s |
| 46 C, 30 %, 50 % (155) | exact 12 | 78 | 75 | 770 | -31.09 | 102 | 1.4 s |
| | one-mismatch 12 | 115 | 34 | 349 | -23.08 | 2,196 | 22.8 s |
| | one-mismatch 14 | 93 | 51 | 524 | -26.09 | 216 | 3.0 s |
| | one-mismatch 16 | 70 | 81 | 832 | -26.97 | 45 | 1.2 s |
| 37 C, 10 %, 1 % (15,396) | exact 12 | 143 | 15,234 | 156,000 | -40.70 | 146 | 2.0 s |
| | one-mismatch 12 | 715 | 14,159 | 145,000 | -32.74 | 3,184 | 32.9 s |
| | one-mismatch 14 | 193 | 15,126 | 155,000 | -34.73 | 306 | 4.1 s |
| | one-mismatch 16 | 81 | 15,302 | 157,000 | -36.19 | 63 | 1.7 s |
| 37 C, 10 %, 50 % (5,441) | exact 12 | 131 | 5,296 | 54,400 | -40.70 | 138 | 1.9 s |
| | one-mismatch 12 | 478 | 4,680 | 48,100 | -32.74 | 2,940 | 30.4 s |
| | one-mismatch 14 | 174 | 5,214 | 53,600 | -34.73 | 289 | 4.0 s |
| | one-mismatch 16 | 80 | 5,348 | 54,900 | -36.19 | 56 | 1.5 s |

("Covered" + "missed" is less than the envelope by the pairs found anyway, through a seed of
another window.) The estimate for exact seeds at 46 C / 30 %, 1 % (4,017) is above the 3,100
of the 200 x 2,000 cluster run: 40 probes, one of them the Alu probe of above.

- One-mismatch seeds of 12 roughly halve what exact seeds of 12 miss at stringent conditions
  (770 -> 349 per probe at 50 %) and remove the most stable misses: the diverged Alu copies
  (-31.1 kcal/mol, run 11, one-mismatch window 20) are found; what is left at 46 C / 30 % are
  duplexes with mismatches every 6-11 bases (windows 5-11), the strongest -23.1. The cost is
  16-22 times the run time (2.2-3.2 s per probe; 20 times the seed diagonals: a 12-mer with
  one substitution has 37 variants, each in about 36 copies in 597 Mb).
- One-mismatch seeds of 14 cost about twice exact seeds of 12 and miss fewer (524 against 770
  at 46 C / 30 %, 50 %; the strongest miss -26.1 against -31.1). Seeds of 16 are faster than
  exact seeds of 12 and find the strong diverged repeats too (strongest miss -27.0), but miss
  more weak sites with runs of 12-15 (832 against 770).
- At 37 C / 10 % no seed mode helps: the envelope is dominated by duplexes whose longest
  window is 5-9 positions (12.4), and every mode misses about 94-99 % of it.
- **Single-base bulges.** Of the pairs one-mismatch seeds of 12 miss, those with a one-bulge
  window of 12 (two runs of r1 + r2 >= 12 pairs around one unpaired base on one strand):
  19 of 2,875 at 46 C / 30 %, 1 % (3 of 264 random), 0 of 378 at 50 %, 1,605 of 196,270 at
  37 C / 10 %, 1 % (62 of 14,159 random). Under 1 %: one-indel seeds, which branch at least
  as much as one-mismatch seeds, are not worth their cost.

### 12.8 Thermodynamic and count-based filters on five genes

All candidates of two published designs with both kinds of measures, human transcriptome as
above registered with `genome add --transcriptome` (transcript table from Ensembl 113, MANE
windows), sample HeLa S3 transcript TPM (Ensembl 113 salmon quantification, `min_value: 1`),
GAPDH, ACTB, TP53, EEF1A1, KRT18 (four with many pseudogenes or paralogs, one without):

- smFISH (`examples/smfish_stellaris.upl`): 20 nt, GC 40-60 %, Tm >= 37 C; 37 C, 390 mM Na+,
  2.6 nM, 10 % formamide;
- MERFISH (`examples/merfish.upl`): 30 nt, GC 43-63 %, Tm 66-76 C (`merfish_design`); 37 C,
  390 mM, 2.6 nM, 30 % formamide.

Count: `mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense) <= 1` (the
templates' rule), and with `expression: hela`. Thermodynamic: `offtarget_dg(binding)`,
`specificity(binding, expression: hela)` at the same conditions, `min_bound` 1 %. Script and
protocols: not in the repository (a one-off; `cmp/*.upl` and `compare.py` of the run).

**No absolute thermodynamic threshold reproduces the count.** Almost every candidate has an
off-target site above 1 % occupancy (`offtarget_dg == 0`: 4 of 6,481 smFISH, 24 of 5,745
MERFISH candidates; medians -17.8 to -23.9 kcal/mol for 20-mers, -18.9 to -34.8 for 30-mers).
In the two-state model with the probe in excess, -15 kcal/mol at 2.6 nM is already fully
bound. So the comparison below ranks by `offtarget_dg` and keeps as many candidates as the
count keeps (same size; the cut is in-sample, chosen per gene to match):

| design | gene | candidates | `mapped_genes <= 1` | same-size `offtarget_dg` cut | kept by both | Jaccard |
|---|---|---|---|---|---|---|
| smFISH | GAPDH | 851 | 47 | -16.18 | 18 | 0.24 |
| smFISH | ACTB | 943 | 72 | -15.39 | 32 | 0.29 |
| smFISH | TP53 | 1,519 | 762 | -17.84 | 472 | 0.45 |
| smFISH | EEF1A1 | 2,232 | 495 | -16.59 | 306 | 0.45 |
| smFISH | KRT18 | 936 | 10 | -14.95 | 4 | 0.25 |
| MERFISH | GAPDH | 751 | 106 | -27.21 | 80 | 0.61 |
| MERFISH | ACTB | 842 | 147 | -24.86 | 111 | 0.61 |
| MERFISH | TP53 | 1,404 | 1,284 | -27.20 | 1,267 | 0.97 |
| MERFISH | EEF1A1 | 1,802 | 585 | -27.15 | 559 | 0.91 |
| MERFISH | KRT18 | 946 | 63 | -26.27 | 50 | 0.66 |

With expression (`mapped_genes(..., expression: hela) <= 1` against the same number of best
`specificity`): Jaccard 0.08 / 0.41 / 0.66 / 0.07 / 0.20 (smFISH, genes in the order above),
0.10 / 0.50 / 0.97 / 0.08 / 0.35 (MERFISH). `specificity` divides by the on-target load, so a
highly expressed target (GAPDH 4,664 TPM, EEF1A1) tolerates off-target sites that the count
rejects, and a weakly expressed one (TP53) passes almost nothing: `specificity >= 0.9` keeps
508 GAPDH and 1,033 EEF1A1 smFISH candidates but 14 of TP53's 1,519.

What the thermodynamic measures reject and the count keeps (`mapped_genes == 1`), the worst
of each gene; perfect on-target duplex for comparison:

- smFISH GAPDH `TAGGCCCCTCCCCTCTTCAA`: ZFYVE21 (ENST00000555501) `GGGAAGAGGGGAGGGGCCCC`
  against the site `TTGAAGAGGGGAGGGGCCTA`, 16 perfect pairs and 2 mismatches at each end:
  -27.83 kcal/mol, the designed site -29.33.
- smFISH EEF1A1 `ACCAGCAGGTGGTGCTCAAG`: KANSL1, 16 perfect pairs and 3 end mismatches,
  -22.65 against -24.03 on target; `specificity` 0.015.
- smFISH TP53 `TTTGGCTGGGCCAGCAGAGA`: GEMIN4, 15 perfect pairs with mismatched ends, -22.83
  against -24.74.
- MERFISH GAPDH `CCGTTGACTCCGACCTTCACCTTCCCCATG`: pseudogene GAPDHP65 at -39.52, GAPDHP1 -35.38
  (more than 2 mismatches or an indel: not an end-to-end hit).
- MERFISH ACTB `AGCAGCCGTGGCCATCTCTTGCTCGAAGTC`: POTEE (actin-domain paralog) -32.62, ACTG1P19
  -31.65.
- MERFISH EEF1A1 `CAGCACTTTAGGAGGCCGAGGCGATCACCT` (an Alu sequence in the 3' UTR): hundreds of
  Alu-bearing transcripts at -31 kcal/mol; `specificity` 0.003.

What the count rejects and the thermodynamic measures keep: 2-substitution hits that are weak
duplexes, typically AT-rich or with central mismatches, e.g. smFISH TP53
`GGGATATAAAAAGGGAGAAG` (`mapped_genes` 3: LINC00299, SRSF1) has no site above 1 %
(`offtarget_dg` 0); smFISH EEF1A1 `TCTTGAGCAATACACATTGC` (LINC02276) likewise; MERFISH GAPDH
`ACTTTATTGATGGTACATGACAAGGTGCGG` (LINC01588, 2 substitutions) -16.9 kcal/mol, `specificity`
0.999.

So the two disagree mostly where they should: the count misses near-perfect sites with 3+
mismatches, indels or partial overlap (paralogs, pseudogenes, Alu), and counts weak
2-substitution sites. Where a gene has no close relatives (TP53 MERFISH: 0.97) they agree.
Whether the thermodynamic choice gives better images is not measured here: no imaging data.

### 12.9 Limitations and in-sample choices

- **Two-state equilibrium.** theta is the equilibrium of one duplex with the probe in excess:
  no kinetics, no competition between sites for the probe, no target structure or
  accessibility, no partition function. Partial duplexes of 15-20 pairs come out fully bound
  at nM probe; real washes and kinetics discriminate more. The absolute values of
  `offtarget_load` and `specificity` are model quantities; rankings are what 12.8 compares.
- **Parameters outside their data.** Off-target duplexes with several mismatches, tandem
  mismatches next to bulges and RNA/DNA loops use stand-in parameters (flags in the lock).
- **Seed floor.** Chosen as 12 for run time (12.6), not from recall: the floored envelope
  misses most of the model's 1 % envelope at permissive conditions and about half at
  stringent ones (12.7). `summary.json` counts truncated probes; no warning is issued.
  `seed: one_mismatch` (12.4) extends the guarantee from runs of `seed_floor` pairs to
  one-mismatch windows of `seed_floor` positions; at 12 it halves the stringent-condition
  misses for 16-22 times the run time, at 14 it misses about a third fewer than exact seeds of
  12 for twice the time (12.7). The default stays `exact`, 12; the one-mismatch numbers are
  from 40 probes x 1,000 transcripts on a laptop, confirmed at 200 x 2,000 on hg38 (12.6.1).
- **In-sample.** `SEED_FLOOR` 12 and `OFFTARGET_MAX_LOOP` 6 were chosen from the run times of
  12.6 on the same mouse and human references; the same-size cuts of 12.8 are fitted per gene. The energy
  parameters were not fitted on any of these data. The brute-force sample (40 probes x 300
  transcripts) is small; repeated at 200 x 2,000 on hg38 (12.6.1), 0 violations.
- **One duplex per window, per transcript strand.** `.sites` and loads see one site per
  window (12.3); the brute-force check is per transcript minimum, not per site.

## 13. Off-target measurements: UPL and YAML

```upl
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
experiment { hybridize probe at hyb }
sample hela(file: "quant.tsv", ids: ["transcript_id"], value: "tpm", min_value: 1, level: transcripts)
measure worst = offtarget_dg(binding)                         // kcal/mol; 0 when none
measure load = offtarget_load(binding, expression: hela)      // summed bound fraction off target
measure spec = specificity(binding, expression: hela)         // on / (on + off), 0-1
require worst >= -15 kcal/mol or spec >= 95 %
select {
  offtarget_pool(load, max_probes: 2.0)    // summed theta per off-target transcript, kept units
  take_evenly(48)
}
```

Arguments (all optional but `expression` on `specificity`): `at`, `target`, `wash` as in
section 11; `scope: transcriptome | genome` (default: genome for a DNA target, else the
transcriptome, also for a cDNA target; needs the native index of that scope); `exclude: own_gene | none`
(`offtarget_dg`, `offtarget_load`; the own gene of a `transcript` target is the gene it
states, so another transcript of that gene is never an off-target: `upl.md` 5.1); `expression: SAMPLE` (gene- or transcript-level; not with
`scope: genome`, `E0533`); `min_bound` (default 1 %, the recall threshold, 12.1);
`seed: exact | one_mismatch` (default `exact`) and `seed_floor` (default 12 nt, 10-64 nt; at
least 12 nt with `one_mismatch`, `E0535`): the recall's seeds and the duplexes it is complete
for (12.4).
`offtarget_pool(m, max_probes: 2.0, min_value:, rank:)`: `m` an `offtarget_load` or
`specificity` measurement; visits the units as `pool_limit` and drops a unit that would raise
the summed bound fraction of the kept units on an off-target transcript above `max_probes`;
`min_value` ignores transcripts whose sample value is below it (needs `expression`, `E0534`).
Report: `optimizer.offtarget_pool` in `summary.json`; recall statistics (`seed`, `seed_floor`,
`truncated`, seed lengths, sites) per measurement; one `thermo/recall` lock entry. Semantics of own and off-target sites
and of the loads: `upl-exec/src/align/recall.rs` module documentation.

**cDNA targets.** With `target: cdna` (from the `experiment` block or the call) and the
transcriptome scope, the targets of the recall are the reverse strands of the transcript
records, their first-strand cDNA, and the duplex model is `model_spec(Target::Dna)`:
`offtarget::Strands::Reverse`, next to `Forward` (RNA) and `Both` (a genome). The seeds are
then exact copies of the probe itself in the transcript (the cDNA holds its reverse
complement), the window, widening and scoring are those of a reverse-strand site of a genome
search, and a site is reported in forward transcript coordinates like every other. Own and
off-target sites, the loads, `expression:` weights and `offtarget_pool` are by transcript and
gene as for RNA. `scope: genome` with `cdna` is the genome search of `dna`. Nothing of 12.1
to 12.4 changes: the envelope is computed for the probe on the DNA/DNA model, as for a DNA
target. Tested: every value against a direct call of the recall with reverse strands
(`upl-exec/tests/offtarget.rs`), and `offtarget_dg(exclude: none)` against `subject_dg` on
the cDNA of the same transcript, an implementation without the index
(`uprobe-cli/tests/cdna.rs`). The recall figures of 12.5 to 12.8 were measured for RNA and
genome targets; none was measured for cDNA (reverse strands of a transcriptome, DNA/DNA).
The lock entry `thermo/recall` gains `parameters.cdna` when a measurement of the plan
searches cDNA. `uprobe-upl conditions` does not sweep a cDNA protocol (`conditions.md` 1).

YAML (`yaml-mapping.md`): attributes of `type: offtarget_dg | offtarget_load | specificity`
with `scope`, `exclude`, `min_bound_pct`, `seed`, `seed_floor` (bases), the `experiment` from `hybridization` / `wash` /
`target_type` as for the other thermodynamic attributes, `expression:` from `gene_expression`;
`post_process.offtarget_pool: {attribute, max_probes, min_value, enabled}` (not 0.7.0's
`off_target_pool`, which stays `pool_limit`):

```yaml
hybridization: {temperature_c: 37, na_mM: 390, probe_nM: 2.6, formamide_pct: 10}
gene_expression: {table: quant.tsv, level: transcript, transcript_column: transcript_id, value_column: tpm, min_value: 1}
attributes:
  worst: {target: target_region, type: offtarget_dg}
  load:  {target: target_region, type: offtarget_load, min_bound_pct: 1}
  spec:  {target: target_region, type: specificity}
post_process:
  filters:
    spec: {condition: spec >= 0.95}
  offtarget_pool: {attribute: load, max_probes: 2.0}
```

## 14. Validation against measured melting data

From `compiler/`, run the second command alone for the bundled hybrid panels.
To reproduce the full tables, first review the source terms below and run the
fetch step with Python 3 and Poppler's `pdftotext` on PATH.

```sh
python3 crates/upl-thermo/tests/data/melting/fetch.py
cargo run --release -p upl-thermo --example melting-validation > melting.tsv
```

Both commands use `~/.cache/uprobe/melting/` by default. To override it, export
`UPL_MELTING_CACHE` pointing outside Git before running either command.
The fetcher checks SHA-256 for each download and generated TSV against
[`sources.json`](../crates/upl-thermo/tests/data/melting/sources.json), which also records
the URLs, extraction methods and source terms. It reuses verified downloads.
The two Biochemistry supplements restrict commercial reuse and the patent table
has no explicit reuse licence. Their data stay out of the MIT repository.
The attributed CC BY 4.0 `hybrid.tsv` carries its own source metadata.
The fetch step also writes `bi200904e.tsv`, the LNA duplexes of section 18.5 (a supplement
with no explicit reuse licence, kept out of the repository likewise). The benchmark below
does not read it; `tests/lna.rs` does.

The benchmark runs offline, lists missing panels on stderr and writes metrics on
stdout. With no cache it covers 142 hybrid measurements including section 7.
The full run covers 982 measured Tm values, including 149 with dG37. Only the
measured columns enter the benchmark. It evaluates the reported alignment directly
and does not test sequence search or bound fractions in cells.

For per-point errors, supply a new TSV path in an existing directory. The
summary still goes to stdout.

```sh
cargo run --release -p upl-thermo --example melting-validation -- --points /tmp/melting-points.tsv
```

Each row gives the dataset (panel), sequence ID (aligned top/bottom strands),
total strand, monovalent and magnesium concentrations (mol/L), formamide (%),
model, metric, measured value, prediction and signed error (predicted minus
measured). Concentrations are those evaluated, including the halved strand
concentration for `-half`. Tm and its shift are in °C, dG37 and its shift in
kcal/mol. Shifts are relative to zero formamide. Models prefixed with `FA-CV-`
are the separate calibration comparisons of section 14.4.

When any cached panel is loaded, the example refuses destinations inside the
source tree or another Git worktree, including through directory symlinks.
This keeps restricted measurements (including CC BY-NC supplements) out of
version control. Existing files and links are never overwritten. For a
bundled-only export, set `UPL_MELTING_CACHE` to an empty directory.

### 14.1 Measurements and conventions

- [NAR hybrid stability study](https://doi.org/10.1093/nar/gkaa572),
  [corrected tables and supplement](https://doi.org/10.1093/nar/gkab780), CC BY 4.0.
  All 78 measurements include Tm and dG37 at nominal added salt, 8 µM total strands.
  T1 is the 100 mM NaCl fit panel (38). S4 is the external literature panel at the
  same salt (26). S1 repeats seven T1 sequences at 1 M NaCl. S5 repeats four at
  100 mM KCl, treated as monovalent. S6 repeats three at 100 mM NaCl plus 1 mM
  MgCl2. Use the stated salt as the parameter reference, excluding phosphate and EDTA
  counterions. S6 has no EDTA. Avoid repeating T1 via S2 or the S6 controls.
  The original [1995 study](https://doi.org/10.1021/bi00035a029) returned an HTML
  challenge instead of a public PDF and the Figshare DOI lookup returned no supplement.
- MM reuses section 7's 64 paired Tm and dG37 measurements from
  [NAR Table S1](https://doi.org/10.1093/nar/gkq905) (article CC BY-NC 2.5).
  Use the existing curated transcription, including its exclusions and strand reversals.
  Only four mismatch classes have data here. The mismatch parameters were fit on this panel.
- [Effects of Sodium Ions on DNA Duplex Oligomers](https://doi.org/10.1021/bi034621r.s001)
  (Biochemistry 2004, S-2), DSC, 81 DNA
  sequences at two salts. At 1 M use the measured Tm1 and row-specific Ct1.
  At 69 mM use 180 µM. The published adjusted Tm0 is excluded. DSC peak and
  theoretical two-state midpoint can differ.
- [Predicting Stability of DNA Duplexes in Solutions Containing Magnesium and Monovalent Cations](https://doi.org/10.1021/bi702363u.s001)
  (Biochemistry 2008), UV, S1, 74 DNA
  sequences at 2 µM across eight buffers (592 measurements). Use the printed 1 M
  reference including its typo correction. For Mg buffers use half of 2 or 10 mM
  Tris as monovalent per Eq. 3, with no added KCl. S1 contributed to the Mg fit.
  MIX is S2's independent validation panel, all 69 experimental Buffer 2 values
  for 39 sequences, using each row's total concentration and reported monovalent
  and Mg concentrations. Predictions start from sequence without using measured
  Buffer 1 Tm. Both Biochemistry supplements carry
  [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) on Figshare.
- [US20110117554A1, Table 2](https://patents.google.com/patent/US20110117554A1/en),
  published patent application, no explicit reuse licence found. FA-D and FA-H cover
  a single 20-mer pair as DNA and both RNA orientations at 0, 25 and 50% formamide.
  Assume the reported 1.5 µM single strand means each strand, 3 µM total. The
  `-half` rows test 1.5 µM total. Use 100 mM NaCl, excluding K-phosphate and EDTA
  counterions. Omit analogues and Table 3, which lacks its own concentration details.
  The [1996 solution study](https://doi.org/10.1093/nar/24.11.2095) measures long
  DNA domains, outside the isolated oligo model.

Ct is total strand molarity passed to `tm` (section 1). Mg is nominal with zero
dNTP. Errors are predicted minus measured. Each cell below gives **MAE / RMSE /
bias / maximum absolute error**, °C for Tm and kcal/mol for dG37. Each observation
has equal weight. The TSV includes pooled results by model and separate breakdowns
by panel, length, top-strand GC percentage, pair type, salt combination (mM) and
formamide percentage. Repeated sequences across buffers and overlapping fit panels
make the pooled errors unsuitable for choosing defaults.

Model codes follow section 2. D04 and D98 are the two DNA sets in order. S3, H95
and H100 are the three hybrid sets in order. L is the log entropy correction, O the
reciprocal-temperature correction with Mg. The default mismatch table and M3 apply
unless marked `-proxy` (DNA mismatches) or `-M1`. No parameters were refit.


### 14.2 RNA/DNA

For S3 and H95 at 1 M, and H100 at 100 mM without Mg, L and O coincide.
The table shows L once in those cases.

| Panel | n | Model | Tm | dG37 |
|---|---|---|---|---|
| S1 | 7 | S3-L | 0.69 / 0.93 / -0.64 / 2.00 | 0.19 / 0.20 / 0.13 / 0.30 |
| S1 | 7 | H95-L | 1.69 / 2.21 / -1.54 / 4.16 | 0.40 / 0.49 / 0.40 / 0.80 |
| S1 | 7 | H100-L | 2.70 / 3.02 / 2.70 / 4.20 | 0.64 / 0.71 / -0.64 / 1.07 |
| S1 | 7 | H100-O | 1.93 / 2.20 / 1.78 / 3.79 | 0.47 / 0.56 / -0.46 / 0.97 |
| MM | 64 | S3-L | 1.84 / 2.20 / -0.07 / 4.67 | 0.43 / 0.53 / 0.06 / 1.62 |
| MM | 64 | H95-L | 2.34 / 2.85 / -0.64 / 7.16 | 0.50 / 0.63 / 0.26 / 2.02 |
| MM | 64 | H100-L | 6.31 / 6.81 / 6.30 / 11.53 | 1.42 / 1.52 / -1.41 / 2.68 |
| MM | 64 | H100-O | 3.91 / 4.60 / 3.82 / 9.31 | 0.92 / 1.08 / -0.87 / 2.28 |
| T1 | 38 | S3-L | 3.02 / 3.53 / -2.51 / 7.75 | 0.70 / 0.82 / 0.59 / 1.62 |
| T1 | 38 | S3-O | 2.29 / 2.78 / -1.57 / 6.40 | 0.53 / 0.69 / 0.38 / 2.00 |
| T1 | 38 | H95-L | 4.00 / 4.85 / -3.40 / 12.63 | 0.90 / 1.11 / 0.86 / 2.52 |
| T1 | 38 | H95-O | 3.25 / 4.13 / -2.66 / 10.51 | 0.80 / 1.02 / 0.71 / 2.74 |
| T1 | 38 | H100-L | 1.12 / 1.50 / 0.33 / 3.30 | 0.27 / 0.36 / -0.08 / 0.90 |
| S4 | 26 | S3-L | 2.14 / 2.90 / 0.52 / 9.28 | 0.67 / 0.85 / -0.28 / 2.56 |
| S4 | 26 | S3-O | 3.20 / 4.16 / 1.73 / 9.74 | 0.85 / 1.07 / -0.51 / 2.73 |
| S4 | 26 | H95-L | 3.00 / 3.93 / 0.57 / 11.11 | 0.73 / 0.88 / 0.02 / 2.07 |
| S4 | 26 | H95-O | 4.09 / 4.87 / 1.41 / 11.71 | 1.03 / 1.19 / -0.10 / 2.29 |
| S4 | 26 | H100-L | 2.62 / 3.60 / 2.13 / 11.59 | 0.88 / 1.08 / -0.69 / 2.40 |
| S5 | 4 | S3-L | 1.14 / 1.39 / -0.21 / 1.95 | 0.45 / 0.56 / 0.28 / 0.99 |
| S5 | 4 | S3-O | 0.99 / 1.07 / 0.22 / 1.61 | 0.39 / 0.43 / 0.15 / 0.56 |
| S5 | 4 | H95-L | 1.41 / 1.55 / -0.23 / 2.02 | 0.50 / 0.63 / 0.38 / 0.97 |
| S5 | 4 | H95-O | 1.34 / 1.63 / 0.01 / 2.66 | 0.55 / 0.65 / 0.33 / 1.15 |
| S5 | 4 | H100-L | 2.68 / 2.97 / 2.68 / 4.05 | 0.67 / 0.74 / -0.53 / 1.10 |
| S6 | 3 | S3-L | 4.73 / 4.89 / -4.73 / 5.76 | 1.69 / 1.73 / 1.69 / 2.19 |
| S6 | 3 | S3-O | 2.20 / 2.61 / -2.01 / 3.61 | 0.91 / 0.99 / 0.91 / 1.36 |
| S6 | 3 | H95-L | 4.55 / 4.66 / -4.55 / 5.65 | 1.66 / 1.68 / 1.66 / 1.99 |
| S6 | 3 | H95-O | 2.27 / 2.79 / -2.27 / 4.39 | 0.98 / 1.04 / 0.98 / 1.29 |
| S6 | 3 | H100-L | 2.87 / 3.41 / -2.87 / 5.18 | 1.10 / 1.18 / 1.10 / 1.50 |
| S6 | 3 | H100-O | 1.82 / 1.95 / -0.98 / 2.79 | 0.61 / 0.75 / 0.58 / 1.11 |

**Keep S3 with the measured mismatch table and L as the general hybrid default.**
It wins on both metrics on the seven 1 M repeats and the external 100 mM panel.
H100 wins on its own T1 fit, yet its positive Tm bias on S4 and MM argues against
a blanket switch even at 100 mM. S3-L can still miss by 9.28 °C on S4 (below
40% GC). For S6, O improves every set and H100-O has the lowest MAE. Three
sequences cannot establish a general hybrid Mg correction. Neither 390 mM salt
nor long hybrid probes are well represented by these measurements.

### 14.3 DNA/DNA

Tm by monovalent/Mg concentration in mM. MIX pools the validation buffers.
The output TSV gives each MIX combination separately.

| Panel | Mono/Mg | n | Set | L | O |
|---|---|---|---|---|---|
| DSC | 1000/0 | 81 | D04 | 2.23 / 2.63 / -1.77 / 5.87 | 2.23 / 2.63 / -1.77 / 5.87 |
| DSC | 1000/0 | 81 | D98 | 2.39 / 2.80 / -1.94 / 6.26 | 2.39 / 2.80 / -1.94 / 6.26 |
| DSC | 69/0 | 81 | D04 | 2.24 / 2.43 / -2.20 / 4.09 | 2.05 / 2.42 / -1.49 / 5.34 |
| DSC | 69/0 | 81 | D98 | 2.33 / 2.51 / -2.30 / 4.16 | 2.18 / 2.56 / -1.65 / 5.56 |
| UV | 1000/0 | 74 | D04 | 1.65 / 2.16 / 0.82 / 6.03 | 1.65 / 2.16 / 0.82 / 6.03 |
| UV | 1000/0 | 74 | D98 | 1.63 / 2.14 / 0.67 / 6.03 | 1.63 / 2.14 / 0.67 / 6.03 |
| UV | 1/0.5 | 74 | D04 | 21.66 / 21.75 / -21.66 / 25.30 | 1.60 / 2.14 / 0.91 / 5.69 |
| UV | 1/0.5 | 74 | D98 | 21.65 / 21.74 / -21.65 / 25.21 | 1.58 / 2.12 / 0.78 / 5.69 |
| UV | 1/1.5 | 74 | D04 | 24.26 / 24.32 / -24.26 / 27.90 | 1.52 / 2.04 / 0.71 / 5.55 |
| UV | 1/1.5 | 74 | D98 | 24.24 / 24.30 / -24.24 / 27.81 | 1.51 / 2.04 / 0.57 / 5.55 |
| UV | 1/3 | 74 | D04 | 25.37 / 25.43 / -25.37 / 29.10 | 1.56 / 2.06 / 0.80 / 5.35 |
| UV | 1/3 | 74 | D98 | 25.35 / 25.41 / -25.35 / 29.01 | 1.56 / 2.05 / 0.66 / 5.35 |
| UV | 1/10 | 74 | D04 | 26.80 / 26.87 / -26.80 / 31.08 | 1.60 / 2.13 / 0.91 / 5.68 |
| UV | 1/10 | 74 | D98 | 26.78 / 26.86 / -26.78 / 30.91 | 1.59 / 2.12 / 0.77 / 5.68 |
| UV | 1/20 | 74 | D04 | 27.34 / 27.42 / -27.34 / 32.00 | 1.56 / 2.07 / 0.92 / 5.32 |
| UV | 1/20 | 74 | D98 | 27.32 / 27.40 / -27.32 / 31.91 | 1.54 / 2.05 / 0.78 / 5.32 |
| UV | 5/50 | 74 | D04 | 20.66 / 20.79 / -20.66 / 25.42 | 1.49 / 1.96 / 0.75 / 5.09 |
| UV | 5/50 | 74 | D98 | 20.68 / 20.81 / -20.68 / 25.31 | 1.48 / 1.95 / 0.62 / 5.09 |
| UV | 5/125 | 74 | D04 | 20.73 / 20.89 / -20.73 / 26.12 | 1.49 / 1.96 / 0.61 / 5.01 |
| UV | 5/125 | 74 | D98 | 20.75 / 20.90 / -20.75 / 26.01 | 1.48 / 1.95 / 0.47 / 5.01 |
| MIX | all | 69 | D04 | 8.72 / 10.99 / -8.53 / 26.13 | 2.62 / 3.60 / 0.60 / 12.89 |
| MIX | all | 69 | D98 | 8.75 / 10.95 / -8.58 / 25.59 | 2.62 / 3.60 / 0.41 / 12.91 |

**Use O by default for DNA with Mg outside indexed recall (12.3).** The `D04-default` rows reproduce O on
the seven UV Mg buffers (MAE 1.49–1.60 °C versus 20.66–27.34 °C for L). On MIX the D04 MAE falls from 8.72 to 2.62 °C.
L ignores Mg and the low Tris concentrations of UV also put L outside its
monovalent range. Even D04-O has MIX bias −2.57 °C below 40% GC and +3.48 °C
above 60% GC, versus +1.12 °C in between. These groups also differ in sequence
length and buffers. Without Mg, D04 DSC MAE improves only from 2.24 to 2.14 °C
overall and RMSE is 2.53 °C for both. Keep L without Mg to preserve monovalent predictions.

### 14.4 Formamide

Shift is Tm at the indicated percentage minus that duplex's Tm at 0%, computed
separately for prediction and observation. It isolates the incremental effect.
Here the salt model is L. The TSV also compares O and the other stack sets.

| Panel | Model | % | n | Tm | Shift |
|---|---|---|---|---|---|
| FA-D | D04-L | 0 | 1 | 3.54 / 3.54 / -3.54 / 3.54 | — |
| FA-D | D04-L | 25 | 1 | 3.16 / 3.16 / 3.16 / 3.16 | 6.71 / 6.71 / 6.71 / 6.71 |
| FA-D | D04-L | 50 | 1 | 10.87 / 10.87 / 10.87 / 10.87 | 14.41 / 14.41 / 14.41 / 14.41 |
| FA-D | D04-L-M1 | 25 | 1 | 15.59 / 15.59 / -15.59 / 15.59 | 12.05 / 12.05 / -12.05 / 12.05 |
| FA-D | D04-L-M1 | 50 | 1 | 26.63 / 26.63 / -26.63 / 26.63 | 23.09 / 23.09 / -23.09 / 23.09 |
| FA-H | S3-L | 0 | 2 | 1.94 / 2.01 / -0.54 / 2.48 | — |
| FA-H | S3-L | 25 | 2 | 6.01 / 6.24 / 6.01 / 7.68 | 6.55 / 6.56 / 6.55 / 6.82 |
| FA-H | S3-L | 50 | 2 | 9.07 / 9.26 / 9.07 / 10.96 | 9.61 / 9.61 / 9.61 / 9.65 |
| FA-H | S3-L-M1 | 25 | 2 | 13.04 / 13.09 / -13.04 / 14.17 | 12.50 / 12.53 / -12.50 / 13.31 |
| FA-H | S3-L-M1 | 50 | 2 | 29.04 / 29.05 / -29.04 / 29.85 | 28.50 / 28.52 / -28.50 / 29.62 |

At 50% M3 underestimates the patent's Tm drops by 14.41 °C for DNA and
9.61 °C on average for hybrids. M1 overshoots. Halving Ct changes M3 shift
MAE by only 0.04 °C for each chemistry.

**Additional solution panel (FA-S).** [Sen & Nielsen 2007](https://doi.org/10.1093/nar/gkm210),
[supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC1904262.1/nar_gkm210_1.pdf)
Tables S1 and S5, DNA3 paired with DNA4. The article carries
[CC BY-NC 2.0 UK](https://creativecommons.org/licenses/by-nc/2.0/uk/).
Keep the PDF and extracted data in the external cache. This 22-mer (59% GC)
adds eight Tm means at 0–70% in 10% steps and seven curve-fit dG37 means
through 60%. Exclude the extrapolated 100% row. Use 100 mM added NaCl,
excluding phosphate and EDTA counterions. Assume 5 µM total strands from
main Table 1 and Figure 1C, since S5 footnote b names only PNA. The 60%
and 70% points appear in the TSV outside the calibration range.

**Fit and source holdout.** Use D04-L and S3-L. For each observation at
10–50%, let y be the measured Tm shift and x the predicted shift with
m = 1. The model predicts m x exactly, so fit m = Σxy / Σx² with equal
weight per observation and no intercept. Keep all three patent duplexes
(20 nt, 50% GC) together. Holding out the patent gives m = 0.302911,
holding out S5 gives 0.279676, and fitting all 11 gives 0.287232 kcal/mol
per %. The example prints slopes on stderr. `FA-CV` uses held-out
predictions for the refit and fixed published values for M3 and M1.
The separate `-solution` rows use the pooled parameter.

MAE / RMSE / bias in °C, excluding zero controls from both metrics.

| Held out | n | Model | Tm | Shift |
|---|---:|---|---|---|
| Patent | 6 | M3 | 7.36 / 7.93 / 7.36 | 8.91 / 9.34 / 8.91 |
| Patent | 6 | M1 | 21.07 / 22.30 / -21.07 | 19.52 / 20.89 / -19.52 |
| Patent | 6 | Refit | 3.35 / 3.82 / -3.22 | 1.83 / 2.69 / -1.68 |
| S5 | 5 | M3 | 4.70 / 5.75 / 4.40 | 7.64 / 8.49 / 7.64 |
| S5 | 5 | M1 | 16.22 / 17.30 / -16.22 | 12.98 / 14.31 / -12.98 |
| S5 | 5 | Refit | 1.90 / 2.03 / -1.90 | 1.34 / 1.52 / 1.34 |
| Combined | 11 | M3 | 6.15 / 7.02 / 6.02 | 8.33 / 8.96 / 8.33 |
| Combined | 11 | M1 | 18.86 / 20.18 / -18.86 | 16.55 / 18.20 / -16.55 |
| Combined | 11 | Refit | 2.69 / 3.14 / -2.62 | 1.60 / 2.24 / -0.31 |

**Keep M3 as the flagged default.** The shared slope improves Tm and
shift on both sources, but the same m also drives binding free energy.
For the five held-out S5 dG37 changes relative to zero, MAE / RMSE / bias
in kcal/mol are 0.65 / 0.76 / 0.65 (M3), 11.12 / 12.33 / 11.12 (M1)
and 3.85 / 4.29 / 3.85 (refit). S5 reports changes in both enthalpy
and entropy, whereas the model adds a temperature-independent penalty.
Use `SolutionTm` only as an experimental Tm option. Two sequence families
confound length and GC with source, and only the patent has RNA/DNA.
Neither a chemistry split nor a length or GC coefficient can be validated
across these sources. The conditions scale stays unchanged.

The historical long-DNA and reassociation studies did not yield additional
sequence-resolved oligo pairs with matched controls. The
[Yilmaz microarray study](https://doi.org/10.1371/journal.pone.0043862),
[FISH dissociation profiles](https://pubmed.ncbi.nlm.nih.gov/16878331/)
and [Wright et al. probe design study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4135741/)
address surface or cellular fluorescence. A formamide midpoint at fixed
temperature cannot supply an independent solution Tm series without
further assumptions.

## 15. Measurements against named subjects

`subject_mismatches`, `subject_dg` and `subject_bound` (`upl.md` 9.1) measure one oligo
against sequences the protocol names. There is no second model: the code is the recall's
(`upl-exec/src/align/recall.rs`), without its index.

| | Off-target recall (12, 13) | Subject measurements |
|---|---|---|
| Where | every transcript (or the genome) of the reference, through the native index | the subjects of the candidate's target, whole |
| Candidate sites | windows around exact seeds of at least `seed_floor` | none: the duplex search runs over the whole subject strand |
| Threshold | sites bound at `min_bound` or more | none |
| Duplex model | `model_spec(target)`: the parameter sets of section 2, SantaLucia salt, `OFFTARGET_MAX_LOOP` 6 | the same function |
| Site energy | `best_duplex` on the window, widened while the duplex touches an open edge | `best_duplex` on the strand; a strand longer than 8,192 nt in overlapping pieces, widened by the same rule |
| Bound fraction | `bound_fraction(dG, min(dG_hairpin, 0), T, [probe])`; with a wash the smaller of the two, the wash scored on the window | the same function (`Folds::theta`), the wash scored on the stretch within one probe length of the site |
| Letters outside `ACGT` in the text | end a duplex, give no dangle | the same |
| Aggregate | per transcript, then by the measurement (`offtarget_dg`: minimum; loads: sums) | strongest site over strands and subjects |

Agreement: for a probe and a transcript on which both apply (the recall finds the site, the
transcript is the subject), `subject_dg` equals `offtarget_dg(exclude: none)` restricted to
that transcript (`uprobe-cli/tests/subjects.rs`, on every site the recall lists), and
`subject_bound` is that energy passed through the recall's own function for the bound
fraction. They differ, as designed, where the recall reports
nothing: a site without an exact seed of `seed_floor` bases (12.4), or bound below
`min_bound`. There `offtarget_dg` is 0 and `subject_dg` is the energy of the site.

Subject kinds and strands: an RNA and a single DNA strand are read as written, a
double-stranded DNA on both strands; an RNA takes the RNA/DNA parameters, a DNA the DNA/DNA
ones. A subject read from a target or the reference with `target: cdna` is the reverse
complement of the transcript, one DNA strand (`upl.md` 9.1): the sequence is turned when the
subjects are bound, and from there it is a `dna` subject read as written. `subject_mismatches` is not thermodynamic: the fewest mismatches of the reverse
complement of the oligo on a subject strand, without gaps.

Cost: one fill of the duplex search per subject strand, proportional to probe length times
strand length times `max_loop`^2 in the worst case (only Watson-Crick cells start work).
Rows that agree on the sequence and on the list of subjects are evaluated once; distinct
sequences run in parallel (`--threads`).

Not modelled (`upl.md` 9.1): the sum over the sites of a subject, cooperative binding of
the two arms of one padlock, ligation and the mismatch discrimination of a ligase, structure
and abundance of the subject.

Lock: one `backends` entry `subject` with the parameter sets and one line per choice above;
the subjects themselves under `subjects` (`lock.md` 1).

## 16. Declared complexes

`complex_fraction` and `complex_dg` (`upl.md` 23) measure a structure of 2 to 8 strands
that the protocol declares: the strands, the helices between them, and one junction
energy. This section says what is computed, and what is not. No parameter value was added
for it: every number is either one the two-strand model already uses or the one the
protocol supplies.

**This model is not calibrated.** It has not been compared with any measured multi-strand
complex, and it leaves out terms that are known to matter (below). Its values order
candidates under stated assumptions and show how an assembly responds to removing a
strand. They are not yields, and a threshold on them is a ranking cut, not a prediction.
Every measurement draws `W0035`; `conditions` does not sweep them.

### 16.1 States

Let the strands be `1 .. n`, the helices a set of pairs of strands, and the anchor `a`
the first strand (after `without: X`, the first strand that is left). A **state** is a
set `S` of strands that

- contains the anchor,
- is connected through declared helices between its members.

In a state every declared helix whose two strands are both present is **fully formed**;
no helix is partly formed, and nothing pairs that was not declared. The complete complex
is the state of all strands. With `n` <= 8 there are at most 128 subsets; they are
enumerated (`upl-thermo/src/complex.rs`).

### 16.2 Free energy of a state

```
dG(S) = sum over formed helices h of dG_duplex(h)
      + (|S| - 1 - #formed helices) * dG_init(DNA/DNA)
      + (#junctions of which every helix is formed) * junction
```

- `dG_duplex(h)` is exactly what `duplex_dg` returns for the sequence of the helix at the
  conditions (section 3): the nearest-neighbour stacks, initiation, the terminal
  penalties and symmetry term of the set, the salt correction and the linear formamide
  term. A helix on an RNA target uses the RNA/DNA set, every other helix (two probes, a
  DNA or cDNA target) the DNA/DNA set. The helix is scored **blunt**: the bases of the
  strand next to it give no dangling-end term and no stacking on the neighbouring helix.
- **Initiation.** Bringing `k` strands together costs `k - 1` initiations. Each helix
  evaluation carries one, so a state with as many helices as it has strands minus one is
  already right, and a state with more helices (a ring: a three-way junction of three
  strands has three) gets the surplus taken out, at the DNA/DNA initiation value of the
  set in use (flag `complex_initiation_single`). Which helix closes the ring is not
  modelled, so on an RNA target the correction is approximate.
- **Junction.** The checker derives the junctions from the declaration (helix ends that
  meet on a strand with no base between them; `upl.md` 23.1). Each junction whose helices
  are all formed adds the declared `junction:` energy once. That number stands for
  everything the helix model leaves out at that point: coaxial stacking, the strain of
  the junction, unpaired bases at the branch point. It is the protocol's, not a
  parameter (`params/MISSING.md`: no coaxial-stacking or junction table has been
  transcribed), and it is the same for every junction of the complex.

`complex_dg` is `dG` of the complete complex (of what is left after `without:`).

### 16.3 Fraction

```
w(S) = exp(-dG(S) / RT) * product over s in S, s != anchor of [probe] * exp(min(dG_hairpin(s), 0) / RT)
complex_fraction = w(all strands) / sum over states S of w(S)
```

`[probe]` is the one strand concentration of the conditions (mol/L), used for every
strand but the anchor (flag `complex_one_concentration`). `dG_hairpin(s)` is the most
stable DNA hairpin of the whole strand (section 5): a strand that folds on itself is
that much harder to recruit, as the probe of `bound_fraction` is. The target strand and
the anchor get no such term. The state of the anchor alone has weight 1, so the value is
the fraction **of the anchor strand** that is in the complete complex, with the other
strands in excess at `[probe]`.

`without: X` removes `X` from the strands, the helices that touch it and the junctions
they belong to, and evaluates the same expression on the rest.

**Reduction.** For two strands and one helix the sum has two states and the expression
is `1 / (1 + exp((dG - min(dG_hairpin, 0) - RT ln [probe]) / RT))`: `bound_fraction`. The
implementation evaluates it in that form, and the tests require equality to the last
digit written, on an RNA and on a DNA target, with `complex_dg` equal to `duplex_dg`
(`uprobe-cli/tests/complex.rs`). The enumeration is checked against a second
implementation written from the definition, on a three- and a four-strand topology with
random energies, with and without every strand; the fraction falls as `junction` rises
and rises with the concentration (`upl-thermo/src/complex.rs`).

### 16.4 What the model does not capture

Plainly, so that no value is read for more than it is:

- **Calibration.** None. No measured three-way junction, split-probe signal or
  multi-strand melting curve was used or compared.
- **The junction.** Its energy is an input. With `0 kcal/mol` a junction costs nothing
  and gains nothing, which is an assumption, not a finding; the answer can move by
  orders of magnitude with it (the bundled example shows two values side by side).
  Every junction of a complex gets the same value.
- **Dangling ends and coaxial stacking** as separate terms. A helix inside a longer
  strand is scored as if it were cut out.
- **Partly formed helices and undeclared pairing.** A helix is there or not. Fraying,
  branch migration, a probe bound by one arm with the other arm on a different site, and
  any helix the declaration does not name are outside the states.
- **Competing structures** other than the hairpin of each strand: no dimers between the
  strands outside the declared helices, no structure of the target, no other molecules
  of the sample.
- **Concentrations and stoichiometry.** One concentration for every strand but the
  anchor; no depletion; the anchor is taken to be scarce. A probe pair and an amplifier
  are in practice at different concentrations. (One helix between two oligos has a
  concentration per strand, copies and depletion: section 17. A complex of more helices
  does not.)
- **Steps of a protocol.** No dilution or wash (`wash:` is not accepted), no order of
  addition: `without: target` describes strands mixed at `[probe]`, not what survives a
  wash after the probes were hybridised. (Section 17 follows one helix between two
  oligos through later steps, at equilibrium.)
- **Kinetics.** Equilibrium only.
- **Modified nucleotides.** A strand is scored as DNA, LNA included (section 18 applies to
  measurements of two strands only; `W0026` at the measurement, naming
  every strand that carries one). The helix energies of a complex come from the caller, so
  LNA masks (section 18) can reach a complex through the helix evaluations; the complex
  measurements do not pass them yet (`upl.md` D149).
- **Comparison with `bound_fraction` of one helix.** A complex value is not comparable
  with `bound_fraction` of one of its helices measured as a part of its own, and the two
  can differ by orders of magnitude for the same docking event in one run. The complex
  sets every strand it recruits against the hairpin of the **whole** strand (16.3; a long
  amplifier strand folds where its short docking domain does not, and the hairpin of a
  long strand is a sum of small stems), counts one initiation per strand (16.2), adds the
  junction term, and asks for all strands at once; `bound_fraction` of the helix has the
  hairpin of the paired part only and none of the rest. They agree only in the reduction
  of 16.3, where the strand is the paired part. `W0035` says so in one sentence.
- **Palindromes.** A self-complementary helix sequence gets the symmetry term of
  `duplex_dg`, which belongs to a duplex of two copies of one strand and not to a helix
  between two different strands. The reduction above requires it; avoid palindromic
  helix parts or read the value with that in mind.
- **Salt record.** The lock's `salt_by_stage` entry for a complex states the DNA/DNA salt
  choice; an RNA/DNA helix of the complex carries its own salt flags in `flags_used`.

A consequence worth knowing: with a junction energy of 0, an amplifier that docks on two
half sites closes a ring with the stem, and the model finds the ring stable without the
target wherever the stem holds. The `leak` column of `examples/three_way_junction.upl` is
near 1 for most candidates for that reason. That is the model saying "under these
assumptions the stem and the docks suffice", and it depends on the unmeasured junction
term more than on anything else; it is a reason to report the column, not to require on
it.

### 16.5 Flags and lock

| Flag | Set when |
|---|---|
| `complex_declared_helices` | always: the states are those of the declaration |
| `complex_helix_ends_blunt` | always: no dangling end, no coaxial stacking |
| `complex_junction_declared` | the complex has a derived junction: the user-supplied energy is in the value |
| `complex_initiation_single` | the complex has more or fewer helices than strands minus one: the surplus initiation is taken at the DNA/DNA value |
| `complex_one_concentration` | `complex_fraction`: one concentration for every strand but the anchor |

together with the flags of the helix and hairpin evaluations (salt, `formamide_linear`,
stand-ins). The `thermo` entry of the lock gains `parameters.complex`, one line that
states the model, when the plan has a complex measurement of this section (`lock.md`).
A measurement evaluated as identical sites (section 17) has the flags of 17.6 instead of
`complex_one_concentration`, `complex_junction_declared` and
`complex_initiation_single`.

## 17. Identical independent sites: copies, a concentration per strand, later steps

`complex_occupancy`, and `complex_fraction` of a complex with copies, with `then:`, or at
conditions that give one of its strands a concentration of its own (`upl.md` 23.5), are
not the partition function of section 16. They answer a narrower question with a
narrower model, for **one helix between two oligos**: a strand `A` that carries `n`
copies of a part, and a strand `B` that binds one copy. An assembled amplifier (a primary
with four arms, four secondaries) is the case it was written for.

No parameter value was added. Every number is one the two-strand model already uses
(sections 3, 5) or a concentration the protocol states.

**This model is not calibrated either**, and it is an equilibrium. Section 17.5 says what
that leaves out; the short form is that it cannot say whether a complex survives a wash.

### 17.1 One site

A site is the part of `A` that pairs with `B`. It binds with the two-state constant that
`bound_fraction` uses (sections 1 and 11):

```
Kd = exp((dG_duplex(helix) - min(dG_hairpin(B), 0)) / RT)        [mol/L]
```

`dG_duplex(helix)` is what `duplex_dg` returns for the sequence of the helix at the
conditions, with the DNA/DNA set, blunt (section 16.2); `dG_hairpin(B)` is the most
stable hairpin of the whole strand `B`, as for the probe of `bound_fraction`. The strand
that carries the sites gets no such term, as the anchor of section 16.3 gets none.
`bound_fraction` is `c / (c + Kd)` with this `Kd`.

### 17.2 n sites, both strands finite

The `n` sites of one `A` are **identical** (the same part, by the check of `upl.md`
23.5) and **independent**: whether a site is occupied does not change the constant of
another. Then the sites are one pool:

```
S = n * [A]_total          the sites, mol/L
L = [B]_total              the strand that binds them
B = bound sites:           Kd = (S - B)(L - B) / B
```

which is the quadratic `B^2 - (S + L + Kd) B + S L = 0`. Its two roots are positive and
their product is `S L`; the larger exceeds `min(S, L)`, so the physical root is the
smaller one:

```
theta = B / S = 2 L / (b + sqrt(b^2 - 4 S L)),      b = S + L + Kd
```

The discriminant is evaluated as `(S - L)^2 + Kd (2 (S + L) + Kd)`, a sum of
non-negative terms, and the root in the form above, which subtracts nothing
(`upl-thermo/src/complex.rs`, `site_occupancy`).

- `complex_occupancy` is `theta`: the fraction of all sites that are occupied.
- `complex_fraction` is `theta^n`: the fraction of `A` strands with all `n` sites
  occupied, the sites being independent (the binomial term for `n` of `n`). For a complex
  without copies `n = 1` and the two are equal.

`[A]_total` and `[B]_total` are the entries of the two strands in `strands:` of the
conditions of `at:`; a strand without an entry is at `probe`.

**Limits.** `S -> 0` (the binding strand in excess): `theta = L / (L + Kd) = K L /
(1 + K L)`, the value of section 16 for two strands and of `bound_fraction`. `Kd -> 0`:
`theta = min(1, L / S)`, the scarcer strand is used up. `L` < `S`: `theta` <= `L / S`,
whatever the helix; four sites and two secondaries per primary are never more than half
full.

### 17.3 Later steps and dilution

With `then: [c1, c2, ...]` and `dilution: d`, the same expression is evaluated at each
later step: `Kd` at the temperature, salt and formamide of that step, the totals those of
the assembly divided by `d`:

```
theta_0 = theta(S,     L,     Kd(at))
theta_i = theta(S / d, L / d, Kd(c_i))             i = 1, 2, ...
value   = min(theta_0, theta_1, ...)               (complex_fraction: that minimum to the power n)
```

`d` is one factor, applied once; it is not compounded from step to step. The `probe` and
`strands:` of a later step are not read. The minimum is the wash rule of section 11
(`theta = min(theta_hyb, theta_wash)`: bound at the hybridisation and still bound after
the wash), and one function of the executor serves both (`upl-exec/src/thermo.rs`,
`worst_step`).

`theta` falls monotonically with `d`: for any finite `Kd`, `theta(S / d, L / d) -> 0` as
`d` grows.

### 17.4 Evidence

All of it is internal consistency; none of it is a comparison with a measurement.

- The closed form against a bisection on the mass-balance residual that shares no code
  with it, over totals from 1e-9 to 1e-3 M and constants from 1e-12 to 5e-5 M
  (`upl-thermo/src/complex.rs`); again end to end, where the test computes `Kd` from the
  `duplex_dg` and `hairpin_dg` columns of the same run and solves the balance itself
  (`uprobe-cli/tests/complex_sites.rs`).
- Mass conservation: the bound sites never exceed either total, and the free
  concentrations satisfy the equilibrium they were computed from.
- The excess limit: with no sites to deplete the partner the value is `bound_fraction`;
  the gap closes monotonically as the sites become scarce; end to end, a complex at
  1e-15 M of sites against 50 nM equals the same complex evaluated by section 16 at
  `probe: 50 nM` to 1e-6.
- Monotonic: falling with dilution, rising with the binding strand, falling with more
  sites for the same binding strand, rising with a more stable helix.
- `then:` equals the minimum of the steps evaluated one by one at conditions that write
  the diluted concentrations out.
- The complex example that existed before (`examples/three_way_junction.upl`) has the
  plan hash and every value it had, digit for digit, and the plan of every other bundled
  protocol is unchanged.

### 17.5 What the model does not capture

- **Kinetics. This is the important one.** Every value is an equilibrium, the state after
  unlimited time with everything, bound and free, still in the volume. A wash removes the
  free strand; the equilibrium with no free strand is complete dissociation. A
  pre-assembled complex is used because it dissociates slowly, and "stable through
  dilution and washes" is a statement about an off-rate. No rate constant and no lifetime
  is among the compiler's parameters, none is estimated, and none is implied by these
  numbers. A high value says the complex is favoured at the diluted concentrations; a low
  value says equilibrium is against it there, not that it will have fallen apart by the
  end of a 15-minute wash. `then:` with a large `dilution:` tends to 0 for every complex.
- **Calibration.** None. No measured occupancy, yield or stoichiometry of an amplifier
  was used or compared.
- **Independence.** Neighbouring sites do not help or hinder each other: no stacking
  between two bound copies (touching sites are accepted only with `junction: 0
  kcal/mol`), no steric or electrostatic crowding, no change of the constant with the
  number of copies already bound. Real multi-arm amplifiers show both kinds of coupling.
- **Bridging.** One `B` holds one site. A `B` with two binding parts that joins two `A`
  strands, or two sites of one, and the networks that follow from it, are not states.
- **Modified nucleotides.** Strands are scored as DNA. An LNA-containing arm, which is how
  such complexes are usually made stable, binds more tightly than the value says. The crate
  has LNA parameters for one strand of a DNA/DNA helix (section 18), but the measurements do
  not pass masks yet.
- **The structure of the carrier.** `A` gets no hairpin term, and a site buried in the
  fold of `A` is scored as free.
- **Everything section 16.4 lists for a helix**: blunt ends, no dangling ends or coaxial
  stacking, no partly formed helix, no other pairing, the palindrome caveat.
- **More than one helix.** Copies next to other helices, a junction, or the target as a
  strand are refused (`E0589`), not approximated.
- **Order of steps.** The value is the minimum over the steps, whatever their order, and
  the dilution is applied once before all of them.
- **Salt record.** The lock's `salt_by_stage` names the stage `at`; each later step
  resolves its salt correction by the same policy at its own buffer, and the flags of all
  steps are merged under the measurement.

### 17.6 Flags and lock

| Flag | Set when |
|---|---|
| `complex_declared_helices` | always |
| `complex_helix_ends_blunt` | always |
| `complex_independent_sites` | always: identical sites that bind independently, both strands finite |
| `complex_bridging_not_modelled` | always: one binding strand per site |
| `complex_equilibrium_steps` | `then:` is given: every step is an equilibrium at the diluted totals, the lowest is returned, nothing kinetic |

together with the flags of the helix and hairpin evaluations of every step. The `thermo`
entry of the lock gains `parameters.complex_sites`, one line that states this model, when
the plan has such a measurement, and `parameters.complex` only when it also has one of
section 16 (`lock.md`).

## 18. LNA nucleotides in one strand

Status: `Engine::evaluate_lna` and `Engine::best_duplex_lna` score LNA when the caller
passes a mask, and the measurements of two DNA strands pass one for a sequence that carries
`nucleotide("LNA")`: `duplex_dg` and `bound_fraction` with `target: dna` or `cdna`,
`dimer_dg`, `cross_dg`, `cross_bound` and `dimer_limit` (`upl.md` 7.2, D146-D150; 18.8
below). Every call without a mask, and every call with a mask that marks nothing, returns
what it returned before, bit for bit (tested).

Source: Owczarzy, You, Groth & Tataurov 2011, *Biochemistry* 50:9352
([10.1021/bi200904e](https://doi.org/10.1021/bi200904e), PMC3201676), 1 M Na+, pH 7. +C is
5-methylcytosine LNA.

### 18.1 What is scored

LNA in one strand of a stack, opposite DNA, in a DNA/DNA model (`Target::Dna`):

- **A Watson-Crick stack with LNA in one strand** (one or both of its two nucleotides, the
  other strand DNA): the doublet of `lna_dna_nn_owczarzy2011`. 16 doublets of two consecutive
  LNAs (Tables 1 and 2), 16 of an LNA followed by a DNA nucleotide (`+AC/TG`) and 16 of a DNA
  nucleotide followed by an LNA (`A+C/TG`), the last 32 for an isolated LNA and for the two
  edges of a run of LNAs (Eq. 15: `TA+C+AGG` = TA, A+C, +C+A, +AG, GG). There is no rotation
  symmetry: the doublet is read 5'->3' along the LNA strand, whichever row it is on.
- **A single mismatch in the centre of three consecutive LNAs of one strand**, the other
  strand DNA (the mismatched nucleotide is the middle LNA): the two doublets of
  `lna_dna_mismatch_owczarzy2011` (Table 3, 96 doublets: 12 mismatch types, 4 neighbours on
  each side). Like the DNA mismatch tables, it is flagged `PENULTIMATE_MISMATCH` next to a
  terminal pair.

The salt term counts these stacks like DNA stacks. The duplex search ranks with the same
terms (tested against exhaustive enumeration with masks on one strand and on both: 477
searches, the LNA terms in the best duplex of 153 and a different best duplex than without
LNA in 47).

### 18.2 Increments on the DNA set, read as dH and dS

Table 1 is the primary result of the paper: the differences between measured LNA duplexes and
measured DNA duplexes of the same sequence, fitted as 16 doublet increments ("they represent
deviations from native DNA duplexes"; the total is "the native DNA duplex [...] according to
eq 1" plus the increments). Table 2 is Table 1 plus the SantaLucia 1998 stack (Eq. 14),
printed for convenience. Table 3 prints both forms.

The model therefore holds every LNA doublet as an increment and adds it to the DNA stack of
the active set:

    LNA doublet = DNA stack of the model (same bases) + (ddH, ddS)

- consecutive LNAs: (ddH, ddS) of Table 1;
- mismatch doublets: (ddH, ddS) of Table 3, on the *matched* DNA stack of the LNA strand's
  two bases (that is how the paper defines them);
- the 32 isolated doublets are printed as full values only. Their increment is taken when the
  tables are built: Table 2 value minus the printed dH and dS of the SantaLucia 1998 stack.

An increment has ddG37 = ddH - 310.15 ddS. The files are read as dH and dS, not as dH and
dG37 like the other sets: the paper sums dH and dS, the dG37 column of Table 2 has two
decimals, and the ddG37 of Table 1 come from a separate fit that agrees with ddH - 310.15 ddS
only "within 0.09 kcal/mol". Reading dS from dH and the printed dG37 would move the predicted
Tm of the validation duplexes by up to 1.7 C.

Consequences:

- With `DnaSet::SantaLucia1998` the enthalpy of an LNA doublet is the printed Table 2 value
  (tested for all 48). The term of an energy names the LNA set and the doublet
  (`lna_dna_nn_owczarzy2011:+C+A/GT`, kind `Stack` or `MismatchStack`); its `dh` and `dg37`
  are the sum, DNA stack included.
- With the default `SantaLuciaHicks2004` the same increments sit on that set's stacks. The
  two DNA sets print the same dG37 per stack, so the free energy at 37 C of every LNA doublet
  is the same on both (tested); dH and dS differ as the DNA sets differ. The paper did not use
  the 2004 table ("seems to have typographical errors, so we used parameters from Table 2 of
  ref 16"), so an energy that uses an LNA parameter on a set other than SantaLucia 1998 is
  flagged `LNA_BASE_SET_DIFFERS`.
- The 32 isolated rows are Owczarzy's reprint of McTigue, Peterson & Kahn 2004
  ([10.1021/bi035976d](https://doi.org/10.1021/bi035976d), Table 4), "calculated from the 32NN
  set of ref 21". The original was not accessible: the rows are in the file as reprinted in
  Owczarzy 2011 Table 2, not compared with the original, and that their base is SantaLucia
  1998 is inferred from the consecutive rows and from Table 3 (`params/MISSING.md`).

All 16 consecutive increments are stabilising (ddG37 -0.55 to -2.29 kcal/mol; negative from
20 to 75 C). The isolated ones run from -0.77 to 0.00 kcal/mol at 37 C; five are slightly
positive at 20 C (at most +0.10).

### 18.3 What is not scored

Everything else stays the DNA term (the hybrid term for an RNA target) and sets a flag.

| Context | Scored as | Flag |
|---|---|---|
| a pair with LNA on both strands, or LNAs on opposite strands of one stack | DNA stack | `lna_pair_standin` |
| LNA in a terminal pair of the helix | the stack next to it with the LNA doublet (as the paper does for its Table S4); initiation, terminal AT penalty and dangling ends as DNA | `lna_terminal_standin` |
| LNA in or next to a single mismatch that is not the centre of three LNAs of one strand with the other strand DNA | DNA mismatch stacks | `lna_context_as_dna` |
| LNA in or next to a tandem G.T, a bulge or an internal loop (a closing pair or an unpaired base) | DNA loop terms | `lna_context_as_dna` |
| LNA as the dangling base next to the helix | DNA dangle | `lna_context_as_dna` |
| LNA opposite RNA (`Target::Rna`), anywhere in the duplex | hybrid terms | `lna_hybrid_standin` |
| an LNA parameter used away from 1 M Na+ or with Mg2+ (a non-zero salt term) | salt term of DNA duplexes | `lna_salt_standin` |
| an LNA parameter used on a DNA set other than SantaLucia 1998 | increment on that set (18.2) | `lna_base_set_differs` |
| hairpins (`Engine::hairpin`, `eval_structure`) | DNA; they take no mask | none from the engine. The caller reports it: `W0026` for `hairpin_dg` and `fold`, and `lna_hairpin_as_dna` on a `bound_fraction` whose probe carries LNA (its competitor is the DNA hairpin) |
| the recall envelope (`Engine::envelope`, `run_bound`, `window_bound`) | DNA; they take no mask (18.6) | none: the off-target measurements score the sites as DNA too and draw `W0026` (18.6) |

A flag about a stack does not stop the next stack from being scored: in `GAC+TGAC` over
`CTGACT+G` the terminal `+G` sets `lna_terminal_standin` and its stack, like the two around
`+T`, is an LNA doublet. An LNA in an overhang beyond the base next to the helix enters no
term and sets no flag. The paper measured its parameters with the LNAs at least five
nucleotides from the duplex ends and says of Table 3 that the values will not be accurate at
a terminus.

The salt flag is set by the paper's own practice too: its Table S4 corrects LNA duplexes from
1 M with the DNA equation (Owczarzy 2004 Eq. 22). The formamide term is the linear stand-in
of section 3 for every duplex and has no LNA measurement behind it either
(`formamide_linear`).

Two strands with the same sequence and different LNAs are two molecules: the duplex of a
palindrome with LNA on one strand gets no symmetry term and `tm` uses ct/4.

### 18.4 API

```rust
use upl_thermo::{parse_lna, Alignment, LnaColumns};

let (probe, mask) = parse_lna("ACGT+T+G+CAGGTACC")?;        // letters and mask, 5'->3'
let e = eng.evaluate_lna(&Alignment::perfect(&probe)?, &LnaColumns::perfect(&mask))?;
let d = eng.best_duplex_lna(target, &probe, &vec![false; target.len()], &mask)?;
d.unwrap().lna;                                              // Some(LnaColumns) of d.alignment
```

- `LnaColumns { top, bottom }`: one `bool` per column of an `Alignment`, `false` in a gap.
  `LnaColumns::perfect(probe_mask)` goes with `Alignment::perfect`,
  `LnaColumns::antiparallel(target_mask, probe_mask)` with `Alignment::antiparallel`, and
  `LnaColumns::along(&alignment, top_mask, bottom_mask)` spreads two strand masks (each in the
  order of its row) over a gapped alignment.
- `Engine::evaluate_lna` / `evaluate_dg_lna`: `evaluate` / `evaluate_dg` with the masks.
- `Engine::best_duplex_lna(target, probe, target_lna, probe_lna)`: masks 5'->3' like the
  strands; the `Duplex` carries the masks of its alignment in `lna`.
- A mask of the wrong length, or an LNA in a gap, is `ThermoError::LnaMask`.
- `Spec::lna_set_ids()` lists the sets an evaluation with a mask adds to `Spec::set_ids()`
  (the two LNA sets and SantaLucia 1998). `set_ids()` itself is unchanged, so no lock file
  changes. `Spec::lna_on_reference_set()` says whether `lna_base_set_differs` will be set.
- Complexes (section 16) take helix energies as numbers: an LNA arm enters through the
  `evaluate_lna` of its helix. `complex.rs` needs no mask.

### 18.5 Evidence

- **Transcription.** Both files were parsed from the Europe PMC XML and compared with a
  second parse of the publisher PDF; the tables were also read from page images. 34
  `[[checks]]`: Eq. 15 (dH of `TA+C+AGG` = -40.0 kcal/mol), Table 2 = Table 1 + SantaLucia
  1998 for dH and dS of the 16 consecutive doublets, and the text's least stable mismatch
  triplet (`+A+C+T/TCA`, 2.7 kcal/mol). A test asserts for all 96 rows of Table 3 that full
  minus differential is the SantaLucia 1998 stack and that the marked column is the one that
  does not pair.
- **The paper's predictions.** The supplement prints a predicted Tm for 53 validation
  duplexes (Table S2: 8 and 10 bp, 20-60 % LNA, no LNA at an end, 1 M Na+, 4 uM) and for 11
  duplexes of earlier papers with one strand 89-100 % LNA (Table S4: 2-3 uM, 115-300 mM
  Na+). Summing the printed tables as the paper does (printed dH and dS of SantaLucia 1998
  and of Table 2; for S4 then Owczarzy 2004 Eq. 22) reproduces every printed Tm within
  0.07 C (S2) and 0.06 C (S4); the test allows 0.15 C.
- **The engine against those predictions.** On `DnaSet::SantaLucia1998` the engine gives the
  paper's enthalpy to 1e-9 kcal/mol for all 64 duplexes. Its entropy differs by the
  convention of section 2 and by nothing else (tested to 1e-5 kcal/(mol K), about 0.02 C):
  the entropy of the SantaLucia 1998 terms is (dH - dG37)/310.15, the paper uses the printed
  dS. That moves Tm by at most 0.54 C on S2 (mean -0.2 C) and 0.31 C on S4. The engine is
  therefore not within 0.15 C of the printed predictions; the printed tables are.
- **Against the measurements** (Tm, mean absolute error, predicted minus measured per row):

  | | n | paper's own prediction | engine, SantaLucia 1998 | engine, default DNA set | scored as DNA |
  |---|---|---|---|---|---|
  | Table S2 | 53 | 2.11 (paper: 2.1) | 2.04 | 2.06 | 12.59 |
  | Table S2, VAL-01 to 33 (20-25 % LNA) | 33 | 1.55 (paper: 1.5) | 1.50 | | |
  | Table S4 (Owczarzy salt) | 11 | 2.74 (paper: 2.7) | 2.72 | | |

  These duplexes were not used to fit the parameters, but they are the paper's own validation
  set, measured in the same laboratory. The paper notes that accuracy drops when a strand is
  50 % LNA or more.

The measured Tm values and the paper's predicted ones are not in the repository. The fetch
step of section 14 writes them to `bi200904e.tsv` in the melting cache (source, extraction
and SHA-256 in `sources.json`); `tests/lna.rs` skips the two tests that read it, with a line
on stderr, when the file is absent. The predicted values are kept there too: Watkins'
predictions are committed with the article's CC BY-NC tables (section 7), the Biochemistry
supplements of section 14 leave predictions out altogether, and this supplement carries no
explicit reuse licence.

### 18.6 Recall envelope

The envelope of section 12 is computed from the probe's bases alone and bounds the energy
`best_duplex` gives, i.e. the DNA-scored energy. It takes no mask, and it is **not** a bound
of the LNA-scored energy: LNA doublets are more stable than the DNA stacks they replace (18.2),
so `best_duplex_lna` can go below `Envelope::dg_min`, and a duplex that the LNA makes stable
enough to reach a threshold can hold a shorter exact run than the seed the DNA envelope
gives. A test shows a probe with three LNAs whose LNA-scored site lies below the DNA
`dg_min`.

Nothing is weakened by this change: the recall of section 12 still scores DNA on both sides
(envelope and exact scoring), as before, and its guarantee is the one stated there. The
conclusion binds the next step: a measurement that scores candidates with LNA masks must not
take its seeds from the DNA envelope. It needs an envelope whose joins use the LNA doublets
of the probe (the probe's bases and LNA positions fix which doublet a matched stack would
use, so the bound of 12.2 carries over with those values; a mismatch inside three probe LNAs
must take the lower of the DNA and the Table 3 value), or it must keep recall DNA-scored and
say so.

**What the measurements do** (`upl.md` 7.2, D149): the second. `offtarget_dg`,
`offtarget_load` and `specificity` of a sequence with LNA keep the envelope, the seeds,
the exact scoring of every site and the on-target term as they are for unmodified DNA, so
every statement of section 12 holds for the numbers they return; `subject_dg` and
`subject_bound`, which share that model, do the same, and so does `uprobe-upl conditions`.
The measurement is reported (`W0026`, which names the reason), the plan marks it
(`lna_as_dna: "search"`) and the lock lists it under `parameters.lna_scored_as_dna` of its
back end. No LNA-scored energy is compared with a bound derived for DNA anywhere: the
measurements that score LNA (18.8) evaluate one given duplex or search two given strands
exhaustively, without an envelope.

### 18.7 Limits

- One strand of a stack, opposite DNA, DNA/DNA duplexes. No LNA.LNA pairs, no LNA opposite
  RNA (the case of RNA FISH), no hairpins, no loops, no terminal effects (18.3).
- 1 M Na+ parameters; the salt and formamide terms are those of DNA duplexes.
- The 32 isolated doublets rest on a reprint (18.2).
- The paper's validation covers 8 and 10 bp duplexes; its average error is 2.1 C and rises
  with LNA content. No longer LNA duplex was checked here.
- Only +C as 5-methylcytosine LNA was measured.
- In the language (18.8): not for RNA targets, hairpins, `tm`, complexes, the off-target and
  subject searches or `conditions`.

### 18.8 In the measurements

`upl.md` 7.2 defines which nucleotides of a measured expression are LNA; the plan holds the
recipe per measurement (`plan.md`) and the run evaluates it per row with the site resolver
of the `modifications` column. A measured sequence has two masks, 5'->3' along it: its own
LNAs, and the LNAs opposite it (`rc(x)` of a piece `x` with LNA: unmodified DNA whose
perfect complement is `x`).

| Measurement | Call |
|---|---|
| `duplex_dg(s, target: dna \| cdna)` | `evaluate_dg_lna(Alignment::perfect(s), LnaColumns::antiparallel(opposite reversed, own))` |
| `bound_fraction` (same targets) | that energy against `hairpin(s)` scored as DNA; `lna_hairpin_as_dna` when `s` has LNA of its own |
| `dimer_dg(s, with: t)`, `cross_dg`, `cross_bound` | `best_duplex_lna(t, s, own of t, own of s)`; `dimer_dg(s)`: `s` with itself, both with its LNA |
| `dimer_limit` | `best_duplex_lna` for every pair of texts; a text is its letters and its LNAs |
| `duplex_dg`, `bound_fraction` with `target: rna` | the same call on the RNA/DNA model: the hybrid value, bit for bit that of the unmasked call (tested), with `lna_hybrid_standin` |

Rows without LNA, and every measurement without a mask, take the calls they took before.
Tested (`upl-exec/tests/lna.rs`, `uprobe-cli/tests/lna.rs`): each value against the direct
call with a mask written by hand, for a part, `rc(part)`, slices from both ends, a
concatenation, the oligo, positions along the oligo moved into its parts, and `each`; that
`duplex_dg(rc(part))` equals `duplex_dg(part)`; the RNA, hairpin, ambiguous and unplaced
fall-backs with their warnings; `dimer_limit` against `best_duplex_lna` of every kept pair;
the lock with `--locked` and `lock verify`; `audit` against the run.

The lock (`lock.md`) names the sets of `Spec::lna_set_ids()` and
`Spec::lna_on_reference_set()` under `parameters.lna` of the `thermo` entry when the plan
has a mask, and the flags of 18.3 per measurement in `flags_used`.
