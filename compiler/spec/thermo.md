# Thermodynamic model (`upl-thermo`)

Status: library crate (phase 1) with its UPL surface (phase 3a, section 11): the measurements
`duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg`, the select step `dimer_limit` and the
`experiment` block. Off-target energies (`offtarget_dg`, `offtarget_load`, `specificity`,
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
| `duplex_dg(s, at:, target:)` | `evaluate_dg(Alignment::perfect(s))` at `at`, set `Spec::rna()` for `target: rna`, `Spec::dna()` for `dna`; dG includes the formamide term | per distinct sequence |
| `hairpin_dg(s, at:)` | `hairpin(s)` with `Spec::dna()` at `at`, `min(dG, 0)`; formamide not applied (section 5) | per distinct sequence |
| `bound_fraction(s, at:, target:, wash:)` | `bound_fraction(duplex_dg, hairpin_dg, T, probe)` (section 1): two-state, perfect target, probe in excess at the `probe` field, the probe's DNA hairpin as competitor. With `wash`: `min(theta(at), theta(wash))` | per distinct sequence |
| `dimer_dg(s, with:, at:)` | `best_duplex(with or s, s)` with `Spec::dna()` at `at`, `min(dG, 0)`; 0 when no duplex | per distinct pair |
| `dimer_limit(oligos:, at:, wash:, max_bound:, ...)` | for every pair of distinct listed sequences of the pool (each with itself included), theta = `bound_fraction(best_duplex dG, 0, T, probe)`; a conflict when theta >= `max_bound`, and with `wash` also theta at the wash >= `max_bound` | pairs in parallel (`--threads`) |

Units: energies in kcal/mol, `bound_fraction` a `float` 0-1, so `require on >= 50 %` and
`require hp >= -3 kcal/mol` check as other measurements (ranges: `upl.md` 10). The fields read
from `conditions`: `temperature`, `sodium`, `magnesium`, `dntp`, `formamide` for all, and
`probe` for `bound_fraction` and `dimer_limit` (`E0501` when one without a default is missing).

**Target type.** `target:` chooses the parameter set of the probe/target duplex: `rna` the
RNA/DNA hybrid set, `dna` the DNA/DNA set. Left out, it is the `target` line of `experiment`,
else inferred from the source:

| Source | Target type |
|---|---|
| `mrna()`, `cds()`, `utr()` | `rna` |
| `genome()` | `dna` |
| `literal()` | none: write `target:` or `target` in `experiment` (`E0531`) |

Hairpins and dimers are probe strands, always DNA (`target:` on them is `E0532`).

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
the table above and, per measurement and step, the approximation flags its values carried
(`lock.md` 1). `uprobe-upl audit` evaluates these measurements on given probes like any other
(`audit.md`).

## 12. Off-target recall

The off-target measurements (`offtarget_dg`, `offtarget_load`, `specificity`; section 13) need
every site of the reference where a probe binds at least the occupancy floor `min_bound`
(theta_min, default 1 %). The recall finds them in two stages: exact seeds on the native
FM-index (`native-index.md`), then the duplex search of section 4 on a window around each
seed. Code: `upl-thermo/src/envelope.rs` (the bounds), `upl-index` `Index::exact_runs` (the
seeds, the anchor search of `native-local.md` 3), `upl-exec/src/offtarget.rs` (the recall).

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

**Target gap.** A second programme with the number of unpaired target bases in the state gives
the largest number g of unpaired target bases (summed over the loops) of a chain at or below
dG*. A chain with a run at the probe diagonal d (target offset of the reverse complement's
base 0) has all its pairs at target offsets within [d - g, d + n - 1 + g].

**Recall.** For every diagonal on which the probe's reverse complement (forward strand of the
record) or the probe itself (reverse strand, DNA targets only) has an exact run of s bases
(`Index::exact_runs`), the most stable duplex of the window [d - g - 1, d + n + g + 1) is
computed; while it touches an end of the window that the record continues past, the window is
widened by g + 1 on that side. The kept sites are the distinct duplexes (record, strand, span)
at or below dG*.

**Claim.** Every duplex D of the probe with a stretch of the reference (any strand the target
type allows) with dG(D) <= dG* (and, with b, at most b non-stack joins) is matched by a recalled
site of the same record and strand with dG <= dG(D), and every recalled site's dG is the energy
of a real duplex in its reference context. Proof: D has a run of s pairs, so its diagonal is
found; D lies inside that diagonal's window with one base of context on each side (target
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
- **Salt model.** The bound is proven for the SantaLucia salt term (per stack), which the
  search ranks by. Under the Owczarzy option the reported energy is not the ranked one
  (`Envelope::exact` is false); the recall measurements use the default (SantaLucia).
- **Gaps.** An `N` in the reference ends a duplex and gives no dangle.
- **Complementary strand.** For DNA targets both strands are searched as single strands;
  competition from the complementary genomic strand (reannealing) is a later phase, so theta is
  an upper bound.

### 12.4 How large the envelope is: the seed floor

The bound is short for real probes. With the energy model as it stands, runs of 2 to 4 pairs
joined by the most favourable mismatches, bulges or terminal-mismatch loops already reach
dG* = -9.35 kcal/mol. Proven seed lengths for 200 random 30-mers, RNA targets, 390 mM Na+,
2.6 nM, theta_min 1 % (`cargo run --release -p upl-thermo --example envelope rna 30 [b]`):

| conditions | all duplexes | at most 1 non-stack join | perfect stretches only |
|---|---|---|---|
| 37 C, no formamide | 2-3 nt | 3-6 nt | 5-9 nt |
| 37 C, 10 % formamide | 2-3 | 4-6 | 6-10 |
| 37 C, 30 % formamide | 2-4 | 4-8 | 7-15 |
| 46 C, 30 % formamide | 2-6 | 5-11 | 9-21 |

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

### 12.5 Evidence

| What | Where | Size |
|---|---|---|
| run_bound <= best_duplex energy, for the longest run and the non-stack joins of the best duplex; seed <= its run; target gap >= its unpaired target bases; four parameter choices (DNA, RNA/DNA Banerjee 2020 S3, Sugimoto 1995, max_loop 6 and 30), two conditions | `upl-thermo/src/envelope.rs` tests | 480 random probe/target pairs (planted sites with substitutions, insertions, deletions, flanks) |
| the same for every target of 1-7 bases with three 6-base probes (max_loop 4) | same | 21,844 targets x 3 |
| recall = brute force: per record and strand, the minimum over the recalled sites equals `best_duplex` over the whole record whenever that is <= dG*, and no site is below it; no floor (seeds of 2-18 bases) and floor 10 (equal when the brute-force duplex has a run of 10, else not below it) | `upl-exec/tests/offtarget_recall.rs` (`UPL_RECALL_CASES`) | default 6 references x 30-60 records, 4 probes each, RNA and DNA targets, 3 conditions, 3 thresholds: 30,780 record strands, 3,218 with a duplex in the envelope, 2,511 of them with a run of 10 |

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
n + 2g bases); every envelope at 1 % is truncated by the floor (12.4). The human genome is
measured by `tools/thermo_recall.sbatch` (not run yet).
