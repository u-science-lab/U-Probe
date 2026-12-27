# Parameter sets not yet transcribed

Status on 2026-12-16 (after access through the Stanford library proxy). A set is listed here
when its primary source could not be accessed, or when it was accessible but not
transcribed. No value in this directory was guessed or taken from a program's parameter
file to fill these gaps. Copies on third-party sharing sites were not used.

## Sources not accessed

| Source | DOI | What it would supply | Why not accessed |
| --- | --- | --- | --- |
| Coaxial stacking database (SantaLucia & Hicks 2004, ref. 63) | — | DNA coaxial stacking parameters for multiloops and nicks | Not looked up. The review gives only the −3.35 kcal/mol example, which is in `dna_santaluciahicks2004.toml`. |
| McTigue, Peterson & Kahn 2004, *Biochemistry* 43:5388, Table 4 (the "32NN set") | 10.1021/bi035976d | The 32 nearest-neighbour parameters of an isolated LNA (an LNA next to a DNA nucleotide in the same strand), as increments on DNA stacks | Subscription only, not accessed (2026-12-26). The 32 rows are in `lna_dna_nn_owczarzy2011.toml` **as reprinted in Owczarzy 2011 Table 2; not compared with the original**. Wanted: a comparison of those 32 rows (ΔH, ΔS, ΔG37) with McTigue's Table 4, and which DNA set McTigue's increments refer to. The model takes the increment of each row as the reprinted value minus the SantaLucia 1998 stack; that Owczarzy built the rows on SantaLucia 1998 is inferred from the 16 consecutive rows and from Table 3, not stated for these 32. |

## Accessed, not transcribed (no parameters, or out of scope)

| Source | What | Why not |
| --- | --- | --- |
| Sugimoto et al. 2000, *Biochemistry* 39:11270 (10.1021/bi000819p) | Tables 1–2: measured ΔG37, ΔH, ΔS and Tm of RNA/DNA hybrids with one internal mismatch, from both fitting methods. About 58 + 70 rows covering all 12 mismatch types, rG·dU vs rG·dT, and position effects. | The paper gives **no nearest-neighbour mismatch parameters**, only per-duplex values. These are validation data, not yet transcribed (optional; the HTML tables are accessible through the proxy). The 11 rA·dA, rG·dG and rU·dT duplexes that Watkins 2011 reuses are in `../validation/rnadna_mismatch_watkins2011_duplexes.toml` (`from_sugimoto2000`). |
| Banerjee et al. 2020, Supplementary Tables S1, S2, S4–S7 | S1: measured/predicted stabilities in 1 M NaCl. S2: measured at 100 mM vs predicted at 1 M, with sequence factors. S4: 100 mM NaCl. S5: 100 mM KCl. S6: 100 mM NaCl ± 1 mM MgCl2. S7: sgRNA binding vs cleavage. | Per-duplex validation and application data, not parameters. S3 (the parameters) is transcribed in `rnadna_nn_banerjee2020_1M.toml`. |
| Owczarzy et al. 2004, Table 2 and Table 3 Eqs. 19–21 | measured Tm of 92 duplexes at 5 Na+ concentrations; alternative salt fits | Validation data and superseded fits. Only Eq. 22 is used; three Table 2 rows serve as checks. |
| Tanaka et al. 2004, Table 1 | per-duplex thermodynamics of core and bulged duplexes | Used only in checks. Table 2 holds the parameters. |
| Yilmaz et al. 2012, Table S1B, S1C | microarray-fitted single-mismatch loop (104) and bulge (64) free energies | Outside the formamide file's scope. They belong to the microarray-fitted model that goes with m = 0.173. |
| Owczarzy et al. 2011, Supporting Information Table S1 and Table S3 | S1: the 279 duplexes of the fit with ΔH, ΔS, ΔG37 from two methods. S3: the 7 unique triplets per LNA mismatch type. | S1 is the fitted data, not parameters. S3 holds the same information as the 96 doublets of Table 3, which are transcribed. Tables S2 and S4 (validation duplexes) are read from the melting cache, not committed (`thermo.md` 18.5). |
| Xiang et al. 2022 (bioRxiv 10.1101/2022.11.25.517909) | 96 RNA/DNA single-mismatch NN parameters | Preprint. Per the design, used only after peer review. |

## Gaps in what is published (not an access problem)

- **DNA terminal mismatches (hairpin and internal-loop closing mismatches)**: SantaLucia &
  Hicks 2004 cite them as "S. Varma & J. SantaLucia, unpublished". The review and its
  supplement do not tabulate them (the text quotes one value, −1.23 for CGCAAG, used only in a
  check). Hairpins of 4 or more nt and internal loops therefore lack this term from a
  primary source. The internal-mismatch parameters (Table 2 of the review and the
  Allawi/Peyret sets) are the closest published substitute; whether to use them is a design
  decision.
- **DNA internal loops of 3–8 nt**: Table 4 of the review gives them, but they rest on
  unpublished measurements. The asymmetry penalty (0.3 kcal/mol per nt) is "not yet fully
  tested". Tandem mismatches other than tandem G·T are approximated by Eq. 12.
- **DNA single bulges in degenerate contexts**: Tanaka 2004 measured 40 of the 64 contexts.
  For the other 24 (bulged base equal to a flanking base), use the length-1 bulge rule of
  the 2004 review (bulge_1 + intervening stack + closing AT penalty).
- **RNA/DNA dangling ends, terminal mismatches, loops**: no published hybrid set. The design
  uses DNA/DNA terms as a stand-in, flagged in the lock file.
- **LNA**: parameters exist only for LNA in one strand of a DNA/DNA duplex (Owczarzy 2011,
  McTigue 2004). Nothing in `params/` covers an LNA·LNA pair, LNA opposite RNA, an LNA in a
  terminal pair, a dangling LNA, or an LNA next to a bulge, a loop or a mismatch outside
  three consecutive LNAs. The model scores these as DNA and flags them (`thermo.md` 18.3).
  The salt dependence of LNA duplexes is not parameterised either: Owczarzy 2011 apply the
  DNA equation.
- **RNA/DNA mismatches other than rA·dA, rC·dC, rG·dG, rU·dT**: no peer-reviewed NN set.
  The design's stand-in is the DNA/DNA value of the same mismatch, now available for all
  12 DNA mismatch types (Allawi 1997/1998a/1998b/1998c, Peyret 1999; compiled ΔG37 in the
  2004 review).

## Validation data transcribed

- Watkins 2011 Supplementary Tables S1–S2 are in
  `../validation/rnadna_mismatch_watkins2011_duplexes.toml` (downloaded 2026-12-16 with user
  approval; the "docx" is a legacy Word .doc and was converted with textutil).

## Inconsistencies found in the sources (recorded as failing checks, not adjusted)

- **Watkins 2011**: Table 2 prints rUAA = 2.03 kcal/mol, while Table 1 gives
  1.13 + 1.36 = 2.49.
- **Banerjee 2020 Supplementary Table S3**: the reprint of the 1995 rAA/dTT ΔS reads −20.8.
  The 1995 paper prints −21.9, which is the value consistent with ΔH −7.8 and ΔG37 −1.0.
- **Watkins 2011 Supplementary Table S2**: three printed group averages of |pred − expt| do
  not match the rows: rG·dG ΔH 5.3 (rows give 5.23), rG·dG Tm 1.3 (1.38), rU·dT Tm 1.5 (1.57).
  The other nine agree. Three S1 controls print the DNA strand 5′→3′. The rU·dT duplex
  CGCAGUUCCAC/GCGTGTAGGTG does not pair as a single mismatch, which is probably a typo.
- **SantaLucia & Hicks 2004, Eq. 14**: the intact 10-bp duplex is printed as ΔG37 = −12.19.
  Table 1 of the same review gives −12.34. The source of −12.19 is not stated.
- **Owczarzy 2004 Eq. 22 vs measured** (a model error, not a transcription problem): for the
  10-mer ATCAATCATA it predicts 20.07 °C at 69 mM Na+, against a measured 21.3 °C. The two
  checked 25/30-mers agree within 0.7 °C.

## Other notes

- **LNA sets and the DNA base set**: the increments of `lna_dna_nn_owczarzy2011` and
  `lna_dna_mismatch_owczarzy2011` are defined on `dna_nn_santalucia1998`. Owczarzy 2011
  write that Table 1 of SantaLucia & Hicks 2004 "seems to have typographical errors, so we
  used parameters from Table 2 of ref 16 instead". The model adds the increments to
  whichever DNA set is active and flags the result when it is not SantaLucia 1998.

- **Formamide**: m = 0.173 kcal/mol per % is fitted together with Yilmaz's own
  microarray-fitted NN energies at 42 °C (DNA probe/DNA target). With solution NN energies
  the paper's fitted m is 0.522 (model M1). See `formamide_yilmaz2012.toml`.
- **Two DNA Watson–Crick formats**: `dna_nn_santalucia1998` (init_GC/init_AT) and
  `dna_santaluciahicks2004` (initiation + terminal AT penalty) differ slightly in some
  stacks' ΔH/ΔS (e.g. AA/TT ΔH −7.9 vs −7.6). ΔG37 values are the same. The Tanaka 2004
  bulge values were derived with the 1998 stacks.
