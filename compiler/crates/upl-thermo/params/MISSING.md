# Parameter sets not yet transcribed

Status on 2026-12-16. A set is listed here when its primary paper could not be accessed
(paywalled, no institutional access, no open copy from the publisher, PMC or the authors), or
when it was accessible but not transcribed. No value in this directory was guessed or taken
from a program's parameter file to fill these gaps. Copies on third-party sharing sites were
not used.

## Papers not accessed (paywalled)

| Paper | DOI | What is needed from it |
| --- | --- | --- |
| Allawi & SantaLucia 1997, G·T mismatches, *Biochemistry* 36:10581 | 10.1021/bi962590c | NN mismatch dimer table for internal G·T (ΔH, ΔS, ΔG37), with the paper's own worked examples. Also the source (ref. 22 of SantaLucia 1998) of the unified Watson–Crick set, which *is* transcribed from SantaLucia 1998. |
| Allawi & SantaLucia 1998a, G·A mismatches, *Biochemistry* 37:2170 | 10.1021/bi9724873 | NN mismatch table for internal G·A. |
| Allawi & SantaLucia 1998b, A·C mismatches, *Biochemistry* 37:9435 | not confirmed | NN mismatch table for internal A·C (pH 7). |
| Peyret et al. 1999, A·A, C·C, G·G, T·T mismatches, *Biochemistry* 38:3468 | 10.1021/bi9825091 | NN mismatch tables for the four homo-mismatches. |
| SantaLucia & Hicks 2004, *Annu Rev Biophys Biomol Struct* 33:415 | 10.1146/annurev.biophys.32.110601.141800 | Main-text tables: Watson–Crick set in the 2004 format (initiation + terminal AT penalty), compiled internal mismatches, terminal mismatches, hairpin/bulge/internal-loop initiation by length, loop rules, salt equations. Only the Supplemental Material (tri/tetraloop bonuses, multiloop increments) was accessible and is transcribed in `dna_loops_santaluciahicks2004_supp.toml`. |
| Tanaka et al. 2004, single bulge loops, *DNA Computing (DNA9)* LNCS 2943 | 10.1007/978-3-540-24628-2_16 | NN parameters for single-nucleotide bulges in DNA. |
| Sugimoto et al. 1995, RNA/DNA hybrid NN, *Biochemistry* 34:11211 | 10.1021/bi00035a029 | 16 hybrid NN stacks + initiation at 1 M NaCl (ΔH, ΔS, ΔG37); one of the switchable hybrid sets (decision 4). Banerjee 2020 does not reprint it in the main text. |
| Sugimoto et al. 2000, single mismatches in RNA/DNA, *Biochemistry* 39:11270 | 10.1021/bi000819p | Mismatch thermodynamics for the 12 hybrid mismatch types (as published; whether as NN parameters or per-duplex values must be checked). Watkins 2011 uses 11 of its duplexes as fit input but reprints no values. |
| Owczarzy et al. 2004, Na+ correction, *Biochemistry* 43:3537 | 10.1021/bi034621r | The primary statement of the quadratic monovalent Tm correction, its ΔS/ΔG forms and validity range. The coefficients themselves are transcribed from the authors' restatement in Owczarzy 2008 (Eq. 4), flagged as such in `salt_owczarzy.toml`. |

## Accessible, not yet transcribed

| Source | What | Why not yet |
| --- | --- | --- |
| Banerjee et al. 2020, Supplementary Tables S1–S7 | includes S3, NN parameters the authors re-derived for 1 M NaCl | Europe PMC supplementary service returned HTTP 503; PMC/OUP block scripted download. Retry from a browser. |
| Watkins et al. 2011, Supplementary Tables S1, S2 | per-duplex measured and predicted ΔG for the mismatch duplexes | same (HTTP 500/403). |
| Yilmaz et al. 2012, Table S1B, S1C | microarray-fitted single-mismatch loop (104) and bulge (64) free energies | outside the formamide file's scope; they belong to the microarray-fitted model that goes with m = 0.173. |
| Xiang et al. 2022 (bioRxiv 10.1101/2022.11.25.517909) | 96 RNA/DNA single-mismatch NN parameters | preprint; per the design, used only after peer review. |

## Gaps in what is published (not an access problem)

- **DNA terminal mismatches**: no primary table was accessible; the 2004 review is the
  expected source.
- **RNA/DNA dangling ends, terminal mismatches, loops**: no published hybrid set; the design
  uses DNA/DNA terms as a stand-in, flagged in the lock file.
- **RNA/DNA mismatches other than rA·dA, rC·dC, rG·dG, rU·dT**: no peer-reviewed NN set; the
  design's stand-in is the DNA/DNA value of the same mismatch, which in turn needs the
  missing Allawi/Peyret tables (only C·T is transcribed so far).
- **Watkins 2011 internal inconsistency**: Table 2 prints rUAA = 2.03 kcal/mol while Table 1
  gives 1.13 + 1.36 = 2.49; recorded as a failing check, not adjusted.
- **Formamide**: m = 0.173 kcal/mol per % is fitted together with Yilmaz's own
  microarray-fitted NN energies at 42 °C (DNA probe/DNA target). With solution NN energies
  the paper's fitted m is 0.522 (model M1). See `formamide_yilmaz2012.toml`.
