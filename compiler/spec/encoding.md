# Encoding, amplification and imaging

Status: ROADMAP section 5. **Phase A implemented**: the algorithmic core (`crates/upl-code`:
codes, assignment, blanks, imaging checks, orthogonal sequences) and the standard-library data
(`stdlib/encoding/components.tsv`). **Phase B implemented** (2026-12-18): the language
(`codebook`, `imaging`, `image`, `amplify`, `code.readout(k)`, component types, `not encoded`,
`import ... from "std:encoding"`; `crates/upl-check/src/encoding.rs`), the outputs (section 8;
`crates/uprobe-cli/src/encoding.rs`) and the CLI; what differs from the design below is listed
in section 12.1. Open questions: section 13 (all recommendations adopted; Q1 and Q2 pending).

Decisions of the user (2026-12-16), binding here: code words are balanced by expression when a
sample is given, else assigned in declaration order (seeded random in templates that reproduce a
paper); unused words are blanks; assignment ignores the final probe counts in v1 and under-probed
genes are flagged; the standard library ships HCR B1-B5, SABER primers and MERFISH readouts with
citations, not B6-B20, and prints a patent notice for HCR and SABER; no dye spectra in v1. The
`experiment { target; hybridize ... at; wash at; image }` block is the one of `upl.md` 18 and
`thermo.md` 11.

## 1. What a protocol says, and what the compiler checks

A multiplexed FISH experiment has four layers that UPL 0.x writes by hand (`examples/merfish.upl`,
`seqfish_plus.upl`, `hcr_v3.upl`): the per-gene readouts are a table typed `seq[4]`, filled by the
user, and nothing checks that they form a code, that the code is imaged without conflicts, or
that the auxiliary sequences are orthogonal. Section 5 adds:

| Layer | Declares | Checked (section 7) |
|---|---|---|
| components | readouts, HCR initiators and hairpins, SABER primers and imagers, RCA backbones, each with a type and a source | orthogonality among themselves and against the reference; pairing within a system; placeholders |
| `codebook` | the code (binary constant-weight or pseudocolour), the readout of each bit, the assignment of genes to words, blanks | minimum distance; enough words; load per bit |
| `imaging` | rounds, channels, which round and channel image each bit (or amplifier) | two bits in one round and channel; unimaged bits; spots per round |
| probe parts | `code.readout(k)`: the readout of the gene's `k`-th on-bit | the part reads a codebook that has readouts |

## 2. Typed components

A component is a sequence with a **type** and a **source**. Types are subtypes of `seq`: a value of
a component type is accepted wherever a `seq` is (`+`, `rc`, slices), so existing protocols keep
working, and a `seq` column can be retyped without touching the oligos that read it.

| Type | What it is | Orientation stored | Partner (pairing, 7) |
|---|---|---|---|
| `readout` | binding site of a fluorescent readout probe (MERFISH, seqFISH, smFISH secondary) | the **readout probe**, 5'-3'; the encoding probe carries `rc` of it (as `examples/merfish.upl`) | none (the readout probe is derived) |
| `hcr_initiator` | one half (18 nt) of a split HCR v3 initiator, `odd` (5' of the odd probe) or `even` (3' of the even probe) | as on the probe | the other half and both hairpins of the same amplifier |
| `hcr_hairpin` | H1 or H2 of an HCR amplifier (about 72 nt) | as ordered | the initiator of the same amplifier |
| `saber_primer` | the PER primer at the 3' end of a SABER probe | as on the probe | an imager of the same primer |
| `saber_imager` | the fluorescent oligo that binds the concatemer of a primer | as ordered | its primer |
| `saber_hairpin` | the PER hairpin of a primer, and the Clean.G hairpin | as ordered | its primer |
| `rca_backbone` | the constant part of a padlock or SNAIL backbone (anchor, detection site) | as on the padlock | none in v1 |

A column is typed in a table: `table readout(probe: readout) { ... } from "..."`. Every table
with a component column needs a `from` (`E0859`; a `from` is optional on other tables), because
the provenance of an auxiliary sequence is what the lab checks before ordering it. Dyes are not components in v1 (decision 2026-12-16): channels are names
(section 5) without spectra.

## 3. Standard library

### 3.1 Contents (version 1)

`stdlib/encoding/components.tsv`, compiled into `upl-code` (`stdlib::library()`), one row per
component: `name`, `kind`, `system`, `sequence` (5'-3', or `TODO`), `source` (the primary
publication), `transcribed` (where in this repository the sequence was copied from). A test
checks the file (ACGT only, a source on every row, a transcription place on every sequence,
unique names, the B1 initiator equal to the one quoted in `uprobe/templates/hcr_v3.yaml`, no
shared run of 12 nt between the Moffitt readouts).

| System | Rows | Sequences | Source |
|---|---|---|---|
| `merfish_chen2015` | `MERFISH_Chen2015_bit1` .. `bit16`, 30-nt readout probes (3' Cy5 in the paper) | real | Chen et al. 2015, Science, doi:10.1126/science.aaa6090, readout probe table; transcribed from `fish-methods-corpus/MERFISH/probes.md` |
| `merfish_moffitt2016` | `RS0015` .. `RS0548` (16), 20-nt readout probes | real | Moffitt et al. 2016, PNAS, doi:10.1073/pnas.1612826113, SI Table S1; same corpus file and `uprobe/templates/merfish.yaml` |
| `hcr_B1` .. `hcr_B5` | `Bk.odd`, `Bk.even` (18-nt initiator halves), `Bk.spacer_odd`, `Bk.spacer_even` | real | Choi et al. 2018, Development, doi:10.1242/dev.165753 (SI probe tables) and the initiators of Choi et al. 2014, ACS Nano, doi:10.1021/nn405717p, SI S6; B1, B2 from `examples/hcr_v3.upl` (insitu_probe_generator v0.3.2 table), B3-B5 from `uprobe/skills/u-probe/references/techniques/hcr-v3.md` |
| `hcr_B1` .. `hcr_B5` | `Bk.h1`, `Bk.h2` hairpins (72 nt, dye modifications omitted) | real | Choi et al. 2014, ACS Nano, doi:10.1021/nn405717p, SI S6 (p. 43 of the PMC copy, PMC4046802), extracted from the PDF's text layer; test `hcr_hairpins_pair_with_their_initiator` (H1 opens on I1, H2 begins with I1, H2's 3' half is the reverse complement of H1's) |
| `saber` | `SABER.primers`, `SABER.imagers`, `SABER.clean_g` | **placeholders** | Kishi et al. 2019, Nat Methods, doi:10.1038/s41592-019-0404-0, Supplementary Tables (to transcribe, one row per primer) |
| `seqfish_takei2025` | `seqFISH_Takei2025_R61` .. (64), 15-nt readout probes, round-major (round 1 pseudocolours 1-16, then round 2, ...) | real | Takei et al. 2025, Nature (DOI to confirm), readout file of the CaiGroup repository `dna-seqfish-plus-multi-omics`, `data/experimental-resource` (cell-culture channel 1); transcribed from `recovery/seqfish_plus_2025_1194gene/readouts.csv`, stored as the reverse complement of the probe-body site listed there (test `takei_readouts_are_the_reverse_complement_of_the_recovery_file`) |
| `seqfish_eng2019` | `seqFISH_Eng2019` | **placeholder** | Eng et al. 2019, Nature, doi:10.1038/s41586-019-1049-y (to transcribe) |

No sequence was written from memory. The placeholders carry the citation and `TODO`; a protocol
that uses one is an error (`E0856`) until the row is filled from the primary source. The 36-nt
initiator of an amplifier is `odd + even` (`stdlib::hcr_initiator`). Not shipped: HCR B6-B20
(decision 2026-12-16), dyes, RCA backbones (the published ones are technique-specific and stay
in the templates with their sources), Eng 2019's seqFISH+ readouts (a placeholder row until
transcribed; Takei 2025's are shipped, open question 4).

### 3.2 In UPL (phase B)

The library is reached as a library file with the reserved path `"std:encoding"`, generated from
the TSV by the compiler (no file on disk is read; the lock records `std:encoding` with the
library version and the sha256 of the TSV, `lock.md`):

```upl
import merfish_moffitt2016, hcr from "std:encoding"
```

| Table | Columns | Rows |
|---|---|---|
| `merfish_chen2015` | `probe: readout` | `bit1` .. `bit16` |
| `merfish_moffitt2016` | `probe: readout` | `RS0015` .. `RS0548`, in the bit order of SI Table S1 |
| `seqfish_takei2025` | `probe: readout` | `R61` .. `R334`, round-major (64) |
| `seqfish_eng2019` | `probe: readout` | `Eng2019` (placeholder) |
| `hcr` (`shared`) | `odd: hcr_initiator, spacer_odd: seq, spacer_even: seq, even: hcr_initiator, h1: hcr_hairpin, h2: hcr_hairpin` | `B1` .. `B5` |
| `saber` (`shared`) | `primer: saber_primer, imager: saber_imager, hairpin: saber_hairpin` | one per primer (placeholder) |

`fmt --explicit` prints the imported rows with their sources, so a protocol can be frozen into a
self-contained file. (Phase B: the library text is `upl_check::encoding::std_library()`, its
sha256 that of `components.tsv`; `fmt --explicit` keeps the `import` line, as for other
libraries.) A placeholder cell is `"TODO"`; it is an error only where it is used (`E0856`).

### 3.3 Patent notices

A protocol that emits an oligo containing an HCR or SABER component, or lists one in `amplify`,
gets the notice `W0850` once per family, at `check` and `run`, and the text is copied into
`summary.json` (`notices`) and the order file (section 8). The text is in
`stdlib::HCR_NOTICE` / `SABER_NOTICE`: the technique may be covered by patents of its owner,
commercial use may need a licence, U-Probe grants none. `--no-notice` does not exist: the notice
is informative and cheap.

## 4. `codebook`

```upl
codebook code(
  binary(bits: 16, weight: 4, distance: 4),
  readouts: merfish_moffitt2016,          // bit k reads row k of this table
  assign: balanced(brain),                // or `declaration` (default), or `seeded(20150409)`
  blanks: all                             // default; or an int
) from "Chen 2015, MHD4 16-bit code"
```

One codebook per protocol in v1 (open question 3). Every `gene`, `region` and `sequence` target
is encoded, in declaration order, unless the target says `not encoded` (for a control that has
probes but no word, e.g. an smFISH reference gene). The name `code` in `codebook code(...)` is
the name read by `code.readout(k)` (section 6); it may not also be a table (`E0100`, duplicate
name). A hand-written codebook is a table read by the codebook (4.5).

### 4.1 Binary constant-weight codes: `binary(bits:, weight:, distance:)`

Words of `bits` bits with exactly `weight` ones, any two at Hamming distance `>= distance`
(MHD4: one error corrected, two detected; MHD2: one detected). `upl-code::binary::constant_weight`
builds the largest code it can, deterministically, and verifies the distance:

1. `distance <= 2`: all `C(bits, weight)` words (Chen 2015 MHD2: 14 bits, weight 4, 1001 words).
2. The lexicode: weight-`w` words in lexicographic order of their on-bits, each kept when far
   enough from all kept so far. For 16 bits, weight 4, distance 4 it is the set of weight-4
   words of the extended Hamming code [16, 11, 4], 140 words, a Steiner quadruple system: the
   published MERFISH MHD4 code (Chen 2015), optimal (Johnson bound 140).
3. Distance 4: the largest XOR-syndrome class (labels in `GF(2)^m`) and the largest sum class
   (on-bit positions summed modulo `bits`, Graham and Sloane 1980; `>= C(n, w) / n` words), each
   extended greedily.
4. With at most 256 candidate words, an exact maximum-clique search (branch and bound with a
   colouring bound) from the best code so far, within 10^6 nodes.

The code is **optimal** when the exact search finished or the size reaches the Johnson bound.
The lock records the construction, the size, `optimal` and the bound.

`binary()` uses `upl_code::best_constant_weight`. It takes a strictly larger code of the same
shape from `stdlib/encoding/codes.tsv` when available. Ties keep the built word order, including
the 140-word 16-bit MERFISH lexicode. Every shipped code is checked once at load time for bit
range, weight and pairwise distance. `E0857` covers bits outside 1–64, weight outside 1–bits,
distance zero, more than 2^22 candidates or more targets than available words.

#### Shipped binary codes (2026-12-18)

The table compares the default construction with the shipped size and the lower bound in
[Brouwer’s table](https://aeb.win.tue.nl/codes/Andw.html) accessed 2026-12-18. A matching
lower bound alone does not prove optimality. We checked lengths through 24, weights 2–6
and distances 4 and 6, using complements for weights above half the length. Weight 2
uses disjoint pairs at distance 4. At distance 6, weight 2 allows only a singleton and
weight 3 uses disjoint triples. Shapes already at the bound stay with the built code.

Run `python3 stdlib/encoding/generate_codes.py` from `compiler/` to regenerate the table
offline. The versioned `orbits.json` contains the permutation generators and representative
blocks for each construction. The script closes the blocks under the permutations,
applies the indicated transformations and sorts the on-bit tuples. The Rust build
embeds the result and needs no Python or solver.

- **Orbit search** uses the group method in Brouwer, Shearer, Sloane & Smith,
  *A new table of constant weight codes*, IEEE Trans. Inform. Theory 36 (1990), 1334–1380.
  We enumerated orbits of weight-`w` subsets, rejecting those repeating a subset of
  size `w − d/2 + 1`. We selected whole orbits by set packing with that same uniqueness
  constraint and the listed total size. The representatives freeze the search result.
- Keys such as `d4/i14.5` identify published group constructions relative to
  [Brouwer’s code directory](https://aeb.win.tue.nl/codes/cwc/). These searches use
  the cited permutation groups and, where needed, orbit sizes or incidence counts.
  **Bao & Ji** uses the base-block construction of
  [The completion of optimal (3,4)-packings, Lemma 2.1](https://arxiv.org/abs/1401.2022).
- **Shorten** fixes coordinates and deletes them, **pad** adds a zero bit, and **extend**
  adds compatible blocks. **Double** uses two copies of the 12-point packing and
  pairs of edges from equal rounds of a round-robin factorization of the complete graph.
  Each mixed triple determines its round and the missing fourth point.
- [bounds.tsv](../stdlib/encoding/bounds.tsv) also records shapes still below the bound
  with source paths relative to [the tables](https://aeb.win.tue.nl/codes/).
  We found no clear redistribution permission for the downloadable word lists.
  No such lists are included. A protocol can supply its own words (4.5).

The 15 remaining gaps use the default constructions.

| Distance | Weight | Lengths below the listed bound |
|---:|---:|---|
| 4 | 5 | 12, 13, 15, 17, 19, 20, 24 |
| 4 | 6 | 13, 14, 17 |
| 6 | 5 | 18, 21, 23 |
| 6 | 6 | 17, 18 |

The following 72 shapes use shipped codes.

| n | w | d | Built | Shipped | Best known | Construction or source |
|---:|---:|---:|---:|---:|---:|---|
| 10 | 5 | 4 | 33 | 36 | 36 | Orbit search, shorten A(12,4,6) |
| 11 | 4 | 4 | 30 | 35 | 35 | Orbit search |
| 11 | 5 | 4 | 42 | 66 | 66 | Orbit search, shorten A(12,4,6) |
| 11 | 6 | 4 | 42 | 66 | 66 | Orbit search, shorten A(12,4,6) |
| 11 | 5 | 6 | 6 | 11 | 11 | Orbit search, shorten A(12,6,6) |
| 12 | 4 | 4 | 45 | 51 | 51 | Orbit search |
| 12 | 6 | 4 | 80 | 132 | 132 | Orbit search |
| 12 | 6 | 6 | 10 | 22 | 22 | Orbit search |
| 13 | 3 | 4 | 22 | 26 | 26 | Orbit search |
| 13 | 4 | 4 | 55 | 65 | 65 | Orbit search, shorten A(14,4,4) |
| 13 | 5 | 6 | 12 | 18 | 18 | d6/i16.6, shorten A(16,6,6) |
| 13 | 6 | 6 | 23 | 26 | 26 | Orbit search |
| 14 | 4 | 4 | 77 | 91 | 91 | Orbit search |
| 14 | 5 | 4 | 143 | 169 | 169 | d4/i14.5 |
| 14 | 4 | 6 | 11 | 14 | 14 | Orbit search |
| 14 | 5 | 6 | 13 | 28 | 28 | d6/i16.6, shorten A(16,6,6) |
| 14 | 6 | 6 | 23 | 42 | 42 | d6/i16.6, shorten A(16,6,6) |
| 15 | 6 | 4 | 335 | 399 | 399 | d4/i15.6 |
| 15 | 4 | 6 | 13 | 15 | 15 | Orbit search |
| 15 | 5 | 6 | 27 | 42 | 42 | d6/i16.6, shorten A(16,6,6) |
| 15 | 6 | 6 | 31 | 70 | 70 | d6/i16.6, shorten A(16,6,6) |
| 16 | 3 | 4 | 35 | 37 | 37 | Orbit search |
| 16 | 5 | 4 | 273 | 322 | 322 | d4/i16.5 |
| 16 | 6 | 4 | 504 | 624 | 624 | d4/i16.6a |
| 16 | 4 | 6 | 15 | 20 | 20 | Orbit search |
| 16 | 5 | 6 | 35 | 48 | 48 | d6/i17.5, shorten A(17,6,5) |
| 16 | 6 | 6 | 53 | 112 | 112 | d6/i16.6 |
| 17 | 3 | 4 | 40 | 44 | 44 | Orbit search, shorten A(18,4,4) |
| 17 | 4 | 4 | 140 | 157 | 157 | Orbit search |
| 17 | 4 | 6 | 17 | 20 | 20 | Pad A(16,6,4) |
| 17 | 5 | 6 | 47 | 68 | 68 | d6/i17.5 |
| 18 | 4 | 4 | 172 | 198 | 198 | Orbit search |
| 18 | 5 | 4 | 476 | 544 | 544 | d4/i18.5 |
| 18 | 6 | 4 | 1044 | 1260 | 1260 | d4/i18.6 |
| 18 | 4 | 6 | 20 | 22 | 22 | Orbit search |
| 19 | 3 | 4 | 51 | 57 | 57 | Orbit search |
| 19 | 4 | 4 | 204 | 228 | 228 | Orbit search, shorten A(20,4,4) |
| 19 | 6 | 4 | 1428 | 1620 | 1620 | d4/i20.6, shorten A(20,4,6) |
| 19 | 4 | 6 | 21 | 25 | 25 | Orbit search |
| 19 | 5 | 6 | 59 | 76 | 76 | Orbit search |
| 19 | 6 | 6 | 125 | 172 | 172 | d6/i19.6 |
| 20 | 3 | 4 | 57 | 60 | 60 | Orbit search |
| 20 | 4 | 4 | 249 | 285 | 285 | Orbit search |
| 20 | 6 | 4 | 1944 | 2304 | 2304 | d4/i20.6 |
| 20 | 4 | 6 | 24 | 30 | 30 | Orbit search |
| 20 | 5 | 6 | 71 | 90 | 90 | d6/i20.5 |
| 20 | 6 | 6 | 154 | 232 | 232 | d6/i20.6 |
| 21 | 3 | 4 | 64 | 70 | 70 | Orbit search |
| 21 | 4 | 4 | 285 | 315 | 315 | Orbit search, shorten A(22,4,4) |
| 21 | 5 | 4 | 969 | 1113 | 1113 | d4/i21.5 |
| 21 | 6 | 4 | 2586 | 2880 | 2880 | d4/i21.6, extend |
| 21 | 4 | 6 | 26 | 31 | 31 | Orbit search |
| 21 | 6 | 6 | 196 | 273 | 273 | d6/i21.6 |
| 22 | 3 | 4 | 70 | 73 | 73 | Orbit search |
| 22 | 4 | 4 | 335 | 385 | 385 | Orbit search |
| 22 | 5 | 4 | 1197 | 1386 | 1386 | d4/i24.6, shorten A(24,4,6) |
| 22 | 6 | 4 | 3399 | 3927 | 3927 | d4/i24.6, shorten A(24,4,6) |
| 22 | 4 | 6 | 30 | 37 | 37 | Orbit search |
| 22 | 5 | 6 | 97 | 132 | 132 | d6/i22.5 |
| 22 | 6 | 6 | 248 | 343 | 343 | d6/i22.6a, extend |
| 23 | 3 | 4 | 77 | 83 | 83 | Orbit search |
| 23 | 4 | 4 | 385 | 419 | 419 | Bao & Ji, Lemma 2.1 |
| 23 | 5 | 4 | 1463 | 1771 | 1771 | d4/i24.6, shorten A(24,4,6) |
| 23 | 6 | 4 | 4389 | 5313 | 5313 | d4/i24.6, shorten A(24,4,6) |
| 23 | 4 | 6 | 33 | 40 | 40 | Orbit search |
| 23 | 6 | 6 | 299 | 399 | 399 | d6/i28.7, shorten A(28,6,7) |
| 24 | 3 | 4 | 85 | 88 | 88 | Orbit search |
| 24 | 4 | 4 | 454 | 498 | 498 | Double A(12,4,4) |
| 24 | 6 | 4 | 5620 | 7084 | 7084 | d4/i24.6 |
| 24 | 4 | 6 | 35 | 42 | 42 | Orbit search |
| 24 | 5 | 6 | 129 | 168 | 168 | d6/i28.7, shorten A(28,6,7) |
| 24 | 6 | 6 | 367 | 532 | 532 | d6/i28.7, shorten A(28,6,7) |

### 4.2 Pseudocolour codes: `pseudocolour(rounds:, colours:, parity:)`

seqFISH+ (Eng et al. 2019): in each of `rounds` barcoding rounds a gene shows one of `colours`
pseudocolours (each pseudocolour a separate hybridisation of one channel); a word is the list of
colours. All `colours^rounds` words are used. `parity: true` appends a round whose colour is the
sum of the others modulo `colours` (Eng 2019's error-correcting round): two words then differ in
`>= 2` rounds and a word with one round missing still decodes uniquely. A slot is a (round,
colour) pair; `readouts:` lists one readout per slot, round-major (round 1 colours 1..C, then
round 2, ...). seqFISH+ runs one code per channel: a protocol with three channels declares three
codebooks (open question 3) or one codebook with `channels: 3` that deals the genes out to the
channels in declaration order (adopted): target `i` goes to channel `i mod N`, each channel has
its own copy of the code and its own assignment and blanks, and `readouts:` lists
`N x slots` readouts channel-major (channel 1's slots first). `map: sequential` images channel
`k` of the code in channel `k` of the plan, one slot per round.

### 4.3 Assignment

`assign:` matches encoded targets to words (`upl-code::assign`):

- `declaration` (default without a sample): target `i` takes word `i` of the code's canonical
  order.
- `balanced(SAMPLE)`: the expression of each target from a declared `sample` (`upl.md` 8; the
  sample's `value` column, genes missing from it count 0; a sample named here is used, so
  `W0004` does not apply). With `e_g` the expression of target
  `g`, the **load** of slot `s` is `L_s = sum of e_g over the targets whose word has s`. The
  assignment minimises `sum_s L_s^2`. Every word has the same number of slots, so `sum_s L_s` is
  fixed and the objective is the variance of the loads: every bit (or round and colour) carries
  as nearly as possible the same expected signal, which keeps the per-bit thresholds of the
  decoder comparable and no round over-crowded. Algorithm, deterministic: targets by decreasing
  expression (ties: declaration order) each take the free word whose slots have the smallest
  summed load (ties: first in code order); then swaps of two targets, or of a target and a free
  word, are applied while one lowers the objective by more than 1e-9 of it, at most 100 passes.
  The result is a local optimum; the lock records the objective. On a 16-bit MHD4 code with 130
  genes spread over four orders of magnitude, the coefficient of variation of the bit loads is
  below 5 % (test `balanced_beats_declaration_order`).
- `seeded(N)`: the words shuffled by SplitMix64 with seed `N` (Fisher-Yates from the last word),
  then declaration order. For templates that reproduce a paper whose assignment was random and
  not published; a paper that published its assignment is reproduced with a written codebook
  (4.5).

Assignment ignores probe counts in v1 (decision 2026-12-16). After the design, a target with
fewer than `min_probes:` probes (argument of `codebook`, default: the `take` of `select`) is
flagged `W0853`: it keeps its word, and its detection efficiency will be lower.

### 4.4 Blanks

Words no target takes are **blanks** (decision 2026-12-16): they go into every codebook output
with names `Blank-01`, ... so that the decoder estimates the misidentification rate. `blanks: N`
keeps `N` of them: each pick is the unused word whose slots appear least often among the words
kept so far (targets and blanks), ties in code order, so the bits stay evenly used
(`assign::select_blanks`). `blanks: 0` keeps none.

### 4.5 A written codebook

A codebook can be given instead of generated, for a published code or a code from another tool:

```upl
table words(bits: int[16]) {
  GAPDH = [[1,0,0,0, 1,0,0,0, 0,1,0,0, 0,0,1,0]]
  ...
} from "Moffitt 2016, Dataset S1"
codebook code(words: words, distance: 4, readouts: merfish_moffitt2016)
```

The checker verifies the weight (all words equal) and the declared distance (`E0850` for each
pair below it, `check::distance_violations`); rows that no target binds are blanks.

### 4.6 Auxiliary sequences: `orthogonal(...)` (absorbs `generate-barcodes`)

U-Probe 0.7.0 `uprobe generate-barcodes` called seqwalk to make readout or barcode sequences that
share no k-mer. `upl-code::orthogonal::generate(n, length, k, options)` does the same natively:
sequences built base by base, depth first, with the base order at each position drawn from
SplitMix64; no k-mer occurs twice in the set, nor (with `rc_free`) as the reverse complement of
another or of itself; GC limits and forbidden patterns (and their reverse complements) prune the
search; `avoid:` makes the k-mers of given sequences (the stdlib, existing readouts) unavailable.
Any two sequences then share fewer than `k` contiguous bases in either orientation.
`max_orthogonality(n, length)` searches the smallest such `k`. The output is deterministic for a
seed. See `parity.md` for the difference from seqwalk. UPL generates readouts during checking
and expands them into an ordinary table before checking the codebook.

```upl
table extra = orthogonal(count: 8, length: 20 nt, alphabet: "ACT", k: 8, gc: 0.4 .. 0.6,
                         forbid: ["AAAA", "CCCC", "GGGG", "TTTT"], avoid: [merfish_moffitt2016],
                         seed: 1) as readout
```

`as readout` yields a column `probe: readout` with rows `R1`, `R2`, ... in generation
order. `as seq` yields the same rows with one plain column `seq: seq`: sequences that are no
readouts (stems, barcodes, a set drawn with `distinct`, `upl.md` 21.9), under none of the
rules of a component type. No other type is defined for generation. The generator supplies provenance. Use the table in
`readouts:` or bind its rows like a written table. Section 2 defines no generic barcode or
primer type. A SABER primer has its own pairing rules.

Give a positive `count` and `length` in nt (1 to 1024 nt, bounding the recursive search).
Omit `k` to search, or set it to a positive integer up to the smaller of 31 and the length.
For the legacy `max_size` mode a fixed `k` alone with length requests as many rows as fit
within the CLI search bound. The defaults are `alphabet: "ACGT"`, `rc_free: true`, `seed: 0`,
unrestricted GC and empty lists. GC bounds are ordered fractions in [0, 1]. The low base count
rounds down and the high count rounds up. `preset: pcr` and `preset: sequencing` provide
the defaults in section 11, with GC rescaled for a different length as in 0.7.0. Explicit
options replace defaults, including the entire `forbid` list.

`avoid` takes table names, including imported tables, local sequence tables and other
generated tables in any declaration order. Their sequence cells reserve k-mers. Cycles
are errors. The standalone `uprobe-upl generate-readouts --format tsv` uses the same
generator and row format. `run` writes `<name>.tsv` and records the effective arguments,
resolved k and SHA-256 of these bytes under `generated_tables` in `summary.json` and
`source.generated_tables` in the lock. `run --locked` regenerates and compares before
execution. See `examples/encoding/orthogonal.upl`.

## 5. `imaging`

```upl
imaging merfish_8x2(
  rounds: 8,
  channels: ["Cy5", "Alexa750"],
  map: sequential,                // bit k -> round ceil(k / 2), channel ((k - 1) mod 2) + 1
  max_spots: 3000 per cell        // optional; W0852 above it in any round
)
```

`map:` is `sequential` (slots in order, `len(channels)` per round), or a table with columns
`round: int, channel: int` and one row per slot in slot order (`upl-code::imaging::Imaging`). For
a pseudocolour code `sequential` gives each (round, colour) its own hybridisation round in one
channel. For an HCR or SABER multiplex the slots are the amplifiers (`map: {B1: [1, 1], B2: [1,
2], B3: [1, 3]}`, open question 5: keys are rows of the amplifier table; only rows bound by a
target are checked). Channels are names; no spectra (decision 2026-12-16). `max_spots:` is a
number of spots per cell (`max_spots: 3000`; the `per cell` of the sketch above is not parsed).

### 5.1 The `image` line of `experiment`

```upl
experiment {
  target rna
  hybridize encoding_probe at hyb
  wash at hyb_wash
  image code with merfish_8x2
}
```

`image CODEBOOK with IMAGING` ties a codebook to its imaging plan; `image hcr with three_colour`
does the same for an amplifier table. Like the other lines, at most once per codebook (`E0530`).
`amplify hcr` (or `amplify saber`) lists the amplifier table whose hairpins or imagers the
experiment adds; it is what the pairing check (7) reads.

## 6. Probe parts that refer to the code

| Form | Type | Meaning |
|---|---|---|
| `code.readout(k)` | `readout` | the readout of the `k`-th on-bit (binary) or of the `k`-th round's colour (pseudocolour) of the current target's word, `k` taken cyclically as in `cycle` (`upl.md` 7): `code.readout(weight + 1)` is the first again |
| `code.word` | `str` (summary only) | the word as written in codebooks (`0110...`, or `3-17-4-2`) |

`code.readout(k)` is index-dependent when `k` reads `index` (`upl.md` 7) and then cannot be read
by a requirement or select step. The MERFISH oligo of `examples/merfish.upl` becomes

```upl
oligo encoding_probe = fwd + "A" + rc(code.readout(index + 1)) + binding + "A"
  + rc(code.readout(index + 2)) + rc(code.readout(index + 3)) + rev_rc
```

and the target line loses its `with code GAPDH`: the word comes from the codebook. A protocol
whose oligos read `code.readout` without a codebook is `E0858`; a codebook whose `readouts:`
table has fewer rows than slots is `E0858` too.

## 7. Static checks

| Check | Code | Needs | Implemented (`upl-code`) |
|---|---|---|---|
| words of a written code closer than `distance` | `E0850` | nothing | `check::distance_violations` |
| two slots imaged in one round and channel (their spots cannot be told apart); two amplifiers in one round and channel | `E0851` | imaging | `Imaging::check` |
| a slot that some word uses and the plan does not image | `E0852` | imaging | `Imaging::check` |
| a slot mapped to a round or channel the plan does not have | `E0853` | imaging | `Imaging::check` |
| two auxiliary sequences (readouts, initiators, primers, the probe's constant parts) sharing a run of `>= 12` nt, or able to pair over `>= 12` nt (one with the reverse complement of the other, or itself) | `E0854` | nothing | `orthogonal::overlaps` |
| an amplifier component without its partner (an HCR half without the other half or without both hairpins of its system in `amplify`; a SABER primer without its imager); two halves of different systems in one pair | `E0855` | nothing | `stdlib::check_pairing` |
| a standard-library placeholder used | `E0856` | nothing | `stdlib::check_pairing` |
| a code that cannot be built, or fewer words than encoded targets | `E0857` | nothing | `binary::BinaryError`, `AssignError::TooFewWords` |
| `code.` without a codebook; a readout table with fewer rows than slots | `E0858` | nothing | `upl-check::encoding` |
| a component table without `from` | `E0859` | nothing | `upl-check::encoding` |
| patent notice (HCR, SABER) | `W0850` | nothing | `ComponentKind::notice` |
| a slot whose load exceeds 1.5 x the mean load (with a sample) | `W0851` | sample | `check::load_imbalance` |
| expected spots in a round above `max_spots` (expression x on-bits imaged in the round) | `W0852` | sample, imaging | `Imaging::density_findings` |
| a target with fewer probes than `min_probes` after selection | `W0853` | run | `check::under_probed` |
| an auxiliary sequence that shares an exact run with a transcript of the reference, in either orientation, which reaches the threshold `k(L, N)` of the sequence (below: 14 nt on a small reference, more on a large one; D96) | `W0610` | reference | `upl_exec::reference_check::auxiliary_hits`, reported by `run`; whether or not anything warns, the longest run of every checked sequence is recorded in `reference_check` of `summary.json` and one line gives the count (D97). Not done: alignment with mismatches (the Bowtie end-to-end search of the first design) and weighting by expression |

`W0610` also covers the design-level oligos of a protocol (`upl.md` 21.5): with a reference,
`run` checks every distinct design-level sequence the same way and reports it as
`design-level oligo` with the oligo and its instance; a sequence already reported as an
auxiliary sequence is not checked twice.

A table or a design-level oligo declared with `accept reference_hits "reason"` (`upl.md`
21.8) is searched all the same: for its sequences `run` prints one `note:` line with the
reason and the number of transcripts instead of `W0610`, and `summary.json` records them
under `accepted_reference_hits`. On a table the clause covers every sequence the check
reads from it (the readouts of used slots, the component cells of bound rows). A clause on
a declaration none of whose checked sequences has a hit is `W0611`.

**The threshold of the reference check.** A run counts for `W0610`, for the hits of
`accept reference_hits` and for `W0611` when it reaches the threshold of its sequence, which
depends on the length `L` of the sequence and on the number `N` of transcript bases of the
reference (the bases of every transcript the check reads, summed):

```
k(L, N) = the smallest k >= 14 with (L - k + 1) * 2N / 4^k <= 0.05, at most L
```

`(L - k + 1) * 2N / 4^k` is the expected number of exact runs of `k` nt that a uniform random
sequence of `L` nt shares with `N` bases read on both strands. So the warning means the same
on every reference: the sequence shares more with it than a random sequence of its length
would. On a small reference the threshold is 14 nt, the floor (`N` up to 958 kb for a
20-mer, 394 kb for a 30-mer, 113 kb for 72 nt); on the human transcriptome (`N` =
564,119,462) it is 18 nt for 20 nt, 19 for 30 and 21 for 72, where 14 nt is what 83 % of
random 20-mers share (`notes/w0610-hg38/README.md`). A sequence shorter than 14 nt is never
reported. "At most `L`": a sequence too short to meet the level on a reference (15 to 17 nt
on the human transcriptome) is reported when the whole of it occurs in a transcript, which
for a 15-mer there is expected of a random sequence about once; the line says so. The level
0.05 is a constant of the compiler (`upl_exec::reference_check::CHANCE_LEVEL`), not a
protocol setting: on the human transcriptome it warns about 1 % of random 20-mers and, of
the 116 standard-library sequences of 14 nt or more, none of the 20- and 30-nt readouts,
HCR initiators and hairpins, and the 3 of the 64 15-nt seqFISH+ readouts that occur whole
in a transcript (`R76`, `R163`, `R331`; at a fixed 14 nt it was 66 of the 116). 0.3 would
give 17 nt for a 20-mer, which 2 of the 16 shipped 20-nt readouts reach, and 0.01 gives 19 nt.

- The line of `W0610` states the threshold applied and why: the floor, or the size of the
  reference. Its `max_shared` in `summary.json` is that threshold, and its `hits` are the
  transcripts that reach it.
- The hit count of an accepted sequence (its `note:` line, `hits` of
  `accepted_reference_hits`) counts the transcripts that reach the threshold; an acceptance
  is unnecessary (`W0611`) when no checked sequence of the declaration reaches its
  threshold, and its line then gives the longest run that fell short.
- Nothing is hidden by a higher threshold: for every checked sequence `summary.json`
  records the longest shared run, where it is, the threshold and `N` under
  `reference_check` (`summary.md` 3), and `run` prints one line per check whatever it
  found:

  ```
  note: reference check of the auxiliary sequences: 4 sequence(s) against reference `hg38` (387,944 transcript(s), 564,119,462 bases); threshold 18 nt (the shortest run, of 14 nt at least and of the whole sequence at most, that a random sequence of that length is expected to share with a reference of this size at most 0.05 times); 0 at or above it; largest shared run 16 nt (readout `RS0015`: transcript ENST00000608623, gene LINC01278, as written)
  ```

  A run under 14 nt is not looked for (the scan seeds on 14-mers): such a sequence has
  `longest_run: null`, and a check without any run says "no shared run of 14 nt or more".
- What the threshold does not say: a 16- or 17-nt exact run with an abundant transcript is
  not warned on a large reference. Whether such a run binds is a thermodynamic question
  (section 12, "Thresholds"); the longest run is recorded so that it can be asked.

The thresholds 12 nt (auxiliary vs auxiliary) and 14 nt (the floor of auxiliary vs reference)
are defaults with sources to confirm: Moffitt 2016 required no cross-homology over 11
contiguous nt among readouts and against the transcriptome (SI, transcribed in
`fish-methods-corpus/MERFISH`), which the shipped readouts pass (test
`readouts_are_distinct_and_moffitt_set_is_orthogonal`). The first is an argument of `codebook`
and `amplify` (`max_shared:`), so a protocol can state its own with a
source. The thermodynamic successor (a pair counts when `dimer_limit` finds it bound, `thermo.md`
11) replaces the run length once section 3 settles.

## 8. Outputs (phase B)

| File | Content |
|---|---|
| `NAME.codebook.merlin.csv` | MERlin codebook: header lines `version,1.0`, `codebook_name,NAME`, `bit_names,bit1,...`, then `name,id,barcode` rows (gene, transcript id, the word as 0/1), blanks as `Blank-01`, ... (format to confirm against `merlin.data.codebook` before release) |
| `NAME.codebook.starfish.json` | SpaceTx codebook: `{"version": ..., "mappings": [{"codeword": [{"r": round-1, "c": channel-1, "v": 1}, ...], "target": "GAPDH"}]}` with rounds and channels from `imaging` (0-based as starfish counts) |
| `NAME.rounds.tsv` | per round and channel: the bit, the readout name, the readout probe sequence (5'-3', to order), and the targets that light up |
| `NAME.codebook.tsv` | U-Probe's own: target, word, slots, expression, load contribution, probes after design, flags (`under_probed`, `blank`) |
| `summary.json` | `encoding`: construction, size, `optimal`, Johnson bound, distance, assignment mode, objective, loads per slot, spots per round, blanks, notices |

All written after the design, so `W0853` can be reported in the same run.

## 9. Diagnostics codes

Range `E0850`-`E0869`, `W0850`-`W0869` (encoding), owner `upl-check` (static) and `upl-exec`
(after a run), plus `W0610` and `W0611` in the binding range for the reference check. Each code in section 7;
messages follow `diagnostics.md` (what, where, the fix). Examples:

| Code | Message |
|---|---|
| `E0850` | words `GAPDH` (1000100001000010) and `ACTB` (1000100001000100) are at distance 2; the codebook declares distance 4 |
| `E0851` | bits 3 and 11 are both imaged in round 2, channel `Cy5`: their spots cannot be told apart; map one of them to another round or channel |
| `E0855` | `hcr.odd` of B2 is emitted but the experiment does not add the B2 hairpins: add `amplify hcr` (with B2 bound by a target) |
| `E0856` | `SABER.primers` is a placeholder in std:encoding v1 (Kishi 2019, Supplementary Table 1): its sequence has not been transcribed; give the primers in a table with their source |
| `E0857` | 160 encoded targets but `binary(bits: 16, weight: 4, distance: 4)` has 140 words; use 18 bits (172 words) or distance 2 |
| `W0852` | round 3 is expected to show 4200 spots per cell (above `max_spots` 3000): genes `MALAT1`, `ACTB` carry most; balance with a sample or move them to a non-barcoded round |
| `W0853` | `INS` has 12 probes (fewer than 24): it keeps word 0001001000100100 but will be detected less often |

## 10. Examples

### 10.1 MERFISH, MHD4 16-bit, two colours

```upl
protocol merfish_mhd4 "MERFISH, 16-bit MHD4 code, two-colour imaging (Moffitt et al. 2016)"
reference hg38
import merfish_moffitt2016 from "std:encoding"

sample brain(file: "brain_tpm.tsv", ids: ["gene"], value: "TPM", min_value: 0)

targets {
  gene GAPDH
  gene ACTB
  // ... up to 140 genes; unused words become blanks
}

codebook code(
  binary(bits: 16, weight: 4, distance: 4),
  readouts: merfish_moffitt2016,
  assign: balanced(brain),
  min_probes: 48
) from "Chen 2015 (MHD4); Moffitt 2016 (readouts, 2-colour)"

imaging two_colour(rounds: 8, channels: ["Cy5", "Alexa750"], map: sequential)

conditions hyb(temperature: 37 C, sodium: 390 mM, formamide: 30 %) from "Moffitt 2016"

experiment {
  hybridize encoding_probe at hyb
  image code with two_colour
}

site = windows(mrna(transcripts: mane), length: 30 nt)
part binding = rc(site)
oligo encoding_probe = "A" + rc(code.readout(index + 1)) + binding + "A"
  + rc(code.readout(index + 2)) + rc(code.readout(index + 3))
// requirements and select as examples/merfish.upl
emit encoding_probe
```

### 10.2 seqFISH+, pseudocolour with parity

```upl
codebook code(
  pseudocolour(rounds: 4, colours: 20, parity: true),
  readouts: seqfish_readouts,       // 100 rows: round 1 colours 1-20, ..., parity round
  assign: balanced(cortex)
) from "Eng 2019, Methods"
imaging channel_647(rounds: 100, channels: ["647"], map: sequential, max_spots: 1500 per cell)
oligo primary_probe = fwd + rc(code.readout(index)) + "T" + rc(code.readout(index + 1)) + "T"
  + binding + "T" + rc(code.readout(index + 2)) + "T" + rc(code.readout(index + 3)) + t7_rc
```

### 10.3 HCR-FISH multiplex (no code, amplifiers in channels)

```upl
import hcr from "std:encoding"
targets {
  gene GAPDH with hcr B1
  gene ACTB with hcr B2
  gene MKI67 with hcr B3
}
imaging three_colour(rounds: 1, channels: ["488", "546", "647"],
                     map: {B1: [1, 1], B2: [1, 2], B3: [1, 3]})
experiment {
  hybridize probes at hyb
  wash at hyb_wash
  amplify hcr                      // adds H1, H2 of B1, B2, B3 (section 3.1)
  image hcr with three_colour      // E0851 if two amplifiers share round and channel
}
oligo probe_odd = hcr.odd + hcr.spacer_odd + rc(site.left)
oligo probe_even = rc(site.right) + hcr.spacer_even + hcr.even
// W0850: HCR patent notice
```

### 10.4 SABER

```upl
import saber from "std:encoding"
targets {
  gene GAPDH with saber p27        // row names follow Kishi 2019 once transcribed
  gene ACTB with saber p28
}
experiment {
  hybridize probe at hyb
  amplify saber                    // imagers of p27, p28; E0855 if a primer has none
  image saber with two_colour
}
oligo probe = rc(site) + "TTT" + saber.primer
// W0850: SABER patent notice; E0856 while the primer rows are placeholders
```

## 11. YAML (U-Probe 0.7.0)

| 0.7.0 | UPL |
|---|---|
| `encoding: {GENE: {readouts: [r1, r2, r3, r4]}}` (per-gene readout lists, `merfish.yaml`, `seqfish_plus.yaml`) | unchanged: `table code(readouts: seq[4]) { GENE = [[...]] }` with `with code GENE` (what `migrate` writes today); `migrate --codebook` (phase B) recognises lists drawn from one readout set and writes a written codebook (4.5) with `readouts:` and the words, so the checks of section 7 apply |
| `{{encoding.readouts[(probe_index + c) % 4]}}` in a probe template | `cycle(code.readouts, index + c + 1)` (today), `code.readout(index + c + 1)` (with a codebook) |
| `barcode_generation: {strategy: max_orthogonality, num_barcodes, length, alphabet, gc_limits, prevent_patterns}` | `orthogonal(count:, length:, alphabet:, gc:, forbid:)` with `k` searched (4.6); `gc_limits` percentages become fractions, converted as 0.7.0 did (`floor` of the low, `ceil` of the high count) |
| `strategy: max_size` with `k_constraint` | `orthogonal(..., k: K)` with `count:` |
| `strategy: pcr` (length 8, ACGT, GC 25-75 %, no 4-runs) / `sequencing` (length 12, GC 33-67 %, no 3-runs) | presets `orthogonal(preset: pcr)` / `preset: sequencing` with the same values |
| `strategy: precomputed` (not implemented in 0.7.0) | the standard library |
| amplifier tables of `hcr_v3.yaml` | `import hcr from "std:encoding"`; the template's own table remains valid |

`migrate` translates a standalone generator configuration into a UPL library and a block
inside a protocol into a table. Direct YAML runs still require a probe design without
`barcode_generation`.

## 12. Phases

- **A (this change)**: `crates/upl-code` with codes (binary, pseudocolour), assignment, blanks,
  imaging checks, density, under-probed flags, orthogonal sequences and overlaps, the stdlib
  file and its loader with pairing and notices; 35 unit and property tests.
- **B (done 2026-12-18)**: syntax and checker (`codebook`, `imaging`, `image`, `amplify`,
  component types, `orthogonal`, `code.`, `std:encoding`, codes `E0850`-`E0864`, `W0850`-`W0853`), the
  reference check `W0610`, outputs (section 8), `migrate --codebook`, `uprobe-upl
  generate-readouts`, examples on codebooks, the skill.
- **C**: simulation (decoding error rate from the code and the expected spots, ROADMAP 7),
  dye spectra and channel bleed-through, protocol sheets (ROADMAP 6).

### 12.1 Phase B as built

- **Lowering.** The checker lowers a codebook to a table named after it, `NAME(readouts:
  seq[W])`, one row per encoded target (the readouts of its word in slot order), bound by the
  target; `NAME.readout(k)` becomes `cycle(NAME.readouts, k)`. Planner and executor see tables
  and `cycle` only. Tables read only by encoding declarations (readouts, words, maps) and an
  `experiment` left empty are dropped from the design, so `examples/merfish.upl` lowers to the
  protocol it replaced (same probes).
- **Balanced assignment** is computed when the file is read (`upl-front`): a target's
  expression is the value of the first row of the sample whose `ids` column holds the target's
  name (missing: 0). Text not read from a file keeps declaration order;
  `summary.json` `encoding.assignment_applied` says which.
- **Outputs** are named after the protocol: `PROTOCOL.codebook.merlin.csv` (binary codes
  only; the `id` column is the target name), `PROTOCOL.codebook.starfish.json` (SpaceTx
  `version` `0.0.0`), `PROTOCOL.rounds.tsv`, `PROTOCOL.codebook.tsv`. Without an `image` line
  the default plan of the code is used (binary: one bit per round, one channel). The patent
  notice goes to `summary.json` `notices`; the order file does not carry it yet.
- **Pairing (`E0855`)** asks for `amplify TABLE` only when the table declares the partner
  columns (hairpins, imagers): a lab table of initiators alone (hairpins bought from the
  supplier) needs none. Split initiators: both halves must be emitted.
- **`not encoded`** targets take no word; an oligo that reads `code.readout` cannot be built
  for them (`E0407`, the target binds no codebook row): in v1 they belong to oligos that do not
  read the codebook.
- **Thresholds.** `max_shared:` of `codebook` (default 12 nt) sets the auxiliary-vs-auxiliary
  run; the reference check `W0610` uses 14 nt as its floor. Both are inferred from Moffitt
  2016's 11-nt rule (open question 7). On a whole transcriptome 14 nt is the chance level
  (83 % of random 20-mers share that much with the human one), so the threshold of the
  reference check grows with the reference and the sequence (section 7, `upl.md` D96;
  measurement in `notes/w0610-hg38/README.md`). It is still an exact-run test: whether a run
  below the threshold binds at the conditions of its step is not asked.

## 13. Open questions (recommendation in each)

**Resolved 2026-12-17: the user accepted every recommendation below.** Q3-Q8 are implemented
(phase B, section 12.1). Q2 and the hairpins in Q1 are resolved. SABER remains open.

1. **Hairpin and SABER sequences.** *Hairpins resolved 2026-12-18:* H1/H2 of B1-B5 taken from the
   text layer of Choi 2014 SI S6 (no retyping), checked against the initiators already in the
   library and by `hcr_hairpins_pair_with_their_initiator`. *SABER still open:* Kishi 2019 lists
   primers, hairpins and branches in Supplementary Table 1, a spreadsheet on the publisher's site
   that is not in the PMC copy (its supplementary protocols give only the hairpin rule
   `A(primer)GGGCCTTTTGGCCC(rc primer)T(rc primer)`). Original text: H1/H2 of B1-B5 and all SABER
   sequences are placeholders: they are in no file of the repository. Recommendation: transcribe from Choi 2014 SI S6 (or the
   Molecular Instruments sheets cited by Choi 2018) and Kishi 2019 Supplementary Tables by a
   person with the PDFs, two people checking each row, and add a test of the published lengths
   and of the hairpin/initiator complementarity (H1 must contain the reverse complement of the
   initiator's toehold and stem); until then `E0856` keeps them from being ordered.
2. **Best known codes vs. built codes.** Resolved 2026-12-18. The verified stdlib table
   and fallback together reach the listed sizes for every weight-4 shape through 24 bits
   at distances 4 and 6. Section 4.1 lists the improvements and their sources.
3. **One codebook per protocol.** seqFISH+ uses one code per channel; MERFISH sometimes adds a
   sequential (non-barcoded) round for highly expressed genes. Recommendation: v1 allows one
   codebook plus `channels: N` dealing targets to channels (seqFISH+), and `not encoded`
   targets imaged by a separate `image` line; several codebooks later if a real protocol needs
   them.
4. **seqFISH+ readouts.** Eng 2019 readouts are not in the repository; Takei 2025 readouts (64,
   from the Cai lab repository) are, in `recovery/`. Recommendation: add `seqfish_takei2025`
   to the stdlib with that source, and keep Eng 2019 as a placeholder until transcribed.
5. **HCR/SABER multiplex as a code.** An amplifier multiplex is a one-hot code (each gene one
   slot). Recommendation: do not force it into `codebook`; let `image TABLE with IMAGING` map
   rows of the amplifier table to round and channel, so the channel-conflict and density checks
   are shared without a fake code.
6. **Balance objective.** Variance of the slot loads (`sum L_s^2`) is simple and deterministic.
   Alternatives: minimise the maximum load (protects the most crowded bit), or balance spots per
   round (density) instead of per bit. Recommendation: keep `sum L_s^2` (it also lowers the
   maximum in practice) and report both the maximum load and spots per round; revisit if a
   decoder needs a different target.
7. **Orthogonality thresholds.** 12 nt between auxiliary sequences, 14 nt against the
   reference are defaults inferred from Moffitt 2016's 11-nt rule (since 2026-12-22 the
   14 nt are the floor of a threshold that grows with the reference, section 7). Recommendation: make both
   `max_shared:` arguments with sources, and switch to the thermodynamic test (`dimer_limit`)
   once it is the default for probe pools.
8. **Parity with seqwalk.** The native orthogonal generator meets the same guarantee (no shared
   k-mer, RC-free) but different sequences. Recommendation: accept the difference (0.7.0 output
   was never pinned by a test and depended on seqwalk's version), record it in `parity.md`.
