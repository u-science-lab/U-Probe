# Roadmap

Goal: a language and compiler for FISH experiments, not only a probe designer. The protocol
describes the experiment (targets, probe structure, encoding, amplification, imaging,
conditions); the compiler checks it before anything is synthesised and produces what the lab
uses (probe tables, codebooks, order files, protocol sheets).

The order follows dependencies. Items marked *paper* are candidates for the U-Probe v2
manuscript. Decisions are dated; times are Pacific.

## Done

- UPL and the U-Probe YAML front end; checker, planner, executor; tables byte-identical to
  U-Probe 0.7.0 (`spec/parity.md`).
- Native back end: FM-index for the Bowtie 1 searches, k-mer scan for Jellyfish counts
  (`spec/native-index.md`); checked on the human genome. Default since 2026-12-16.
- Native folding equal to RNAfold 2.8.0 (`spec/native-fold.md`).
- Agent skill `skill/u-probe-upl`.
- Control flow in UPL: `if`/`then`/`else`, `mod`, `repeat`, `join(for ...)` (`spec/upl.md` 19)
  and non-recursive templates, `template NAME(params) = Expr`, expanded by the checker and
  importable from libraries (`spec/upl.md` 20; example `examples/template_demo.upl` with
  `examples/lab/layouts.upl`).

## 1. In progress

- Exhaustive local alignment replacing Bowtie 2 `--very-sensitive-local` (decision
  2026-12-16: exhaustive, not an imitation of Bowtie 2's heuristics; finds every alignment
  over the score threshold).
- Exhaustive replacement for the blastn-short search of `cross_hybridization`. It finds every
  conflict blastn finds but about 12 times as many in total under the 80 % / 10 filter, which
  was calibrated to BLAST's seeded search. Decision 2026-12-16: the step keeps running on
  blastn by default under every back end; the exhaustive search is opt-in until the
  thermodynamic `dimer_limit` (section 3) replaces the identity filter.
- Reference configuration: registry lookup `-g`, `UPL_GENOMES`, `./genomes.yaml`,
  `~/.config/uprobe/genomes.yaml`; `uprobe-upl genome fetch|add|list`; inline
  `reference custom(fasta:, gtf:)` with a warning.
- Thermodynamic parameters, phase 0: tables transcribed from the primary papers with a
  source per value.

## 2. Probe audit (linter for existing probes) — *paper*

Check a given probe set (FASTA or table: published, commercial or old lab sets) with the same
measures as design: what fails, where, how badly, and a suggestion. Uses a protocol to choose
checks and thresholds, or a default set. Does not need the thermodynamic model; gains its
measures when they exist. Application: audit published probe sets.

Status 2026-12-16: `uprobe-upl audit` (`spec/audit.md`). Protocol checks (UPL or YAML) and a
default set; oligos matched to the protocol's construction (orientation, mismatches, flanks);
requirements with value, bound, margin and span; select steps as conflict checks; text, JSON
and TSV reports. A design audited against its protocol passes with the same table (tested on
the offt corpus). Next: audit a published set (e.g. Stellaris, MERFISH codebooks) for the
paper; thermodynamic measures when section 3 lands.

## 3. Thermodynamic specificity — *paper*

Design: `thermo-design.md` (to be added under `spec/`). Two stages: exhaustive candidate
recall, then nearest-neighbour duplex energies at the protocol's conditions, bound fractions,
weighting by expression. New opt-in measures (`duplex_dg`, `hairpin_dg`, `bound_fraction`,
`offtarget_dg`, `offtarget_load`, `specificity`, `dimer_dg`) and steps (`offtarget_pool`,
`dimer_limit`). An `experiment { target; hybridize at; wash at }` block names the conditions
of each step; `target: rna | dna` is inferred from the source and can be stated in UPL and
YAML. Validation on measured melting data; defaults change only if the new measures beat the
old ones. Later phases: target RNA accessibility (partition function), competition from the
complementary genomic strand for DNA targets.

Status 2026-12-16: phase 1 (`upl-thermo`, `thermo.md`) and phase 3a done: `experiment` block,
`duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg`, `dimer_limit`, YAML `wash:`,
`target_type:` and the attributes of the same names (`thermo.md` 11). Next: off-target
measures (`offtarget_dg`, `offtarget_load`, `specificity`, `offtarget_pool`).

Decisions 2026-12-16: specificity at hybridisation conditions, and also at wash conditions
when declared; thresholds calibrated on data; RNA/DNA parameter sets switchable, default by
fit to data; provenance record per parameter, no legal review; no NUPACK, the two-strand
partition function is implemented from the papers.

## 4. Condition recommendation

Given a probe set or a design, sweep temperature, formamide, salt and probe concentration;
report on-target bound fraction against off-target and dimer load, and recommend the
conditions with the widest margin, with curves. Model-based; narrows the range for pilot
experiments, does not replace them. Needs section 3.

Status 2026-12-17: `uprobe-upl conditions` (`spec/conditions.md`). Reads a design table or any
probe set as `audit` does (binding region from the table, the protocol, or the audit's
placement); per grid point the executor's `bound_fraction`, `offtarget_load` and the pair
energies of `dimer_limit`, the wash held fixed; one off-target recall per probe for the whole
grid (per temperature and salt at the loosest threshold; `--exact-recall` per point);
feasibility by four uncalibrated thresholds, margin = grid steps to the nearest infeasible point
or the grid's edge; text, JSON, TSV and an HTML page of curves. Worked example on the human
transcriptome (POLR2A smFISH and MERFISH, GAPDH). Open: calibration of the thresholds,
expression weighting, copies, sweeping the wash (`spec/conditions.md` 9).

## 5. Encoding, amplification, imaging — *paper*

Design: `spec/encoding.md`. Phase A done 2026-12-17: `crates/upl-code` (constant-weight codes
with verified distance, pseudocolour codes, expression-balanced assignment, blanks, imaging
checks, orthogonal sequences, patent notices) and `stdlib/encoding/components.tsv`. Phase B done
2026-12-18: the language (`codebook`, `imaging`, `image` / `amplify`, component column types,
`code.readout(k)`, `not encoded`, `import ... from "std:encoding"`), the checks `E0850`-`E0864`,
`W0850`-`W0853`, `W0610`, the outputs of `run` (MERlin and starfish codebooks, round lists,
`summary.json` `encoding`, report sections), `seqfish_takei2025` in the stdlib,
generated readout tables (`orthogonal`, migration, TSV and locked replay), the shipped-code
hook of `binary()` (`stdlib/encoding/codes.tsv`), `generate-readouts` and `migrate
--codebook`; examples `merfish.upl`, `seqfish_plus_codebook.upl`, `hcr_multiplex.upl`. The
recommendations of `encoding.md` 13 are adopted. Q2 resolved 2026-12-18 with 72 verified
constant-weight codes improving the default constructions. At weight 4 the stdlib and
fallback reach Brouwer’s listed sizes through 24 bits for distances 4 and 6. See
`spec/encoding.md` §4.1 for coverage, sources and regeneration. Q1 still lacks SABER sequences.

Typed components with provenance (readouts, HCR v3 initiators and
hairpins, SABER, RCA backbones, dyes) in a standard library built from published sequences;
`codebook` (constant-weight codes with minimum distance, seqFISH pseudocolour, blanks,
assignment balanced by expression); `imaging` (rounds, channels, bit mapping); probe parts
that refer to the code (`code.readout(k)`). Static checks: code distance, channel conflicts,
system pairing, orthogonality of auxiliary sequences, spot density per round. Outputs:
MERlin and starfish codebooks, per-round readout lists. Absorbs `generate-barcodes` of
U-Probe 0.7.0.

Decisions 2026-12-16: code words balanced by expression when a sample is given, else in
declaration order (seeded random in templates that reproduce a paper); unused words are
blanks; assignment ignores final probe counts in v1 (under-probed genes are flagged); the
standard library ships HCR B1–B5, SABER primers and MERFISH readouts with citations, not
B6–B20, and prints a patent notice for HCR and SABER; no dye spectra in v1. The
`experiment { target; hybridize … at; wash at; image }` block is shared with section 3.

## 6. Outputs for the lab

- Order files for oligo-pool and plate vendors, with pool amplification primers, orthogonal
  primer sets for several pools in one synthesis, and a cost estimate.
- Protocol sheet from the declared conditions: buffer recipes, hybridisation and wash steps,
  imaging rounds with their readout probes.

## 7. Tooling, as needed

- Simulation: expected spots per cell, signal to background, decoding error rate.
- "Why not" queries: per gene, where candidates were lost.
- Language server (diagnostics, hover, completion) for editors.
- Standard and shared libraries with versions; `import` across labs.
- Python bindings; a WebAssembly playground.
- Import and export of other tools' probe formats (OligoMiner, PaintSHOP, Stellaris).

## Not yet ported from U-Probe 0.7.0

Nothing (`generate-barcodes` moves to section 5; genome commands to section 1). Ported:
the XLSX workbooks and the HTML report (`uprobe-upl report` for `generate-report`), `--raw`,
`optimizer.homogeneity` (`spec/yaml.md` 3b), `n_sites` / `oligo_sites`, negative
`location_interval` (`spacing(overlap:)`), `genome add --transcriptome`.
