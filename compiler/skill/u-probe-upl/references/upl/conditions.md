# Recommending hybridisation conditions (`uprobe-upl conditions`)

Use when the user asks at what temperature / formamide / salt / probe concentration to
hybridise a probe set (a design of this compiler or probes they have), how stringent the wash
should be, or whether their protocol's conditions are stringent enough. Full specification:
`compiler/spec/conditions.md`.

## Commands

```bash
# A design table with its protocol: binding region, oligos, target type, declared conditions
# and the expression sample come from the protocol; off-targets from the native index
uprobe-upl conditions out/name_probes.tsv -p protocol.upl -g genomes.yaml -o cond -t 4
# Any probe set; a native index and a record -> gene table instead of a registry entry;
# off-target genes weighted by a cell type's expression (TPM table, per transcript or gene)
uprobe-upl conditions probes.fa --index tx.uplidx --genes records.tsv --target ACTB \
    --sample hela_transcripts.tsv.gz -o cond
# Another grid, a fixed wash, the protocol's conditions given explicitly
uprobe-upl conditions probes.tsv -p p.upl -r GRCh38 --temperature 30:60:2 --formamide 0:50:5 \
    --sodium 390 --probe-conc 1,2.6,10 --wash "temperature: 42 C, sodium: 30 mM, formamide: 10 %"
# Sweep the wash instead, the hybridisation fixed at the protocol's (or --declared)
uprobe-upl conditions probes.tsv -p p.upl -r GRCh38 --sweep wash --formamide 10 \
    --sodium 15,30,75,150,300
```

- Not yet for cDNA targets: with a protocol that states `target cdna` (padlock ISS / HybISS)
  the command stops with "not yet supported for cDNA targets" (exit 2) instead of sweeping the
  probes as if they bound RNA. Report that; the design's own `duplex_dg` / `bound_fraction` /
  `offtarget_*` measurements do model cDNA.
- Design-level oligos of the protocol take no part in the sweep: their hairpins and dimers are
  not swept (`W0032`).
- Binding region: a table column (`--binding-column`, or the protocol's `rc(site)` part as a
  design table has it); an smFISH oligo is its own; with a protocol and a reference, whole
  oligos are placed as `audit` places them. Otherwise the whole sequence (note `W0844`).
- Dimers pair the binding regions by default; `--dimers whole` pairs whole oligos (readouts,
  flanks), `--dimers none` drops the criterion.
- No reference: only on-target and dimer criteria (`W0842`).
- Exit 0: a recommendation; 1: no feasible point (`W0840`); 2: usage, invalid grid, unusable
  sample, wash sweep without a hybridisation (`E0840`-`E0846`).

## Reading the result

- Feasible point: every target has >= 80 % of its probes >= 50 % bound; the worst off-target
  gene collects <= 10 % of the on-target signal; no pair of binding regions > 10 % dimerised.
  All four thresholds are **uncalibrated defaults** (`--on-bound`, `--on-fraction`,
  `--max-off-ratio`, `--max-dimer`); say so when reporting.
- Margin: distance to the nearest infeasible point or the grid's edge in C-equivalents (1 C =
  2.5 % formamide = a 1.23-fold Na+ change = a 2.2-fold probe change), reported per axis
  (`+/-3 C, +/-7.5 % formamide`). Recommended: among the points within the grid's resolution
  of the widest margin, the one nearest the declared conditions. Its choice does not depend on
  the step sizes (within one coarse step). `ranges` are the feasible runs through it per axis;
  `W0846`: a range reaches the grid's edge, widen the grid before trusting it.
- `declared`: the protocol's own conditions measured, whether they meet the criteria and lie
  in the ranges.
- Abundance: without a sample every off-target gene counts as abundant as the target (the
  output says so). With `--sample` (or the protocol's `expression:` sample) each gene is
  weighted by its value over the target's: highly expressed off-targets weigh more, unexpressed
  pseudogenes nothing. `W0847`: off-target genes missing from the table (counted as 0);
  `W0848`: the target itself is not in the table (equal abundance kept). Report which sample.
- Copies (pseudogenes, haplotype copies) are detected and listed and **counted** by default;
  every ratio is shown with and without them (`[copy]` marks a worst gene that is one). `W0849`:
  only the copies make every point fail; the answer is a sample, `--copies 50` or
  `--exempt 'GAPDHP*'` when the user accepts them (state it), not the conditions.
- `conditions.html`: feasibility map and curves against temperature, one line per formamide.

Model-based: present the ranges as a starting point for a pilot experiment, never as the
answer.
