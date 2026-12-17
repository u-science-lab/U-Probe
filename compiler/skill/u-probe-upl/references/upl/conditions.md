# Recommending hybridisation conditions (`uprobe-upl conditions`)

Use when the user asks at what temperature / formamide / salt / probe concentration to
hybridise a probe set (a design of this compiler or probes they have), or whether their
protocol's conditions are stringent enough. Full specification: `compiler/spec/conditions.md`.

## Commands

```bash
# A design table with its protocol: binding region, oligos, target type and declared
# conditions come from the protocol; off-targets from the reference's native index
uprobe-upl conditions out/name_probes.tsv -p protocol.upl -g genomes.yaml -o cond -t 4
# Any probe set; a native index and a record -> gene table instead of a registry entry
uprobe-upl conditions probes.fa --index tx.uplidx --genes records.tsv --target ACTB -o cond
# Another grid, a fixed wash, the protocol's conditions given explicitly
uprobe-upl conditions probes.tsv -p p.upl -r GRCh38 --temperature 30:60:2 --formamide 0:50:5 \
    --sodium 390 --probe-conc 1,2.6,10 --wash "temperature: 42 C, sodium: 30 mM, formamide: 10 %"
```

- Binding region: a table column (`--binding-column`, or the protocol's `rc(site)` part as a
  design table has it); an smFISH oligo is its own; with a protocol and a reference, whole
  oligos are placed as `audit` places them. Otherwise the whole sequence (note `W0844`).
- No reference: only on-target and dimer criteria (`W0842`).
- Exit 0: a recommendation; 1: no feasible point (`W0840`); 2: usage or invalid grid
  (`E0840`-`E0844`).

## Reading the result

- Feasible point: every target has >= 80 % of its probes >= 50 % bound; the worst off-target
  gene collects <= 10 % of the on-target signal; no oligo pair > 10 % dimerised. All four
  thresholds are **uncalibrated defaults** (`--on-bound`, `--on-fraction`, `--max-off-ratio`,
  `--max-dimer`); say so when reporting.
- Recommended: the feasible point with the largest margin (grid steps to the nearest
  infeasible point or the grid's edge); `ranges` are the feasible runs through it per axis.
  `W0846`: the range reaches the grid's edge, widen the grid before trusting it.
- `declared`: the protocol's own conditions measured, whether they meet the criteria and lie
  in the ranges.
- `conditions.html`: feasibility map and curves against temperature, one line per formamide.
- Off-target genes count at equal abundance. A target with pseudogenes (GAPDH) can fail at
  every point: report the worst gene; `--copies 50` or `--exempt 'GAPDHP*'` leave copies out
  when the user accepts them (state it).

Model-based: present the ranges as a starting point for a pilot experiment, never as the
answer.
