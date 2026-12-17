# Condition recommendation (`uprobe-upl conditions`)

Sweeps hybridisation conditions (temperature, formamide, Na+, probe concentration) over a probe
set or a design, measures on-target binding against off-target and dimer load at every grid
point with the executor's own measurements, and recommends the conditions with the widest
margin, with curves. **Model-based**: it narrows the range for a pilot experiment and does not
replace one; the thresholds are defaults that no data has calibrated yet (section 5), and every
output says so.

```
uprobe-upl conditions PROBES [-p PROTOCOL] [-r REFERENCE | --index FILE.uplidx [--genes TSV]]
                      [--temperature 30:60:2] [--formamide 0:50:5] [--sodium MM] [--probe-conc NM]
                      [--magnesium MM] [--wash "FIELDS" | --no-wash] [--declared "FIELDS"]
                      [--on-bound 50] [--on-fraction 80] [--max-off-ratio 10] [--max-dimer 10]
                      [--min-bound 1] [--copies PCT] [--exempt GENE ...] [--no-dimers]
                      [--seed exact|one_mismatch] [--seed-floor 12] [--exact-recall]
                      [--target-type rna|dna] [--binding-column C] [--target GENE ...]
                      [-g genomes.yaml] [-o OUTDIR] [--format text|json|tsv] [-t N]
                      [--seq-column C] [--name-column C] [--target-column C] [--as COLUMN]
                      [--build-missing] [--cache-dir DIR]
```

Code: `upl-exec::conditions` (grid, sweep, objective), `upl-exec::offtarget::recall_sets` (the
shared recall), `uprobe-cli::conditions` (input, reference, output). Percentages on the command
line are in % (`--on-bound 50` is a bound fraction of 0.5).

## 1. Input

`PROBES` is read as `audit` reads it (`audit.md` 1): FASTA (`>name target=GENE`) or a TSV/CSV
table with a sequence column, a name and a target column; a table written by `uprobe-upl run`
is read as it is. `--target` gives the target of probes that name none.

Per probe the sweep needs the **binding region** (the strand that pairs with the target, 5'->3'
as synthesised) and the **oligo** (the whole molecule, for dimers and its hairpin):

1. the column `--binding-column`, else the protocol's binding part (the first part or oligo
   built from the site alone: `rc(site)`, or `site` for a protocol that carries the site as
   itself), when the table has it (a design table does);
2. with a protocol whose first emitted oligo is built from the site alone (smFISH), the given
   oligo itself;
3. with a protocol and a reference, the audit places the given oligo on its target and matches
   it to the protocol's construction (`audit.md` 2); the binding region is the part built at
   the placement (`ProbeResult.sequences`);
4. otherwise the whole given sequence (`W0844`).

The oligo is the given sequence. A sequence with a letter outside `ACGT` has no values
(`W0845`; e.g. the `N` primer placeholders of `examples/merfish.upl`).

## 2. What is read from the protocol

`upl_exec::conditions::from_plan` (`-p` is optional; without it the defaults apply):

| Item | From | Default |
|---|---|---|
| target type (probe/target duplex model) | `--target-type`; the `target` of a thermodynamic measurement (the `experiment` block's or the call's); the source (`genome` DNA, `mrna`/`cds`/`utr` RNA) | RNA |
| declared hybridisation conditions | `--declared`; the `at` of a thermodynamic measurement or `dimer_limit`; the `conditions` declaration named `hyb` (or the only one) | none |
| wash | `--wash`; the `wash` of a thermodynamic measurement; `--no-wash` ignores it | none |
| sodium, probe-concentration axes | `--sodium`, `--probe-conc`; the declared conditions' value | 390 mM, 2.6 nM |

`FIELDS` is the field list of a UPL `conditions` declaration
(`temperature: 42 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %`; `temperature` and
`sodium` required). A declaration without `probe` takes the first value of the probe axis.
RNA and DNA parameter sets are those of `thermo.md` 2 (RNA/DNA Banerjee 2020 S3, DNA/DNA
SantaLucia & Hicks 2004); `--target-type` switches between them.

## 3. Measurements per grid point

The grid is every combination of the axis values. An axis is `FROM:TO:STEP` (both ends
included when a whole number of steps apart), a list `A,B,C`, or one value, in C, %, mM, nM; at
most 20,000 points. Mg2+ (`--magnesium`) and dNTP are fixed. The wash, when declared, is fixed
while the hybridisation varies (the wash rule of `thermo.md` 11: bound = min(theta at the
hybridisation, theta at the wash)).

Per probe, at each point (no second implementation: the executor's functions are called):

| Value | Definition |
|---|---|
| `on` | `bound_fraction(binding)` (`thermo.md` 11, `upl_exec::thermo::occupancy`): the perfect duplex of the binding region with its target, the binding region's DNA hairpin as competitor, probe in excess at the point's concentration; with the wash rule |
| `off_load` | `offtarget_load(binding)` (`thermo.md` 13): the off-target sites bound at `--min-bound` (1 %) or more, summed per transcript, the largest transcript per gene, summed over genes (`align::recall::gene_terms`); on a genome the sum of theta |
| `off_max` | the largest theta of one off-target site |
| `dimer_max` | the largest bound fraction of the most stable DNA/DNA duplex of the oligo with any oligo of the set, itself included (the pairs of `dimer_limit`, `thermo.md` 11, at the point's probe concentration, with the wash rule) |
| `hairpin_dg` | `hairpin_dg(oligo)` at the point's temperature and salt |

Per target (the probes stating it), and for the set:

| Value | Definition |
|---|---|
| `on_median` | median of `on` |
| `on_fraction` | share of the target's probes with `on >= --on-bound` (50 %) |
| `signal` | sum of `on`: expected probes bound per target molecule |
| `off_load` | the load of the target's probes as one pool: their off-target sites summed per transcript, largest transcript per gene, summed over genes; expected probes bound to off-target molecules |
| `off_worst`, `off_worst_gene` | the largest per-gene term of `off_load`: expected probes on one molecule of the worst off-target gene |
| `off_ratio` | `off_worst / signal` |
| `dimer_max`, `dimer_pairs` (set) | the largest dimer bound fraction of any pair; the pairs at 1 % or more |

Own and off-target sites are split as in `offtarget_load`: a site on a transcript of the
target's gene keys is the target's own (transcriptome); on a genome the first perfect
full-length site is. Two options take sites out of the count, both off by default:
`--copies PCT` takes as copies of a target the genes on which at least PCT % of its probes have
a site with at most 2 unpaired probe bases (pseudogenes, haplotype copies, transcripts that
contain the target; listed as `copies`, not counted); `--exempt GENE ...` (a trailing `*`
matches a prefix) does not count the named genes.

## 4. One recall for the whole grid

The duplex energies depend on temperature and salt; the formamide term of the model (Yilmaz
2012, `thermo.md` 2) is one constant per duplex at given conditions, the same for every
alignment, so the most stable duplex of two strands does not depend on the formamide (tested:
`best_duplex` at any formamide = the duplex at 0 % plus the term, spans equal). The probe
concentration changes only theta. Every duplex search is therefore run once per **energy key**
(temperature, sodium) at 0 % formamide, and each point adds its engine's formamide term.

The off-target recall (`thermo.md` 12) depends on the threshold dG* = -RT ln(theta_min /
((1 - theta_min) [P])) minus the formamide term. Per probe and energy key, the **loosest
threshold** over the key's points (largest probe concentration, least formamide) gives an
envelope whose seed is no longer and whose target gap is no smaller than those of any of the
key's points (the envelope programmes are monotone in the threshold: a looser threshold allows
more chains, so the least seed reaching it falls and the largest gap grows). One recall per
probe (`recall_sets`) locates the seed diagonals once per distinct seed length, and searches,
per key, the windows of that key's seed and gap at that key's engine.

**What this guarantees.** For every grid point and every record and strand, the recall of the
sweep has a site at least as stable as every site the per-point recall (`offtarget::recall` at
that point's own envelope) finds there, and every sweep site is a real duplex in its reference
context: the point's diagonals are a subset of the key's (shorter seed), each of its windows
lies inside the key's window on the same diagonal (larger gap), and the key's threshold is
looser. It does **not** guarantee the same set of sites: a key's wider window can hold a more
stable duplex next to a weaker one, and the window then reports the stronger only (the "nearby
sites" limit of `thermo.md` 12.3, at the key's gap). Loads at grid points can then be lower
than `offtarget_load` at those conditions. `--exact-recall` recalls every point at its own
threshold (the same sites as `offtarget_load`, at about seven times the time in the example of
section 8); the declared conditions are always recalled at their own threshold, so their values
equal the design's measurements.

Evidence (`upl-exec/tests/conditions.rs`): on random references with planted sites (RNA and
DNA targets, seeds from the envelope and with a floor of 10, 16 conditions over two
temperatures, two sodium values, two formamide values and two probe concentrations), every site
of every per-point recall is covered (30,000 sites; about 6 % of them held by a more stable site
of a wider window), and a set at a point's own threshold equals that point's recall site for
site; on `tests/refs/offt` the values at a grid point and at the declared conditions equal the
design's `bound_fraction`, `offtarget_load` and `hairpin_dg`, with and without a wash (the wash
case with `--exact-recall`). On the human transcriptome (section 8) the default and the exact
recall gave identical values at all 176 points.

## 5. Objective: feasibility and margin

A grid point is **feasible** when, for every target:

- `on_fraction >= --on-fraction` (80 %; with `--on-bound` 50 %): most probes bind their target;
- `off_ratio <= --max-off-ratio` (10 %): the worst off-target gene collects at most a tenth of the
  probes the target collects, i.e. it is at most a tenth as bright (only with a reference;
  otherwise `W0842` and this criterion is not applied);

and for the set `dimer_max <= --max-dimer` (10 %; `--no-dimers` drops it).

The **margin** (radius) of a feasible point is the largest r such that every grid point within r
steps of it on every axis is feasible (an L-infinity ball in grid steps). Beyond the grid nothing
is known: a ball that leaves the grid on an axis with several values is not feasible, so a point
on the grid's edge has margin 0. The **recommended** point has the largest margin; ties go to the
point nearest the declared conditions (Euclidean distance in grid steps), then to the first in
grid order (temperature fastest, then formamide, sodium, probe). Its **ranges** are, per axis
with several values, the contiguous feasible run through it with the other axes at their
recommended values; a range that reaches the grid's edge is noted (`W0846`: widen the grid).

The defaults are uncalibrated (`criteria.calibrated: false` in the JSON). They are chosen to be
interpretable: 50 % bound is the two-state midpoint; 80 % of the probes is the usual "most
probes bind"; 10 % of the signal on one off-target gene is a dim spot next to a bright one; 10 %
dimer is a tenth of one probe's copies tied up. Calibrating them on measured probe sets is open
(section 9).

## 6. The declared conditions on the curves

The declared conditions are measured as an extra point (recalled at their own threshold), and
reported with their values, whether they meet the criteria, whether every value lies inside the
recommended ranges (`in_recommended_ranges`), and the nearest grid point. On the curves they are
a dashed vertical line (temperature) and a cross on the feasibility map. Outside the grid:
`W0841`.

## 7. Output

- standard output, `--format text` (default): the input, grid, wash, off-target reference,
  copies, criteria; the recommended point with its margin, ranges and per-target values; the
  declared conditions; the notes; the caveat.
- `--format json`: one object, `conditions_version: 1`: `probes_file`, `protocol`, `reference`,
  `target_type`, `probes`, `targets`, `copies`, `grid`, `wash`, `criteria` (with `calibrated:
  false`, `exempt`, `copies`), `recall`, `recommended` (`conditions`, `point`, `radius`,
  `feasible_points`, `ranges`, `measured`, `probes`), `declared` (`from`, `measured`,
  `nearest_point`, `in_recommended_ranges`, `probes`), `notes`, `caveat`, `points` (every grid
  point: `conditions`, `feasible`, `radius`, `dimer_max`, `dimer_pairs`, `targets`).
- `--format tsv`: one line per grid point and target (and `declared`).
- `-o DIR`: `conditions.txt`, `conditions.json`, `conditions.tsv`, `conditions_probes.tsv` (per
  probe at the recommended and the declared conditions) and `conditions.html`: the feasibility
  map (temperature x formamide, shaded by margin) and curves against temperature, one line per
  formamide value (fewest probes bound over targets, off-target ratio, largest dimer), at the
  sodium and probe concentration of the recommended point; inline SVG, no script.

The output is deterministic: the same input gives the same files whatever `-t` (tested); the
times go to standard error only.

Exit codes: 0 a recommendation; 1 no grid point meets the criteria (`W0840`); 2 usage error,
unreadable input, an invalid grid or criterion, a missing reference or index.

| Code | Meaning |
|---|---|
| `E0840` | a grid axis does not parse (not `FROM:TO:STEP`, a list or a value; step not above 0; end below start) |
| `E0841` | a grid value outside what the model accepts (temperature 0-100 C, formamide 0-100 %, sodium and probe above 0) |
| `E0842` | more than 20,000 grid points |
| `E0843` | a criterion outside (0, 100 %] (`--min-bound` outside (0, 100 %)) |
| `E0844` | `--wash` or `--declared` does not parse |
| `W0840` | no grid point meets the criteria |
| `W0841` | the declared conditions lie outside the grid |
| `W0842` | no off-target reference (or probes without a target: everything they bind counts as off-target) |
| `W0843` | the recall is truncated by the seed floor (`thermo.md` 12.4): off-target loads are lower bounds |
| `W0844` | the binding region is the whole given sequence |
| `W0845` | a sequence with letters outside `ACGT`: no values |
| `W0846` | the feasible range reaches the edge of the grid |

## 8. Worked example: human transcriptome

Reference: human transcriptome GRCh38 (Ensembl 113 cDNA + ncRNA, 410,909 records) as a native
index, gene names from the bench's `records.tsv` (`--index hs_tx.uplidx --genes records.tsv`).
Probes (the bench script `make_probes.py`, not a design of this compiler: windows of the MANE
transcript chosen as the protocols' GC and spacing filters would, evenly along it): smFISH, 48
20-mers, GC 40-60 %, 3 nt apart (`examples/smfish_stellaris.upl`); MERFISH, 92 30-mer encoding
regions, GC 43-63 %, no overlap, each with the three readouts of `examples/merfish.upl` (the
`N` primer placeholders left out, 92 nt). Default grid (30-60 C by 2, 0-50 % by 5, 390 mM, 2.6
nM: 176 points), default criteria, 4 threads, laptop.

```
uprobe-upl conditions smfish.tsv -p examples/smfish_stellaris.upl \
    --index hs_tx.uplidx --genes records.tsv -t 4 -o smfish
```

| Probe set | Recommended (margin) | Ranges through it | Declared (published) | Time |
|---|---|---|---|---|
| POLR2A smFISH, 48 x 20 nt | 40 C, 25 % (1 step) | 36-48 C at 25 %; 20-45 % at 40 C | 37 C, 10 %: fails; outside the ranges | 4.8 s (`--exact-recall` 37 s, same values) |
| POLR2A MERFISH, 92 x 30 nt (+ readouts) | 48 C, 40 % (2 steps)* | 40-60 C at 40 %; 20-50 % at 48 C | 37 C, 30 %: fails; outside the ranges | 81 s (recall 50 s, dimers of 92-nt oligos most of the rest) |
| GAPDH smFISH, 48 x 20 nt | none (`W0840`) | - | 37 C, 10 %: fails | 4.5 s |

\* MERFISH: 79 of 176 points feasible; both ranges reach the grid's edge (`W0846`: a wider
grid would move the recommendation). At the published 30 % formamide the first feasible
temperature is 46 C. smFISH: 68 of 176 points feasible.

What fails at the published conditions, and why (values at the declared point):

- **POLR2A smFISH, 37 C / 10 %:** all 48 probes bound (median 100 %), but the worst off-target
  gene (MUC6, tandem repeats: one probe binds many copies) collects 11.9 probes per molecule,
  24.8 % of the signal; and the most dimerised pair of oligos is 72 % bound (4 pairs at 1 % or
  more). Along 10 % formamide the
  off-target ratio falls from 36 % at 30 C to 15 % at 42 C and 4.8 % at 46 C, the dimer from
  99 % to 3 %, while the probes stay bound up to 50 C (96 % bound) and lose hold at 54 C (79 %).
- **POLR2A MERFISH, 37 C / 30 %:** the worst gene (LINC02078) collects 14.2 % of the signal and
  54 pairs of the 92-nt oligos dimerise at 1 % or more (largest 99.5 %); both clear at 46 C. The
  30-nt regions stay bound up to 58 C at 30 %.
- **GAPDH smFISH:** off-target ratio 52-65 % at every point: GAPDH has dozens of processed
  pseudogenes (GAPDHP1, GAPDHP65, ...) and a lncRNA that contains one (ENSG00000293174), with
  sites too close to the target for any condition to separate. `--copies 50` takes GAPDHP1 out
  (at least half of the probes within 2 unpaired bases) and leaves the others: the answer here is expression
  (unexpressed pseudogenes do not matter) or `--exempt`, not the conditions.

Reading: the model says the published conditions are permissive for these probe sets: cooler
and with less formamide than needed to keep the worst repeat-containing off-target and the
dimers down. That the published protocols work in practice is consistent with two facts the
model leaves out: off-target transcripts are counted at equal abundance (no expression
weighting), and a dimer or a few off-target probes per molecule do not make a visible spot
(no imaging model). These are exactly the uncalibrated parts (section 9). The ranges are a
starting point for a pilot (e.g. smFISH at 37-45 C, 10-30 % formamide), not a replacement for
one.

## 9. Open questions (for the user)

- **Calibration.** The four thresholds (50 % bound, 80 % of probes, 10 % off-target ratio, 10 %
  dimer) are defaults. Which measured data calibrates them (spot counts against conditions for
  known probe sets) is open; until then the output says `calibrated: false`.
- **Expression.** Off-target genes count at equal abundance. `offtarget_load` can weight by a
  sample (`expression:`); the sweep does not take a sample yet. With it, GAPDH-like cases
  (pseudogenes) would have an answer.
- **Copies.** `--copies` is off by default; the smFISH templates exempt non-coding copies
  (`copies(kmer: 30 nt, shared: 0.5)`). Whether the sweep should exempt copies by default, and
  only non-coding ones, is open.
- **What varies.** The hybridisation varies and the wash is held fixed. Sweeping the wash
  (stringency) with the hybridisation fixed is a natural second mode.
- **Margin.** The margin counts grid steps, so it depends on the step sizes chosen (2 C and 5 %
  by default, about equal in effect: 1 % formamide lowers Tm by about 0.6 C). A margin in
  physical units (C-equivalent) is an alternative.
- **Dimers of long oligos.** The dimer criterion is applied to whole oligos (readouts and
  flanks included); for MERFISH-like oligos it dominates at low temperature. Whether to apply
  it to the binding regions only is open.
