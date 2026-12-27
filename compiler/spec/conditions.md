# Condition recommendation (`uprobe-upl conditions`)

Sweeps hybridisation conditions (temperature, formamide, Na+, probe concentration) over a probe
set or a design, measures on-target binding against off-target and dimer load at every grid
point with the executor's own measurements, and recommends the conditions with the widest
margin, with curves. **Model-based**: it narrows the range for a pilot experiment and does not
replace one; the thresholds are defaults that no data has calibrated yet (section 5), and every
output says so.

```
uprobe-upl conditions PROBES [-p PROTOCOL] [-r REFERENCE | --index FILE.uplidx [--genes TSV]]
                      [--sweep hyb|wash]
                      [--temperature 30:60:2] [--formamide 0:50:5] [--sodium MM] [--probe-conc NM]
                      [--magnesium MM] [--wash "FIELDS" | --no-wash] [--declared "FIELDS"]
                      [--sample NAME|FILE [--sample-value COL] | --no-sample]
                      [--on-bound 50] [--on-fraction 80] [--max-off-ratio 10] [--max-dimer 10]
                      [--min-bound 1] [--copies PCT] [--exempt GENE ...]
                      [--dimers binding|whole|none] [--no-dimers]
                      [--seed exact|one_mismatch] [--seed-floor 12] [--exact-recall]
                      [--target-type rna|dna] [--binding-column C] [--target GENE ...]
                      [-g genomes.yaml] [-o OUTDIR] [--format text|json|tsv] [-t N]
                      [--seq-column C] [--name-column C] [--target-column C] [--as COLUMN]
                      [--build-missing] [--cache-dir DIR]
```

Code: `upl-exec::conditions` (grid, sweep, weights, objective; `recall_grid`, `recall_wash`),
`upl-exec::offtarget::recall_sets` (the shared recall), `upl-exec::align::Expression` (the
sample), `uprobe-cli::conditions` (input, reference, sample, output). Percentages on the command
line are in % (`--on-bound 50` is a bound fraction of 0.5).

Design-level oligos of the protocol (`upl.md` 21) take no part in the sweep: their dimers
and hairpins are not swept, and the command says so (`W0032`). The complex measurements of
the protocol (`complex_fraction`, `complex_dg`; `upl.md` 23) are not swept either, and the
command says so (`W0037`): the recommendation is from the two-strand quantities alone.
`strands:` of a `conditions` declaration (a concentration per strand, `upl.md` 23.5) is
read by the complex measurements only: the command ignores it and says so (`W0039`), and
the sweep varies `probe`. The sweep has no LNA terms (`upl.md` 7.2, `thermo.md` 18.6: its
off-target recall bound holds for DNA-scored energies): for a protocol that reads an oligo
with `nucleotide("LNA")` every oligo is scored as unmodified DNA and the command says so
(`W0026`); the recommendation is that of the unmodified oligos.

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
| first-strand cDNA | a protocol whose `experiment` states `target cdna`, or with a measurement that writes `target: cdna` (`upl.md` 18.1), is refused (exit 2, "not yet supported for cDNA targets"), whatever `--target-type` says: the sweep places probes on transcripts as RNA or on a genome as double-stranded DNA, and would report RNA numbers for probes that bind the other strand as DNA. `run` models cDNA in its thermodynamic measurements | - |
| declared hybridisation conditions | `--declared`; the `at` of a thermodynamic measurement or `dimer_limit`; the `conditions` declaration named `hyb` (or the only one) | none |
| wash | `--wash`; the `wash` of a thermodynamic measurement; `--no-wash` ignores it | none |
| sodium, probe-concentration axes | `--sodium`, `--probe-conc`; the declared conditions' value (with `--sweep wash`: sodium the wash's, else the hybridisation's; probe the hybridisation's) | 390 mM, 2.6 nM |
| expression sample (3.1) | `--sample NAME` (a `sample` declaration of the protocol) or `--sample FILE`; the `expression:` sample of the first thermodynamic measurement that has one; else the protocol's only `sample` declaration; `--no-sample` ignores it | none: equal abundance |

The names of `hybridize` in the `experiment` block are not read: the sweep takes the
conditions from the calls (which have `at:` from the block when they leave it out) and the
binding region from the construction of the oligos (section 1), so a block that names one
oligo, several (`hybridize odd, even at hyb`) or `probes` gives the same sweep (`upl.md` 18).

`FIELDS` is the field list of a UPL `conditions` declaration
(`temperature: 42 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %`; `temperature` and
`sodium` required). A declaration without `probe` takes the first value of the probe axis.
RNA and DNA parameter sets are those of `thermo.md` 2 (RNA/DNA Banerjee 2020 S3, DNA/DNA
SantaLucia & Hicks 2004); `--target-type` switches between them.

## 3. Measurements per grid point

The grid is every combination of the axis values. An axis is `FROM:TO:STEP` (both ends
included when a whole number of steps apart), a list `A,B,C`, or one value, in C, %, mM, nM; at
most 20,000 points. Mg2+ (`--magnesium`) and dNTP are fixed. By default the grid is the
hybridisation and the wash, when declared, is fixed (the wash rule of `thermo.md` 11: bound =
min(theta at the hybridisation, theta at the wash)); `--sweep wash` turns the roles round (3.2).

Per probe, at each point (no second implementation: the executor's functions are called):

| Value | Definition |
|---|---|
| `on` | `bound_fraction(binding)` (`thermo.md` 11, `upl_exec::thermo::occupancy`): the perfect duplex of the binding region with its target, the binding region's DNA hairpin as competitor, probe in excess at the point's concentration; with the wash rule |
| `off_load` | `offtarget_load(binding)` (`thermo.md` 13): the off-target sites bound at `--min-bound` (1 %) or more, summed per transcript, the largest transcript per gene, summed over genes (`align::recall::gene_terms`); on a genome the sum of theta |
| `off_max` | the largest theta of one off-target site |
| `dimer_max` | the largest bound fraction of the most stable DNA/DNA duplex of the probe's binding region with any binding region of the set, itself included (the pairs of `dimer_limit`, `thermo.md` 11, at the point's probe concentration, with the wash rule); `--dimers whole` pairs the whole oligos instead (readouts and flanks included), `--dimers none` (or `--no-dimers`) measures none. The binding region is the one of section 1, the same strand the on- and off-target values use |
| `hairpin_dg` | `hairpin_dg(oligo)` at the point's temperature and salt |

Per target (the probes stating it), and for the set:

| Value | Definition |
|---|---|
| `on_median` | median of `on` |
| `on_fraction` | share of the target's probes with `on >= --on-bound` (50 %) |
| `signal` | sum of `on`: expected probes bound per target molecule |
| `off_load` | the load of the target's probes as one pool: their off-target sites summed per transcript, largest transcript per gene, summed over genes; expected probes bound to off-target molecules (with a sample: per target molecule, 3.1) |
| `off_worst`, `off_worst_gene`, `off_worst_copy` | the largest per-gene term of `off_load`: expected probes on one molecule of the worst off-target gene (with a sample: on its molecules per target molecule); whether that gene is a copy of the target |
| `off_ratio` | `off_worst / signal`: the criterion's |
| `off_ratio_copies`, `off_ratio_no_copies`, `off_worst_gene_no_copies` | the ratio with the copies of the target counted and without them, and the worst gene that is not a copy; one of the two is `off_ratio` |
| `dimer_max`, `dimer_pairs` (set) | the largest dimer bound fraction of any pair; the pairs at 1 % or more |

The per-probe `off_load` is `offtarget_load(binding)` at equal abundance (the design's
measurement without `expression:`) whatever the sample; the sample weights the per-target
values.

Own and off-target sites are split as in `offtarget_load`: a site on a transcript of the
target's gene keys is the target's own (transcriptome); on a genome the first perfect
full-length site is. A target of the table that is a `transcript` target of the
protocol (`upl.md` 5.1) counts as its stated gene, for its own sites and for its abundance in
the sample; without `--protocol` such a name is not a gene of the annotation and the target
has no own site. `--exempt GENE ...` (a trailing `*` matches a prefix) does not count the
named genes, in any value.

**Copies.** The copies of a target are the off-target genes on which at least 50 % of its
probes (`--copies PCT`: PCT %) have a site with at most 2 unpaired probe bases (`mapped_genes(
mismatches: 2)` of the smFISH templates): processed pseudogenes, haplotype copies, transcripts
that contain the target (transcriptome only). They are always detected and listed (`copies`),
the worst gene is marked when it is one, and every target's off-target ratio is reported with
and without them; by default the criterion **counts them** (a pseudogene that is transcribed
lights up as the target does); `--copies PCT` leaves them out of the criterion and of the
per-probe loads (state it when reporting). When no grid
point meets the criteria with the copies counted and some would without, the note `W0849`
says so: the copies decide, and the answer is expression (3.1), `--copies` or `--exempt`, not
the conditions.

### 3.1 Expression weighting

Without a sample every off-target gene counts as abundant as the target (the output says so:
`abundance: no sample`). With a sample (`--sample`, or the protocol's, section 2), the per-gene
terms are weighted by abundance relative to the target:

- gene-level sample: term(g) = (x_g / x_T) * max over transcripts t of g of (sum of theta on
  t);
- transcript-level sample: term(g) = sum over transcripts t of g of (x_t / x_T) * (sum of
  theta on t);

with x the sample's value (TPM or any linear abundance) and x_T the target's: its gene keys'
values, or the sum of the values of their transcripts. `off_worst` is then the expected number
of probes on molecules of gene g **per target molecule**, and `off_ratio` = term(g) / signal is
the share of the cell's probe signal on gene g relative to the target's (a gene ten times as
abundant with a tenth of the probes per molecule weighs as much as the target). For one probe,
x_T times the target's weighted `off_load` is `offtarget_load(binding, expression: SAMPLE)`
(`recall.rs`, tested on `tests/refs/offt` with a gene- and a transcript-level sample).

The table is read as the protocol's `sample` is (`upl_exec::align::Expression`: TSV/CSV, gzip,
version-stripped Ensembl ids, a listed identifier at its highest value). `--sample FILE`
detects the columns: per transcript with a `transcript_id`, `Name` or `transcript` column, else
per gene by every `gene_id`, `gene_symbol`, `gene_name`, `gene` column (else the first); the
value `--sample-value`, else `tpm`, `TPM`, `value`. `min_value` and `min_fraction_of_target`
are not applied: a low value is a small weight.

Missing values, explicitly:

- an off-target gene (or transcript) the sample does not list counts as not expressed (weight
  0, as `offtarget_load` does); the off-target genes of a target absent from the sample are
  counted and named in the note `W0847`;
- a value 0 is weight 0;
- a target the sample does not list, or lists at 0: its off-targets keep equal abundance
  (weight 1) and `W0848` says so (a relative abundance is undefined; the per-molecule
  criterion is the conservative one);
- a sample that cannot be read, or `--sample` naming neither a protocol sample nor a file:
  `E0845` (exit 2); with a genome reference (DNA target) a sample is refused (`E0845`, as
  `E0533` for the measurements).

### 3.2 Wash sweep

`--sweep wash` varies the wash with the hybridisation fixed at the declared conditions
(`--declared` or the protocol's; required, else `E0846`); the axes `--temperature`,
`--formamide`, `--sodium` are the wash's, and `--wash` (or the protocol's wash) is the
declared point on the curves. The probe concentration is the hybridisation's, one value
(several: `E0846`). Bound is still min(theta at the hybridisation, theta at the wash) for
every value (on-target, off-target sites, dimers), so a wash can only strip: feasibility asks
which washes keep 80 % of the probes at 50 % while stripping the off-targets and dimers that
the fixed hybridisation lets bind, and the margin is the distance (section 5) to the nearest
wash that fails. If the hybridisation itself does not bind the probes, no wash is feasible.

The off-target recall of a wash sweep is exact: one recall per probe at the fixed
hybridisation's own threshold and envelope (as `offtarget_load` at those conditions), every
site scored at each wash temperature and Na+ (`recall_wash`); a site counts only when bound at
both, so no site is missed. At the design's wash the values equal the design's
`bound_fraction` and `offtarget_load` (tested).

## 4. One recall for the whole grid

At each grid point and at the fixed stage, on-target DNA duplexes and DNA probe
dimers use Owczarzy when Mg2+ is positive. They use SantaLucia without Mg2+ or
when the protocol specifies `salt_model santalucia`. RNA/DNA and hairpins retain
SantaLucia. The JSON field `salt_model` reports the grid and fixed-stage models.
Off-target recall always uses SantaLucia for ranking and scoring (`off_target` in
the JSON). This preserves the section 12.2 guarantee of `thermo.md`. In Mg buffers
the off-target loads can be underestimated relative to direct DNA binding because
the off-target model ignores Mg (`thermo.md` 12.3, 14.3).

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

**The shared recall stays the default** (decided): it is complete in the sense above, its
values at grid points can only be lower than the per-point ones by the "nearby sites" limit,
and on the worked example it gave the same values as `--exact-recall` at every point. The text
output states it on the `off-targets:` line and the JSON in `recall.shared`; use
`--exact-recall` when a grid point's values must equal `offtarget_load` at those conditions.
The wash sweep (3.2) does not share: its one recall is exact.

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

and for the set `dimer_max <= --max-dimer` (10 %; `--dimers none` drops it).

**Scales.** The axes are compared in **C-equivalents**: how far a change moves the on-target
midpoint (theta = 0.5) of the model. Measured with the model (RNA/DNA and DNA/DNA, four 20- and
30-mers, midpoints 46-77 C at 10 %, 390 mM, 2.6 nM): +10 % formamide lowers it by 2.2-4.9 C
(0.22-0.49 C per %), Na+ tenfold lower by 9-15 C, probe tenfold higher raises it by 2-4 C. The
scales are rounded to a 20-mer's (`Axis::scale`):

| Axis | Distance measured in | C-equivalents per unit |
|---|---|---|
| temperature | C | 1 |
| formamide | % (v/v) | 0.4 |
| Na+ | tenfold (log10 of mM) | 11 |
| probe concentration | tenfold (log10 of nM) | 3 |

Concentrations are logarithmic because their effect is (RT ln), so a margin on them is a fold
factor: "x/1.9 Na+" means from the value divided by 1.9 to the value times 1.9. The
conventional 0.6-0.7 C per % formamide (McConaughy 1969, long DNA) is larger than this model's
term for oligos; the scale is the model's, since feasibility is the model's.

The **margin** of a feasible point is the distance, in C-equivalents and in the maximum norm
over the axes, to the nearest infeasible grid cell or to the grid's edge. A value's cell
reaches halfway to its neighbours (the boundary between a feasible and an infeasible value is
estimated at the midpoint); beyond the grid nothing is known, so the edge itself is the limit
on an axis with several values and a point on the edge has margin 0. It is reported in each
axis' units (`margin 3 C-equivalents (+/-3 C, +/-7.5 % formamide)`), with the **room** along
each axis alone (the same distance with the other axes held). A grid with no varying axis gives
0. Margins carry the grid's **resolution**: half the widest step of a varying axis in
C-equivalents (2 C and 5 % by default: 1), the uncertainty of where a boundary falls.

The **recommended** point: among the feasible points whose margin is within the resolution of
the largest, the one nearest the declared conditions (Euclidean distance in C-equivalents: the
least change from the protocol), else, without declared conditions or equally near, the one
nearest the centroid of those points (the middle of the widest region), then the first in grid
order (temperature fastest, then formamide, sodium, probe). Taking the points within the
resolution, not only the exact largest, is what makes the choice independent of the step sizes:
the feasible region is typically a band along a temperature/formamide diagonal (more formamide,
lower temperature), whose middle line has near-equal margins everywhere, and the exact largest
would follow grid rounding along it. Tested (`refining_the_grid_keeps_the_recommendation`): on
a box, a diagonal band and a region open to the grid's edge, with and without declared
conditions, refining 2 C / 5 % to 1 / 2.5, 0.5 / 1 and 0.25 / 0.5 keeps the recommendation at
the coarse grid point nearest the fine one or a neighbour, and the margin within one coarse
step; on the worked example 2 C / 5 % gives 40 C, 25 % (margin 3) and 1 C / 2.5 % gives 41 C,
27.5 % (margin 3.5).

Its **ranges** are, per axis with several values, the contiguous feasible run through it with
the other axes at their recommended values; a range that reaches the grid's edge is noted
(`W0846`: widen the grid).

The defaults are uncalibrated (`criteria.calibrated: false` in the JSON). They are chosen to be
interpretable: 50 % bound is the two-state midpoint; 80 % of the probes is the usual "most
probes bind"; 10 % of the signal on one off-target gene is a dim spot next to a bright one; 10 %
dimer is a tenth of one probe's copies tied up. With a sample the 10 % off-target ratio reads
"one gene holds at most a tenth of the probe signal the target holds" (3.1). Calibrating them,
and the scales above, on measured probe sets is open (section 9: the planned back-test).

## 6. The declared conditions on the curves

The declared conditions are measured as an extra point (recalled at their own threshold), and
reported with their values, whether they meet the criteria, whether every value lies inside the
recommended ranges (`in_recommended_ranges`), and the nearest grid point. On the curves they are
a dashed vertical line (temperature) and a cross on the feasibility map. Outside the grid:
`W0841`. In a wash sweep (3.2) the declared point is the declared wash (`--wash` or the
protocol's), with the hybridisation fixed; without one there is none.

## 7. Output

- standard output, `--format text` (default): the input, grid, the stage that varies and the
  fixed one, the off-target reference and how it was recalled, the abundance (the sample and
  each target's value, or `no sample: every off-target gene counts as abundant as the
  target`), the copies (counted or not), criteria; the recommended point with its margin in
  each axis' units, the room per axis, the ranges and per-target values (the worst gene marked
  `[copy]`, the ratios with and without copies when they differ); the declared conditions; the
  notes; the margin rule; the caveat.
- `--format json`: one object, `conditions_version: 2`: `probes_file`, `protocol`, `reference`,
  `target_type`, `probes`, `targets`, `copies`, `copies_counted`, `stage` (`hybridisation` |
  `wash`), `sample` (described, or null), `abundance` (per target its value, null when not
  listed), `grid`, `fixed` (the fixed stage's conditions: the wash, or with `--sweep wash` the
  hybridisation), `criteria` (with `calibrated: false`, `exempt`, `copies`, `dimers`:
  `binding` | `whole` | `none`), `recall` (with `shared`), `recommended` (`conditions`,
  `point`, `radius` in C-equivalents, `margin` and `room` per varying axis in its units (C, %,
  fold), `margin_scale`, `feasible_points`, `feasible_points_no_copies`, `ranges`, `measured`,
  `probes`), `declared` (`from`, `measured`, `nearest_point`, `in_recommended_ranges`,
  `probes`), `notes`, `caveat`, `points` (every grid point: `conditions`, `feasible`,
  `feasible_no_copies`, `radius`, `dimer_max`, `dimer_pairs`, `targets` with the values of
  section 3). Version 1 had `wash` for `fixed` and the radius in grid steps.
- `--format tsv`: one line per grid point and target (and `declared`), with `off_worst_copy`,
  `off_ratio_copies`, `off_ratio_no_copies`, `feasible_no_copies` and the radius in
  C-equivalents. The `fails` column lists failed criteria separated by commas in order:
  `on` (too few probes bound), `off` (excess off-target load), `dimer` (the set exceeds
  `--max-dimer`). A dimer failure appears on every target row at that point.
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
| `E0845` | the expression sample cannot be used: not a protocol sample nor a file, unreadable, no value column; with a genome reference |
| `E0846` | `--sweep wash` without hybridisation conditions to hold fixed, or with several probe concentrations |
| `W0840` | no grid point meets the criteria |
| `W0841` | the declared conditions lie outside the grid |
| `W0842` | no off-target reference (or probes without a target: everything they bind counts as off-target) |
| `W0843` | the recall is truncated by the seed floor (`thermo.md` 12.4): off-target loads are lower bounds |
| `W0844` | the binding region is the whole given sequence |
| `W0845` | a sequence with letters outside `ACGT`: no values |
| `W0846` | the feasible range reaches the edge of the grid |
| `W0847` | off-target genes of a target absent from the sample: counted as not expressed (named, up to five) |
| `W0848` | a target the sample does not list or lists at 0: its off-target genes count at equal abundance |
| `W0849` | no grid point meets the criteria with the copies of a target counted, some would without |

## 8. Worked example: human transcriptome

Reference: human transcriptome GRCh38 (Ensembl 113 cDNA + ncRNA, 410,909 records) as a native
index, gene names from the bench's `records.tsv` (`--index hs_tx.uplidx --genes records.tsv`).
Probes (the bench script `make_probes.py`, not a design of this compiler: windows of the MANE
transcript chosen as the protocols' GC and spacing filters would, evenly along it): smFISH, 48
20-mers, GC 40-60 %, 3 nt apart (`examples/smfish_stellaris.upl`); MERFISH, 92 30-mer encoding
regions, GC 43-63 %, no overlap, each with the three readouts of `examples/merfish.upl` (the
`N` primer placeholders left out, 92 nt). Default grid (30-60 C by 2, 0-50 % by 5, 390 mM, 2.6
nM: 176 points), default criteria, 4 threads, laptop. Sample (3.1): HeLa S3 transcript TPM
(Ensembl 113 salmon quantification of the bench, the table of `thermo.md` 12.8, 410,909
transcripts), `--sample human_hela_s3_ens113_salmon.transcripts.tsv.gz`.

```
uprobe-upl conditions smfish.tsv -p examples/smfish_stellaris.upl \
    --index hs_tx.uplidx --genes records.tsv -t 4 -o smfish [--sample hela.transcripts.tsv.gz]
```

Recommended point (margin) and the feasible points of 176; the ranges through it; then the
declared (published) conditions. "Before": the first version (margin in grid steps, dimers of
whole oligos, no sample); "now": the defaults of this specification (margin in C-equivalents,
resolution 1, dimers of binding regions); "HeLa": now with the sample.

| Probe set | Before | Now, no sample | Now, HeLa sample |
|---|---|---|---|
| POLR2A smFISH, 48 x 20 nt | 40 C, 25 % (1 step); 68 feasible; 36-48 C, 20-45 % | 40 C, 25 % (3 C-eq: +/-3 C, +/-7.5 %); 68; 36-48 C, 20-45 % | 40 C, 45 % (1 C-eq); 2; 40 C, 45 % only |
| declared 37 C, 10 % | fails: off 24.8 % (MUC6), dimer 72 % | same (the oligo is the binding region) | fails: off 307 % (RPL10A) |
| POLR2A MERFISH, 92 x 30 nt (+ readouts) | 48 C, 40 % (2 steps); 79; 40-60 C, 20-50 % (edges) | 48 C, 40 % (4 C-eq: +/-4 C, +/-10 %; largest 5); 99; 32-60 C, 20-50 % (edges) | 52 C, 50 % (0, at the edge); 14; 52-56 C, 50 % |
| declared 37 C, 30 % | fails: off 14.2 % (LINC02078), dimer 99.5 % (54 pairs) | fails: off 14.2 %; dimer 3.3 % (3 pairs) | fails: off 410 % (GAPDH) |
| GAPDH smFISH, 48 x 20 nt | none (`W0840`) | none; copy GAPDHP1 listed, ratio 65 % with it, 61.5 % without | 40 C, 20 % (3 C-eq); 67; 34-48 C, 15-35 % |
| declared 37 C, 10 % | fails: off 65 % | fails: off 65 % (GAPDHP1 [copy]), dimer 31.5 % | fails: dimer 31.5 % only (off 1.1 %, RPS10) |
| Time | 4.8 s / 81 s / 4.5 s | 5.6 s / 62 s / 5.1 s | 5.0 s / 62 s / 5.6 s |

MERFISH with `--dimers whole` (the old criterion) gives back 79 feasible points and the same
recommendation (106 s on a loaded laptop): the dimers of the 92-nt oligos are what made 37-38
C infeasible before; between the 30-nt binding regions they stay at 3 % at the published
conditions.

**Step sizes** (section 5). POLR2A smFISH at 1 C / 2.5 % (651 points, 9.8 s): 41 C, 27.5 %,
margin 3.5 C-eq, ranges 34-47 C, 15-45 %; at 2 C / 5 %: 40 C, 25 %, margin 3. The feasible
region is a band along the diagonal (more formamide, lower temperature: 30-40 C at 45 %, 50-58
C at 0 %) of near-equal margin along its middle; taking only the exact largest margin, the
choice moved along the band with the step (42 C, 30 % at 2 C / 5 % against 38 C, 35 % at 1 C /
2.5 %), which is why the rule works within the resolution.

**Wash sweep** (3.2), POLR2A smFISH, hybridisation fixed at the published 37 C / 10 %, 390
mM: varying wash temperature and formamide (390 mM), the recommended wash is 40 C, 30 %
(3 C-eq, 68 feasible; the same band as the hybridisation sweep: the wash rule takes the
minimum, so a wash at a feasible hybridisation strips what the permissive hybridisation
bound); at 10 % formamide varying the wash's Na+ (15-390 mM), 42 C, 75 mM (2.2 C-eq: +/-2.2
C, x/1.58 Na+; 38-46 C, 30-150 mM; 26 s, 96 temperature/Na+ keys).

What fails at the published conditions, and why (values at the declared point, no sample):

- **POLR2A smFISH, 37 C / 10 %:** all 48 probes bound (median 100 %), but the worst off-target
  gene (MUC6, tandem repeats: one probe binds many copies) collects 11.9 probes per molecule,
  24.8 % of the signal; and the most dimerised pair of oligos is 72 % bound (4 pairs at 1 % or
  more). Along 10 % formamide the
  off-target ratio falls from 36 % at 30 C to 15 % at 42 C and 4.8 % at 46 C, the dimer from
  99 % to 3 %, while the probes stay bound up to 50 C (96 % bound) and lose hold at 54 C (79 %).
- **POLR2A MERFISH, 37 C / 30 %:** the worst gene (LINC02078) collects 14.2 % of the signal;
  between whole 92-nt oligos 54 pairs dimerise at 1 % or more (largest 99.5 %), between the
  30-nt binding regions 3 (3.3 %). The 30-nt regions stay bound up to 58 C at 30 %.
- **GAPDH smFISH:** off-target ratio 52-65 % at every point: GAPDH has dozens of processed
  pseudogenes (GAPDHP1, GAPDHP65, ...) and a lncRNA that contains one (ENSG00000293174), with
  sites too close to the target for any condition to separate. Only GAPDHP1 is a copy by the
  50 % rule (marked `[copy]`); without it the worst is ENSG00000293174 at 61.5 %, so no point is
  feasible either way (no `W0849`). With HeLa expression the pseudogenes weigh nothing (not
  expressed against 4,747 TPM of GAPDH): 67 points are feasible, and the published conditions
  fail only on a dimer (31.5 %).

**With expression** the criterion changes meaning (3.1): the share of the cell's probe signal
on one gene relative to the target. For a highly expressed target (GAPDH, 4,747 TPM)
off-target genes shrink; for a weakly expressed one (POLR2A, 12.3 TPM) highly expressed genes
with weak sites dominate: RPL10A and GAPDH (hundreds of times POLR2A's abundance) collect 3-4
times the target's signal at the published conditions, and only the most stringent corner of
the grid is feasible (smFISH 2 points, MERFISH 14, at its edge). This is the model's version of
the known difficulty of low-abundance targets (`thermo.md` 12.8: `specificity` keeps 14 of
TP53's 1,519 candidates); whether such diffuse background prevents spot calling is the
imaging question the model leaves out.

Reading: the model says the published conditions are permissive for these probe sets: cooler
and with less formamide than needed to keep the worst repeat-containing off-target (and, for
smFISH, the dimers) down. That the published protocols work in practice is consistent with
what the model leaves out: a dimer or a few off-target probes per molecule do not make a
visible spot, and diffuse off-target signal spread over an abundant transcript is background,
not spots (no imaging model). These are the uncalibrated parts (section 9). The ranges are a
starting point for a pilot (e.g. smFISH at 36-48 C, 20-45 % formamide), not a replacement for
one.

## 9. Decisions and what remains open

Resolved (2026-12, the user's decisions):

- **Expression.** Weighted by abundance relative to the target when a sample is given (`--sample`
  or the protocol's), equal abundance without one, and the output says which (3.1).
- **Copies.** Not left out by default: detected, listed, marked and reported with and without
  (`off_ratio_copies`, `off_ratio_no_copies`); the criterion counts them unless `--copies` or
  `--exempt` (section 3; `W0849` when they alone decide).
- **What varies.** The hybridisation by default; `--sweep wash` varies the wash with the
  hybridisation fixed (3.2).
- **Margin.** In physical units, per axis, from documented scales (C-equivalents); the
  recommendation is chosen within the grid's resolution, independent of the step sizes
  (section 5, tested).
- **Dimers.** Between binding regions by default; `--dimers whole` for whole oligos.
- **Recall.** The shared recall stays the default, stated in the output (section 4).

Open:

- **Calibration** (deferred until lab data). The four thresholds (50 % bound, 80 % of probes,
  10 % off-target ratio, 10 % dimer) and the scales of section 5 are model defaults; every
  output says `calibrated: false`. The planned back-test: take probe sets that were run in the
  lab at known conditions, some that worked and some that failed, run `conditions` on each
  with the conditions used as `--declared` (and the cells' expression as `--sample`), and ask
  whether "meets the criteria at the conditions used" separates the worked from the failed;
  then choose the thresholds (per criterion, by ROC over the four values at the declared
  point: `on_fraction`, `off_ratio` with and without copies, `dimer_max`) that separate them
  best, and check them on held-out sets. Ten or more sets per outcome are the minimum to say
  anything; sets that worked under several conditions, or a titration of temperature or
  formamide with one set, are worth most (they place the boundary, not only a side of it).
  Data needed, one row per experiment (TSV):

  | Column | Content |
  |---|---|
  | `probe_set` | file of the probes (FASTA or TSV with name, target, sequence; the binding region when the oligo has flanks) |
  | `protocol` | optional: the UPL protocol that designed it |
  | `target` | gene(s) |
  | `species`, `reference` | e.g. human, GRCh38 Ensembl 113 |
  | `temperature_c`, `formamide_pct`, `sodium_mm`, `probe_nm_per_oligo` | hybridisation |
  | `wash_temperature_c`, `wash_formamide_pct`, `wash_sodium_mm` | wash, if any |
  | `cells`, `expression` | the cell type and a TPM table of it (or its source) |
  | `outcome` | `worked` / `failed`, and if measured: spots per cell, signal-to-background, fraction of spots in a second colour or after RNase (off-target), the imaging setup |
  | `notes` | what failed (no spots, background, nuclear haze, ...) |

- **Imaging model.** A dimer or a few off-target probes per molecule do not make a visible spot
  (section 8); without a model of detection the ratios are relative, not a prediction of
  image quality. Calibration (above) is the way to bound it empirically.
