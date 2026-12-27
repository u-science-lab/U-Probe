# Measurements and select steps: catalogue

Read this when you need the exact arguments, units, defaults, cost or output columns of a
measurement function or a select step. Syntax of the surrounding declarations:
`references/upl/language.md`. `name = value` is a default, `name?` optional (feature off), all other
arguments are required. The first argument `s` is any sequence expression (`site`, `site.left`, a
part, an oligo, `rc(site)`).

## Measurements

| Function | Result | Arguments | Needs |
| --- | --- | --- | --- |
| `gc(s)` | float 0-1 | | |
| `length(s)` | nt | | |
| `base_fraction(s, bases:, positions?:)` | float 0-1 | `bases`: distinct letters of `ACGT` (`"G"`, `"GC"`); `positions`: int range, 1-based from the 5' end, negative from the 3' end (`1 .. 5`, `-5 .. -1`) | |
| `max_homopolymer(s, bases = "ACGT", positions?:)` | int | longest run of one of `bases` | |
| `max_tandem_repeat(s, unit:)` | int | most whole copies standing in a row of one motif of `unit` nt: `unit: 3 nt`, or a range `3 nt .. 4 nt` (the most over the lengths), each >= 2 nt (`E0207`). `CAGCAGCAG` is 3 for `unit: 3 nt`. Any phase; a partial copy does not count (`ACGACGAC`: 2); case ignored; a motif with `N` is none; a motif of one base repeated is not counted (`AAAAAA` is 0 for `unit: 2 nt`: use `max_homopolymer`); 1 when no motif repeats, 0 when `s` is shorter than the unit. "No 3- or 4-nt motif three times": `require r < 3` | |
| `max_window_count(s, bases:, window:, positions?:)` | int | most `bases` in any `window` (a length, `8 nt`) | |
| `matches(s, "PATTERN")` | bool | base pattern, below; use `require not m` to exclude | |
| `start(site)`, `end(site)` | nt | position of the first / last base of `site` or a site part along the target | |
| `tm(s, at:, method = primer3)` | C | `at`: a `conditions` name; `method`: `primer3` (reads sodium, magnesium, dntp, probe, formamide), `multi_padlock_design` (sodium, magnesium, probe, formamide), `merfish_design` (sodium, probe), `oligominer` (sodium, probe, formamide) | |
| `fold(s, at:)` | kcal/mol, >= 0 | minus the minimum free energy of `s` folded as RNA at the conditions' `temperature`; lower is better | RNAfold |
| `rna_dna_dg37(s)` | kcal/mol | RNA/DNA duplex energy at 37 C with `s` read as the DNA probe 5'->3'; for a sense sequence pass `rc(...)` | |
| `self_match(s)` | float | 4-mer pairs between `s` and its reverse complement; lower is better | |
| `spread(m1, m2, ...)` | type of `m1` | max - min of two or more measurements of one type (two Tm: their difference) | |
| `lookup(s, values, otherwise:)` | float | the number the map `values` gives for the sequence `s` (`{"AT": 1.0, "GC": 0.1}`), `otherwise` for any other; keys are `ACGT` sequences of one length, the exact static length of `s` (`E0895`); `otherwise` is required | |
| `NAME = EXPR` (no function) | by the units | arithmetic over measurement names: `+ - * /`, unary `-`, parentheses, numbers, quantities, `count(COND, ...)` (int: how many conditions hold); language reference, "measure expressions" | |
| `mapped_genes(s, method:, mismatches:, strand:, exempt?:, binding?:, max_gap?:, expression?:, search = exhaustive)` | int | below | transcriptome index |
| `mapped_sites(s, search = exhaustive)` | int 0-100 | genome sites of `s`, local alignment, both strands, at most 100; `search: budgeted` as for `mapped_genes` | Bowtie 2 genome index |
| `kmer_count(s, k = 35 nt, strand = both, scope?:)` | int | highest genome count among the `k`-mers of `s` (0 if shorter than `k`); `strand`: `both` \| `sense` \| `antisense`; `scope: locus` counts only the candidates' k-mers in one pass over the FASTA (no index; same counts), `genome` (default) uses the genome-wide table | Jellyfish table of that `k`, or none |

Thermodynamic measurements (nearest-neighbour model, in process, `spec/thermo.md`). `at`,
`target` and `wash` may be left out when the protocol has an `experiment` block (language
reference); `target` is also inferred from the source (mrna/cds/utr: `rna`, genome: `dna`).

| Function | Result | Arguments | Needs |
| --- | --- | --- | --- |
| `duplex_dg(s, at:, target:)` | kcal/mol | dG of probe `s` (5'->3') with its perfect target at `at` (formamide included); `target`: `rna` (RNA/DNA) \| `dna` \| `cdna` (first-strand cDNA: DNA/DNA, probe side = sense; `language.md`, experiment) | |
| `hairpin_dg(s, at:)` | kcal/mol, <= 0 | most stable DNA hairpin of `s` (0: none); no `target:` (`E0532`) | |
| `bound_fraction(s, at:, target:, wash?:)` | float 0-1 | fraction of perfect targets bound at the conditions' `probe` concentration, the hairpin of `s` competing; with `wash`, the smaller of the two fractions. `require on >= 50 %` | |
| `dimer_dg(s, with?: OLIGO, at:)` | kcal/mol, <= 0 | most stable DNA duplex of `s` with itself, or with the oligo or part `with` of the same unit | |
| `cross_dg(s, with: SEQ, at:)` | kcal/mol, <= 0 | design-level oligos only (`E0574`): for each instance, the most stable DNA duplex of its `s` with the `with` of every other instance of the level; column `NAME.partner`: which one. Undefined on a level with one instance (`W0034`) | |
| `cross_bound(s, with: SEQ, at:)` | float 0-1 | the fraction bound in that same duplex at the conditions' `probe` concentration | |
| `complex_fraction(c, without?: STRAND, at:)` | float 0-1 | `c` is a declared `complex` (`language.md`, Complexes). Of the first strand (the target when listed; after `without:` the first one left), the fraction that is in the complete complex, the other strands at the conditions' `probe` concentration. `without: target`: what holds together with no target. Uncalibrated: `W0035` on every call; a ranking value, not a yield | |
| `complex_dg(c, without?: STRAND, at:)` | kcal/mol | free energy of the complete complex from its free strands: the declared helices as `duplex_dg` scores them, plus the declared junction energy per junction. No `target:` argument (the protocol's target type) | |
| `complex_occupancy(c, at:, then?:, dilution?:)` | float 0-1 | `c` is one helix between two oligos, with or without copies (`strands: [CARRIER, NAME * n]`). The fraction of the n identical sites that are occupied, both strands finite: concentrations from `strands: {OLIGO: c}` of the conditions, `probe` for a strand without an entry. `complex_fraction` of the same complex is the occupancy to the power n (all sites of a carrier occupied). `then: [CONDITIONS, ...]` re-evaluates at each later step with the totals divided by `dilution:` and returns the lowest step. Equilibrium only: `W0038` besides `W0035`; says nothing about survival through a wash | |
| `offtarget_dg(s, at:, target:, wash?:, scope?:, exclude = own_gene, min_bound = 1 %, seed = exact, seed_floor = 12 nt)` | kcal/mol, <= 0 | lowest free energy among the off-target sites bound at `min_bound` or more; 0: none. `scope`: `transcriptome` \| `genome`; `exclude`: `own_gene` \| `none`; `seed`: `exact` \| `one_mismatch` (`seed_floor` >= 12 nt then, `E0535`) | native index |
| `offtarget_load(s, ..., expression?: SAMPLE)` | float >= 0 | summed bound fraction of those sites, weighted by the sample's expression (not with `scope: genome`, `E0533`); same arguments | native index |
| `specificity(s, ..., expression: SAMPLE)` | float 0-1 | on-target load over on- plus off-target load; no `exclude` | native index |

The three `offtarget_*` / `specificity` measurements are the thermodynamic counterpart of
`mapped_genes` (`spec/thermo.md` 12): they need the native index of their scope (`reference build --index native`, or
`native:genome`) and a
model whose thresholds are not calibrated; the methods' published rule stays `mapped_genes`
(SKILL.md rules 4-5). They count by gene: for "this molecule" use `subject_*` below.

An oligo with a `modify` is measured as unmodified DNA, except `nucleotide("LNA")`, which
`duplex_dg` / `bound_fraction` (with `target: dna` or `cdna`), `dimer_dg`, `cross_dg`,
`cross_bound` and `dimer_limit` score with LNA parameters. With a `nucleotide` or a `spacer` in
the measured sequence every other thermodynamic function of this page warns (`W0026`), and
these do for another `nucleotide` name, a `spacer`, an RNA target, or (`W0040`) a part whose
LNA positions are not determined.

A measurement on a sequence with an `N` or other ambiguity code may be undefined (empty cell); an
undefined value fails every comparison.

### Exon-exon junctions (`junction_*`)

Where the window lies relative to the junctions of the target's transcript. `s` is `site` or a
site part (`E0545`); cheap, no index; the filter runs before every alignment.

| Function | Result | Meaning |
|---|---|---|
| `junction_distance(s, absent_from?:)` | nt, >= 0 | from the boundary after the last base of `s` to the nearest junction; `0 nt`: `s` ends on a junction. Undefined (empty cell, fails every comparison) for a target without a junction that counts |
| `nearest_junction(s, absent_from?:)` | nt, >= 1 | the position of the junction that `junction_distance` measures to: the number of bases of the target before it (two junctions equally near: the 5' one). Two candidates with one value are on one junction, so it is the key of `per:` ("one probe per junction": `take_best(1, by: m ascending, per: junction)`); `end(site.up) - junction` is the signed offset of the boundary. Undefined as `junction_distance` |
| `junction_overhang(s, absent_from?:)` | nt, >= 0 | the junction inside `s` that leaves the most on both sides: its shorter side; `0 nt`: no junction inside `s` |

```upl
site = windows(mrna(), length: 40 nt, parts: [up 20 nt, down 20 nt])
measure to_junction = junction_distance(site.up, absent_from: sibling_targets())
measure across = junction_overhang(site)
require to_junction == 0 nt     // nick on a junction the other isoform target does not have
require across >= 10 nt         // (another design) spans a junction, 10 nt on each side
require across == 0 nt          // (another design) within one exon
```

`absent_from` (optional; without it every junction counts): `sibling_targets()` (the other
`transcript` targets of the same gene), `sibling_transcripts()` (every other annotated transcript
of the gene), `transcript("ENST...", of: GENE)`, or a list. Junctions those transcripts also have
do not count; the same junction = the same donor and acceptor coordinates, so the two junctions
around an included exon and the one that skips it are three different junctions. Names nothing
for any target: `E0552`.

Needs one spliced transcript per target: `transcript` targets, or `gene` targets with
`transcripts: mane | canonical | [ids]` and source `mrna` or `cds` (`E0546`, `E0547`; several
tagged transcripts: `E0613`). A reference registered from a transcriptome FASTA has no introns:
`E0614`. A target with one exon, or with no junction left by `absent_from`, is reported (`W0606`)
and passes no `require` on `junction_distance`. The lock file lists the junctions used
(`reference.junctions`).

Minimum intron length: a gap between two exons shorter than `min_intron` (default 20 nt) is not
a junction. Annotations hold such gaps for frameshifts and sequence corrections (Ensembl 113:
79 below 20 nt, e.g. OAZ3, FOXO6), and a "junction probe" there would be designed against a
sequence the RNA does not have. A run that meets one prints `W0607` once, with the target, the
position and the coordinates, and records it in the lock (`reference.excluded_gaps`). The
windows are not changed: windows across the gap are still cut (from the annotated sequence,
without the gap bases) and now count as lying inside one exon; to drop them, use the position
from the warning: `require end(site) <= 260 nt or start(site) > 260 nt`. Another value is
stated on the reference: `reference hg38(min_intron: 30 nt)`; `1 nt` counts every gap.

### Against a named sequence or transcript (`subject_*`)

"Must not bind the other isoform / this family member / this vector" and "must also bind X".
The off-target measurements cannot say this: they search the whole reference and count by gene.
No index is needed.

| Function | Result | Meaning |
| --- | --- | --- |
| `subject_mismatches(s, on:, target?:)` | int >= 0 | fewest mismatches of the oligo on a subject, ungapped; the length of `s` when the target has no subject. No placement overhangs: a 20-nt probe that pairs with a 21-nt relative over 19 nt (2 mismatches) with its last base beyond the relative's end scores 14, not 2, while `subject_dg` gives about -17 kcal/mol; for subjects about as long as the oligo, require on `subject_dg` / `subject_bound` as well |
| `subject_dg(s, on:, at:, target?:)` | kcal/mol, <= 0 | most stable duplex of the oligo anywhere on a subject (mismatches and loops included); 0: none |
| `subject_bound(s, on:, at:, target?:, wash?:)` | float 0-1 | bound fraction at that site, the hairpin of `s` competing; the model of `offtarget_*` |

`s` is the oligo as synthesised (the probe, an arm, `rc(site)`), never the site: `site` against
an RNA is `E0550` with the fix `rc(site)`. Under `target cdna` the oligo is the sense sequence
and a subject read from a target or the reference is its first-strand cDNA (the reverse
complement, one DNA strand): there `rc(site)` is the `E0550` mistake. `on:` is required: one subject or a list, the
strongest binding over the list is the value.

| Subject | What the oligo is measured against |
| --- | --- |
| `rna("ACGT...")`, `rna(TABLE.column)` | that RNA, as written 5'->3' (DNA letters) |
| `dna(SEQ)` | that single DNA strand, as written |
| `dsdna(SEQ)` | both strands of that DNA |
| `target(NAME)` | the sequence of another target of the protocol (a transcript target: its full spliced transcript) |
| `transcript("ENST...", of: GENE)` | a transcript of the annotation that is not a target (needs `reference`; wrong id or gene: `E0620`, `E0621`) |
| `sibling_targets()` | the other `transcript` targets of the same gene |
| `sibling_transcripts()` | every other annotated transcript of the target's gene |

`SEQ` is a literal or a `seq` / `seq[n]` table column (one value per target; `""` = no subject),
never a candidate's sequence, not one element of a list column (`TABLE.column[2]`: give it a
`seq` column of its own) and not a design-level oligo (write the literal, or build the oligo from
a `seq` column and name the column; all `E0551`); a bare string in `on:` is `E0200`. Subjects read from a
target or the reference follow `target:` (`rna`: as written; `dna`: both strands; `cdna`: the reverse complement, one DNA strand), taken from the
`experiment` block or the source. A target is never its own subject, so
`on: [target(A), target(B)]` measures each against the other.

```upl
measure leak = subject_bound(probe, on: sibling_targets())
measure near = subject_mismatches(rc(site), on: rna(relatives.avoid))
require leak <= 5 %      // does not bind the other isoform
require near >= 3
```

One number is one oligo on one site: the two arms of a padlock are measured one at a time, and
neither ligation nor a ligase's mismatch discrimination is modelled. Say so when reporting it.

### `mapped_genes`

Counts the distinct genes with a site in the transcriptome, the target's own gene included: `1`
means no other gene, so the specificity requirement is `require m <= 1`.

| Argument | Values | Meaning |
| --- | --- | --- |
| `method` | `end_to_end` \| `local` | `end_to_end`: every site within `mismatches` substitutions, no indels, exhaustive (Bowtie 1, or the in-process index with `--backend native`). `local`: Bowtie 2 local alignment, heuristic, at most 100 hits; cannot align sequences below 22 nt (`W0007`) and misses sites up to 30 nt |
| `mismatches` | int 0-3 | required with `end_to_end`, forbidden with `local` (`E0502`) |
| `strand` | `sense` \| `antisense` \| `both` | orientation of the sites counted, relative to `s`: `sense` when `s` is `site` or a site part (the probe is its reverse complement), `antisense` when `s` is the probe sequence itself. `both` on a sense sequence also counts transcripts the probe cannot bind (`W0008`) |
| `exempt?` | `copies(kmer = 30 nt, shared = 0.5)` | a gene with a transcript holding at least `shared` of the target's distinct `kmer`-mers (12-32 nt) is not counted unless it is protein-coding or the annotation gives it no biotype; listed in `.copies`. The share is over all windows of the target (UTRs included with `mrna()`): a pseudogene that copies only the CDS of a long mRNA stays below 0.5 and is counted; the run says so (`W0756`) |
| `binding?` | list of 2 or more site parts | units of several oligos: `s` must be `site`; each entry is a site part or a `+` of adjacent parts in order (`[site.arm5 + site.arm3, site.primer]`). Each entry is searched on its own; a gene counts when every entry has a site on one of its transcripts. Needs `end_to_end` |
| `max_gap?` | length | with `binding`: the sites must also lie on one strand, not overlapping, within this distance |
| `expression?` | a `sample` name | off-target genes below the sample's thresholds are not counted; listed in `.unexpressed` |
| `search` | `exhaustive` (default) \| `budgeted` | `local` only (`E0528` otherwise). `budgeted` bounds the work per sequence like Bowtie 2: about 6 times faster on a genome, but may miss sites in repeats (`W0019`); keep the default when every off-target site must count |

Detail columns in the table (output only, not usable in `require`): `<m>.off_targets`
(`GENE:mismatches, ...`), `<m>.copies`, `<m>.unexpressed`, `<m>.hit_transcripts` (sample of level
`transcripts`); `mapped_sites`: `<m>.sites`.

With a `sample`: a gene counts when its value is at least `min_value` and, with
`min_fraction_of_target`, at least that fraction of the target's value; a gene missing from the
table counts under `absent: count` (warning `off_target_genes_not_in_expression_table`) and is
skipped under `absent: ignore`; `targets_not_in_expression_table` means the fraction rule did not
apply to those targets.

### Base patterns (`matches`)

A small language of its own, not regular expressions: bases and IUPAC codes (`S` = G or C, `W` = A
or T, `N` = any of ACGT), repetition `x{n}`, `x{n,}`, `x{n,m}`, groups `( )`, alternatives `|`, and
`^` / `$` at the ends of a branch. Examples: `"A{5}|T{5}|C{5}|G{5}"` (a run of five), `"G{4}"`,
`"^S{2}"` (starts with two G/C), `"CCAN{6}TGG"`, `"^N{1,}$"` (only definite bases: `require m`).
No `[ACG]`, `.`, `*`, `+` or back-references (`E0510`).

## Select steps

Steps run top to bottom, each per target unless stated. Stage names are those of `summary.json`.

| Step | Arguments | Effect | Stage name |
| --- | --- | --- | --- |
| `spacing(gap, prefer?: m)`, `spacing(overlap: o, prefer?: m)` | `gap` or `overlap` (one of the two): length >= 0 nt; `prefer`: numeric measurement, lowest wins | visits candidates by start along the target and keeps one when it starts more than `gap` after the end of the last kept one (first fit from the 5' end); `overlap: o` lets kept windows share up to `o` nt (U-Probe's negative `location_interval`). Among candidates of one start: lowest `prefer`, else the shortest. Identical sequences of a target are one oligo, kept once | `Remove overlap` |
| `take_evenly(count?, per_target?: {GENE: n}, per?: KEY)` | int >= 1; at least one of the two; `per`: a discrete measurement | keeps that many units at evenly spaced ranks along the target (first and last kept); fewer candidates: all kept, target status `partial`. With `per: KEY`: that many of every set of the target's units with one value of `KEY` (below) | `Equal spacing` |
| `take_uniform(count?, per_target?:, by: {m: weight}, seed: n, normalize = minmax, iterations = 1000)` | weights >= 0, one > 0; `normalize`: `minmax` \| `zscore` \| `none` | keeps the units whose weighted measurements are least dispersed; replaces `take_evenly` | `Homogeneity` |
| `take_best(count?, per_target?: {GENE: n}, by: m ascending, per?: KEY)` or `by: [m ascending, n descending]` | int >= 1, at least one of the two; `by`: sort keys on numeric measurements, required; `per`: a discrete measurement | per target (with `per: KEY`: per target and value of `KEY`, below), keeps the `count` best units by the keys (undefined values last); ties go to the 5'-most unit (start, then candidate number), never to table order. Filters only: the kept units stay in the order they had. Fewer candidates: all kept, target status `partial`. Lower-is-better key sorted `descending`: `W0005` | `take_best` |
| `pool_limit(m, ..., max_per_gene: n, rank?: [m ascending, n descending])` | `mapped_genes` measurements | visits the units of each target from best to worst (`rank`, else the current order) and drops a unit when one of its off-target genes is already hit by `max_per_gene` kept units. No effect next to `require m <= 1` (`W0006`) | `Off-target pool limit` |
| `cross_hybridization(oligos: [a, b], identity = 80 %, coverage = 0 %, min_length = 10 nt, strategy = by_degree, search = seeded, allow = [])` | `oligos`: oligos or parts; `strategy`: `by_degree` \| `by_larger_region`; `search`: `seeded` (blastn-short as in U-Probe 0.7.0, so it runs blastn, every back end) \| `exhaustive` (in process, no blastn, finds more conflicts, so removes more units); `allow`: `[within_unit(a, b), across_pool(a, b)]` | whole set: aligns the listed sequences against each other's reverse complements (blastn) and removes units until no pair meets all three minima, except inside an allowed pair | `Cross-hybridization` |
| `dimer_limit(oligos?: [a, b], at?:, wash?:, max_bound = 1 %, strategy = by_degree, allow = [])` | `oligos`, `at`, `wash`: from `experiment` when left out; `max_bound`: float above 0, at most 1; `strategy`, `allow` as `cross_hybridization` | whole set: for every pair of listed sequences (each with itself too) the most stable DNA/DNA duplex; a pair whose bound fraction is at least `max_bound` at `at` (and, with `wash`, also at the wash) conflicts; removes units as `cross_hybridization`. Pairs evaluated in parallel (`--threads`); the report gives `pairs_evaluated` and `seconds` | `dimer_limit` |
| `offtarget_pool(m, max_probes = 2.0, min_value?: x, rank?: [m ascending])` | `m`: an `offtarget_load` or `specificity` measurement; `min_value` needs `expression:` on `m` (`E0534`) | whole set: visits the units as `pool_limit` and drops one that would raise the summed bound fraction of the kept units on one off-target transcript above `max_probes`; report: `optimizer.offtarget_pool` of `summary.json` | |
| `avoid_clusters(m, on_target: {"chr:s-e": ["chr:s-e"]}, density = 0.0001, upstream = 1_000_000 nt, downstream = 1_000_000 nt, overlap_target = true)` | `m`: a `mapped_sites` measurement or a list of them | removes units whose off-target genome hits cluster with other units' hits; `genome` source only; adds columns `on_target`, `off_target`, `target_ratio` | |
| `order(m ascending, n descending, ...)` | sort keys | stable sort of the whole table (all targets together) | `Sort` |
| `isoform_coverage(min_probes = 1)` | int >= 1 | evaluation only, removes nothing: per target, the share of annotated isoforms bound by at least `min_probes` final units; must be last; gene targets | |
| `PLUGIN.step(...)` | as declared in `extern` | returns a subset of the candidates | `plugin.function` |

`per: KEY` (`take_best`, `take_evenly`): the step is applied to each group of a target's units
that have one value of the measurement `KEY`; units with an undefined `KEY` are one group. `KEY`
must be discrete (`E0507`): an int, a bool, or a whole-nt position or length (`start`, `end`,
`length`, `junction_distance`, `junction_overhang`, `nearest_junction`, and `+ - *`, `abs`, `min`,
`max` over them, whole numbers and whole-valued table columns); not index-dependent (`E0506`).
The count is per group, the number of groups is whatever the candidates give, so the target has
no requested number (never `partial` by this step) and `distinct` has no bound from it (`E0576`).
A group with no candidate left after `require` is not seen: nothing reports a junction without a
probe.

With `relax`, only `spacing`, `take_evenly`, `take_best`, `order` and `isoform_coverage` are
allowed (`take_best` in a level keeps the earlier units and fills with the best new ones).

Usual order: `spacing`, then `pool_limit` and `cross_hybridization` if used, then `take_evenly`,
`take_uniform` or `take_best` (one of them), then `order`, then `isoform_coverage`. `take_evenly` before or without `spacing`
picks evenly spaced ranks of overlapping windows.

## What each search needs at run time

| Measurement or step | Index (`reference build --index`) | Program | With `--backend native` |
| --- | --- | --- | --- |
| `mapped_genes(method: end_to_end)` | `bowtie` (transcriptome) | bowtie | index `native`, no program |
| `mapped_genes(method: local)` | `bowtie2` (transcriptome) | bowtie2 | index `native`, exhaustive local alignment: Bowtie 2's hits and more |
| `mapped_sites` | `bowtie2-genome` | bowtie2 | genome index `native`, exhaustive local alignment: Bowtie 2's hits and more |
| `kmer_count`, `scope: genome` | `jellyfish:K` (one per `k`; `:stranded` for `sense`/`antisense`) | jellyfish | one pass over the FASTA, no index |
| `kmer_count`, `scope: locus` | none | jellyfish 2 | none |
| `fold` | none | RNAfold | in process, same energies |
| `cross_hybridization` | none | blastn | still blastn (`W0751`); in process only with `search: exhaustive` |
| `duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg`, `dimer_limit` | none | none (in process) | same |
| `offtarget_dg`, `offtarget_load`, `specificity`, `offtarget_pool` | `native` (transcriptome) or `native:genome` (`scope: genome`) | none (in process) | required |
| `junction_distance`, `junction_overhang` | none (the GTF of a genome reference) | none (in process) | same |
| `subject_mismatches`, `subject_dg`, `subject_bound` | none (the GTF for `transcript(...)`, `sibling_transcripts()`) | none (in process) | same |

`uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.upl` builds exactly the
indexes the protocol's measurements search.
