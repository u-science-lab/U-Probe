# Probe-set optimization

Read this when a method or user asks to screen a pool for complementarity, select probes with
similar properties, or assess which isoforms the final set can bind. For arguments and software
defaults see `references/upl/catalogue.md`. Defaults are not biological cutoffs.

## Probe-set optimization principles

- Keep the method's hard constraints. A Tm window tests each candidate, whereas a narrow spread
  describes a set. A set can have zero spread and every probe outside the required window.
  Retain the `require`s, minimum gap and specificity checks. Report shortages before changing a design.
- Count one unit per target and distinct tuple of sequences in the emitted `oligo`s.
  One smFISH oligo is a unit, as are a MiP-seq padlock and its primer together. Repeated sites
  do not add units. Screening just one part still removes the whole unit on rejection.
- Write only the steps needed. Cross-hybridization prunes the pool before per-target selection.
  Choose `take_evenly` for positional spread or `take_uniform` for property spread, never both.
  Both pool pruning and `take_uniform` require fixed sequences: an oligo or measurement that
  depends on `index` (the rotating `cycle(...)` readouts of the MERFISH and seqFISH+ templates)
  cannot be read before selection (`E0506`); name the fixed parts instead.
  The tie-break in core rule 2 is a design preference. The `isoform_coverage` step only
  evaluates the final set and never ranks, filters or breaks ties.

## Cross-hybridization

Screen oligos present together for unintended pairing. Keep genomic or transcript off-target
searches and single-oligo folding checks separate. For seqFISH+, [Eng et al. 2019, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6544023/)
screened probes against probes by BLAST and removed hits of at least 17 nt from the larger
probe set. That length and removal preference are method-specific. U-Probe implements the
following screen:

- `blastn` on PATH runs `blastn-short` on the selected sequences against themselves. Include
  whole oligos to check flanks and junctions. Selecting named parts alone misses hits extending
  outside those parts. A reverse-strand local alignment must meet **all three** minima for
  percent identity, alignment length (including gaps) and coverage. Coverage is
  `100 × max(query span / query length, subject span / subject length)`. A 10-base span on
  both a 20-mer and a 50-mer gives 50%. Raising a minimum flags fewer alignments.
- Within a unit, hits on the same physical oligo are ignored. A conflict between different
  oligos of one unit eliminates it first. Exempt intended pairing only if both aligned spans
  lie wholly inside the specified parts. Use `within_unit(a, b)` for cognate partners and `across_pool(a, b)` only if
  pairing across units is also intended.
- Each remaining conflicting unit pair forms one edge. `strategy: by_degree` repeatedly drops
  the unit with most current neighbours. To spare scarce targets, `strategy: by_larger_region`
  prioritizes targets with more remaining units, then degree. Both drop the later input unit
  on a tie. Check per-target losses. Neither strategy guarantees a quota or maximum yield.
  Zero residual conflicts means none detected under the chosen rules. BLASTN needs a four-base
  seed and can miss duplexes. The screen does not predict duplex Tm; the thermodynamic screen is
  `dimer_limit(oligos: [...], at:, max_bound = 1 %)`, which removes units whose DNA/DNA duplex is
  bound at the stated conditions (and still at the wash). Both steps read emitted oligos and parts,
  not design-level oligos: measure a probe against a reagent with `dimer_dg(probe, with: REAGENT)`.

## Property homogeneity

Use when a target has more passing units than requested and similar properties matter more
than uniform placement. The [Oligo Designer Toolsuite tutorial](https://oligo-designer-toolsuite.readthedocs.io/en/latest/_getting_started/_tutorials/5-oligoset-generation.html)
also describes selection by property homogeneity. U-Probe uses the following objective and search:

- For each target choose up to N distinct units (the count of `take_uniform`). Without a count all survive.
  Minimize `loss = sum_j (w_j / sum(w)) × Var_selected(z_j)` using population variance.
  Scale each property on that target's **input** pool. `normalize: minmax` uses (x − min)/range,
  `zscore` uses (x − mean)/population SD, and constant columns contribute zero.
  Use `none` only when raw squared units and weights give the intended trade-off.
- For similar binding Tm under one stringency use the binding Tm measurement alone. Adding GC can
  count related variation twice. For multiple properties, explain the relative cost of their
  scaled variances from the experimental priorities. Ask if the trade-off is unclear.
- One positive weight gives an exact minimum over fixed-size windows sorted by that property.
  Multiple positive weights start with a random subset and exchange one unit at a time to reduce
  loss, up to `iterations` (zero leaves the random subset unchanged). A fixed seed helps
  reproduce a run on the same input. The result may be a local minimum. Compare input and
  selected means, ranges and SDs in original units.
  Low loss alone says nothing about the desired mean, placement or yield (one unit gives zero).

## Isoform coverage

For annotated RNA targets, check how broadly a final set binds even when designed on one
reference transcript. [Eng et al. 2017](https://doi.org/10.1038/nmeth.4500) identified regions
shared across spliced isoforms **before** design. U-Probe's evaluation cannot enforce that choice;
a `require` on `subject_bound` or `subject_mismatches` against a named transcript can (one
measurement per transcript: over a list the strongest binding counts;
`references/concepts/targets-and-isoforms.md`).

- For `cds`, `mrna` or `utr` designs, evaluate the full spliced sequences of all
  annotated transcripts of the target from the reference FASTA and GTF. Each distinct unit
  counts once per matching transcript. Each oligo must have an identifiable binding segment
  from `rc(site)` or `rc(site.NAME)` (sense arms on cDNA have none: `W0021`, `E0538` with a
  `transcript` target; use `subject_*` there). Match the whole window or all required
  arms exactly in target order. Internal unbound spacers fix distance only. Unbound terminal
  bases do not constrain a match.
- For counts c over N transcripts, coverage is `count(c >= 1) / N` and effective coverage is
  `count(c >= k) / N`. Set k (`min_probes`) to a justified minimum unit count.
  The default of one tests presence only. The report field `min_probes_per_isoform` is the **observed**
  minimum. Inspect individual counts including zeros. Neither fraction weights expression or
  predicts detection efficiency.
- Genome and direct sequence targets are `not_applicable`. An incomplete catalog or unresolved
  binding geometry can give `insufficient_data`. Neither status is zero coverage.
