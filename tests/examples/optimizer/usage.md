# Optimizer smoke test

From the U-Probe checkout, with U-Probe and BLASTN on PATH, run:

```sh
uprobe validate -p tests/examples/optimizer/protocol.yaml -g tests/examples/optimizer/genomes.yaml --check-targets
uprobe run -p tests/examples/optimizer/protocol.yaml -g tests/examples/optimizer/genomes.yaml -o results/optimizer-smoke -t 1 --json
```

The synthetic reference designs from the MANE-tagged transcripts. Coverage evaluates both transcripts of Toy and the Filtered transcript, which has zero passing probes. See `results/optimizer-smoke/summary.json`.

Configure steps under `post_process`. An empty section disables an optimizer. Use `enabled: true` to request defaults and `enabled: false` to disable a populated section.

- `cross_hybridization` accepts `oligos`, `aligner: blastn`, `perc_identity`, `coverage`, `min_alignment_length`, `strategy` and `allowed_interactions`. Reverse-strand alignments must satisfy all three thresholds. Coverage is the larger percentage of the two aligned sequences spanned by the match. Minimum alignment length is at least four bases. The strategies are `remove_by_degree` and `remove_by_larger_region`. Exemptions list two named probe parts under `parts` and use `scope: unit` or `scope: pool`.
- `homogeneity` accepts `number_desired`, a mapping of numerical `properties` to weights, `normalization` (`minmax`, `zscore`, or `none`), `n_iterations` and `random_seed`. Set a target override as `Toy: {number_desired: 2}` within the section. Choose either Homogeneity or Equal spacing.
- `isoform_coverage` accepts `min_probes_per_isoform`. Evaluation uses the reference FASTA and GTF for the final probe set. Reference gaps in the transcript catalog produce an `insufficient_data` result for the affected target.
