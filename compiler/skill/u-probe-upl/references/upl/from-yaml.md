# Coming from protocol YAML

Read this when you know the U-Probe protocol YAML (`uprobe run`), or were handed a `.yaml`
protocol and want it in UPL. Nobody has to translate: `uprobe-upl check|explain|plan|run` read a
YAML protocol directly, with the same checks, and `run protocol.yaml` writes the table of `uprobe
run`.

## Translate with the tool

```bash
uprobe-upl migrate protocol.yaml -o protocol.upl      # the report goes to standard error
uprobe-upl check protocol.upl
```

- The report ends with `exact` when the UPL means what the YAML does; notes (`M....`) say what
  was written out, renamed or dropped without effect; a warning marks something that needs review
  (next to a `// TODO(migrate): ...` comment); an error means no UPL was written.
- `migrate` keeps citations as header comments and `meta.parameter_sources` as `from "..."`
  (long ones are cut with `[...]`), and writes the whole `meta` block, free-form notes included
  (`limitations`, `replace`, `hybridization`, `tm_window`), as a `// meta (...):` comment block
  at the top of the file. The templates of this skill place those notes by hand, next to the
  values they explain.
- `uprobe-upl run protocol.yaml --profile upl` and `uprobe-upl run protocol.upl` write the same
  table.

## Key by key

| YAML | UPL |
| --- | --- |
| `name`, `description` | `protocol NAME "description"` |
| `genome: hg38` | `reference hg38` |
| `targets: [GAPDH]` / `[chr19:1-500]` / `{name: ACGT}` | `targets { gene GAPDH }` / `region "chr19:1-500"` / `sequence name = "ACGT"` |
| `encoding.<target>.<key>` | a column of a `table`; the target binds its row with `with TABLE ROW`; in expressions `TABLE.key` |
| `extracts.target_region` with `source: mRNA\|CDS\|UTR\|genome`, `transcripts`, `length`, `step` | `site = windows(mrna(transcripts: mane), length: 20 nt, step: 1 nt)`; `cds(...)`, `utr(...)`, `genome(masked: drop, mask: "f.bed")`; `source: exon` is `cds`; only literal targets: `literal()` |
| `length: [18, 22]` | `length: 18 nt .. 22 nt` |
| `layout` (template + part lengths) | `parts: [left 25 nt, gap 2 nt, right 25 nt]` |
| `target_region`, `target_parts['p']` | `site`, `site.p` |
| `probes.<name>` with `template: "{a}CC{b}"` and `parts` | `part <probe>_a = ...`, `oligo name = <probe>_a + "CC" + <probe>_b`, `emit name` |
| `x[a:b]`, `x[-n:]`, `x[::-1]`, `x[i]` | `x[a+1 .. b]`, `x[-n .. -1]`, `reverse(x)`, `x[i+1 .. i+1]` (1-based, inclusive) |
| `probe_index` (0, 1, ...) | `index` (1, 2, ...) |
| `encoding[target]['k'][(probe_index + c) % n]` | `cycle(TABLE.k, index + c)`; a constant element `['k'][2]` is `TABLE.k[3]` |
| `modifications` | `modify OLIGO(five_prime: phosphate, ...)` |
| `barcode_generation` | `table NAME = orthogonal(count: 8, length: 20 nt, ...) as readout` (written by `migrate`; a standalone block becomes a `library`) |
| `hybridization: {temperature_c, na_mM, mg_mM, dntp_mM, probe_nM, formamide_pct}` | `conditions hyb(temperature: 37 C, sodium: 390 mM, magnesium: 0 mM, dntp: 0 mM, probe: 2.6 nM, formamide: 10 %)` |
| an attribute's own `hybridization:` override | a second `conditions`, named in `at:` |
| `gene_expression` (`table`, `gene_column` / `transcript_column`, `value_column`, `level: gene\|transcript`) | `sample cells(file: ..., ids: ["col"], value: "col", level: genes \| transcripts, min_value: ..., min_fraction_of_target: ..., absent: ...)` and `expression: cells` on each `mapped_genes` |
| attribute `type: gc_content`, `annealing_temperature` (`tm_method`), `fold_score`, `length`, `self_match`, `mapped_sites`, `kmer_count` (`kmer_len`, `locus_only: true`) | `measure NAME = gc(s)`, `tm(s, at:, method:)`, `fold(s, at:)`, `length(s)`, `self_match(s)`, `mapped_sites(s)`, `kmer_count(s, k: 18 nt, scope: locus)` |
| `type: mapped_genes`, `aligner: bowtie`, `max_mismatches: 2`, `strand`, `exempt_copies: {kmer, min_shared}`, `oligos:` | `mapped_genes(s, method: end_to_end, mismatches: 2, strand: sense, exempt: copies(kmer: 30 nt, shared: 0.5), binding: [site.a, site.b])`; `aligner: bowtie2` is `method: local` |
| `type: difference`, the automatic `tm_diff` | `spread(m1, m2)`, declared explicitly |
| `type: sequence_pattern` / `exclude_patterns` | `measure m = matches(s, "A{5}\|T{5}")` + `require not m` (base patterns, not regular expressions) |
| `target_start` / `target_end` in a filter | `measure pos = start(site)` / `end(site)`, then `require pos ...` |
| `post_process.filters.<f>.condition: "a >= 0.4 & a <= 0.6"` | `require a in 0.40 .. 0.60` (units on quantities: `tm >= 37 C`) |
| `remove_overlap: {location_interval: 3, prefer: m}` | `spacing(3 nt, prefer: m)` |
| `equal_space: {number_desired: 48}` | `take_evenly(48)` |
| `homogeneity` (`random_seed`) | `take_uniform(n, by: {m: 1.0}, seed: 1)` |
| `off_target_pool: {attribute, max_probes_per_gene}` | `pool_limit(m, max_per_gene: 2)` |
| `cross_hybridization`, `isoform_coverage`, `avoid_otp` | `cross_hybridization(oligos: [...])`, `isoform_coverage(min_probes: 1)`, `avoid_clusters(m, on_target: {...})` |
| `sorts: {is_ascending: [m], is_descending: [n]}` | `order(m ascending, n descending)` |
| `summary: {report_name: rna_report, attributes: [...]}` | `summary(columns: [...], report: rna)` |
| `meta.parameter_sources`, comments | `from "..."`, `//` comments |
| `threads`, `size`, `aligner` program names, `align_index` | not in the language: back ends are chosen at run time (`--backend`, `-t`) |

## YAML spelling in a `.upl` file

`check` names each habit and shows the UPL form (`E0041`-`E0045`): no colon after a
declaration keyword (`reference hg38`, not `reference: hg38`); targets are `gene NAME` inside
`targets { }`, not `- NAME` lines; comments start with `//`, not `#`; names are not quoted
(`temperature: 37 C`); booleans are `true` / `false`; a step in `select { }` is a call and is
left out to switch it off (no `step: true`). A YAML section key (`name:`, `genome:`,
`extracts:`, `probes:`, `attributes:`, `post_process:`) is answered with the declaration that
replaces it.

## What behaves differently

- **Order of steps.** YAML runs its post-processing steps in a fixed order whatever the file
  says; `select { }` runs top to bottom as written. Write `spacing` before `take_evenly`.
- **No generated defaults.** An empty `attributes` or `post_process` makes `uprobe` generate
  permissive measurements and filters; a UPL protocol has exactly what it declares (`migrate`
  writes the generated block out).
- **No legacy PCR defaults.** `conditions` has no default `temperature`, `sodium`, `probe`
  (YAML: 37 C, 50 mM, 50 nM) and `dntp` defaults to 0 (YAML: 0.6 mM): write the experiment's values.
- **cDNA targets are UPL only.** YAML has `target_type: rna | dna`; `target_type: cdna` is
  refused (`M0002`). `migrate` never writes `target cdna`, and it does not judge a padlock with
  sense arms (its `experiment` hybridises `probes`, and without a named oligo `W0023` only reports a
  set of oligos that each hold one sense copy of the window, not the two arms of a padlock). For a cDNA
  design add `target cdna` and `hybridize OLIGO at hyb` to the translated `experiment` block (or
  write the block) by hand, as `templates/padlock_iss.upl` has it.
- **Explicit strand and sample.** `mapped_genes` has no default `strand` (YAML: `both`); a
  `sample` applies only to the measurements that name it (YAML: to every `mapped_genes`).
- **Names and columns.** `probe.part` is the flat name `probe_part`; the table has `site`,
  `start`, `end`, `index` (from 1) instead of `target_region`, `target_start`, `target_end`,
  `probe_index` (from 0), detail columns `<m>.off_targets` instead of `<m>_off_targets`, and no
  `probe_id`, `tm_diff`; `oligo_sites` is `sites` (`references/upl/results.md`).
  `scripts/check_probes.py` reads both tables.
- **Files.** `<name>_probes.tsv` without a time stamp, `summary.json`, `<name>.lock.json`
  (`<name>_design_oligos.tsv` when the protocol declares design-level oligos, `timings.json` with
  `--timings`); a
  YAML run also writes `<name>.xlsx`, the HTML report and with `--raw` `<name>_raw.xlsx`, as
  `uprobe run`. The UPL profile writes no raw table (`execution.steps` of `summary.json` says
  which requirement removed how many) and the workbook and report only with `--report`.
- **Indexes.** A UPL run builds a missing index only with `--build-missing`; build ahead with
  `uprobe-upl reference build` (was `uprobe build-index`).
- **Checks.** `uprobe-upl check` replaces `uprobe validate`; it needs no genome and reports every
  static error with a code. Targets are checked against the annotation at the start of `run`
  (was `validate --check-targets`).
- A negative `location_interval: -N` (overlapping probes) is `spacing(overlap: N nt)`.
- **Not translated by `migrate`:** `%` with a modulus other than the list length (`M0025`; by hand
  with `mod`: `l[probe_index % 2]` is `cycle(TABLE.l, mod(index + 1, 2) + 1)`); per-attribute
  summary statistics (UPL has one `stats` list; `migrate` warns when the lists differ).
- **Only in UPL:** per-target parameters from table columns, `relax`, `import`, `extern`;
  conditionals, `mod`, `repeat`, `join`, templates and libraries; `transcript` targets and the
  `junction_*` and `subject_*` measurements; design-level oligos (`oligo NAME per design | per
  row of TABLE | per target`) and `accept reference_hits`; `target cdna`; codebooks and `imaging`
  (`references/upl/language.md`).
