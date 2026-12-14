# U-Probe 0.7.0 protocol YAML -> UPL

Every key and option the 0.7.0 protocol accepts (`uprobe/core/validate.py`), with its UPL
construct (`upl.md`). `uprobe migrate` implements this table. "-" in the UPL column means the key
has no counterpart; the reason is in section 2.

## 1. Key mapping

### Top level

| YAML | UPL |
|---|---|
| `name` | `protocol NAME` |
| `description` | the string after `protocol NAME` |
| `genome` | `reference NAME` |
| `targets` | `targets { ... }` |
| `extracts.target_region` | `site = windows(...)` |
| `encoding` | `table` declarations + `with TABLE ROW` on targets |
| `probes` | `part`, `oligo`, `emit` |
| `attributes` | `measure` |
| `post_process` | `require`, `select { ... }` |
| `summary` | `summary(...)` |
| `hybridization` | `conditions NAME(...)` |
| `gene_expression` | `sample NAME(...)` |
| `meta.citations` | comments at the top of the file |
| `meta.parameter_sources` | `from "..."` on the value; comments for explanations |
| `meta.*` (other), `species`, `probe_type`, `probe_name`, `probetype` | - (comments; the HTTP task API is a non-goal) |
| `barcode_generation` | - (non-goal of the first version) |

### targets

| YAML | UPL |
|---|---|
| `- GAPDH` (RNA sources) | `gene GAPDH`; `gene "HLA-A"` when the name is not an identifier |
| `- chr19:1-500` (source `genome`) | `region "chr19:1-500"` |
| `- name: ACGT...` or mapping form `{name: ACGT}` | `sequence name = "ACGT..."` |

### extracts.target_region

| YAML | UPL |
|---|---|
| `source: genome` | `windows(genome(masked: ...), ...)` |
| `source: mRNA` / `CDS` / `UTR` | `mrna(transcripts: ...)` / `cds(...)` / `utr(...)` |
| `source: exon` | `cds(...)` (same windows in 0.7.0) |
| only literal targets, any source | `literal()` |
| `transcripts: all \| canonical \| mane \| [ids]` | `transcripts: all \| canonical \| mane \| ["id", ...]`; the default `all` is written out |
| `length: N` / `[min, max]` | `length: N nt` / `length: MIN nt .. MAX nt` |
| `step` | `step: N nt`; the default 1 is written out |
| `overlap` (legacy) | `step: (length - overlap) nt` |
| `masked: keep \| drop` | `genome(masked: keep \| drop)`; the default `keep` is written out |
| `mask: file` | `genome(masked: drop, mask: "file")` |
| `layout.template` + `layout.parts.<p>.length` | `parts: [p LENGTH, q MIN .. MAX, ...]` in template order |

### encoding

| YAML | UPL |
|---|---|
| `encoding.<target>.<key>: SEQ` | column `key: seq` of a table; cell of the row the target binds |
| `encoding.<target>.<key>: [SEQ, ...]` | column `key: seq[n]` |
| integer or float values | column `key: int` / `float` |
| `encoding: {}` or `<target>: {}` | no table |
| `encoding[target]['k']` in an expression | `TABLE.k` |
| `encoding[target]['k'][i]` | `TABLE.k[i]` (0-based, as in YAML) |

`migrate` writes one table named `encoding` with one row per target; hand-written files may
share rows between targets (`hcr_v3.upl`).

### probes and expressions

| YAML | UPL |
|---|---|
| `probes.<name>` (top level) | `oligo name = ...` and `name` in `emit` |
| `template: "{a}CC{b}"` | `a + "CC" + b` |
| `parts.<p>.expr` | `part <probe>_<p> = ...` (inline when nothing else reads it) |
| `parts.<p>.template` + `parts` (nested) | a `part` whose expression is the `+` of its parts |
| `template: "ACGT"`, `parts: {}` | the literal `"ACGT"` |
| `parts.<p>.length` (declared length) | - (lengths are computed statically) |
| `probes.<name>.modifications.5prime` / `3prime` | `modify name(five_prime: ..., three_prime: ...)` |
| `modifications.internal: [{type, after_base}]` | `internal: [disulfide(after: N), phosphorothioate(after: N)]` |
| `{type: fluorophore, name: X}` | `fluorophore("X")` |
| `target_region` | `site` |
| `target_parts['p']` | `site.p` |
| `probe.part`, `probe:part`, `probe.part.sub` | the part's name, `probe_part`, `probe_part_sub` |
| `probe_index` | `index` |
| `target` (the target's name) | - (used only as the `encoding` key) |
| `rc(x)` | `rc(x)` |
| `x[a:b]` | `x[a+1 .. b]` |
| `x[-n:]` | `x[-n .. -1]` |
| `x[:n]`, `x[a:]` | `x[1 .. n]`, `x[a+1 .. -1]` |
| `x[i]` on a sequence | `x[i+1 .. i+1]` |
| `x[::-1]` | `reverse(x)` |
| `a + b` | `a + b` |
| `a % n` | `a mod n` |
| `-a` | `-a` |
| `'ACGT'` | `"ACGT"` |

### attributes

`target:` becomes the first argument (`target_region` -> `site`, `target_parts.p` -> `site.p`,
`probe.part` -> the part, `probe` -> the oligo).

| YAML `type` and options | UPL |
|---|---|
| `gc_content` | `gc(s)` |
| `length` | `length(s)` |
| `base_fraction`, `bases`, `positions: [a, b]` | `base_fraction(s, bases: "A", positions: a .. b)` |
| `max_homopolymer`, `bases`, `positions` | `max_homopolymer(s, bases: "ACGT", positions: a .. b)`; the default `bases` is written out |
| `max_window_count`, `bases`, `window`, `positions` | `max_window_count(s, bases: "C", window: 6 nt, positions: 1 .. 12)` |
| `annealing_temperature` | `tm(s, at: COND, method: primer3)` |
| `tm_method` | `method: primer3 \| multi_padlock_design \| merfish_design \| oligominer` |
| `hybridization:` override on an attribute | a second `conditions` holding the merged fields, named in `at:` |
| `fold_score` | `fold(s, at: COND)` |
| `rna_dna_dg37`, `sequence: probe` | `rna_dna_dg37(s)` |
| `rna_dna_dg37`, `sequence: target` | `rna_dna_dg37(rc(s))` |
| `self_match` | `self_match(s)` |
| `mapped_genes`, `aligner: bowtie`, `max_mismatches: N` | `mapped_genes(s, method: end_to_end, mismatches: N, ...)`; the default 2 is written out |
| `mapped_genes`, `aligner: bowtie2` | `mapped_genes(s, method: local, ...)` |
| `n_mapped_genes` (alias) | `mapped_genes` |
| `strand` | `strand: sense \| antisense \| both`; the default `both` is written out |
| `exempt_copies: {kmer, min_shared}` / `true` | `exempt: copies(kmer: 30 nt, shared: 0.5)` |
| `oligos: [left, [a, b]]` | `binding: [site.left, site.a + site.b]` |
| `max_gap: N` | `max_gap: N nt` |
| (protocol has `gene_expression`) | `expression: SAMPLE` on every `mapped_genes` |
| `mapped_sites`, `aligner: bowtie2` | `mapped_sites(s)`; value = `<attr>_num`, detail `.sites` = `<attr>` |
| `kmer_count`, `aligner: jellyfish`, `kmer_len`, `strand` | `kmer_count(s, k: 35 nt, strand: both)`; defaults written out |
| `difference`, `of: [a, b]` | `spread(a, b)` |
| `aligner` (program name), `threads`, `size`, `locus_only` | - (back-end and run settings) |
| `blocks` | - |
| columns `<attr>_off_targets`, `_copies`, `_unexpressed`, `_hit_transcripts` | detail columns `.off_targets`, `.copies`, `.unexpressed`, `.hit_transcripts` |
| column `tm_diff` (automatic) | `spread(tm_a, tm_b, ...)`, declared when wanted |
| columns `target_start`, `target_end` | `start(site)`, `end(site)` |

### hybridization

| YAML | UPL (`conditions`) |
|---|---|
| `temperature_c` | `temperature: N C` |
| `na_mM` | `sodium: N mM` |
| `mg_mM` | `magnesium: N mM` |
| `dntp_mM` | `dntp: N mM` |
| `probe_nM` | `probe: N nM` |
| `formamide_pct` | `formamide: N %` |
| unset field | written out with the 0.7.0 legacy value (50 mM, 0 mM, 0.6 mM, 50 nM, 0 %, 37 C) when a measurement reads it |

### gene_expression

| YAML | UPL (`sample`) |
|---|---|
| `table` | `file: "path"` |
| `level: gene \| transcript` | `level: genes \| transcripts` |
| `gene_column` (name or list), `transcript_column` | `ids: ["col", ...]` |
| `value_column` | `value: "col"` |
| `min_value` | `min_value: N` |
| `min_fraction_of_target` | `min_fraction_of_target: N` |
| `absent: count \| ignore` | `absent: count \| ignore`; the default `count` is written out |

### post_process

`migrate` writes the steps in the 0.7.0 `STEP_ORDER`: requirements, then `avoid_clusters`,
`spacing`, `pool_limit`, `cross_hybridization`, `take_evenly`, `take_uniform`, `order`,
`isoform_coverage`. With `off_target_pool` and `sorts` together it also writes the `order` step
before `pool_limit`, because 0.7.0 ranks the pool by the sort keys.

| YAML | UPL |
|---|---|
| `filters.<f>.condition: "a >= 1 & a <= 2"` | `require a in 1 .. 2` (or `require a >= 1 and a <= 2`), with units |
| `condition: [c1, c2]` | one `require` per condition |
| `filters.<f>` with `type: sequence_pattern`, `target`, `exclude_patterns: [p, q]` | `measure f = matches(s, "p\|q")` and `require not f` |
| `<attr>_num == 1` (mapped_sites) | `require attr == 1` |
| `avoid_otp.<target>.target_regions` | `avoid_clusters(m, on_target: {"target": ["chr:s-e"]}, ...)` |
| `avoid_otp.<target>.density_thresh` | `density: 0.0001` |
| `avoid_otp.<target>.search_range: [-a, b]` | `upstream: a nt, downstream: b nt` |
| `avoid_otp.<target>.avoid_target_overlap` | `overlap_target: true \| false` |
| `avoid_otp` with settings that differ between targets | one `avoid_clusters` step per group of targets |
| `remove_overlap.location_interval` | `spacing(N nt)` |
| `remove_overlap.prefer` | `spacing(N nt, prefer: m)` |
| `off_target_pool.attribute`, `max_probes_per_gene` | `pool_limit(m, n, max_per_gene: N)` |
| `cross_hybridization.perc_identity`, `coverage` | `identity: 80 %`, `coverage: 0 %` |
| `cross_hybridization.min_alignment_length` | `min_length: 10 nt` |
| `cross_hybridization.strategy: remove_by_degree \| remove_by_larger_region` | `strategy: by_degree \| by_larger_region` |
| `cross_hybridization.oligos` | `oligos: [oligo, part, ...]`; the default (all probes) is written out |
| `cross_hybridization.allowed_interactions: [{parts: [a, b], scope: unit \| pool}]` | `allow: [within_unit(a, b), across_pool(a, b)]`; `[]` written out |
| `cross_hybridization.aligner: blastn` | - (back end) |
| `equal_space.number_desired` | `take_evenly(N)` |
| `equal_space.<target>.number_desired` | `take_evenly(N, per_target: {GAPDH: 30})` |
| `homogeneity.number_desired`, `<target>.number_desired` | `take_uniform(N, per_target: {...}, ...)` |
| `homogeneity.properties: {attr: w}` | `by: {attr: w}` |
| `homogeneity.normalization` | `normalize: minmax \| zscore \| none` |
| `homogeneity.n_iterations`, `random_seed` | `iterations: 1000, seed: N` |
| `sorts.is_ascending`, `is_descending` | `order(a ascending, b descending)` (ascending keys first, as 0.7.0) |
| `isoform_coverage.min_probes_per_isoform` | `isoform_coverage(min_probes: N)` |
| `<step>.enabled: true \| false` | the step is written or not |
| `post_process.summary` | - (ignored by 0.7.0) |

### summary

| YAML | UPL |
|---|---|
| `report_name: rna_report \| dna_report \| ""` | `report: rna \| dna \| none` |
| `attributes: [a, b]` | `columns: [a, b]` |
| `attributes.<a>.stats` | `stats: [...]` (one list for all columns; default `count mean std min max` written out) |
| `report.embed_raw` | `embed_raw: true \| false` |
| `attributes.<a>.group_by_target`, `visualizations` | - |

## 2. 0.7.0 behaviours that UPL does not reproduce

Each row is a behaviour of 0.7.0 and what the compiler does instead. Codes are placeholders
until M1 assigns them.

| # | 0.7.0 behaviour | UPL | Diagnostic |
|---|---|---|---|
| 1 | A filter on a column that does not exist is skipped silently. | Names are resolved. | error: unknown measurement `x`; did you mean `y`? |
| 2 | An unknown top-level key or step is ignored (warning). | Not in the grammar. | syntax error with the list of declarations |
| 3 | `attributes`, `post_process`, `summary` missing or empty: generated from the probe structure, the genome entry and the tools on `PATH`. | Nothing is generated. `migrate` writes the generated blocks out. | none at check; warning: protocol has no `require` |
| 4 | Unset `hybridization` fields take legacy PCR values (50 mM Na+, 0.6 mM dNTP, 50 nM). | Conditions have no defaults. | error: `tm(method: primer3)` reads `dntp`, which conditions `hyb` does not declare |
| 5 | An attribute `hybridization:` override is merged over the protocol block. | A second, complete `conditions`. | - (`migrate` writes the merged block) |
| 6 | Empty step stubs (`equal_space: {}`), `enabled:` flags and blank options switch steps off. | A step is present or absent. | syntax error on an empty argument where one is required |
| 7 | `avoid_otp` in an RNA protocol is dropped silently. | | error: `avoid_clusters` needs a `genome` source |
| 8 | Steps run in `STEP_ORDER` whatever the YAML order. | `select` runs top to bottom. | warning when `take_evenly` precedes `spacing`, or `order` is not last |
| 9 | `off_target_pool` ranks by `sorts`, which runs later. | `pool_limit` uses the current order. | - (`migrate` writes `order` before it) |
| 10 | Sort keys that are not columns are dropped. | | error: unknown measurement |
| 11 | A candidate whose expression fails (missing encoding key, index out of range) gets an empty probe; status `no_probes_constructed`. | Lookups, slices and list indexes are checked statically. | errors of checks 12, 13, 15 in `upl.md` |
| 12 | `encoding` is free-form; values may be any YAML. | Typed tables. | error: cell type or count does not match the column |
| 13 | Attributes on parts that read `probe_index` are computed twice; filters and sorts see extraction-order numbering (warning). | Index-dependent names cannot be read before selection. | error: `m` depends on `index` and is read by `require` |
| 14 | `source: exon` means CDS (warning). | `cds`. | error: unknown source `exon`; did you mean `cds`? |
| 15 | `transcripts` with `source: genome`, `masked` with RNA sources: ignored (warning). | Parameters belong to their source. | error: `genome` has no parameter `transcripts` |
| 16 | `mapped_genes` attributes pick up `gene_expression` implicitly. | `expression:` names the sample. | warning: sample `s` is declared but not used |
| 17 | `tm_diff` is added when Tm attributes are comparable, omitted otherwise (log line). | `spread(...)` when declared. | error if the measurements differ in type |
| 18 | `tm_method` formulas fill undeclared fields with legacy values (warning). | As row 4. | error |
| 19 | `rna_dna_dg37` on `target_region` with `sequence: probe` gives the other strand's value (warning). | One orientation; `rc(site)` is explicit. | warning: `rna_dna_dg37(site)` reads a sense sequence as the probe |
| 20 | `aligner`, `threads`, `size`, `locus_only` chosen in the protocol; generated defaults depend on `align_index` and `PATH`. | Back end chosen at binding, recorded in the lock file; threads on the command line. | binding error with the install hint when no back end can run the plan |
| 21 | `homogeneity.random_seed: null` gives a different set on each run. | `seed` is required. | error: missing argument `seed` |
| 22 | Python slice semantics: 0-based, end-exclusive, out-of-range bounds clipped, steps. | 1-based inclusive, bounds checked; only `reverse` for `[::-1]`. | error: slice `1 .. 30` exceeds the minimum length 28 nt of `site` |
| 23 | `%` and `+` on arbitrary YAML values; `target` usable as a string. | `int` arithmetic only; no target-name string. | type error |
| 24 | Sequences may contain `U` or lower case; chemistry notation in templates is detected by a heuristic. | Upper-case IUPAC DNA only; chemistry in `modify`. | error: `U` in a sequence literal; write `T` |
| 25 | `blocks` attribute (legacy). | Removed. | error: unknown function `blocks` |
| 26 | Declared `parts.<p>.length` is checked by `validate` only. | Lengths are derived. | - (`uprobe explain` prints every static length) |
| 27 | Conditions parse `\w+ op number`; `1e-5` and `or` are rejected; numbers carry no unit. | Full boolean expressions with typed quantities. | error: `tm >= 37` compares a temperature with a number; write `37 C` |
| 28 | Per-attribute `stats`, `group_by_target`, `visualizations` in `summary`. | One `stats` list. | - (`migrate` warns when per-attribute lists differ) |
| 29 | Column names `probe.part`, `<attr>_num`, `<attr>_off_targets`. | `probe_part`, `attr`, `attr.off_targets`. | - (`summary.json` keeps schema 1 names through a compatibility map; see open questions) |
| 30 | `barcode_generation`, HTTP API keys (`species`, `probe_type`, ...). | Not in the language. | syntax error |
