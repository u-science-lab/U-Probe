# U-Probe 0.7.0 protocol YAML -> UPL

Every key and option the 0.7.0 protocol accepts (`uprobe/core/validate.py`), with its UPL
construct (`upl.md`). `uprobe-upl migrate` (crate `upl-migrate`) implements this table; section 3
states the choices it makes where the table leaves one. "-" in the UPL column means the key
has no counterpart; the reason is in section 2.

## 1. Key mapping

### Top level

| YAML | UPL |
|---|---|
| `name` | `protocol NAME` |
| `description` | the string after `protocol NAME` |
| `genome` | `reference NAME`; not carried when every target is a literal sequence and nothing reads the reference (`M0037`) |
| `targets` | `targets { ... }` |
| `extracts.target_region` | `site = windows(...)` |
| `encoding` | `table` declarations + `with TABLE ROW` on targets |
| `probes` | `part`, `oligo`, `emit` |
| `attributes` | `measure` |
| `post_process` | `require`, `select { ... }` |
| `summary` | `summary(...)` |
| `hybridization` | `conditions NAME(...)` |
| `wash` (UPL extension) | `conditions hyb_wash(...)` and `wash at hyb_wash` in `experiment` (below) |
| `salt_model: auto \| santalucia` (UPL extension) | `salt_model auto \| santalucia` in `experiment` (default `auto`, see `upl.md` 18) |
| `target_type: rna \| dna` (UPL extension) | `target rna \| dna` in `experiment` |
| `gene_expression` | `sample NAME(...)` |
| `meta.citations` | comments at the top of the file |
| `meta.parameter_sources` | `from "..."` on the value; comments for explanations |
| `meta.*` (other) | comments: the `meta` block at the top of the file holds every key and value |
| `species`, `probe_type`, `probe_name`, `probetype` | - (the HTTP task API is a non-goal) |
| `barcode_generation` | `migrate` emits `table barcodes = orthogonal(...) as readout` (a library for a standalone block). Also read by `uprobe-upl generate-readouts --config` (`encoding.md` 4.6, 11) |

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
| `transcripts: all \| canonical \| mane \| [ids]` | `transcripts: all \| canonical \| mane \| ["id", ...]`; same default `all` |
| `length: N` / `[min, max]` | `length: N nt` / `length: MIN nt .. MAX nt` |
| `step` | `step: N nt`; same default 1 |
| `overlap` (legacy) | `step: (length - overlap) nt` |
| `masked: keep \| drop` | `genome(masked: keep \| drop)`; same default `keep` |
| `mask: file` | `genome(masked: drop, mask: "file")`; without `masked: drop` 0.7.0 does not read it and it is dropped (`M0039`) |
| `layout.template` + `layout.parts.<p>.length` | `parts: [p LENGTH, q MIN .. MAX, ...]` in template order |

### encoding

| YAML | UPL |
|---|---|
| `encoding.<target>.<key>: SEQ` | column `key: seq` of a table; cell of the row the target binds |
| `encoding.<target>.<key>: [SEQ, ...]` | column `key: seq[n]` |
| integer or float values | column `key: int` / `float` |
| `encoding: {}` or `<target>: {}` | no table |
| `encoding[target]['k']` in an expression | `TABLE.k` |
| `encoding[target]['k'][i]`, `i` a constant | `TABLE.k[i+1]` (UPL list elements are 1-based) |
| `encoding[target]['k'][(probe_index + c) % n]`, `n` the list length | `cycle(TABLE.k, index + c)` |

`migrate` writes one table named `encoding` with one row per target; hand-written files may
share rows between targets (`hcr_v3.upl`). With `migrate --codebook`, per-target `readouts`
lists drawn from one readout set are also written as a written codebook (`encoding.md` 4.5,
11): a `words` table (one 0/1 word per target over the readouts in first-seen order), a
`readouts` table (`probe: readout`) and `codebook code(words:, distance:, readouts:)` with the
minimum pairwise distance (2 for one word); the probes keep reading `encoding`. Lists of
different lengths, a repeated readout or two targets with the same readouts give a note
(`M0040`) and nothing more.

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
| `probe_index` | `index - 1`: `index` starts at 1 (see "Index correspondence" below) |
| `target` (the target's name) | - (used only as the `encoding` key) |
| `rc(x)` | `rc(x)` |
| `x[a:b]` | `x[a+1 .. b]` |
| `x[-n:]` | `x[-n .. -1]` |
| `x[:n]`, `x[a:]` | `x[1 .. n]`, `x[a+1 .. -1]` |
| `x[i]` on a sequence | `x[i+1 .. i+1]` |
| `x[::-1]` | `reverse(x)` |
| `a + b` | `a + b` |
| `a % n` | only inside a list index, as `cycle` (above); otherwise - |
| `-a` | `-a` |
| `'ACGT'` | `"ACGT"` |

### Index correspondence

0.7.0 numbers the probes of a target `probe_index` = 0, 1, 2, ... and indexes lists from 0. UPL
numbers them `index` = 1, 2, 3, ... and indexes lists from 1, so `index = probe_index + 1` and
UPL element `j` is YAML element `j - 1`. `cycle(list, k)` returns UPL element
`((k - 1) mod n) + 1`, i.e. YAML element `(k - 1) mod n`. Therefore

| YAML | selects YAML element | UPL | selects UPL element |
|---|---|---|---|
| `l[(probe_index + c) % n]` | `(probe_index + c) mod n` | `cycle(l, index + c)` | `((index + c - 1) mod n) + 1` = `((probe_index + c) mod n) + 1` |
| `l[probe_index % n]` | `probe_index mod n` | `cycle(l, index)` | `(probe_index mod n) + 1` |
| `l[2]` | 2 | `l[3]` | 3 |

The same physical element in every row: the constant `c` is unchanged by the translation. This
holds when `n` is the length of the list. `l[probe_index % m]` with `m` different from the list
length has no UPL form (section 2, row 23). The output column `index` is `probe_index + 1`.

### attributes

`target:` becomes the first argument (`target_region` -> `site`, `target_parts.p` -> `site.p`,
`probe.part` -> the part, `probe` -> the oligo).

| YAML `type` and options | UPL |
|---|---|
| `gc_content` | `gc(s)` |
| `length` | `length(s)` |
| `base_fraction`, `bases`, `positions: [a, b]` | `base_fraction(s, bases: "A", positions: a .. b)` |
| `max_homopolymer`, `bases`, `positions` | `max_homopolymer(s, bases: "A", positions: a .. b)`; same default `"ACGT"` |
| `max_window_count`, `bases`, `window`, `positions` | `max_window_count(s, bases: "C", window: 6 nt, positions: 1 .. 12)` |
| `annealing_temperature` | `tm(s, at: COND)` |
| `tm_method` | `method: primer3 \| multi_padlock_design \| merfish_design \| oligominer` |
| `hybridization:` override on an attribute | a second `conditions` holding the merged fields, named in `at:` |
| `fold_score` | `fold(s, at: COND)` (RNAfold at the `temperature` of `COND`; 37 C is written out when 0.7.0 had none) |
| `rna_dna_dg37`, `sequence: probe` | `rna_dna_dg37(s)` |
| `rna_dna_dg37`, `sequence: target` | `rna_dna_dg37(rc(s))` |
| `self_match` | `self_match(s)` |
| `mapped_genes`, `aligner: bowtie`, `max_mismatches: N` | `mapped_genes(s, method: end_to_end, mismatches: N, ...)`; the 0.7.0 default 2 is written out |
| `mapped_genes`, `aligner: bowtie2` | `mapped_genes(s, method: local, ...)` |
| `n_mapped_genes` (alias) | `mapped_genes` |
| `strand` | `strand: sense \| antisense \| both`; the 0.7.0 default `both` is written out (UPL has none) |
| `exempt_copies: {kmer, min_shared}` / `true` | `exempt: copies(kmer: 30 nt, shared: 0.5)` / `exempt: copies()` |
| `oligos: [left, [a, b]]` | `binding: [site.left, site.a + site.b]` |
| `max_gap: N` | `max_gap: N nt` |
| (protocol has `gene_expression`) | `expression: SAMPLE` on every `mapped_genes` |
| `mapped_sites`, `aligner: bowtie2` | `mapped_sites(s)`; value = `<attr>_num`, detail `.sites` = `<attr>` |
| `kmer_count`, `aligner: jellyfish`, `kmer_len`, `strand` | `kmer_count(s, k: N nt, strand: ...)`; same defaults (35 nt, `both`) |
| `difference`, `of: [a, b]` | `spread(a, b)` |
| `locus_only: true` on `kmer_count` | `scope: locus` (`align.md` 2); `false`: nothing written |
| `aligner` (program name), `threads`, `size`; `locus_only` on another attribute (0.7.0 ignores it there) | - (back-end and run settings) |
| `blocks` | - |
| columns `<attr>_off_targets`, `_copies`, `_unexpressed`, `_hit_transcripts` | detail columns `.off_targets`, `.copies`, `.unexpressed`, `.hit_transcripts` |
| column `tm_diff` (automatic) | `spread(tm_a, tm_b, ...)`, declared when wanted |
| columns `target_start`, `target_end` | `start(site)`, `end(site)` |
| `duplex_dg` (UPL extension) | `duplex_dg(s)` |
| `hairpin_dg` (UPL extension) | `hairpin_dg(s)` |
| `bound_fraction` (UPL extension) | `bound_fraction(s)` |
| `dimer_dg`, `with: OLIGO_OR_PART` (UPL extension) | `dimer_dg(s, with: NAME)` |
| `offtarget_dg` (UPL extension) | `offtarget_dg(s)` |
| `offtarget_load` (UPL extension) | `offtarget_load(s)`; with `gene_expression`: `expression: SAMPLE` (not with `scope: genome`, `E0533`: a note `M0017`) |
| `specificity` (UPL extension) | `specificity(s, expression: SAMPLE)`; needs `gene_expression` and no `scope: genome` (else `M0002`: UPL requires the sample) |
| `scope: transcriptome \| genome` (off-target attributes) | `scope: transcriptome \| genome`; absent: not written (genome for a DNA target, else transcriptome) |
| `exclude: own_gene \| none` (`offtarget_dg`, `offtarget_load`) | `exclude: none`; `own_gene` is the default and is not written; on `specificity`: `M0002` |
| `min_bound_pct: N` (off-target attributes) | `min_bound: N %`; same default 1 %; above 0, at most 100 |
| `seed: exact \| one_mismatch` (off-target attributes) | `seed: one_mismatch`; `exact` is the default and is not written (`thermo.md` 12.4) |
| `seed_floor: N` (off-target attributes) | `seed_floor: N nt`; same default 12; a whole number from 10 to 64, from 12 with `seed: one_mismatch` (else `M0002`, `E0535`) |
| `scope`, `exclude`, `min_bound_pct`, `seed`, `seed_floor` on another attribute | - (unknown option, `M0003`) |

The thermodynamic attributes (`thermo.md` 11) read the probe strand: a sense `target`
(`target_region`, `target_parts.p`) is written `rc(...)`, the sequence the probe pairs as.
Their `at:`, `target:` and `wash:` come from the `experiment` block that `migrate` writes when
the protocol has any of them (the off-target ones included), `post_process.dimer_limit`, `wash`
or `target_type`:

```upl
experiment {
  target rna                    // only with `target_type`; otherwise inferred from `source`
  hybridize probes at hyb       // `hybridization`, which such a protocol must have (M0002)
  wash at hyb_wash              // only with `wash`
}
```

**cDNA.** `target_type` is `rna` or `dna`. U-Probe YAML has no first-strand cDNA target
(`upl.md` 18.1): `target_type: cdna` is `M0002`, and `migrate` never writes `target cdna`,
also not for a padlock whose arms are the sense sequence (the bundled `padlock_iss`), because
the YAML does not say whether that is a cDNA design or a missing `rc`. For the same reason
a translated padlock is not judged: the block hybridises `probes`, every emitted oligo, and
without a named oligo the warning of a hybridised oligo of the target's own strand (`W0023`)
is only for a set of oligos that each hold one piece of the window, all in sense (`upl.md`
18, D106): two sense arms are two pieces. A translation whose only probe is `target_region`
itself, with no `rc`, is warned, as the same protocol written in UPL is; of the YAML files of
the repository that is one, `align_corpus/iso_sense_copy.yaml`, which is that mistake on
purpose. To state a cDNA design, edit the UPL: `target cdna` and
`hybridize padlock at hyb`, as `compiler/examples/padlock_iss.upl` does; its windows, oligos,
measurements and plan are those of the translation (`upl-migrate/tests/templates.rs`).

### hybridization

| YAML | UPL (`conditions`) |
|---|---|
| `temperature_c` | `temperature: N C` |
| `na_mM` | `sodium: N mM` |
| `mg_mM` | `magnesium: N mM` |
| `dntp_mM` | `dntp: N mM` |
| `probe_nM` | `probe: N nM` |
| `formamide_pct` | `formamide: N %` |
| `wash:` with the same keys (UPL extension) | `conditions hyb_wash(...)`, each key as above; named in `wash at hyb_wash` |
| unset `mg_mM`, `formamide_pct` | omitted (same default, 0) |
| unset `dntp_mM` | `dntp: 0.6 mM` written out when a `tm` with `method: primer3` reads the conditions (0.7.0 legacy value, read by Primer3 only; the UPL default is 0 mM) |
| unset `na_mM`, `probe_nM`, `temperature_c` | written out with the 0.7.0 legacy value (50 mM, 50 nM, 37 C) when a measurement reads the field; UPL has no default |

### gene_expression

| YAML | UPL (`sample`) |
|---|---|
| `table` | `file: "path"` |
| `level: gene \| transcript` | `level: genes \| transcripts`; same default `genes` |
| `gene_column` (name or list), `transcript_column` | `ids: ["col", ...]` |
| `value_column` | `value: "col"` |
| `min_value` | `min_value: N` |
| `min_fraction_of_target` | `min_fraction_of_target: N` |
| `absent: count \| ignore` | `absent: count \| ignore`; same default `count` |

### post_process

`migrate` writes the steps in the 0.7.0 `STEP_ORDER`: requirements, then `avoid_clusters`,
`spacing`, `pool_limit`, `cross_hybridization`, `take_evenly`, `take_uniform`, `order`,
`isoform_coverage`. With `off_target_pool` and `sorts` together it writes the sort keys as
`rank:` of `pool_limit`, because 0.7.0 visits the pool in the order of the sort keys while the
rows stay where they are (`rank_order`); the migration is exact. The extensions take fixed
places in that order: `offtarget_pool` right after `pool_limit` (both prune the pool by its
off-target genes or transcripts, ranked the same way: with `sorts` the keys are its `rank:`),
`dimer_limit` right after `cross_hybridization`.

| YAML | UPL |
|---|---|
| `filters.<f>.condition: "a >= 1 & a <= 2"` | `require a in 1 .. 2` (or `require a >= 1 and a <= 2`), with units |
| `condition: [c1, c2]` | one `require` per condition |
| `filters.<f>` with `type: sequence_pattern`, `target`, `exclude_patterns: [p, q]` | `measure f = matches(s, "p\|q")` and `require not f`, each regex rewritten as a base pattern (below) |
| `<attr>_num == 1` (mapped_sites) | `require attr == 1` |
| `avoid_otp.<target>.target_regions` | `avoid_clusters(m, on_target: {"target": ["chr:s-e"]}, ...)` |
| `avoid_otp.<target>.density_thresh` | `density: N`; same default 0.0001 |
| `avoid_otp.<target>.search_range: [-a, b]` | `upstream: a nt, downstream: b nt`; same default 1,000,000 nt each |
| `avoid_otp.<target>.avoid_target_overlap` | `overlap_target: true \| false` |
| `avoid_otp` with settings that differ between targets | one `avoid_clusters` step per group of targets |
| `avoid_otp` with several `mapped_sites` attributes | `avoid_clusters([m1, m2], ...)`: the hits are pooled, as in 0.7.0 |
| `encoding[target]['n']` (an integer) as a slice end, a negative slice start or a list index | `site[1 .. encoding.n]`, `site[encoding.tail .. -1]`, `cycle(encoding.RO, encoding.pick + 1)` |
| `remove_overlap.location_interval` | `spacing(N nt)`; a negative `-N` (windows may share up to N nt): `spacing(overlap: N nt)` |
| `remove_overlap.prefer` | `spacing(N nt, prefer: m)` |
| `off_target_pool.attribute`, `max_probes_per_gene` | `pool_limit(m, n, max_per_gene: N)`; with `sorts`: `rank: [key ascending, ...]` |
| `cross_hybridization.perc_identity`, `coverage` | `identity: 80 %`, `coverage: 0 %` |
| `cross_hybridization.min_alignment_length` | `min_length: 10 nt` |
| `cross_hybridization.strategy: remove_by_degree \| remove_by_larger_region` | `strategy: by_degree \| by_larger_region` |
| `cross_hybridization.oligos` | `oligos: [oligo, part, ...]`; the 0.7.0 default (all probes) is written out |
| `cross_hybridization.allowed_interactions: [{parts: [a, b], scope: unit \| pool}]` | `allow: [within_unit(a, b), across_pool(a, b)]`; same default `[]` |
| `cross_hybridization.aligner: blastn` | - (back end) |
| `dimer_limit` (UPL extension; runs after `cross_hybridization`) | `dimer_limit(...)`; `at`, `wash` from `experiment` |
| `dimer_limit.max_bound_pct: N` | `max_bound: N %`; same default 1 % |
| `dimer_limit.strategy`, `oligos`, `allowed_interactions`, `enabled` | as for `cross_hybridization` |
| `offtarget_pool` (UPL extension; not `off_target_pool`; runs after `pool_limit`) | `offtarget_pool(m, ...)`; with `sorts`: `rank: [key ascending, ...]` |
| `offtarget_pool.attribute` | `m`: an `offtarget_load` or `specificity` attribute (else `M0002`) |
| `offtarget_pool.max_probes: N` | `max_probes: N`; same default 2.0 |
| `offtarget_pool.min_value: N` | `min_value: N`; the attribute must have `expression:` (`gene_expression`, transcriptome), else `M0002` (`E0534`) |
| `offtarget_pool.enabled` | `false`: the step is dropped (`M0008`); other keys: `M0002` |
| `equal_space.number_desired` | `take_evenly(N)` |
| `equal_space.<target>.number_desired` | `take_evenly(N, per_target: {GAPDH: 30})` |
| `homogeneity.number_desired`, `<target>.number_desired` | `take_uniform(N, per_target: {...}, ...)` |
| `homogeneity.properties: {attr: w}` | `by: {attr: w}` |
| `homogeneity.normalization` | `normalize: minmax \| zscore \| none` |
| `homogeneity.n_iterations`, `random_seed` | `iterations: N` (same default 1000), `seed: N` (required) |
| `sorts.is_ascending`, `is_descending` | `order(a ascending, b descending)` (ascending keys first, as 0.7.0) |
| `isoform_coverage.min_probes_per_isoform` | `isoform_coverage(min_probes: N)` |
| `<step>.enabled: true \| false` | the step is written or not |
| `post_process.summary` | - (ignored by 0.7.0) |

### Sequence patterns

`exclude_patterns` are Python regular expressions; `matches` takes a base pattern (`upl.md`,
section 9). `migrate` rewrites: a character class to its IUPAC code (`[GC]` -> `S`, `[ACGT]` and
`.` -> `N`, `[^A]` -> `B`), `x*` -> `x{0,}`, `x+` -> `x{1,}`, `x?` -> `x{0,1}`, a run of four or
more of one base to a repeat (`AAAAA` -> `A{5}`). Every pattern in the 0.7.0 templates, `tests/`, `examples/` and the skill
references is expressible:

| 0.7.0 pattern | Base pattern | Note |
|---|---|---|
| `AAAAA`, `GGGGGGGGGG`, `CTCGAG`, ... | unchanged, or `A{5}` | |
| `^[GC]{2}`, `[GC]{2}$` | `^S{2}`, `S{2}$` | |
| `GCT[ACGT]AGC`, `CCA[ACGT]{6}TGG` | `GCTNAGC`, `CCAN{6}TGG` | |
| `^[^A]*$` (no A at all) | `^B{0,}$` | |
| `^(?!G)` (excluded unless it starts with G) | `^H` | the only lookahead in use |
| `N` (an unknown base) | `require m` with `m = matches(s, "^N{1,}$")` | pattern `N` means "A, C, G or T"; the rewrite also rejects other ambiguity codes (`R`, `Y`, ...), which 0.7.0 lets pass |

Not expressible, reported by `migrate`: back-references, lookaround other than a leading
single-base `(?!x)`, lazy quantifiers, anchors inside a group, and matching of lower case (soft
masking is handled by `genome(masked: drop)`).

### summary

| YAML | UPL |
|---|---|
| `report_name: rna_report \| dna_report \| ""` | `report: rna \| dna \| none`; `rna`/`dna` always written out (UPL default `none`) |
| `attributes: [a, b]` | `columns: [a, b]` |
| `attributes.<a>.stats` | `stats: [...]` (one list for all columns; same default `count mean std min max`) |
| `report.embed_raw` | `embed_raw: true \| false` |
| `attributes.<a>.group_by_target`, `visualizations` | - |

## 2. 0.7.0 behaviours that UPL does not reproduce

Each row is a behaviour of 0.7.0 and what the compiler does instead. The Diagnostic column is
what `check` says about a UPL file; what `migrate` says about the YAML construct is a migration
diagnostic (`M0001`-`M0099`, `diagnostics.md`, which lists the code of every row here).

| # | 0.7.0 behaviour | UPL | Diagnostic |
|---|---|---|---|
| 1 | A filter on a column that does not exist stops the run at `post_process` (since #57; 0.7.0 skipped it silently). `migrate`: `M0002`. | Names are resolved at check time. | error: unknown measurement `x`; did you mean `y`? |
| 2 | An unknown top-level key or step is ignored (warning). | Not in the grammar. | syntax error with the list of declarations |
| 3 | `attributes`, `post_process`, `summary` missing or empty: generated from the probe structure, the genome entry and the tools on `PATH`. | No measurement, requirement or step is generated (`migrate` writes the generated blocks out); `summary` has constant defaults. | none at check; warning: protocol has no `require` |
| 4 | Unset `hybridization` fields take legacy PCR values (50 mM Na+, 0.6 mM dNTP, 50 nM, fold at 37 C). | `sodium`, `probe`, `temperature` have no default; `dntp` defaults to 0 mM. | error: `tm` reads `sodium`, which conditions `hyb` does not declare |
| 5 | An attribute `hybridization:` override is merged over the protocol block. | A second, complete `conditions`. | - (`migrate` writes the merged block) |
| 6 | Empty step stubs (`equal_space: {}`), `enabled:` flags and blank options switch steps off. | A step is present or absent. | syntax error on an empty argument where one is required |
| 7 | `avoid_otp` in an RNA protocol is dropped silently. | | error: `avoid_clusters` needs a `genome` source |
| 8 | Steps run in `STEP_ORDER` whatever the YAML order. | `select` runs top to bottom. | warning when `take_evenly` precedes `spacing`, or `order` is not last |
| 9 | `off_target_pool` ranks by `sorts`, which runs later. | `pool_limit` visits in the current order unless `rank:` is given. | - (`migrate` writes the sort keys as `rank:`) |
| 10 | Sort keys that are not columns are dropped (the other keys keep their direction; every sort is stable since #57). | | error: unknown measurement |
| 11 | A candidate whose expression fails (missing encoding key, index out of range) gets an empty probe; status `no_probes_constructed`. | Lookups, slices and list indexes are checked statically. | errors of checks 12, 13, 15 in `upl.md` |
| 12 | `encoding` is free-form; values may be any YAML. | Typed tables. | error: cell type or count does not match the column |
| 13 | Attributes on parts that read `probe_index` are computed twice; filters and sorts see extraction-order numbering (warning). | Index-dependent names cannot be read before selection. | error: `m` depends on `index` and is read by `require` |
| 14 | `source: exon` means CDS (warning). | `cds`. | error: unknown source `exon`; did you mean `cds`? |
| 15 | `transcripts` with `source: genome`, `masked` with RNA sources: ignored (warning). | Parameters belong to their source. | error: `genome` has no parameter `transcripts` |
| 16 | `mapped_genes` attributes pick up `gene_expression` implicitly. | `expression:` names the sample. | warning: sample `s` is declared but not used |
| 17 | `tm_diff` is added when Tm attributes are comparable, omitted otherwise (log line). | `spread(...)` when declared. | error if the measurements differ in type |
| 18 | `tm_method` formulas fill undeclared fields with legacy values (warning). | As row 4. | error |
| 19 | `rna_dna_dg37` on `target_region` with `sequence: probe` gives the other strand's value (warning). | One orientation; `rc(site)` is explicit. | warning: `rna_dna_dg37(site)` reads a sense sequence as the probe |
| 20 | `aligner`, `threads`, `size` chosen in the protocol (`locus_only` is carried as `scope: locus`: it decides which index a run needs); generated defaults depend on `align_index` and `PATH`. | Back end chosen at binding, recorded in the lock file; threads on the command line. | binding error with the install hint when no back end can run the plan |
| 21 | `homogeneity.random_seed: null` gives a different set on each run. | `seed` is required. | error: missing argument `seed` |
| 31 | `exclude_patterns` are Python regular expressions, case-insensitive. | Base patterns ("Sequence patterns" above). | error: `[` is not allowed in a base pattern; write `S` for `[GC]` |
| 32 | The report kind follows the source (`rna_report`/`dna_report`) when `summary` is generated. | `report` defaults to `none`. | - |
| 22 | Python index semantics: 0-based, end-exclusive slices, out-of-range bounds clipped, steps, negative list indexes; `probe_index` from 0. | Everything 1-based, slices inclusive, bounds checked; only `reverse` for `[::-1]`; `index` from 1. | error: slice `1 .. 30` exceeds the minimum length 28 nt of `site` |
| 23 | `%` and `+` on arbitrary YAML values; `%` with a modulus other than the list length; `target` usable as a string. | `int` `+` only; `cycle` for cyclic choice; no target-name string. | `migrate`: cannot translate `l[probe_index % 2]` on a list of 4; shorten the list or repeat its elements |
| 24 | Sequences may contain `U` or lower case; chemistry notation in templates is detected by a heuristic. | Upper-case IUPAC DNA only; chemistry in `modify`. | error: `U` in a sequence literal; write `T` |
| 25 | `blocks` attribute (legacy). | Removed. | error: unknown function `blocks` |
| 26 | Declared `parts.<p>.length` is checked by `validate` only. | Lengths are derived. | - (`uprobe explain` prints every static length) |
| 27 | Conditions are `\w+ op number` joined by `&`; the number may have an exponent (`1e-5`, since #57); `or` and any other text are errors; numbers carry no unit. | Full boolean expressions with typed quantities. | error: `tm >= 37` compares a temperature with a number; write `37 C` |
| 28 | Per-attribute `stats`, `group_by_target`, `visualizations` in `summary`. | One `stats` list. | - (`migrate` warns when per-attribute lists differ) |
| 29 | Column names `probe.part`, `<attr>_num`, `<attr>_off_targets`. | `probe_part`, `attr`, `attr.off_targets`. | - (`summary.json` keeps schema 1 names through a compatibility map; see open questions) |
| 30 | `barcode_generation`, HTTP API keys (`species`, `probe_type`, ...). | Generation migrates to a readout table. HTTP keys are dropped. | invalid generator input or API key |

### Provenance columns of the probe table

| 0.7.0 column | UPL column |
|---|---|
| `target_start`, `target_end` (RNA sources) | `start`, `end` |
| `start`, `end` (RNA sources: within the exon / UTR / spliced segments) | `segment_start`, `segment_end` |
| `sub_region` (`s_e` RNA, `s-e` genome) | RNA: `segment_start`, `segment_end`; genome: `start`, `end` |
| `exon_name` `chr_start_end_strand` (every `chr` removed, `;`-joined when spliced) | `segment` `chrom:start-end(strand)` (GTF name kept) |
| `utr_name` `gene_start_end` | `segment` |
| `transcript_names` (sorted, `, `-joined since #58; UTR rows name the transcript of their GTF line) | `transcripts` (the same names in the same order, `;`-joined) |
| `n_trans` | dropped: the number of ids in `transcripts` |
| - | `chrom`, `strand`, `genome_start`, `genome_end` (derived; 0.7.0 has no genome coordinate per window) |
| `probe_id`, `layout_id` | dropped (`target` + `index`) |

Gene and region targets are written before literal sequences, the order 0.7.0 extracts them in
(`M0038`). `uprobe run --continue-invalid` is `uprobe-upl run --continue-invalid`.

## 3. What `migrate` writes

Where section 1 leaves a choice, `uprobe-upl migrate` makes it as follows. The result is
canonical UPL that passes `check`; a protocol whose translation would not check is not
translated (`M0099`).

| Subject | Rule |
|---|---|
| Names | 0.7.0 names are kept. A name that is not an identifier, is a keyword or `index`, or collides in the flat protocol namespace gets `_` for each foreign character, a trailing `_` or a numeric suffix (`M0033`). Oligos take their names first, then parts, conditions, the sample and the measurements. |
| Table | One table `encoding`, one row per target named after the target, bound with `with encoding <target>`. Every key that has a sequence, a list of sequences of one length, or a number for every target is a column, read or not; other keys (labels such as `amplifier: B1`) are dropped with a note when nothing reads them (`M0013`). |
| Parts | A part is declared (`part <probe>_<path>`) when something other than its parent's template reads it: an attribute or filter `target`, another expression, `cross_hybridization.oligos` or `allowed_interactions`, or when the parent's template leaves it out. Every other part is written inline in its oligo. A hand translation may name more parts; that changes the output columns, not the design. |
| Conditions | The protocol block is `conditions hyb` with every field it sets, plus the legacy value of each field that a measurement reads and the block does not set. An attribute override that changes a value becomes `conditions hyb_<first attribute>` holding only the fields its measurements read (merged over the block, legacy values for the rest); overrides with equal values share one. `magnesium`, `dntp` and `formamide` are left out when zero (the UPL default). |
| `tm_diff` | 0.7.0 adds the column when all Tm attributes share a method and effective conditions. It is declared (`measure tm_diff = spread(...)`) only when a filter, sort, optimizer option or the summary reads it (`M0018`). |
| Built-in columns | `target_start` and `target_end` read by a filter or sort become `measure target_start = start(site)` / `end(site)`. |
| Requirements | One `require` per comparison; a lower and an upper bound on one column in one condition become `x in a .. b`. Numbers are written as in the YAML, with the unit of the measurement. A fractional bound on a count is rounded to the equivalent whole number. |
| Pattern filters | `measure <filter> = matches(s, "p\|q")` and `require not <filter>`; the pattern `N` becomes `measure <filter>_definite = matches(s, "^N{1,}$")` and `require <filter>_definite`. |
| `sorts` | The keys 0.7.0 really applies: missing columns are dropped and, as in `sort_table`, the directions then go to the remaining keys in list order (`ascending[:len(valid_keys)]`). The `rank:` of `pool_limit` follows `rank_order`, which keeps each key's own direction. |
| Sample | `sample expressed(...)`, named in `expression:` of every `mapped_genes`. |
| Generated blocks | Missing or empty `attributes`, `post_process`, `summary` are written out as 0.7.0 generates them, including the Tm filter window (`[T, T + 40] C` at the declared temperature, else 50-90 C). The aligner of the generated `target_mapped_genes` is resolved by `--genomes` only when the genome entry has no `bowtie` in `align_index` (then Bowtie2: `method: local, strand: both`); otherwise it also depends on the installed tools and the Bowtie 1 form is written with `M0005` and a `TODO(migrate)` comment. |
| `meta` | `description` is the protocol description when the protocol has none, else a header comment; `technology` and `citations` are header comments; a `parameter_sources` entry becomes `from "<short source>"` on the value its `parameter` path names (the path tokens before the first parenthesis; `attributes.<a>.<option>` attaches to the measurement, `post_process.<step>.<option>` to the step, `extracts.target_region.transcripts`, `masked` and `mask` to the source), else a header comment. The short source is the first sentence without its asides in parentheses, cut with `[...]` past 100 characters; a label of one to three letters or digits in parentheses (`steps (2)-(3)`, `panel (a)`) is not an aside and stays. Quotes are not copied to `from`. After these comments the whole block is written as a comment block `// meta (...):`, one `key: value` line per entry in the order of the YAML (nested maps and lists indented, short lists of scalars inline as `[a, b]`, long scalars wrapped with indented continuation lines): every key and every scalar of `meta` is in it, including free-form entries (`hybridization`, `tm_window`, `limitations`, `replace`) and the full `value`, `source` and `quote` of each parameter source (`M0035`); `description` is referred to the paragraph above when it is written there. Comment text is ASCII (`upl.md`): white space runs become one space and non-ASCII characters their ASCII spelling (`°` becomes ` deg `). YAML comments are not carried. |
