# Output of `uprobe-upl run`: `probes.tsv`, `summary.json`, exit codes

`uprobe-upl run FILE [-g GENOMES] [-o DIR] [--json] [--no-opt] [--backend B] [--locked]`
executes the plan of a protocol (`plan.md`) with the crate `upl-exec` and writes the table,
the summary and the lock file (`<protocol>.lock.json`, `lock.md`) into `DIR` (default: the current
directory; created if missing):

- `<protocol>_probes.tsv`: the emitted units (characters of the protocol name other than
  letters, digits, `_`, `-` and `.` become `_`). Not written when there is no probe; a table
  left by an earlier run in the same directory is then removed.
- `<protocol>_design_oligos.tsv`: only for a protocol that declares design-level oligos
  (`upl.md` 21.3): one row per oligo and instance. Written also when no probe was designed;
  removed when the run fails.
- `summary.json`: always written once the run has started.
- `<protocol>.lock.json`: written by every run that reaches binding and does not fail
  (`lock.md`); not written, and removed when an earlier run left one, when the run stops
  with status `error` (`upl.md` D142). The line `wrote DIR/summary.json` of such a run says
  that it failed.

File names carry no time stamp and the files no clock time, host name or path: the same
protocol gives the same bytes. With `--json` the text of `summary.json` is also printed to
standard output; the log (one line per schedule step, diagnostics, the files written) goes to
standard error in every mode. `--no-opt` runs the plan as lowered (no passes).

This file describes the `upl` output profile, the default for UPL input. A YAML protocol is
run with the `uprobe` profile by default: the table of `uprobe run` (column names, set, order,
number format), described in `yaml.md` 3; `--profile upl|uprobe` chooses.

Every kind of target runs: literal sequences without a reference, gene and region targets
with one (`--genomes`, section 3); alignment measurements run on the external programs or the
in-process back ends (`--backend`, `native-index.md`). Each run that does not fail also writes the lock file
`<protocol>.lock.json` (`lock.md`). Section 5 lists what is refused before any work.

## 1. Exit codes

| Code | Meaning | `status` in `summary.json` |
|---|---|---|
| 0 | probes were designed | `ok`, `partial` |
| 1 | error: the protocol does not check, a node cannot be executed (`E0740`-`E0743`), a plugin does not bind (`E0720`-`E0723`), or the run failed (`E0744`-`E0747`) | `error` when the run had started; otherwise no file is written |
| 2 | usage error or unreadable file | - |
| 3 | the run finished without any probe | `no_probes`, `no_target_sequences` |

These are the codes of `uprobe run` 0.7.0. `partial`: at least one target has no probe, or
fewer than the count its `take_uniform`, else `take_evenly`, else `take_best` asked for.

## 2. `<protocol>_probes.tsv`

Tab-separated, one header line, `\n` line ends, one row per emitted unit in the order the
`select` block leaves them. Columns, in this order (the order of `emit` in the plan, after
the three the executor adds):

| Column | Content |
|---|---|
| `target` | target name |
| `site` | the window, 5'->3' on the target |
| `site.<part>` | one per part of the window layout, in layout order (an empty part is an empty cell) |
| `start`, `end` | 1-based inclusive position of the window on the target |
| `index` | number of the unit within its target, from 1, along the target |
| `relaxed` | only with a `relax` declaration: the level that admitted the unit, `0` for the protocol as written (`upl.md` 16) |
| `transcripts` | RNA sources: ids of the transcripts the window lies on, sorted, joined by `;` (empty for a literal target) |
| `segment` | RNA sources: the annotation segment(s) the window is cut from, `chrom:start-end(strand)` with the chromosome name of the GTF, joined by `;` in 5'->3' order when a spliced transcript is tiled |
| `segment_start`, `segment_end` | RNA sources: 1-based inclusive position of the window within `segment` (pieces joined) |
| `chrom`, `strand` | `genome` and RNA sources: the sequence name as the FASTA has it, and `+` / `-` (`genome`: always `+`) |
| `genome_start`, `genome_end` | `genome` and RNA sources: smallest and largest reference coordinate the window covers, 1-based inclusive (a window over a junction spans the intron) |
| one per `oligo` | in `emit` order |
| `<oligo>.modifications` | only for an oligo with a `modify`, directly after it: a JSON array with one record per modified site of the row's oligo (`upl.md` 11, "Modifications"); the cell of the oligo itself is the plain sequence |
| one per `part` | in declaration order |
| one per measurement that is read or reported | in declaration order; a measurement nothing reads has no column in an optimised plan (`plan.md` 8.1) |
| `<measure>.<key>` | detail columns returned by an external measurement, after their measurement, in order of first appearance |
| `n_sites`, `sites` | last, only when a kept unit binds several sites of its target (`upl.md` 11, "Multi-site units"): the number of distinct sites and `start-end;...` along the target; a unit with one site: `1` and its own site |

Number format, chosen so that reading a cell back gives the same value:

- integers: decimal digits, `-` when negative;
- floats: the shortest decimal text that parses back to the same IEEE-754 double, always with
  `.` or an exponent (`63.0`, `0.4666666666666667`, `1e-7`). Quantities are written in the
  unit the measurement declares (`C`, `kcal/mol`, `nt`), without the unit;
- an undefined value (`upl.md` 9: no Tm for a window with `N`, ...): the empty cell;
- booleans: `true` / `false`;
- text of detail columns: tabs and line breaks replaced by a space.

0.7.0 writes the same decimal text for floats (Python `repr`), which is why the differential
test can also compare text; it compares numerically with a bound of 1e-6.

Columns of the 0.7.0 table that UPL does not write: `probe_id`, `sub_region`,
`transcript_names`, `n_trans`, `exon_name` (extraction bookkeeping), `layout_id`,
`target_parts.<p>.length/.start/.end`, and the automatic `tm_diff`
(declare `spread`). Renamed: `target_region` -> `site`, `target_parts.<p>` -> `site.<p>`,
`oligo_sites` -> `sites` (0.7.0 leaves the cells of rows a unit step did not merge empty and
writes the count as a float until `equal_space` fills them; UPL always fills them),
`probe_index` (from 0) -> `index` (from 1), `<probe>.<part>` -> the part's UPL name (`M0031`).

## 3. `summary.json`

One object, keys sorted, two-space indent. `schema_version` is `1`: every field of the 0.7.0
run summary that applies has its 0.7.0 name and meaning. `upl_summary_version` (`1`) counts
changes to the fields UPL adds.

| Key | Content |
|---|---|
| `schema_version`, `upl_summary_version` | `1`, `3` (3: `targets.<t>.relaxed` and `relax.targets.<t>.level` are replaced by `relax_level_reached` / `relax_level_used` and `level_reached` / `level_used`; 2: `reference`, `inputs.transcripts`, `targets.<t>.transcripts`, `output_files.lock`, status `no_valid_targets`) |
| `reference` | `null` without a reference; else `name`, `registry`, and for `fasta` and `gtf`: `path`, `size`, `sha256`, `checksum_scope` (`lock.md`) |
| `inputs.transcripts`, `targets.<t>.transcripts` | as 0.7.0: the `transcripts` setting (of the source: it applies to `gene` targets), and per gene target `{selection, chosen_by, ids}`; per `transcript` target the entry of the lock file (`lock.md` 1: `selection: "target"`, the resolved id, `gene`, `exons`, `length`, `sha256`); `null` when the run stopped before extraction |
| `design_oligos`, `output_files.design_oligos` | only with design-level oligos (`upl.md` 21.3): `file`, `rows`, `oligos` (`name`, `level`, `table`, `instances`, `length.min`, `length.max`, `measures`, `modifications`), `requirements` (`require`, `level`, `table`, `instances`, `failed`) |
| `inputs.valid_targets`, `inputs.invalid_targets`, warning `invalid_targets` | as 0.7.0; with `--continue-invalid` the skipped targets are absent from `targets` and the status is `partial`, or `no_valid_targets` (exit 3) when none is left |
| `accepted_reference_hits` | only when a reference hit was accepted (`upl.md` 21.8); absent otherwise. One entry per accepted sequence with hits, in the order of the check (the auxiliary sequences of the encoding, then the design-level oligos): `name` (the sequence as `W0610` names it), `declaration` (`table` or `oligo`), `declared` (the name of the table or oligo that carries the clause), `reason`, `hits` (transcripts sharing a run that reaches the threshold), `shared` (the longest run, nt), `max_shared` (the threshold applied to this sequence: 14 on a small reference, more on a large one, `encoding.md` 7). These sequences have no `W0610` entry in `warnings`; a clause that accepted nothing has a `W0611` entry there (`code`, `declaration`, `declared`, `reason`) |
| `reference_check` | only when a reference check ran (`encoding.md` 7); absent otherwise (no reference, nothing to check, or a check that could not run). One entry per check, the auxiliary sequences of the encoding, then the design-level oligos: `checked` (`auxiliary sequences` or `design-level oligos`), `reference`, `transcripts` (read) and `transcript_bases` (their bases summed: the `N` of the threshold), `min_run` (14: the floor of the threshold, and the shortest run looked for), `chance_level` (0.05), `at_or_above_threshold` (sequences with a run that reaches their threshold), `largest_run` (nt; `null` when no sequence shares 14 nt), and `sequences`: for every checked sequence, in the order of the check, `name` (as `W0610` names it), `length`, `threshold` (the run length from which it is reported), `longest_run` (nt; `null` under 14 nt) with its `transcript`, `gene` and `orientation` (`as written` or `reverse complement`; absent when `longest_run` is `null`; of several transcripts with that run, the first in the annotation), `hits` (transcripts with a run that reaches the threshold) and `result`: `warned` (a `W0610` entry of `warnings`), `accepted` (an entry of `accepted_reference_hits`) or `below_threshold` (reported nowhere else) |
| `generator` | `uprobe-upl VERSION` |
| `protocol_name` | the protocol name |
| `status` | `ok`, `partial`, `no_probes`, `no_target_sequences`, `error` |
| `message` | one sentence for people |
| `stopped_at`, `error` | on `error`: the step that failed and `CODE: message`; else `null` |
| `inputs` | `genome` (the `reference` name), `extract_source`, `target_length`, `step`, `requested_targets`, `valid_targets`, `invalid_targets` |
| `counts` | `requested_targets`, `valid_targets`, `candidate_windows`, `probes_constructed`, `final_probes`, `targets_with_probes` |
| `stages` | array of `{stage, step, before, after, removed}`: all requirements as one stage `Filters`, then one stage per `select` step |
| `targets` | per target: `candidate_windows`, `after_stage` (rows after each stage), `final`, `requested_probes`, `top_removal_stage` |
| `thermo.salt_by_stage` | when thermodynamic backends run, the salt model by backend, measurement or step, and `at` or `wash`. Hairpin competitors always use SantaLucia. |
| `attributes` | per measurement of `summary(columns:)`, over the emitted units: `count`, `min`, `median`, `max`, `mean`, `std`, rounded to 4 decimals |
| `output_files` | `tsv` (file name or `null`), `summary`, `lock` (the file name; `null` when the run failed: status `error` writes no lock, `lock.md`) |
| `flags` | `no_filtered_probes` |
| `warnings` | array of `{code, message, ...}` with the 0.7.0 codes `no_candidate_windows`, `stage_removed_all`, `targets_without_probes`, `fewer_probes_than_requested`, `multi_site_oligos` |
| `relax`, `targets.<t>.relax_level_reached`, `targets.<t>.relax_level_used` | only with a `relax` declaration: `threshold` (as written), `levels` (`level`, `changes`, `targets` it ran for), `targets.<t>` = `{threshold, level_reached, level_used, final, by_level, reached_threshold}`, `measurements` = `{computed, reused}`. `level_reached`: the last level evaluated for the target (0: it had enough units as written); a level can be evaluated and admit nothing. `level_used`: the highest level a unit of the final table comes from, i.e. the largest value of the column `relaxed` among the target's rows (0: every row is from the protocol as written, also when the target has no row). `level_used <= level_reached`. `by_level[k]`: units of the final table admitted by level `k`. `targets.<t>.relax_level_reached` and `targets.<t>.relax_level_used` repeat the two numbers. Until `upl_summary_version` 2 the first was `relax.targets.<t>.level` and `targets.<t>.relaxed`, and the second was not reported |
| `modifications` | only when an emitted oligo has a `modify`: per such oligo the entries as declared, 5' end, internal entries in the order written, 3' end: `position` (`5prime`, `3prime`, `internal`), `type`, `name` or `name_from` (a `text` column, `TABLE.column`), for an internal entry `rule` (the position argument in canonical text) and `of`, and `units`, the number of emitted rows with at least one site of the entry. The key does not exist otherwise, so `upl_summary_version` is not raised for it |
| `notes` | run-time diagnostics (`W0740`, `W0741`): `{code, message}` |
| `execution` | `passes` (the plan passes applied) and `steps`: one `{step, detail, before, after, removed}` per schedule step that can remove rows |

Stage names are those of 0.7.0: `Filters`, `Remove overlap` (`spacing`), `Equal spacing`
(`take_evenly`), `Homogeneity` (`take_uniform`), `Sort` (`order`); `take_best` has no 0.7.0
stage and is named `take_best`; an external step is named
`plugin.function`. `execution` is the only part that depends on whether the plan was
optimised; everything else, and the table, is the same for both.

0.7.0 fields that are left out: `started_at`, `finished_at`, `duration_seconds` (clock),
`uprobe_version` (see `generator`), `inputs.genome_source`, `inputs.transcripts`, and, in the
`upl` profile, `inputs.hybridization*`, `flags.raw_file` and the `html`, `xlsx` and raw
entries of `output_files`. The `uprobe` profile (YAML input) has `inputs.hybridization` and
`inputs.hybridization_conditions` as 0.7.0 writes them, the 0.7.0 warning
`provisional_probe_index_values`, `output_files` naming the workbooks, the report and the
raw files as 0.7.0 (`null` for a file not written), `flags.raw_file`, and the `excel_limits`
warning (`yaml.md` 3b).

## 4. What is checked against U-Probe

The reference is U-Probe main, the successor of 0.7.0 with the fixes of #57 and #58
(`python-behaviours.md`); `parity.md` names the commit.

`crates/upl-exec/tests/differential.rs` migrates each of the 150 protocols of
`crates/upl-exec/tests/corpus/` with `upl-migrate`, runs it with and without the passes, and
compares with what `uprobe run` wrote (`tests/golden/NAME/`, made by
`tools/gen_run_golden.py`; versions in `tests/golden/VERSIONS.json`): rows and their order,
sequences, integers, floats within 1e-6, exit code, `status`, `counts`, `stages`, the warning
codes and the per-target counts. It prints one line per protocol: exact, documented
difference (with its code) or excluded (with the reason), and fails on anything else. The
documented cases are the entries of `python-behaviours.md` that UPL does not reproduce.

The golden data was made on macOS arm64 with the versions in `VERSIONS.json`, by U-Probe main
at the commit recorded there (`uprobe_commit`; the successor of 0.7.0 with #57 and #58). Every
sort is stable since #57, so no row order depends on the platform any more
(`python-behaviours.md`, "What is platform-specific in the golden data").

Minimum genome entry for running 0.7.0 on literal targets: the protocol needs
`genome: NAME`, and `genomes.yaml` an entry `NAME: {fasta: PATH, gtf: PATH, align_index: []}`.
Both paths must exist but are never opened (empty files do); without the key `align_index`
0.7.0 stops with `KeyError`.

## 4a. Running against a reference

`uprobe-upl run FILE.upl --genomes genomes.yaml [--continue-invalid] [--cache-dir DIR] -o OUT`.
`--genomes` names a 0.7.0 `genomes.yaml`; of an entry `fasta`, `gtf`, `index_dir` and `indexes` are read, `align_index` and `jellyfish` are
accepted without effect (indexes are found on disk, never built by a run), other keys
are noted (`W0600`). Relative paths of the registry are relative to the registry file, a relative
`mask:` to the directory of the protocol. The FASTA is read through its `.fai` (created next to
it when missing or older; never loaded whole); a bgzip FASTA
(`.fa.gz`) is read by position when `samtools faidx` has written its `.fai` and `.gzi` next to
it (neither is built here; one older than the FASTA is refused); plain gzip, or bgzip without
both indexes, is rejected (`E0602`, naming the missing file and the command). The GTF may be `.gz`; its parsed model is cached in `<gtf>.uplgtf`, or under
`--cache-dir`, keyed by size, mtime and a hash of the first and last MiB. `uprobe-upl reference
NAME --genomes FILE` prints what a reference holds and the parse and cache-load times.
Outputs: the table, `summary.json` and `<protocol>.lock.json` (`lock.md`).

The differential test `crates/upl-exec/tests/reference.rs` runs the 113 protocols of
`tests/ref_corpus/` against the golden output of `uprobe run` (U-Probe main,
`tools/gen_ref_golden.py`): 113 exact, no documented difference, none excluded; floats within
1e-6 (largest seen 5.7e-14). The differences with 0.7.0 on UTR transcript names, regions past
their contig and targets on a missing sequence (`python-behaviours.md` 19-21) are fixed
upstream: both sides name the transcript, and both stop at `validate_targets` with an invalid
target (`E0604`).

## 4b. Alignment measurements

`mapped_genes`, `mapped_sites`, `kmer_count`, `pool_limit` and `avoid_clusters` run through
Bowtie, Bowtie 2 and Jellyfish (`align.md`). `uprobe-upl reference build NAME --genomes FILE
[--index ...] [--protocol FILE.upl] [--threads N]` builds the indexes; `run --threads N` sets
the threads of the searches (the results do not depend on it). `run` builds a missing index only with the `uprobe` profile or
`--build-missing` (`align.md` 3; otherwise `E0751` names the command). `summary.json` gains `off_targets` (the 0.7.0 object: per
`mapped_genes` measurement the aligner, the program, strand, number of off-target genes, copies and
expression counts, over the candidates that reached the measurement: see below; and
`gene_expression`), the 0.7.0 warning codes `off_target_genes_not_in_expression_table`,
`targets_not_in_expression_table`, `copies_not_checked`, and `external_programs`
(`seconds`, `calls`: wall time inside the child processes).

**`aligner` and `program`.** `aligner` is the kind of search under the name 0.7.0 gives it,
not the program that ran: `bowtie` is the end-to-end search with a number of mismatches,
`bowtie2` the local one, whichever back end answered, so that the object can be compared
with a 0.7.0 summary. `program` is what answered: `bowtie`, `bowtie2`, or `upl-index` for the
in-process index (`--backend native`, or `auto` finding it ready; `native-index.md`), the
same word as `backends[].program` of the lock file. 0.7.0 has no such key.

**What the off-target statistics describe.** One definition for every plan: the statistics
of a `mapped_genes` measurement describe the candidates that reached the measurement at its
first evaluation, and `off_targets.attributes.<m>.candidates_measured` says how many that
was. In the plan as lowered (`--no-opt`) every candidate window reaches every measurement:
`candidates_measured` equals `counts.candidate_windows` and the numbers are those of 0.7.0
(`python-behaviours.md` 33). An optimised plan measures after the filters that do not need
the measurement, so `candidates_measured` is smaller and the counts (`off_target_genes`,
copies, expression counts) cover those candidates only; the settings (`aligner`, `strand`,
`max_mismatches`, `absent`, `max_gap`) are the same. The table and every other field of the
summary do not depend on the mode. The differential test compares all statistics on the plan
as lowered, and on the optimised plan the settings always and the counts whenever it measured
every candidate.

`fold` runs through RNAfold (in process with `--backend native|auto`, `native-fold.md`) and
`cross_hybridization` through blastn (`align.md` 7);
`summary.json` gains `optimizer.cross_hybridization` and `optimizer.isoform_coverage` (the
0.7.0 objects) and `inputs.isoform_coverage`. `take_uniform` writes `optimizer.homogeneity`,
0.7.0's object per target: `input_units`, `requested_units`, `output_units`, `shortfall`,
`normalization`, `properties`, `weights` (normalised), `loss`, `input_attribute_statistics` and
`attribute_statistics` (`mean`, `std`, `variance`, `min`, `max`; population statistics),
attributes under their UPL names, under the YAML names in the `uprobe` profile. The loss of a
single property sums pairwise as NumPy does. Compared within 1e-9 for the 16 literal
protocols with homogeneity (`tests/differential.rs`) and the 6 of `tests/align.rs`.

The differential test `crates/upl-exec/tests/align.rs` runs the 146 protocols of
`tests/align_corpus/` against `uprobe run` (U-Probe main, `tools/gen_align_golden.py`): 146
exact, none excluded. `mapped_sites` reads carry the names U-Probe gives them since #58
(`s` + 20 hex digits of the SHA-1 of the sequence), so the lists of sites are equal in content
and order (`python-behaviours.md` 30). `spec/parity.md` (`tools/parity_report.py`) lists every
suite per U-Probe feature.

## 4c. Timings

Times are not reproducible, so they are never part of `summary.json` (apart from the
`external_programs.seconds` it always had) or of the lock file. The run log (standard error)
ends every schedule step with its wall-clock seconds, and an alignment measurement is followed
by a line with its parts. The reference check of the auxiliary sequences and of the
design-level oligos (`W0610`, `encoding.md` 7, `upl.md` 21.5) is not a schedule step but is
logged like one, after `emit` and before what it found: a line `reference` with what was
checked, the number of sequences and of transcripts read, and its seconds, followed by its
parts and by one line with what it found (`note: reference check of the ...`: the sequences, the
transcript bases, the threshold, how many sequences reach it and the largest shared run). It reads every transcript of the reference, so on a whole annotation it is the slowest
part of a small run (about 7 s for the human transcriptome). `uprobe-upl run --timings` also
writes `timings.json` into the output directory:

```json
{"unit": "seconds (wall clock)", "threads": 8, "total": 9.1,
 "phases": {"bind_reference": 0.2, "bind_backends": 0.1, "schedule": 8.7, "report": 0.1},
 "steps": [{"seq": 6, "action": "measure", "step": "measure `target_mapped_genes`",
            "rows_before": 61493, "rows_after": 61493, "seconds": 8.6,
            "parts": {"aligner_process": 6.9, "parse_hits": 0.8, "...": 0}}]}
```

Parts of an alignment measurement: `gene_table` (reading the annotation's genes, the expression
table), `write_reads` (the thread that feeds the reads to the program; concurrent with the next
two, so it is not part of the sum), `aligner_process` (wall time of the search less
`parse_hits`: what the program itself costs), `parse_hits` (this process reading the program's
lines), `store_hits`, `group_hits` (hits per distinct sequence or unit), `gene_aggregation`,
`copies` (`exempt: copies(...)`: reading `transcript.fa` and sharing k-mers), `details` (counts
and the off-target lists), `other`.

When a reference check ran, the top level has `reference_check`: one entry per check
(`step`, `sequences`, `transcripts`, `seconds`, and `parts`: `gene_table`, reading the genes
of the annotation; `transcripts`, reading the exon lines and splicing the transcripts from
the FASTA; `scan`, looking for shared runs). Their sum is the phase
`phases.reference_check` and is part of `total`; both are absent when no check ran.

The step of an external measurement has `cache` (`items`, `hits`, `misses`, `plugin_calls`,
`stored`), and the top level `plugin_cache` with the totals and one entry per measurement: the
use of the cache of plugin results (`extern.md` 7.5). The run log shows the same counts.

## 5. Nodes refused before the run

Checked before any work; one diagnostic per plan node, naming the node and what is missing.

| Code | Node |
|---|---|
| `E0740` | reserved (was: sources other than `literal()`; every source is executable now) |
| `E0741` | an alignment measurement without a reference |
| `E0742` | reserved (was: `cross_hybridization`, `isoform_coverage` on gene targets) |
| `E0743` | an external function that asks for the reference |

A function of a registered plugin is executed whatever its name. `isoform_coverage` reports
literal and region targets as `not_applicable` (`W0740` when no target is a gene). The lock file (`lock.md`) and the cache
of external results (`extern.md` 7) are implemented; what the plugin interface leaves out is
listed in `extern.md` 9.
