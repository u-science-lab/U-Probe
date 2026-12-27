# Reading the outputs: explain, plan, table, summary.json, lock file

Read this after `uprobe-upl explain`, `plan` or `run`, to know what each output says and where to
look when a target is short. What to change then: `references/upl/troubleshooting.md`.

## `uprobe-upl explain protocol.upl`

The resolved protocol, in dependency order. Each argument is followed by `[written; type]` or
`[default; type]`, each sequence by its static length (`[length 20 nt]`), each `from` by its
source. Read it before the first run:

```text
site = windows    [length 52 nt]
    (source): mrna(transcripts: mane)    [written; mrna(...)]
    step: 1 nt    [default; length]
oligo probe_odd = ...    [length 45 nt]
measure genes = mapped_genes    [int]
    strand: sense    [written; enumeration]
known only after binding to a reference
  - gene `GAPDH` is in the annotation of `hg38`
  - gene `GAPDH` has a `MANE_Select` transcript, or else an `Ensembl_canonical` one
```

- Oligo lengths are what will be ordered: compare them with the method (a 45-nt HCR oligo = 18 +
  2 + 25). A range (`[length 38 .. 42 nt]`) means the length varies per target or candidate.
- The last block lists what `check` cannot know and `run` verifies first.
- `explain --json` has the same content (`declarations`, `targets`, `after_binding`).

## `uprobe-upl plan protocol.upl`

One line per node, in the order of execution: `extract`, `measure` (with `cheap`, `align` or
`heavy`, the back end, and "once per distinct" sequence), `filter` (each `require`, placed directly
after the measurement it waits for, cheapest first), `build`, the `select` steps, `finalize`
(`index`), `emit` with the columns of the table. Use it to see the cost: the `align` measurements
dominate the run time, and the filters listed before them reduce the number of candidates they see.
A measurement nothing reads does not appear (and gets no column). A protocol with design-level
oligos has a last block, `design-level oligos (built and checked once, before any window is cut)`,
with their builds, measurements and `require`s per level. Warnings `W0101`/`W0102`:
`references/upl/diagnostics.md`. `plan --json` (schema `compiler/spec/plan.md`) carries `sha256`:
the hash of the plan as the lock file records it (`plan.sha256` of the lock that `run` writes for
the same protocol and passes).

## Files of a run

`uprobe-upl run protocol.upl -g genomes.yaml -o out/run1` writes into `out/run1`:

- `<protocol>_probes.tsv`: the final table (not written when there is no probe);
- a run that fails (exit 1, `status: error`) leaves `summary.json` only, with `stopped_at`
  and `error`: no table and no lock, and those of an earlier run in the directory are
  removed. The log line reads `wrote .../summary.json (status `error`: ...)`;
- `<protocol>_design_oligos.tsv`, only when the protocol declares design-level oligos
  (`oligo NAME per ...`): one row per oligo and instance, columns `oligo`, `level`
  (`design` / `target` / `row` / `element`), `table`, `row` (`ROW[k]` for element `k` of a list), `targets`, `sequence`, `length`,
  `modifications` (when one is modified: the same JSON cell as `OLIGO.modifications`) and one column per measurement of such an oligo
  (a `cross_dg` / `cross_bound` measurement is followed by `NAME.partner`: the instance its value is against).
  These oligos are ordered once each; they are not in the probe table;
- a `complex_fraction` / `complex_dg` measurement is an ordinary column of the probe table
  (of the second table when all its strands are design-level oligos). The lock lists its
  approximations under `flags_used` (`complex_declared_helices`, `complex_junction_declared`,
  `complex_helix_ends_blunt`, ...) and the model under `parameters.complex`; the junction
  energy and its source are in the plan. The values are uncalibrated: a ranking, not a yield;
  one evaluated as identical sites (copies, `complex_occupancy`, `then:`) has
  `complex_independent_sites`, `complex_bridging_not_modelled` and, with `then:`,
  `complex_equilibrium_steps`, and its model under `parameters.complex_sites`: an
  equilibrium, which says nothing about survival through a wash;
- `summary.json` (also on standard output with `--json`; the log goes to standard error);
- `<protocol>.lock.json`;
- with a `codebook`: `<protocol>.codebook.tsv`, `.codebook.merlin.csv`, `.codebook.starfish.json`,
  `.rounds.tsv`; with a generated table (`table T = orthogonal(...)`): `T.tsv`
  (`compiler/spec/encoding.md` 8);
- with `--timings`, `timings.json` (wall-clock seconds per step, and of the reference check of
  auxiliary sequences and design-level oligos, `reference_check`).

File names carry no time stamp: the same protocol gives the same bytes, and a second run into the
same directory overwrites the first. Use a new `-o` per run.

| Exit | Meaning | `status` |
| --- | --- | --- |
| 0 | probes designed | `ok`, or `partial` (a target has no probe or fewer than its `take_evenly` / `take_uniform` / `take_best` asked for, or targets were skipped with `--continue-invalid`) |
| 1 | error | `error` with `stopped_at`, `error` when the run had started; before that only the diagnostic on standard error |
| 2 | usage error, unreadable file | no summary |
| 3 | finished without any probe | `no_probes`, `no_target_sequences`, `no_valid_targets` |

## The table

Tab-separated, one row per unit, in the order the `select` block leaves it.

| Column | Content |
| --- | --- |
| `target` | target name |
| `site`, `site.<part>` | the window on the target, sense strand, 5'->3', and its parts |
| `start`, `end` | 1-based inclusive position of the window along the target (the spliced transcript when one transcript is tiled; the region; the literal sequence) |
| `index` | number of the unit within its target, from 1 |
| `relaxed` | only with `relax`: the level that admitted the unit (0 = the protocol as written) |
| `transcripts` | RNA sources: ids of the transcripts the window lies on, joined by `;` |
| `segment`, `segment_start`, `segment_end` | RNA sources: the annotation segment(s) `chrom:start-end(strand)` and the position within |
| `chrom`, `strand`, `genome_start`, `genome_end` | reference coordinates the window covers (a junction window spans the intron) |
| one per `oligo`, then one per `part` | sequences 5'->3', under their UPL names |
| one per measurement, in declaration order | numbers without unit (`C`, `kcal/mol`, `nt`); `true`/`false`; empty = undefined |
| `<measure>.off_targets`, `.copies`, `.unexpressed`, `.hit_transcripts`, `.sites` | detail columns of `mapped_genes` / `mapped_sites`; `<measure>.<key>` for details of an external measurement |

- A probe id is `<target>_<index>`; there is no id column.
- An oligo with a `modify` has the column `<oligo>.modifications` directly after it; the oligo's
  own cell stays the plain sequence. A cell is a JSON array, one record per modified site of
  that row: `{"probe", "type", "position": "5prime" | "3prime" | "internal", "name"?,
  "at_base"? | "after_base"?}`, 5' end first, internal sites 5'->3', 3' end last; `at_base` is
  the number of a modified base, `after_base` the base before a modified bond, from 1 at the 5'
  end. Rules (`every`, `each`, `of:`, `boundary`) are written out site by site, so rows can
  differ. `summary.json` -> `modifications` lists the entries as declared with `units`, the
  rows that carry each. A YAML protocol run with the `uprobe` profile has no such column.
- Rows are in `order(...)` order when the protocol sorts, all targets together: sort by `target`,
  `start` to see the tiling. Gap between neighbours = next `start` - previous `end` - 1.
- An oligo that occurs at several places of its target (internal repeat) is one row. When a kept
  oligo binds several sites, the table ends with `n_sites` and `sites` (`start-end;...` along
  the target; `1` and the row's own site for the others), as U-Probe's `n_sites`/`oligo_sites`.
- `--profile uprobe` on a `.upl` file (for tools that read U-Probe 0.7.0 tables) writes
  `probe_id`, `target`, `sub_region`, `target_region` (= `site`), `start`, `end`,
  `transcript_names`, `n_trans`, `exon_name` and the layout parts as `target_parts.<p>` first, then
  every other column of this table (oligos, parts, measurements, `index`, ...) under the names used
  here. Nothing is left out; `check_probes.py` expects the default table.
- There is no raw (pre-filter) table in this profile. To see why candidates fail, use
  `targets.<t>.after_stage`, `execution.steps` (below) and, for one requirement, a scratch copy of
  the protocol with that `require` removed and neither `select` nor `relax` (without `select` every
  passing candidate is written; a `relax` left behind then fails with `E0523`).

## `summary.json`

Keys to read first:

- `status`, `message`, `stopped_at`, `error`.
- `warnings[].code`: `invalid_targets`, `no_candidate_windows`, `stage_removed_all`,
  `targets_without_probes`, `fewer_probes_than_requested` (with `counts` per target),
  `off_target_genes_not_in_expression_table`, `targets_not_in_expression_table`,
  `copies_not_checked`, `multi_site_oligos` (a kept oligo binds several sites of its target, an
  internal repeat; it counts once), `duplicate_gene_names`. `notes[]`: run-time diagnostics
  (`W0741` candidates dropped by a plugin).
- `targets.<name>`: `candidate_windows`, `after_stage` (count after each stage), `final`,
  `requested_probes`, `top_removal_stage`, `transcripts` (`selection`, `chosen_by`, `ids`),
  with `relax` also `relaxed`.
- `stages`: before/after/removed per stage, all targets together. All requirements are one stage,
  `Filters`; then one per select step (`Remove overlap` = `spacing`, `Equal spacing` =
  `take_evenly`, `Homogeneity` = `take_uniform`, `Sort` = `order`).
- `execution.steps`: every filter on its own (`detail` names the requirement) with rows before and
  after, in the order the plan ran them: this is where you see which `require` removed the
  candidates. A later filter only sees what the earlier ones left.
- `attributes`: count, min, median, max, mean, std of the `summary(columns:)` measurements over the
  final table.
- `off_targets.attributes.<m>`: `aligner` (the kind of search as 0.7.0 names it: `bowtie` end to
  end, `bowtie2` local), `program` (what answered: `upl-index` for the built-in index), `max_mismatches`, `strand`, `off_target_genes`,
  `copies` and `copies_not_exempt` (with the reason: `protein_coding`, `unknown_biotype`),
  expression counts (`below_min_value`, `below_target_fraction`, `missing_from_table`),
  `candidates_measured` (the statistics describe the candidates that reached the measurement,
  i.e. those left by the cheaper filters).
- `relax`: `threshold`, `levels` (`level`, `changes`, the `targets` it ran for), `targets.<t>` =
  `{threshold, level_reached, level_used, final, by_level, reached_threshold}`: `level_reached` is
  the last level *tried* for the target, `level_used` the highest level a row of its final table
  comes from (the largest `relaxed` of its rows; a level can be tried and admit nothing, so
  `level_used <= level_reached`), `by_level[k]` the units level `k` admitted (the column `relaxed`
  of each row). `targets.<t>.relax_level_reached` / `relax_level_used` repeat them. Report
  `level_used` as "what was relaxed"; `level_reached > level_used` means the later levels did not
  help. (Summaries with `upl_summary_version` <= 2 had only the first, as `level` and
  `targets.<t>.relaxed`.)
- `optimizer.cross_hybridization` (`conflicts_before`, `conflicts_after`,
  `allowed_interaction_count`, `removed_units`, `per_target_counts`) and
  `optimizer.isoform_coverage.<target>` (`status`, `isoform_probe_counts`, `isoform_coverage`,
  `effective_isoform_coverage`, `covered_isoforms`, `total_isoforms`) when those steps ran;
  `take_uniform` writes no `optimizer` entry: compare the `attributes` statistics (`std`, `min`,
  `max`) of its measurements.
- `accepted_reference_hits` (only with `accept reference_hits`, `language.md`): per accepted
  sequence `name`, `declaration` and `declared` (the table or oligo with the clause), `reason`,
  `hits` (transcripts sharing a run of `max_shared` nt or more, the threshold applied to this
  sequence) and `shared` (the longest run). Report these to the
  user with the reason: they are hits the protocol chose to keep. A `W0610` entry of `warnings`
  is a hit nobody accepted (`max_shared` is its threshold, `hits` the transcripts that reach
  it); a `W0611` entry is a clause that accepted nothing.
- `reference_check` (whenever the reference check ran): per check (`auxiliary sequences`,
  `design-level oligos`) the `transcript_bases` of the reference, `at_or_above_threshold`,
  `largest_run`, and for every checked sequence `name`, `length`, `threshold`, `longest_run`
  (`null` under 14 nt) with its `transcript`, `gene` and `orientation`, `hits` and `result`
  (`warned`, `accepted`, `below_threshold`). The threshold is 14 nt on a small reference and
  grows with the reference and the sequence (18 nt for a 20-mer on the human transcriptome),
  so that only a run longer than a random sequence would share is warned. A `below_threshold`
  sequence with a run of 16 or 17 nt is not an error, but say it when the user asks how
  specific a readout or an amplifier is: the run is exact, and whether it binds was not
  computed. The run log has the same in one line (`note: reference check of the ...`).
- `modifications` (an emitted oligo has a `modify`), `design_oligos` (file, rows, the oligos
  with their instances), `encoding` (with a codebook: construction, size, loads per slot, spots
  per round), `notices` (the HCR / SABER patent notice: pass it on), `output_files`.
- `reference`: name, registry, and for `fasta` and `gtf` path, size and `sha256`; `generator`:
  the compiler version. The conditions of each Tm are in the protocol (`explain`), not in the
  summary.

## The lock file and repeating a run

`<protocol>.lock.json` records the compiler version, the hash of the protocol file and its
imports, the plan, the reference files, the indexes and programs (`backends`), the plugins and the
table (`output.sha256`, `rows`), and for a protocol with design-level oligos their table
(`design_oligos.sha256`, `rows`), and the accepted reference hits the protocol declares
(`source.accepted_reference_hits`). Deliver it with the table.

```bash
uprobe-upl run protocol.upl -g genomes.yaml -o out/run1 --locked   # same inputs? then same table, else exit 1
uprobe-upl lock verify out/run1                                    # the table (and the design-oligo table) still matches its lock
uprobe-upl lock diff out/run1/NAME.lock.json out/run2/NAME.lock.json
```

`--locked` lists every difference (what, locked value, current value) and writes nothing when one
is found. A lock made with one back end differs from a run with the other in the `backends`
entries, although the tables are equal: repeat a run with the `--backend` it was made with
(`--locked` refuses the other one, `E0761`).

`lock diff` prints one line per difference and a verdict; exit 0 = no real difference:

| Line | Meaning |
|---|---|
| `error[E0761]` / `error[E0762]` | real difference: an input, or the table (`output.sha256`) |
| `note[W0762] ... (equivalent back end, equal output checksums: same result expected)` | one run used Bowtie 1 / Jellyfish, the other `--backend native`, and both tables have the same checksum: not a difference of the result |
| `note[W0760]`, `note[W0761]` | platform, file locations, names; a value one lock does not record |

Last line: `equivalent: 0 error-class difference(s), N note(s) (K of an equivalent back end: same
result expected)` or `different: ...`. A back-end change with differing table checksums is
reported as errors: then the two runs did not give the same probes. `--json`: `class` and
`same_result_expected` per difference.
