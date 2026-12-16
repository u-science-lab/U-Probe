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
A measurement nothing reads does not appear (and gets no column). Warnings `W0101`/`W0102`:
`references/upl/diagnostics.md`.

## Files of a run

`uprobe-upl run protocol.upl -g genomes.yaml -o out/run1` writes into `out/run1`:

- `<protocol>_probes.tsv`: the final table (not written when there is no probe);
- `summary.json` (also on standard output with `--json`; the log goes to standard error);
- `<protocol>.lock.json`;
- with `--timings`, `timings.json` (wall-clock seconds per step).

File names carry no time stamp: the same protocol gives the same bytes, and a second run into the
same directory overwrites the first. Use a new `-o` per run.

| Exit | Meaning | `status` |
| --- | --- | --- |
| 0 | probes designed | `ok`, or `partial` (a target has no probe or fewer than its `take_evenly` / `take_uniform` asked for, or targets were skipped with `--continue-invalid`) |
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

- A probe id is `<target>_<index>`; there is no id column. Modifications declared with `modify`
  are not in the table, the summary or the lock file: read them from the protocol or `explain`.
- Rows are in `order(...)` order when the protocol sorts, all targets together: sort by `target`,
  `start` to see the tiling. Gap between neighbours = next `start` - previous `end` - 1.
- An oligo that occurs at several places of its target (internal repeat) is one row; the table has
  no column listing its other sites: `check_probes.py --transcripts` finds them.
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
- `off_targets.attributes.<m>`: `aligner`, `max_mismatches`, `strand`, `off_target_genes`,
  `copies` and `copies_not_exempt` (with the reason: `protein_coding`, `unknown_biotype`),
  expression counts (`below_min_value`, `below_target_fraction`, `missing_from_table`),
  `candidates_measured` (the statistics describe the candidates that reached the measurement,
  i.e. those left by the cheaper filters).
- `relax`: `threshold`, `levels` (`level`, `changes`, the `targets` it ran for), `targets.<t>` =
  `{threshold, level, final, by_level, reached_threshold}`: `level` is the last level *tried* for
  the target, `by_level[k]` the units level `k` admitted (the column `relaxed` of each row).
- `optimizer.cross_hybridization` (`conflicts_before`, `conflicts_after`,
  `allowed_interaction_count`, `removed_units`, `per_target_counts`) and
  `optimizer.isoform_coverage.<target>` (`status`, `isoform_probe_counts`, `isoform_coverage`,
  `effective_isoform_coverage`, `covered_isoforms`, `total_isoforms`) when those steps ran;
  `take_uniform` writes no `optimizer` entry: compare the `attributes` statistics (`std`, `min`,
  `max`) of its measurements.
- `reference`: name, registry, and for `fasta` and `gtf` path, size and `sha256`; `generator`:
  the compiler version. The conditions of each Tm are in the protocol (`explain`), not in the
  summary.

## The lock file and repeating a run

`<protocol>.lock.json` records the compiler version, the hash of the protocol file and its
imports, the plan, the reference files, the indexes and programs (`backends`), the plugins and the
table (`output.sha256`, `rows`). Deliver it with the table.

```bash
uprobe-upl run protocol.upl -g genomes.yaml -o out/run1 --locked   # same inputs? then same table, else exit 1
uprobe-upl lock verify out/run1                                    # the table still matches its lock
uprobe-upl lock diff out/run1/NAME.lock.json out/run2/NAME.lock.json
```

`--locked` lists every difference (what, locked value, current value) and writes nothing when one
is found. A lock made with one back end differs from a run with the other in the `backends`
entries, although the tables are equal: repeat a run with the `--backend` it was made with.
