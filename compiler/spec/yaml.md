# YAML protocols in the compiler: what is supported, what differs from Python

U-Probe protocol YAML is a permanent input of the compiler, next to UPL. A YAML user runs
`uprobe-upl run -p protocol.yaml -g genomes.yaml -o results` in place of `uprobe run ...` and
gets the table `uprobe run` writes, without seeing UPL. This file states what that means
exactly. The reference is U-Probe main at the commit named in `parity.md`.

## 1. The two front ends

```
protocol.upl  --parse-------------------------------.
                                                     >-- check (HIR) -- plan -- optimise -- execute
protocol.yaml --translate (upl-migrate) -- parse ---'            |                           |
                 + source map (UPL offset -> YAML path)       diagnostics                 output
                 + 0.7.0 column list                        at the user's file            profile
```

Crate `upl-front` is the one entry (`upl_front::load`). It returns the checked protocol, the
source map and the output profile; `check`, `explain`, `plan`, `run` and
`reference build --protocol` all call it. Nothing after the front end knows which language
the protocol was written in, except the writer of the output table.

| Question | Answer |
|---|---|
| Format | `.upl` is UPL; `.yaml` / `.yml` is YAML; `--format upl\|yaml` overrides. Another extension: the content decides (a first line `protocol NAME` is UPL, anything else YAML) and a note says so. |
| Profile | YAML input: `uprobe`. UPL input: `upl`. `run --profile upl\|uprobe` overrides (for YAML; a UPL file has no 0.7.0 column list, so `uprobe` on UPL input writes only the bookkeeping columns and is not useful). |
| `fmt` | UPL only. On a YAML file: exit 2 and a message that names `migrate`. |
| `migrate` | Unchanged: the explicit translation, UPL on standard output, every note on standard error. |
| `--show-upl` | Prints the UPL the YAML was translated to (standard error). |
| `--notes` | Also prints the informational notes of the translation (`M....` with severity note). |

For the `uprobe` profile the translation differs from `migrate` in two ways, both so that the
table has the columns of 0.7.0: every part of a probe is a named part (0.7.0 writes one
column per part), and the automatic `tm_diff` column is always declared. The plan is
optimised without the pass `dead`, because 0.7.0 computes and writes every attribute, also
one nothing reads; for the same reason `W0001` (a measurement nothing reads) is not reported.

## 2. Diagnostics

Every diagnostic on a YAML protocol is shown at the YAML file:

```
error[E0402]: probes.probe.bind: position 45 is outside `target_region`, whose length is 30 nt
  --> protocol.yaml:20:7
    |
 20 |       bind:
    |       ^^^^
```

- The translation records, for every declaration, target and `post_process` step it writes,
  the YAML path it came from (`Migration::origins`: offset in the UPL text, YAML path). A span
  of the checker, the planner or the executor belongs to the last entry at or before its
  start. The path is resolved in the YAML text to the line and column of its key; when a
  part of the path is not in the file (a generated attribute, a default), the deepest key
  that exists is shown; when none exists, the path alone (`--> protocol.yaml (attributes.x)`).
  A position in the generated UPL is never shown.
- Diagnostics of binding the reference (`E0600`-`E0602`, `W0600`), which have no span, are
  shown at the `genome` key.
- Wording: UPL terms with a YAML counterpart are replaced (`measurement` -> `attribute`,
  `oligo` -> `probe`, `` `site` `` -> `` `target_region` ``, `` `require` `` -> filter,
  `` `select` `` -> `` `post_process` ``, step names -> their YAML names, `reference` ->
  `genome`), and names the translation changed are written as in the YAML (`probe_bind` ->
  `probe.bind`). The list is `crates/upl-front/src/words.rs`; a term not in it is shown as
  the checker wrote it.
- Migration diagnostics keep their codes (`M0001`...) and are errors and warnings of the YAML
  file. Notes (exact translations: renames, defaults written out) are hidden unless
  `--notes`. An error of the checker on the translation (`M0099` in `migrate`) is shown with
  the checker's own code and message (`E0208`, `E0402`, ...), at the YAML key.
- `check --json` gives each diagnostic `path` (YAML key path) and `span` (`from`/`to` line
  and column in the YAML), and each file its `format`.

Snapshots of 25 mistakes: `crates/uprobe-cli/tests/yaml_snapshots/`.

## 3. Output of the `uprobe` profile

### Files

| `uprobe run` writes | `uprobe-upl run` on YAML |
|---|---|
| `<name>_<YYYYmmdd_HHMMSS>_probes.tsv` | `<name>_probes.tsv` (reproducible: the same protocol gives the same file). With `--python-names`: `<name>_<YYYYmmdd_HHMMSS>_probes.tsv`, local time, as Python. The names differ only by the time stamp. |
| `summary.json` | `summary.json` (section "summary.json" below) |
| `<name>_<time>.xlsx`, the HTML report | not written |
| `--raw`: `<name>_<time>_raw.tsv`, `_raw.xlsx` | not written; `--raw` is accepted with a warning |
| - | `<name>.lock.json` (`lock.md`) |

Default output directory: `./results` for YAML input (as `uprobe run`), `.` for UPL input.

### Columns

Same names, same set, same order as 0.7.0. All are produced; none is left out.

| Column(s) | How the compiler derives it |
|---|---|
| `probe_id` | `<target>_<n>`: `n` numbers the windows of the target in extraction order, counting windows a mask drops; with a layout `<target>_<n>__layout<k>`, `k` the layout among those of the window length |
| `target`, `target_region`, `start`, `end` | the UPL `target`, `site`, and for RNA sources `segment_start`, `segment_end` (literal targets and `genome`: `start`, `end`) |
| `sub_region` | `start-end` (literal, `genome`), `start_end` on the segment (RNA sources) |
| `exon_name` / `utr_name` | from the UPL `segment`: `<chrom without "chr">_<start>_<end>_<strand>` per piece joined by `;`; UTR: `<gene>_<start>_<end>`; `.` for a literal target |
| `transcript_names`, `n_trans` | the UPL `transcripts` joined by `, ` and their number; `custom`, `1` for a literal target |
| `target_start`, `target_end` | RNA sources: the UPL `start`, `end` (position on the target) |
| `layout_id`, `target_parts.<p>`, `.length`, `.start`, `.end` | from the UPL `site.<p>` columns |
| `<probe>.<part>`, `<probe>` | every part and probe, children before the parent, in YAML order (reverse of `M0031`) |
| attributes | in YAML order under their YAML names; `<name>_num` and `<name>` for `mapped_sites`; `<name>_off_targets`, `_unexpressed`, `_copies`, `_hit_transcripts` for off-target attributes; then `tm_diff` |
| `on_target`, `off_target`, `target_ratio` | `avoid_otp` |
| `n_sites`, `oligo_sites` | when a kept oligo binds several sites of its target |
| `probe_index` | when a probe reads `probe_index`: the UPL `index` minus 1 |

### Cell formats

- Floats are written as Python `repr` writes them, which is what pandas `to_csv` gives:
  the shortest digits that parse back to the same double; fixed notation for decimal
  exponents from -4 to 15 (`0.0001`, `63.0`, `1000000000000000.0`), otherwise
  `d.ddde-05` / `1e+16` with at least two exponent digits. An undefined value is the empty
  cell.
- Integers as digits; a column of whole numbers that has undefined cells in the final table,
  or had one in a candidate that was removed after the column was measured, is written with
  `.0`, as a pandas float column.
- Booleans `True` / `False`.
- Sequences keep the letter case of the input (section 5).

### How close

Measured by the three differential suites in YAML mode (`yaml_mode_uprobe_profile_writes_the_table_of_u_probe`
in `crates/upl-exec/tests/{differential,reference,align}.rs`; numbers in `parity.md` 1b):
of 409 protocols, 293 tables are byte-identical to the golden TSV of U-Probe, 111 have the
same header, rows and text in every cell except last digits of floats (largest relative
difference 1.4e-14; the test asserts <= 1e-9), 3 are documented differences and 2 are
excluded (section 5). The float differences are in `annealing_temperature` with formamide
through the primer3 formula (the reference suite sets `formamide_pct: 30` throughout) and in
a few `tm_diff` / free-energy sums: a different order of floating-point additions, not a
different formula.

### `summary.json`

Schema 1 of 0.7.0 (`summary.md` 3): the same keys with the same meaning for `status`,
`message`, `stopped_at`, `error`, `inputs` (targets, transcripts, source, length, step),
`counts`, `stages`, `targets`, `attributes`, `warnings`, `flags.no_filtered_probes`,
`output_files.tsv`, `output_files.summary`. In the `uprobe` profile `output_files` also has
`xlsx`, `html`, `raw_tsv`, `raw_xlsx` (always `null`: not written) and `flags.raw_file`
(`null`). Not present: `started_at`, `finished_at`, `duration_seconds` (clock; the file is
reproducible), `uprobe_version` (`generator` names the compiler instead), `off_targets`,
`inputs.hybridization`, `inputs.hybridization_conditions`, `inputs.genome_source`. Added by
the compiler: `generator`, `upl_summary_version`, `reference`, `execution`, `notes`,
`output_files.lock`. The exit codes are those of `uprobe run` (0, 1, 2, 3).

## 4. Command line: the flags of `uprobe run`

`uprobe-upl run` accepts the command line of `uprobe run` unchanged.

| `uprobe run` flag | `uprobe-upl run` | Status |
|---|---|---|
| `-p`, `--protocol FILE` (required) | `-p`, `--protocol FILE`, or `FILE` as positional argument | same |
| `-g`, `--genomes FILE` (optional) | `-g`, `--genomes FILE` | same; in addition, without `-g`, `genomes.yaml` of the current directory is used when it exists (see below) |
| `-o`, `--output DIR` (default `./results`) | `-o`, `--output DIR` | same; default `./results` for YAML, `.` for UPL |
| `--raw` | `--raw` | accepted, warning: the raw table is not written |
| `--continue-invalid` | `--continue-invalid` | same |
| `-t`, `--threads N` (default 10) | `-t`, `--threads N` (default 1) | same meaning; the default differs, results do not depend on it |
| `--json` | `--json` | same: `summary.json` on standard output, the log on standard error |
| exit codes 0 / 1 / 2 / 3 | 0 / 1 / 2 / 3 | same |
| - | `--profile`, `--python-names`, `--format`, `--show-upl`, `--notes`, `--no-opt`, `--cache-dir` | compiler only |

Other `uprobe` subcommands (`validate-targets`, `generate-targets`, `construct-probes`,
`post-process`, `generate-report`, `generate-barcodes`, `genome ...`, `agent ...`) have no
counterpart in `uprobe-upl`; `uprobe-upl check FILE.yaml` covers `uprobe validate`.

### The genome registry

`uprobe run` reads the genome configuration only from `-g/--genomes`: it has no default
path, no configuration directory and no environment variable (`uprobe/core/cli.py`). The
file `genomes.yaml` in the current directory is the default of the `uprobe genome` commands
that create it. So: `-g FILE` when given; otherwise `./genomes.yaml` when it exists (a
superset of Python, which would stop with "No genome is configured"); otherwise no registry,
which is an error only when the protocol needs a reference (`E0600`, shown at `genome`).
A protocol whose targets are all literal sequences and that has no genome-searching
attribute runs without a registry, as in Python. Entries are read as 0.7.0 reads them
(`fasta`, `gtf`, `index_dir`, `indexes`; `align.md`). Indexes are not built during `run`:
`uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.yaml` builds what the
protocol searches (PB-37).

## 5. Compatibility decisions

| Topic | Python | YAML mode of the compiler | Status |
|---|---|---|---|
| Lower-case and mixed-case literal targets | output keeps the case; attributes ignore it (#57) | `uprobe` profile: `target_region`, the layout parts and every part and probe built from them (`rc`, slices, templates) keep the case of the YAML; attributes are computed case-insensitively. The table is byte-identical (`edge_lowercase`, `edge_mixed_case`, `sp_case_insensitive`); `M0026` is not reported for such a target. The UPL profile and UPL input upper-case (`M0026`). | **implemented** |
| Lower case in `encoding` values and template text; `U`; spaces inside a sequence | kept as written | upper-cased DNA, warning `M0026` | difference, warned |
| Soft-masked reference sequence | upper-cased on extraction | same | same |
| Filter or sort key on an attribute of a part that reads `probe_index`, before selection | allowed; evaluated under extraction-order numbering; warning `provisional_probe_index_values` | the filter or sort key is left out with warning `M0014` at its YAML key; the run goes on, so other probes can be kept (`pi_sort_on_indexed_part`, `pi_attribute_on_indexed_part`) | **not implemented**: the plan numbers units in `finalize`, after selection; a provisional numbering needs a second index column and a second build of every index-dependent part before selection (a plan change, not a front-end one). Kept as a warning, not silent. |
| `base_fraction` with `positions` of mixed sign (`[5, -5]`) | accepted unchecked (PB-12) | error `E0208` at the attribute | **not implemented**: clear error. The range depends on the length of each sequence; the checker's static range type has no such form. |
| `difference` of attributes of different kinds (a Tm and a GC fraction) | computed, with a warning (PB-13) | error `E0514` at the attribute | **not implemented**: clear error (the typed `spread` takes one type). |
| Filter on a column that does not exist | fails at post_process, exit 1 | fails before anything runs, exit 1: `M0002` at `post_process.filters.<name>`: "U-Probe fails the run on this filter: no column ..." | **implemented** (earlier, same exit code) |
| Unknown top-level keys, unknown steps, unknown attribute options (also the removed `blocks`) | ignored | warning `M0003` naming the YAML key; ignored | same behaviour, said aloud |
| Not expressible (`M0034`: an empty template, an `avoid_otp` range not around the hit; `M0024`/`M0025`: Python expressions without a typed form) | accepted | one error at the YAML key | error |
| A count column (`kmer_count`) where a candidate had no value (a window with `N`) | pandas keeps the column as floats (`5.0`), also after the filters removed that candidate | the same when the compiler measured the column before the candidate was removed; a column the optimised plan measures only after a filter removed the candidate never sees it and is written as integers (`4`) | difference in one protocol (`kmer_n_filtered`, column `k12`): the value is equal, the text is not |
| `summary.json` clock fields, XLSX, HTML report, raw table | written | not written | difference (section 3) |

## 6. Tests

| What | Where |
|---|---|
| 409 YAML protocols through the front end, both profiles, against Python | `crates/upl-exec/tests/{differential,reference,align}.rs` (UPL profile: the existing comparisons; `uprobe` profile: byte comparison) |
| 25 YAML mistakes with snapshots at YAML positions | `crates/uprobe-cli/tests/yaml.rs`, `tests/yaml_cases/`, `tests/yaml_snapshots/` |
| Format detection, `--show-upl`, `--notes`, the flags of `uprobe run`, profiles, `--python-names`, `./genomes.yaml` | `crates/uprobe-cli/tests/yaml.rs` |
| The shipped templates and `tests/data` check cleanly | `crates/uprobe-cli/tests/yaml.rs` (table below) |

`uprobe-upl check` in YAML mode:

| File | Result |
|---|---|
| `uprobe/templates/*.yaml` (9: double_hyb_rca, hcr_v3, merfish, mipseq, oligopaint, padlock_iss, seqfish_plus, smfish_stellaris, starmap) | ok, no warning |
| `tests/data/DNA_format.yaml` | ok, no warning |
| `tests/data/RNA_format.yaml` | ok; `M0003` (`attributes.target_mappedGenes.min_mapq` is not an option), `W0008` |
| `tests/data/double_hyb_rca.yaml` | ok; `M0003` (`attributes.n_mapped_genes.similarity_threshold_ratio`), `W0008` |
| `tests/data/probes.yaml`, `tests/data/barcode.yaml` | rejected, as by U-Probe: not protocols (`M0002`: required keys missing) |
