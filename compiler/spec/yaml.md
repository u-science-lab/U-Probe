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
| Profile | YAML input: `uprobe`. UPL input: `upl`. `run --profile upl\|uprobe` overrides for either input. A UPL file has no 0.7.0 column list: `uprobe` on UPL input writes the 0.7.0 names for the columns that have one and every other column under its UPL name (section 3a). |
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

Snapshots of 24 mistakes: `crates/uprobe-cli/tests/yaml_snapshots/`.

## 3. Output of the `uprobe` profile

### Files

| `uprobe run` writes | `uprobe-upl run` on YAML |
|---|---|
| `<name>_<YYYYmmdd_HHMMSS>_probes.tsv` | `<name>_probes.tsv` (reproducible: the same protocol gives the same file). With `--python-names`: `<name>_<YYYYmmdd_HHMMSS>_probes.tsv`, local time, as Python. The names differ only by the time stamp. |
| `summary.json` | `summary.json` (section "summary.json" below) |
| `<name>_<time>.xlsx` | `<name>.xlsx`: the same sheet, cells, values and formats (section 3b) |
| `<name>_report_<time>.html` when `summary.report_name` is set or the protocol has no `summary` | `<name>_report.html`, same rule; the same page and data (section 3b) |
| `--raw`: `<name>_<time>_raw.xlsx`; `<name>_<time>_raw.tsv` only when the table has more rows than an Excel worksheet (or a cell more characters than Excel holds) | the same: `<name>_raw.xlsx`, and `<name>_raw.tsv` on the same condition, or with `--no-report`. The raw table is every candidate before post-processing, probes that read `probe_index` built with provisional numbers, no `probe_index` column; its TSV is byte for byte U-Probe's. |
| no candidate passes: the raw workbook, unasked (`flags.raw_file`) | the same |
| - | `<name>.lock.json` (`lock.md`) |

Default output directory: `./results` for YAML input (as `uprobe run`), `.` for UPL input.

### 3b. Workbooks and the HTML report

Code: `crates/upl-report` (workbook, report page, pandas number formats and binning) and
`crates/uprobe-cli/src/report.rs` (which files a run writes). With `--python-names` the names
carry 0.7.0's time stamp (`<name>_<time>.xlsx`, `<name>_report_<time>.html`);
`output_files.xlsx`, `.raw_xlsx`, `.html`, `.raw_tsv` name what was written (else `null`), and
a table too large for Excel adds the warning `excel_limits` as 0.7.0.

- `--no-report`: no workbook, no report (with `--raw` the raw table is `<name>_raw.tsv`).
- `--report`: workbook and report for a run that does not write them by default (UPL input,
  or `--profile upl`, whose table is the UPL TSV); a UPL protocol is shown as a protocol
  synthesised from the plan (name, genome, targets, region source).
- The report shows the candidates before post-processing (`rawRows`, filter diagnostics,
  per-target counts), so writing it costs a second pass over the plan with filters and
  selections off, as `--raw` does.
- `uprobe-upl report -p PROTOCOL --probes TABLE [-o DIR] [--python-names]` is `uprobe
  generate-report`: the report of a result table (TSV, or CSV by extension; 0.7.0 reads a
  comma-separated file), without raw candidates, stages or optimiser panel, and without `-g`.

**Workbook.** One sheet `Probes` as 0.7.0's XlsxWriter code writes it: header row 26 pt, bold
`#25313C` on the column group colour, per-column format (Consolas for sequences, Calibri
otherwise, vertical centring, thin `#BBC7D2` border, `0.00` for `tm_diff`, the group's
background), widths 48 / 27 / 20, frozen header and first two columns, autofilter, zoom 90,
no gridlines, custom properties `hybridization:<attribute>` (conditions in effect, JSON). The
writer is `rust_xlsxwriter`; the bytes differ from XlsxWriter's (zip metadata), so the test
defines equivalence as what Excel reads: the same parts, each byte-identical except the
worksheet, the shared strings, the clock in `docProps/core.xml` and a trailing newline of the
theme; the worksheet outside the cells byte-identical; the same rows and heights in pixels;
the same cells with the same style index and value. Numbers are written as XlsxWriter writes
them (`%.16G`). Differences: an empty text cell is a blank styled cell (XlsxWriter: an empty
shared string; Excel shows both empty); the header height is written `26.25` (the 35 px both
are shown at; XlsxWriter writes `26`); the creation time is fixed (1980-01-01) so the same
table gives the same file.

**Report.** The page is 0.7.0's template verbatim (`crates/upl-report/src/report.html`,
`optimizer.css`, `optimizer.js`, from `compact.py`), self-contained, with the data block
`<script type="application/json" id="report-data">`: the same keys in the same order and the
same values (rows with pandas `to_json` numbers, statistics binned as pandas `cut` with its
labels, targets, filter diagnostics per `post_process.filters` entry, post-processing stages,
optimiser panels, hybridization, the embedded workbooks, file names). Differences:
`generated` is the clock on both sides; `protocol` is the YAML as written, where 0.7.0 shows
it after normalisation (added filters and summary attributes, defaults); file names differ by
the time stamp.

**Parity.** `tools/gen_report_golden.py` runs 12 protocols from both corpora
(`crates/uprobe-cli/tests/report_corpus/`: filters, Tm conditions, layouts, homogeneity,
sequence patterns, no survivor, mixed case, `report.embed_raw`, no `summary`, the optimiser,
smFISH with off-targets, Oligopaint) with `python -m uprobe run --threads 1 [--raw]` and keeps
the workbooks, data block, page and `summary.json` (`tests/report_golden/`, versions in
`VERSIONS.json`: Python 3.12.13, NumPy 1.26.4, pandas 3.0.6, XlsxWriter 3.2.9).
`crates/uprobe-cli/tests/report.rs` compares the files written, every workbook (embedded ones
too) for equivalence with numbers to 1e-12 relative (Tm values differ in the last digit for a
few candidates, `kernels.md`), the page byte for byte, the data block to 1e-9, and
`output_files`, `flags`, `optimizer.homogeneity` of `summary.json`. One exception: in the raw
workbook of `oligopaint`, `homology_sites` and `homology_sites_num` of candidates with more
sites than allowed (removed by the filter; the final table agrees) list the sites in another
order and, for 451 of 6,741 candidates, one site more than 0.7.0's k-mer search; those two
columns are not compared there.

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
| `n_sites`, `oligo_sites` | when a kept oligo binds several sites of its target: the UPL `n_sites` and `sites`. After `remove_overlap` or `equal_space` every row has both (integers); after `cross_hybridization` or `homogeneity` (0.7.0 `collapse_units`) only the merged rows have them and the counts are floats (`16.0`), until `equal_space` fills the others |
| `probe_index` | when a probe reads `probe_index`: the UPL `index` minus 1 |

### Cell formats

- Floats are written as Python `repr` writes them, which is what pandas `to_csv` gives:
  the shortest digits that parse back to the same double; fixed notation for decimal
  exponents from -4 to 15 (`0.0001`, `63.0`, `1000000000000000.0`), otherwise
  `d.ddde-05` / `1e+16` with at least two exponent digits. An undefined value is the empty
  cell.
- Integers as digits; a column of whole numbers that has undefined cells in the final table,
  or had one in a candidate that was removed after the column was measured, is written with
  `.0`, as a pandas float column. A `kmer_count` column is also written so when a candidate
  that was already removed when the column was measured would have had no value (0.7.0
  measures every attribute before its filters): the executor looks at the pending count
  columns before the first candidate is removed.
- A `fold_score` of 0 is `-0.0`: 0.7.0 writes the negated energy.
- Booleans `True` / `False`.
- Sequences keep the letter case of the input (section 5).

### 3a. The `uprobe` profile of a UPL file

`uprobe-upl run FILE.upl --profile uprobe`. The column list of section 3 comes from the YAML
(`<probe>.<part>` names, attribute names, their order, the pandas cell formats); a UPL file
has none, and its oligos and measurements already have the names the author gave them. The
table is therefore in two parts, and no column of the UPL table (`summary.md` 2) is left out:

1. The columns `uprobe run` writes for every protocol, under its names, in its order and
   derived as in the table above: `probe_id`, `target`, `sub_region`, `target_region`,
   `start`, `end`, `transcript_names`, `n_trans`, `exon_name` / `utr_name`, `target_start`,
   `target_end` (which of them: by source, as for YAML), then for a window layout
   `layout_id` and `target_parts.<p>`, `.length`, `.start`, `.end`, and `n_sites`,
   `oligo_sites` when a kept oligo binds several sites (the UPL `n_sites` and `sites` are
   written again in part 2 only where the 0.7.0 cells are empty or floats).
2. Every column of the UPL table that part 1 does not hold cell for cell, under its UPL
   name, in UPL order, with the UPL cell formats (`summary.md` 2): `index`, `relaxed`,
   `transcripts`, `segment`, `chrom`, `strand`, `genome_start`, `genome_end`, every oligo,
   part and measurement and their detail columns.

| UPL column | In part 1 as | Written again in part 2 |
|---|---|---|
| `target` | `target` | no |
| `site` | `target_region` | no |
| `site.<p>` | `target_parts.<p>` | no |
| `start`, `end` | `start`, `end` (literal targets only); `target_start`, `target_end` (RNA sources); `genome`: none (0.7.0 has `sub_region` only) | literal targets, RNA sources: no. `genome`: yes; with literal targets next to regions, where 0.7.0 fills `start` / `end` on the literal rows only, as `upl.start`, `upl.end` |
| `segment_start`, `segment_end` | `start`, `end` (RNA sources) | only when literal targets next to transcripts make the cells differ |
| `transcripts`, `segment` | `transcript_names`, `n_trans`, `exon_name` in the 0.7.0 spelling | yes: the UPL spelling is not recoverable from every 0.7.0 cell |
| everything else | - | yes |

A UPL column is left out of part 2 only when the part 1 column named here has the same cells
in every row; a UPL column whose name part 1 uses for other content is written as
`upl.<name>`. As for YAML, the profile keeps measurements nothing reads (no `dead` pass),
builds a missing index, and records `output.profile: "uprobe"` in the lock file. `--raw`
writes the same two parts for the candidates before selection. Not part of this profile for
UPL input: the letter case of literal targets (UPL upper-cases) and `probe_index` (the UPL
`index`, from 1, is in part 2). Test: `crates/uprobe-cli/tests/profile_upl.rs`.

### How close

Measured by the three differential suites in YAML mode (`yaml_mode_uprobe_profile_writes_the_table_of_u_probe`
in `crates/upl-exec/tests/{differential,reference,align}.rs`; numbers in `parity.md` 1b):
all 415 protocols give a table byte-identical to the golden TSV of U-Probe (for the two
protocols U-Probe stops with exit 1: no table and exit 1 on both sides). No protocol is a
documented difference or excluded. The raw table is compared byte for byte for 8 protocols
(`yaml_mode_raw_table_is_the_raw_table_of_u_probe`).

Floats are bit-identical, not close: the Tm kernels perform the IEEE operations of the Python
path in the same order (`kernels.md` 1 and 5.1). The 111 tables that differed in last digits
before did so through primer3: primer3-py's `oligotm.c` is compiled with floating-point
contraction, so its three `a + b * c` (salt correction of dS, `dS + R ln(C/4)`, formamide
term; four in the GC% formula above 60 nt) are fused multiply-adds with one rounding. The
kernel uses `mul_add` at the same places. This matches the arm64 build of primer3-py (the
reference platform); an x86-64 build of primer3-py compiled without FMA instructions rounds
twice and can differ from both in the last digit. `log` and `log10` come from the platform
libm on both sides.

### `summary.json`

Schema 1 of 0.7.0 (`summary.md` 3): the same keys with the same meaning for `status`,
`message`, `stopped_at`, `error`, `inputs` (targets, transcripts, source, length, step,
`hybridization`: the block as written, `hybridization_conditions`: the conditions in effect
per Tm and fold attribute), `counts`, `stages`, `targets`, `attributes`, `warnings`
(including `provisional_probe_index_values` with U-Probe's `filters`, `sorts` and message),
`flags.no_filtered_probes`, `output_files` (`tsv`, `xlsx`, `raw_xlsx`, `raw_tsv`, `html`,
`summary`: the files written, section 3b), `flags.raw_file` (the raw workbook, else the raw
TSV, when no candidate passed), `optimizer.homogeneity` (`summary.md` 4). Not present: `started_at`, `finished_at`, `duration_seconds` (clock; the file is
reproducible), `uprobe_version` (`generator` names the compiler instead) and
`inputs.genome_source`. `off_targets` is the 0.7.0 object under the YAML attribute names
(`summary.md` 4; compared with U-Probe in `tests/align.rs`), with one documented difference:
its counts describe the candidates that reached the measurement
(`off_targets.attributes.<name>.candidates_measured`), which in an optimised plan are fewer
than all candidates; `--no-opt` gives the numbers of 0.7.0. Added by the compiler: `generator`, `upl_summary_version`, `reference`,
`execution`, `notes`, `output_files.lock`. The exit codes are those of `uprobe run` (0, 1, 2, 3).

## 4. Command line: the flags of `uprobe run`

`uprobe-upl run` accepts the command line of `uprobe run` unchanged.

| `uprobe run` flag | `uprobe-upl run` | Status |
|---|---|---|
| `-p`, `--protocol FILE` (required) | `-p`, `--protocol FILE`, or `FILE` as positional argument | same |
| `-g`, `--genomes FILE` (optional) | `-g`, `--genomes FILE` | same; in addition, without `-g`, `genomes.yaml` of the current directory is used when it exists (see below) |
| `-o`, `--output DIR` (default `./results`) | `-o`, `--output DIR` | same; default `./results` for YAML, `.` for UPL |
| `--raw` | `--raw` | same: the raw workbook (section 3b); costs a second pass over the candidates |
| `--continue-invalid` | `--continue-invalid` | same |
| `-t`, `--threads N` (default 10) | `-t`, `--threads N` (default 1) | same meaning; the default differs, results do not depend on it |
| `--json` | `--json` | same: `summary.json` on standard output, the log on standard error |
| exit codes 0 / 1 / 2 / 3 | 0 / 1 / 2 / 3 | same |
| - | `--profile`, `--python-names`, `--format`, `--show-upl`, `--notes`, `--no-opt`, `--cache-dir`, `--report`, `--no-report` | compiler only |

Other `uprobe` subcommands (`validate-targets`, `generate-targets`, `construct-probes`,
`post-process`, `generate-barcodes`, `agent ...`) have no counterpart in `uprobe-upl`;
`uprobe-upl check FILE.yaml` covers `uprobe validate`, `uprobe-upl report` covers
`generate-report` (section 3b), `uprobe-upl genome` the genome commands (4a).

### The genome registry

`uprobe run` reads the genome configuration only from `-g/--genomes`: it has no default
path, no configuration directory and no environment variable (`uprobe/core/cli.py`). The
file `genomes.yaml` in the current directory is the default of the `uprobe genome` commands
that create it. The compiler looks further, in this order (every command that reads a
registry: `run`, `reference`, `reference build`, `migrate`, `genome list`):

1. `-g/--genomes FILE`;
2. the file named by the environment variable `UPL_GENOMES` (taken as given: a missing file
   is an error, it does not fall through);
3. `./genomes.yaml`, when it exists;
4. the user's registry, when it exists: `$XDG_CONFIG_HOME/uprobe/genomes.yaml` when
   `XDG_CONFIG_HOME` is set to an absolute path, else `~/.config/uprobe/genomes.yaml`.

Steps 2-4 are a superset of Python, which would stop with "No genome is configured". The
file used is said on standard error (`note: reference registry FILE (how it was found)`) and
recorded in the lock file (`reference.registry`, `lock.md`). Without any, there is no
registry, which is an error only when the protocol needs one (`E0600`, shown at `genome`;
its message lists the places searched). `check`, `explain` and `plan` read no registry.
`genome fetch` and `genome add` write to the registry found the same way, except that when
none of 1-3 applies they create the user's registry (section 4a).
A protocol whose targets are all literal sequences and that has no genome-searching
attribute runs without a registry and without a `genome:` key, as in Python since #58
(`ng_*` in the literal suite: goldens of `uprobe run` without `-g`); when such a protocol
does need a genome and has no `genome:` key, the error is `E0517` at the protocol. Entries are read as 0.7.0 reads them
(`fasta`, `gtf`, `index_dir`, `indexes`; `align.md`). As `uprobe run`, a run with the `uprobe` profile builds an index the protocol needs and the
entry lacks, in the place and layout of 0.7.0, with a log line, one builder at a time
(`align.md` 3); `uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.yaml`
builds them ahead. With `--profile upl` a missing index is `E0751` unless `--build-missing`
is given. `locus_only: true` of a `kmer_count` attribute is `scope: locus`: the candidates'
k-mers are counted with `jellyfish count --if` in a temporary index under the output
directory, no `jf_genome` index is read or built (`align.md` 2).

### 4a. Genome commands (`uprobe-upl genome`)

`uprobe-upl genome fetch | add | list | search` follow `uprobe genome` of 0.7.0
(`uprobe/core/cli.py`, `uprobe/core/genome_fetch.py`): the same options where they apply, the
same registry entry, the same download source and the same files on disk, so that a genome
fetched by either program serves both.

- **`fetch`**: `-s/--species` (production name, display name or taxonomy id), `-r/--release`
  (`latest`: the `VERSION` file of the FTP site, else Ensembl REST), `-d/--division`
  (`vertebrates` from `https://ftp.ensembl.org/pub`; `plants`, `fungi`, `metazoa`,
  `protists` from `https://ftp.ensemblgenomes.ebi.ac.uk/pub`, including `*_collection`
  species), `-o/--out` (`./genomes`; the genome goes to `<out>/<name>/`), `-g`, `--name`
  (`<species>_<assembly>_e<release>`, `_eg<release>` outside vertebrates, `_sm` when
  soft-masked), `--align-index`, `--jellyfish/--no-jellyfish`, `--soft-masked` (`dna_sm`),
  `--build-index`, `-t/--threads` (10), `--keep-compressed`, `--force`, `--dry-run`,
  `--mirror`. The primary assembly FASTA is preferred, else toplevel; the GTF is
  `<Species>.<Assembly>.<release>.gtf.gz` (or the one other plain `*.<N>.gtf.gz`). Each file is
  downloaded to `<file>.gz.part` and renamed when complete; an interrupted download resumes
  with an HTTP range request on the next run. The `.gz` is verified against the `CHECKSUMS`
  file of its directory (BSD `sum`: 16-bit checksum and 1 KiB blocks; a mismatch deletes the
  file and downloads it once more, then fails), decompressed (multi-member gzip) through a
  `.part` file, and the `.gz` removed unless `--keep-compressed`. `genome_source.json` in the
  genome directory records release, species, assembly and per file its URL, checksum, size and
  UTC time; a re-run skips files it records as verified. A directory that holds another genome
  or release is refused unless `--force`, which deletes its files and the indexes derived from
  them. Progress goes to standard error (every 10 s and at the end of a file); the entry is
  printed to standard output as YAML.
- **Entry** (as 0.7.0 writes it): `description`, `species`, `fasta`, `gtf` (absolute paths),
  `out`, `align_index` (bowtie2, plus bowtie when `bowtie-build` is on `PATH`; an existing
  entry's value is kept), `jellyfish` (on when `jellyfish` is on `PATH`), and `source`
  (`provider`, `division`, `release`, `assembly`, `sequence`, `fasta_url`, `gtf_url`,
  `manifest`, `masking` when soft-masked). A run reads `fasta`, `gtf`, `index_dir` and
  `indexes`, and accepts the other keys without the note `W0600`.
- **`add NAME --fasta F [--gtf G] [--index-dir D] [--existing-index KIND=PREFIX]...`**
  registers files already on disk (absolute paths), with `--align-index`,
  `--jellyfish/--no-jellyfish`, `--species`, `--description`, `--dry-run`.
- **`add NAME --transcriptome F --records T`** registers a transcriptome FASTA (one record per
  transcript, named by its header up to the first space) with a transcript table, as
  `uprobe genome add --transcriptome` does (`uprobe/core/transcriptome.py`): the same options
  (`-o/--out` `./genomes`, `--index-dir`, `--existing-index`, `--transcript-column`,
  `--gene-column`, `--gene-id-column`, `--tag-column`, `--mane-column`,
  `--canonical-column`, `--unlisted skip|include`, `--align-index`,
  `--jellyfish/--no-jellyfish` (off), `--species`, `--dry-run`; `--fasta`, `--gtf`,
  `--description` do not combine with it). The table (TSV, CSV when named `.csv`, gzipped when
  `.gz`; a `#` or GCT preamble skipped) is read as pandas `read_csv(dtype=str)` reads it; its
  columns are found by the aliases of 0.7.0, case-insensitively, and a FASTA record matches its
  table row by name, else by the name without `.N` when that is unique. Written: `<out>/<NAME>/
  annotation.gtf` (a single-exon, plus-strand transcript per record, with `gene_id` (`_` written
  `-`), `gene_name`, sorted `tag`s and the CDS when the table has it), `transcript.fa`
  (`<gene_id>_<record>`) in the index directory and `transcriptome.fa`, a symbolic link to the
  FASTA; both files byte-identical to 0.7.0's (`tests/genome_tx/`). The entry (`description`,
  `fasta`, `gtf`, `out`, `align_index`, `jellyfish`, `source`, `species`, `index_dir`,
  `indexes`) holds the values of 0.7.0's in its key order, and replaces an older entry of the
  name whole. Indexes in the index directory built from sequences that changed (`*_transcript`
  and `upl_transcript` from transcript.fa, the others from the FASTA) are deleted; an
  `--existing-index` must exist, and the records of a Bowtie / Bowtie2 transcriptome index are
  checked with `<aligner>-inspect -n` (a warning when it is not installed).
- **`list [-g FILE] [--json]`**: per entry its description, files (`ok` / `MISSING`),
  `index_dir`, the indexes of this compiler (`native`, `native:genome`,
  `bowtie`, `bowtie2`, `bowtie2-genome`: `ready` / `missing`), `jellyfish` and the `source`
  release.
- **`search QUERY [-d] [-r] [--limit] [--mirror]`**: species of the release's species list.

Writing the registry: a new entry is appended to the file's text; an entry of the same name is
replaced in place (its lines up to the next top-level key), so comments and the other entries
are kept. Keys of a replaced entry that the command does not set (`index_dir`, `indexes`,
other scalar or list keys) are kept. The file is written through a temporary file and a
rename.

Differences from 0.7.0:

| Topic | 0.7.0 | `uprobe-upl genome` |
|---|---|---|
| Which registry is written | `-g`, default `./genomes.yaml` | `-g`, else `$UPL_GENOMES`, else `./genomes.yaml` when it exists, else the user's registry (created) |
| `--build-index` | builds every index of `align_index` (`uprobe build-index --all`) | runs `uprobe-upl reference build NAME` on the new entry: its default set, or `--index LIST` (`--index native` builds only the in-process index; `--index` implies `--build-index`), with `--backend` |
| `add --transcriptome` | registry text by `yaml.safe_dump` (long descriptions wrapped, indentless lists); stdout `use \`genome: NAME\``; a failing run can leave `annotation.gtf.tmp` and `transcript.fa.tmp` | the same files and entry values, the text laid out by the compiler's registry writer; stdout `use \`reference NAME\``; temporary files removed on failure; `<aligner>-inspect` looked up in `$UPL_TOOLS_DIR` before `PATH` |
| Replacing an entry | rewrites the whole file (`yaml.safe_dump`), losing comments | replaces the entry's lines only; nested mappings of the old entry other than `source` are not kept |
| Close spellings of an unknown species | `difflib` ratio 0.6, plus an Ensembl REST hint about another division | edit-distance similarity 0.6; no REST hint |
| `latest` with `--mirror` | `VERSION` of the mirror, else Ensembl REST | `VERSION` of the mirror only |
| Disk-space warning before a download | yes | no |
| Sources | Ensembl and Ensembl Genomes (no Bacteria, no UCSC) | the same |
| HTTP | `urllib` | `ureq` with rustls (no OpenSSL); 3 attempts per request, 60 s connect and response timeouts |

## 5. Compatibility decisions

| Topic | Python | YAML mode of the compiler | Status |
|---|---|---|---|
| Lower-case and mixed-case literal targets | output keeps the case; attributes ignore it (#57) | `uprobe` profile: `target_region`, the layout parts and every part and probe built from them (`rc`, slices, templates) keep the case of the YAML; attributes are computed case-insensitively. The table is byte-identical (`edge_lowercase`, `edge_mixed_case`, `sp_case_insensitive`); `M0026` is not reported for such a target. The UPL profile and UPL input upper-case (`M0026`). | **implemented** |
| Lower case in `encoding` values and template text; `U`; spaces inside a sequence | kept as written | upper-cased DNA, warning `M0026` | difference, warned |
| Soft-masked reference sequence | upper-cased on extraction | same | same |
| Filter or sort key on an attribute of a part that reads `probe_index`, before selection | allowed; evaluated under extraction-order numbering; warning `provisional_probe_index_values` | the same: the plan holds index-free shadow columns (`tm_r1 (provisional)`) built with the candidate's number within its target in extraction order (`IntExpr::Candidate`, `plan.md` "Provisional index"); filters, sort keys and sequence filters read them; `Finalize` then numbers the kept probes and recomputes. Warning `M0014` at the YAML key and U-Probe's warning in `summary.json`. UPL input and `--profile upl` keep the rule (`E0506`; `migrate` leaves the key out with `M0014`). | **implemented** (`pi_sort_on_indexed_part`, `pi_attribute_on_indexed_part` byte-identical) |
| `base_fraction` (also `max_homopolymer`, `max_window_count`) with `positions` of mixed sign (`[5, -5]`) | accepted: from the 5th base to the 5th from the 3' end (PB-12) | the same (`check_dialect`); UPL input: `E0208` | **implemented** (`m_base_fraction_mixed_positions`) |
| `difference` of attributes of different kinds (a Tm and a GC fraction) | computed, with a warning (PB-13) | computed (the difference of the plain numbers, a float), warning `W0011` at the attribute with U-Probe's wording; UPL input: `E0514` | **implemented** (`m_difference_mixed_types`) |
| `cross_hybridization` `oligos` naming a probe that reads `probe_index` | aligns the sequences built under provisional numbering | the sequence is left out of `oligos` with warning `M0014` (error `M0034` when none is left) | **not implemented** (no corpus protocol) |
| Filter on a column that does not exist | fails at post_process, exit 1 | fails before anything runs, exit 1: `M0002` at `post_process.filters.<name>`: "U-Probe fails the run on this filter: no column ..." | **implemented** (earlier, same exit code; no table on either side). U-Probe also writes a `summary.json` with `status: error`, `stopped_at: post_process`; the compiler stops before the run and writes none. |
| Unknown top-level keys, unknown steps, unknown attribute options (also the removed `blocks`) | ignored | warning `M0003` naming the YAML key; ignored | same behaviour, said aloud |
| Not expressible (`M0034`: an empty template, an `avoid_otp` range not around the hit; `M0024`/`M0025`: Python expressions without a typed form) | accepted | one error at the YAML key | error |
| A count column (`kmer_count`) where a candidate had no value (a window with `N`) | pandas keeps the column as floats (`5.0`), also after the filters removed that candidate | the same, also for a column the optimised plan measures after that candidate was removed (section 3, cell formats) | **implemented** (`kmer_n_filtered`) |
| `summary.json` clock fields, `uprobe_version`, `inputs.genome_source` | written | not written | difference (section 3) |
| XLSX (final and raw), HTML report, the raw workbook saved unasked when no candidate passes | written | written, equivalent (section 3b): no time stamp in the names, fixed workbook creation time, empty text as blank cells, the report's `protocol` as written | **implemented** |
| `summary.json` `off_targets` counts | over all candidates | over the candidates that reached the measurement in the optimised plan (`candidates_measured`); equal with `--no-opt` | difference, documented (`summary.md` 4) |

## 6. Tests

| What | Where |
|---|---|
| 415 YAML protocols through the front end, both profiles, against Python | `crates/upl-exec/tests/{differential,reference,align}.rs` (UPL profile: the existing comparisons; `uprobe` profile: byte comparison) |
| 24 YAML mistakes with snapshots at YAML positions | `crates/uprobe-cli/tests/yaml.rs`, `tests/yaml_cases/`, `tests/yaml_snapshots/` |
| The raw table (`--raw`) of 8 protocols against the raw TSV of U-Probe (`tools/gen_raw_golden.py`) | `crates/upl-exec/tests/differential.rs`, `tests/raw_golden/` |
| Workbooks, HTML report, `--raw` files and `summary.json` file entries of 12 protocols against `uprobe run` (`tools/gen_report_golden.py`) | `crates/uprobe-cli/tests/report.rs`, `tests/report_corpus/`, `tests/report_golden/` |
| `summary.json`: `inputs.hybridization*` and `warnings` equal to U-Probe's, provisional `probe_index` | `crates/uprobe-cli/tests/yaml.rs` |
| The rules of U-Probe YAML in the checker (`check_dialect`) | `crates/upl-check/tests/negative.rs` |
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
