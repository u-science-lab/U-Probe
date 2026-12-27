# The lock file `<protocol>.lock.json`

`uprobe-upl run` writes it next to the probe table and `summary.json` (name in
`summary.json` `output_files.lock`). It records what the result depends on and what the result
was, so that a run can be repeated and checked: the protocol file, the reference files, the
compiler, the plan, the plugins, the back ends, and the hash of the probe table. It is written
for every run that reaches binding and does not fail, with or without a reference, for UPL and
YAML input alike. A run that stops with status `error` writes no lock and removes the one an
earlier run left in the output directory, as it removes the tables: `summary.json` (status
`error`) is the record of a failed run, and `output_files.lock` is `null` there (`upl.md` D142).
One JSON object, keys sorted, two-space indent. `uprobe-upl run --locked` reads it back
(section 2).

## 1. Keys (lock version 2)

| Key | Content |
|---|---|
| `lock_version` | `2` (version 1: section 4) |
| `protocol` | protocol name |
| `compiler` | `uprobe-upl <version>` |
| `source` | the protocol as it was read: `file` (base name of the protocol file), `sha256` (of its bytes), `imports`: one `{path, sha256}` per imported file, `path` as written in the protocol, in declaration order (`[]` without imports). When present, `generated_tables` lists each generated table name, generation arguments, resolved k and TSV SHA-256 (`encoding.md` 4.6). When the protocol accepts reference hits (`accept reference_hits`, `upl.md` 21.8), `accepted_reference_hits` lists one `{declaration, name, reason}` per clause (`declaration`: `table` or `oligo`), in declaration order, the clauses of imported declarations included; absent otherwise, so the lock of a protocol without the clause is unchanged. `null` in a lock that was not written by `uprobe-upl run` (the library `upl-exec` alone does not know the file) |
| `plan.sha256` | SHA-256 of the plan that was executed, after optimisation, in the compiler's own serialisation: the plan object of `plan.md` 7 as compact JSON with its keys in the order the compiler declares them, without `plan_version`, `file`, `schedule` and `diagnostics`, with `relax` and the plans of its levels when the protocol has one. It is **not** the SHA-256 of what `uprobe-upl plan` prints, as text or with `--json` (indented, keys in alphabetical order, with those four keys), and no command prints the hashed bytes. `uprobe-upl plan FILE --json` gives the value itself as its key `sha256` (`plan.md` 7): for the same protocol and the same choice of passes (`--no-opt` on both or on neither; no `--passes`) it equals the `plan.sha256` of the lock a run writes, so the hash is known without a run (tested). The value is there to be compared with the `plan.sha256` of another lock (`--locked`, `lock diff`) |
| `plan.passes` | the optimisation passes applied, in order (`[]` with `--no-opt`) |
| `reference` | `null` when the protocol declares none; otherwise the object below |
| `reference.name` | the `reference NAME` of the protocol |
| `reference.registry` | path of the registry file that was read: `--genomes FILE`, or the one the lookup found (`$UPL_GENOMES`, `./genomes.yaml`, the user's registry; `yaml.md` 4); `null` for an inline reference (`reference NAME(fasta: ...)`, `upl.md` 5) |
| `reference.fasta`, `reference.gtf` | `path` (as the registry gives it, relative ones resolved against the registry file; for an inline reference, relative ones resolved against the directory of the protocol file), `size` (bytes), `sha256`, `checksum_scope` |
| `reference.transcripts` | per gene target: `{selection, chosen_by, ids}`, the transcripts the windows were cut from. Per `transcript` target (`upl.md` 5.1), keyed by the target's name: `selection` and `chosen_by` are `"target"`, `ids` holds the one id as the annotation writes it (its `transcript_id`: with the version when the annotation writes the version there, also when the protocol gives none), `version` holds the `transcript_version` when the annotation gives the version in that attribute and not in the id (Ensembl; absent otherwise, so that the version resolved is in the lock either way), and four more keys identify what was targeted: `gene` (the gene name of the annotation), `exons` (`chrom:start-end(strand)` of the transcript's exons, 5'->3', joined by `;`), `length` and `sha256` (of the bases the windows were cut from: the tiles of the source, joined by a line feed) |
| `reference.junctions` | only for a plan with a junction measurement (`upl.md` 9.2); absent otherwise. Per `absent_from` setting (`all` without the argument, else the argument as written: `sibling_targets()`, `transcript("ID", of: GENE)`, several joined by `, `), per `gene` or `transcript` target: the junctions that count for that target, 5'->3', each as `POSITION:CHROM:DONOR\|ACCEPTOR(STRAND)`: the position on the target of the last base before the junction, and the genome coordinates of that base and of the first base after it. `[]` for a target without such a junction (`W0606`) |
| `reference.min_intron`, `reference.excluded_gaps` | the minimum intron length of the junction measurements (`upl.md` 9.2) and what it left out; only for a plan with a junction measurement. `min_intron`: the value in nt, present when the protocol states it (`reference NAME(min_intron: N nt)`) **or** when a gap was left out; absent when the default applied and changed nothing, so that such a lock is byte for byte the lock written before the setting existed. `excluded_gaps`: per target with such a gap, the gaps between two segments that are shorter than `min_intron`, 5'->3', written as a junction is (`POSITION:CHROM:DONOR\|ACCEPTOR(STRAND)`); absent when there is none. A stated value is also part of the plan, hence of `plan.sha256` |
| `subjects` | only for a plan with a measurement against named subjects (`upl.md` 9.1); absent otherwise. Per measurement name, per target name: the list of the subjects of that target in the order of `on:`, each `{subject, kind, molecule, strands, length, sha256}`: `subject` says what it is (`target ISO1_short (ISO1-202)`, `transcript ENST00000348035.9`, `rna relatives.avoid`, `dsdna "GGATCC...AAGCTT" (812 nt)`), `kind` the constructor, `molecule` `rna` or `dna` (the parameter set), `strands` `as_written` or `both` (a subject read as first-strand cDNA, `upl.md` 9.1, is `first-strand cDNA of transcript ID` or `first-strand cDNA of target NAME (ID)`, `molecule: dna`, `strands: as_written`, and its checksum is that of the cDNA sequence, the reverse complement of the transcript), `sha256` the checksum of the sequence the probes were measured against, upper case, 5'->3'. A target without a subject has `[]` |
| `plugins` | one entry per bound plugin: `name`, `version`, `sha256` of its executable |
| `backends` | one entry per index searched (empty list when none; `kmer_count(scope: locus)` has an entry with `index.scope: "locus"`, `index.path: null` and the FASTA identity, `align.md` 2): `backend` (`transcriptome/end_to_end`, `transcriptome/local`, `genome/local`, `kmer/<k>`), `measures`, `program`, `version` (as the program reports it), `index` (`path`, `files` with sizes, `sha256` over the index files, `built_from`: the FASTA / GTF identity recorded in `<index>.upl.json`, or null), `index_verified` (the record matches the bound reference). `fold` (`RNAfold`, or `upl-fold` in process, `native-fold.md`) and `cross_hybridization` (`blastn`; with `search: exhaustive` `upl-align`, `version: "<crate version> (exhaustive blastn-short scoring)"`, `cross-hybridization.md` 5) have entries with `backend`, `program`, `version`, `parameters`, and `index: null`. A search answered in process (`--backend native` or `auto`, `native-index.md`) has `program: "upl-index"`, `version: "<crate version> (index format <N>)"`, and for the FM-index an `index` object with, besides the keys above, `index: "native"`, `format_version`, `parameters` (`sa_rate`, `rank_block_rows`, `bases`, `records`, `fragments`) and `source` (size and SHA-256 of the FASTA indexed, read from the index header); an in-process k-mer count has `index: {index: "native-kmer:<K>[:stranded][:locus]", scope: "genome" or "locus", command, path: null, built_from: {fasta}}` |
| `output` | the probe table as written: `table` (file name, `null` when no probe was designed), `sha256` (of the file's bytes, `null` without a table), `rows` (data rows, the header not counted), `profile` (`upl` or `uprobe`: which table, `summary.md`). `null` as for `source` |
| `design_oligos` | only for a protocol with design-level oligos (`upl.md` 21); absent otherwise. The second table as written: `table` (`<protocol>_design_oligos.tsv`), `sha256` (of the file's bytes), `rows` (data rows). The back ends of the measurements of these oligos are entries of `backends` with their own `measures` |
| `platform` | `os` and `arch` of the machine that ran (`macos`, `linux`; `aarch64`, `x86_64`): a note for the reader, never an error (section 3) |

The thermodynamic measurements (`duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg`,
and `cross_dg` / `cross_bound` of design-level oligos, `upl.md` 21.9) and
the step `dimer_limit` (`upl.md` 18, `thermo.md` 11) share one `backends` entry with
`backend: "thermo"`, `measures` and `steps` (the names using it), `program: "upl-thermo"`, its
`version`, `index: null`, `parameters` (the DNA/DNA and RNA/DNA parameter sets by provenance
id, with the salt, formamide and loop-length choices, and one line per model choice: duplex,
hairpin, bound fraction, dimer, wash rule) and `flags_used`: per measurement or step, the
function, the target types it was evaluated for (`rna`, `dna`, or `cdna` for a first-strand
cDNA target, which is scored with the `dna` set and recorded as stated) and the union of the approximation flags
(`thermo.md` 1) carried by any value it computed. `flags_used` depends on the sequences of the
run: `--locked` compares the rest of the entry before the run and leaves `flags_used` out.
When the plan has a complex measurement (`complex_fraction`, `complex_dg`; `upl.md` 23) the
`parameters` have one more key, `complex`: a line that states the model (declared states,
helices scored as `duplex_dg`, the user-declared junction energy, one concentration,
uncalibrated; `thermo.md` 16). The key is absent from every other lock and is known from
the plan, so `--locked` compares it before the run. The flags of a complex measurement are
those of `thermo.md` 16.5. The complexes themselves, with the junction energy and its
source, are in the plan (`plan.md` 12) and so under `plan.sha256`: another junction energy
is another plan.

When the plan has a measurement or a `dimer_limit` with an LNA mask (`upl.md` 7.2) the
`parameters` have the key `lna`: `sets` (the parameter sets an evaluation with a mask adds:
the two LNA sets of Owczarzy 2011 and the DNA set their increments are defined on,
`thermo.md` 18.2), `on_reference_set` (whether the DNA/DNA set in use is that set; `false`
means every LNA-scored value carries `lna_base_set_differs`), `measures` (per measurement
or step, the oligos whose positions it reads), `model` and `not_scored` (one line each:
what is scored, and what stays DNA). A measurement of a `thermo`, `thermo/recall` or
`subject` entry that reads LNA and scores it as DNA is listed under
`parameters.lna_scored_as_dna` of that entry with the reason (`rna_target`, `hairpin`,
`search`, `complex`, `not_placed`). Both keys are known from the plan, so `--locked`
compares them before the run, and both are absent from the lock of a protocol without
`nucleotide("LNA")`, which is byte for byte the lock it was. The flags of an LNA-scored
value (`lna_pair_standin`, `lna_terminal_standin`, `lna_context_as_dna`,
`lna_salt_standin`, `lna_base_set_differs`, `lna_hybrid_standin`, `lna_hairpin_as_dna`;
`thermo.md` 18.3) are in `flags_used` like every other flag. The masks themselves are in
the plan and so under `plan.sha256`.

A complex measurement evaluated as identical sites (`upl.md` 23.5) has its own key,
`complex_sites`: a line that states that model (independent sites with the two-state
constant of the helix, the mass balance of both strands, `occupancy^copies`, the lowest
of the `then:` steps at the diluted totals, equilibrium only, no modified nucleotides, no
bridging, uncalibrated; `thermo.md` 17). `complex` is then present only if the plan also
has a measurement of the states model. Its flags are those of `thermo.md` 17.6:
`complex_independent_sites`, `complex_bridging_not_modelled`, and
`complex_equilibrium_steps` when `then:` is given. The copies, the steps, the dilution and
the concentrations of `strands:` are in the plan: another one of them is another plan.

The off-target measurements share one entry `thermo/recall` (`thermo.md` 13). When a
measurement of the plan searches first-strand cDNA (`target: cdna` on the transcriptome) its
`parameters` have one more key, `cdna`, a line that says so (the reverse strands of the
transcripts, DNA/DNA parameters); the key is absent from every other lock. It is known from
the plan, so `--locked` compares it before the run.

The measurements against named subjects share one `backends` entry with `backend: "subject"`,
`measures`, `program: "upl-thermo"`, its `version`, `index: null` and `parameters` (the
parameter sets and one line per choice of `thermo.md` 15). What they were measured against
is under `subjects`.

`checksum_scope` is `full` (SHA-256 of the whole file) for files up to 256 MiB, and
`head-tail-1MiB` above: SHA-256 over the first MiB followed by the last MiB (read with
`size`). The same head-tail hash keys the GTF cache (`summary.md` 4a). The `reference` object
without `transcripts` and `registry` is repeated in `summary.json` `reference`.

Two runs with equal `source`, `plan.sha256`, reference checksums, back ends and plugin hashes
give the same table on one platform; `output.sha256` says whether they did. The table does
not depend on which back end (`program`) answered the searches of Bowtie 1 and Jellyfish: the
in-process back ends return the same hits and counts (`native-index.md` 5). The lock records
which one ran all the same, and `--locked` holds a run to it (section 3).

The lock is deterministic: the same inputs on the same machine give the same bytes. Not
recorded, on purpose: the thread count (`--threads`; the results do not depend on it), clock
times, the host name, the output directory or any absolute output path, `summary.json` (it
holds `external_programs.seconds`, a wall-clock time, so its hash would change from run to
run), the `.fai` index and the GTF cache (derived from the files above), `mask:` files. With
`--python-names` the table name carries a time stamp and so does `output.table`.

## 2. Verification

### `uprobe-upl run ... --locked [--lock FILE]`

**Which lock.** `--lock FILE` when given; otherwise `<name>.lock.json` in the output directory
of this run (`-o DIR`; `.` for UPL and `./results` for YAML when `-o` is absent), where the
earlier run with the same `-o` wrote it. `<name>` is the protocol name as in the table's file
name. No other place is searched. A lock file that is missing, unreadable, not a JSON object
with `lock_version` 1 or 2 is an error (`E0760`, exit 1; `--lock` without `--locked` is a
usage error, exit 2).

**Procedure.**

1. The protocol is read, checked and lowered to its plan as always (errors there: exit 1 as
   without `--locked`).
2. *Inputs*, once the plugins, the reference, the targets and the transcripts are bound and
   before any window is cut: `protocol`, `compiler`, `source` (file hash, imports), `plan`
   (hash, passes), `reference` (name, sizes, checksums, checksum scope, the transcripts chosen
   per target), `plugins` (name, version, executable hash) and `output.profile` are compared
   with the lock.
3. *Back ends*, once the programs and indexes are bound and still before any window is cut:
   `backends` (program versions, index files and hashes, what the index was built from,
   parameters; for a search answered in process the `upl-index` version, the index format
   version, its parameters and the identity of the FASTA indexed). `--backend` is not
   recorded by itself: what it selected is, entry by entry, so a locked run needs the
   `--backend` of the run that wrote the lock (or `auto` resolving to the same back ends).
   With the `uprobe` profile or `--build-missing` a missing index is built in
   this step, before the comparison, as in every run; it then differs from the locked one only
   if its files do.
4. If step 2 or 3 found a difference of class *error* (section 3): every difference of the
   step is printed to standard error, one line each,
   `error[E0761]: lock: <what>: locked <value>, current <value>` (notes as `note[W076x]: ...`),
   then `error: locked run: N difference(s) with FILE (M note(s)); nothing was run`. Exit
   code 1. No window was cut, no measurement ran, no file was written or changed. Step 3 is
   not reached when step 2 fails.
5. Otherwise the plan runs. Before any output file is written the new probe table is hashed
   and `output` (`sha256`, `rows`) is compared with the lock. A difference is an error
   (`E0762`): this is how an impure plugin, a changed program behind an equal version string,
   or floating-point drift on another platform shows. Exit code 1 and **no file is written**:
   the table, `summary.json` and the lock of the earlier run stay as they were. To look at
   the differing table, run without `--locked` into another directory and use `lock diff`.
   A locked run that fails while running (status `error`) also writes nothing.
6. On success the notes are printed, then
   `locked: inputs and probe table match FILE (M note(s))`, and the outputs are written as by
   any run: the table, `summary.json` and `<name>.lock.json` in the output directory (the
   lock of *this* run: equal to the locked one unless notes say otherwise). A `--lock FILE`
   elsewhere is never written. Exit code as without `--locked` (0, or 3 when the locked run
   had no probes either).

`<value>` is the JSON value (long lists and objects cut at 100 characters) or `not recorded`.
`<what>` is the path in the lock: `plan.sha256`, `reference.fasta.size`,
`plugins[demo].version`, `backends[transcriptome/end_to_end: genes].index.sha256`,
`source.imports[lib/common.upl].sha256`. Entries of `plugins` are matched by name, of
`source.imports` by path, of `backends` by back end and measurements; an entry on one side
only is reported whole.

With `--json`, a failed locked run prints one object to standard output instead of the summary
(a successful one prints `summary.json` as always):

```json
{"lock": "out/p.lock.json", "stage": "inputs", "verified": false, "errors": 1, "notes": 0,
 "differences": [{"class": "error", "code": "E0761", "what": "source.sha256",
                  "locked": "5f0c...", "current": "91ab...",
                  "recorded": {"locked": true, "current": true}}]}
```

Each difference also has `same_result_expected` (boolean): true only for the `W0762` notes of
`lock diff` (section 3, "Equivalent back ends"), never in a locked run.

`stage`: `lock` (the file cannot be used; `error: {code, message}` is added), `inputs`,
`backends`, `output`, `run` (the run itself failed). `recorded` tells a side that does not
record the value from one that records `null`.

### `uprobe-upl lock diff A B [--json]`

Compares two lock files over all keys with the classification of section 3; `A` is the
`locked` side of each line, `B` the `current` one. Lines go to standard output, then
`equivalent: 0 error-class difference(s), M note(s)` or `different: N ...`. Exit 0 when no
difference is of class error, 1 otherwise, 2 when a file cannot be read or is not a lock
file. `--json`: the object above with `a` and `b` in place of `lock` and `stage`, and
`same_result_expected`: the number of `W0762` notes.

`lock diff` has one class `run --locked` does not have: differences that follow from an
equivalent back end when both tables are the same (`W0762`, section 3, "Equivalent back
ends"). They are notes, do not count for the exit code, and are marked in every form:

```
note[W0762]: lock: backends[transcriptome/end_to_end: genes].program: locked "bowtie", current "upl-index" (equivalent back end, equal output checksums: same result expected)
equivalent: 0 error-class difference(s), 12 note(s) (11 of an equivalent back end: same result expected)
```

### `uprobe-upl lock verify DIR [--lock FILE] [--json]`

Hashes the probe table in `DIR` again and compares `sha256` and `rows` with the `output`
record of the lock: `--lock FILE`, else the only `*.lock.json` in `DIR` (none or several:
exit 2). The table is `DIR/<output.table>`. Exit 0 when they are equal (or the lock records a
run without a table), 1 when they differ (`E0762`), when the lock has no `output` record or
the table cannot be read (`E0763`), 2 when the lock cannot be read. `summary.json` is not
hashed (section 1). Nothing is run and no reference is needed.

## 3. Errors and notes

| Difference | Class | Code | Why |
|---|---|---|---|
| `protocol` (name) | error | `E0761` | another protocol |
| `compiler` (version) | error | `E0761` | kernels and defaults belong to a version |
| `source.sha256`; an import added, removed or with another hash | error | `E0761` | the protocol text changed, even where the plan did not (a comment) |
| `source.accepted_reference_hits`: present on one side only, a clause added or removed, its `reason` | error | `E0761` | the protocol accepts other reference hits (`upl.md` 21.8); `source.sha256` differs with it, or the hash of the import that declares the clause |
| `plan.sha256`, `plan.passes` | error | `E0761` | another plan was executed (`--no-opt` included) |
| `reference`: present on one side only, `name`, `fasta` / `gtf` `size`, `sha256`, `checksum_scope`, `transcripts`, `junctions`, `min_intron`, `excluded_gaps` | error | `E0761` | other reference data, or other transcripts chosen (`--continue-invalid` shows here too). `reference.junctions[SETTING][TARGET]` changes when an exon boundary of the target's transcript moves (for a `gene` target, whose `transcripts` entry holds ids only, this is the entry that shows it) and when another transcript that `absent_from` names gains or loses one of the junctions, whether or not it is a target. For a `transcript` target the entry also changes when the annotation resolves the id to another version, moves an exon, or the sequence under it changes: `reference.gtf.sha256` says that the annotation changed, `reference.transcripts[NAME]` whether the targeted transcript did |
| `subjects`: present on one side only, a measurement, a target or a subject added or removed, any field of a subject | error | `E0761` | the probes were measured against another molecule: another table value, another transcript sequence in the annotation, another reading of its strands |
| `plugins`: one added or removed, `version`, `sha256` | error | `E0761` | other code measured |
| `backends`: one added or removed, `program`, `version`, `measures`, `parameters`, `index.files`, `index.sha256`, `index.built_from`, `index_verified`, other `index` fields | error | `E0761` | another program or another index searched. A change of back end is one: `program` `bowtie` / `jellyfish` against `upl-index` (`--backend`, or `auto` finding another index ready), and for the in-process index `index.format_version`, `index.parameters`, `index.source`, `index.index` (`native-index.md`). The table would be the same; the lock holds the run to what was recorded. `lock diff` reports this case as `W0762` when the two tables are the same ("Equivalent back ends" below) |
| `output.profile` | error | `E0761` | another table is written; known before the run |
| `output.sha256`, `output.rows` | error | `E0762` | the result differs although the inputs agree |
| `design_oligos`: present on one side only, `sha256`, `rows` | error | `E0761` | a design-level oligo was added, removed or changed: `--locked` compares it after the run with `output`; `lock verify` hashes the table in `DIR` again |
| `platform.os`, `platform.arch` | note | `W0760` | the last digits of floats can differ across architectures (`real-genome.md`); if they do, `output.sha256` says so |
| `reference.registry`, every `path` (`reference.fasta.path`, `reference.gtf.path`, `backends[..].index.path`) | note | `W0760` | where a file lies does not change what is in it; sizes and checksums are compared |
| `source.file`, `output.table`, `design_oligos.table` | note | `W0760` | a renamed protocol file, a table name with a time stamp |
| `lock_version` | note | `W0760` | section 4 |
| `lock diff` only: `backends[..]` `program`, `version`, `index` and its fields, between equivalent back ends, when `output.sha256` and `output.rows` are recorded and equal on both sides | note | `W0762` | "Equivalent back ends" below: the same search answered by the other implementation, and the tables say it gave the same result |
| `source`, `output` or `platform` absent or `null` on one side | note | `W0761` | not recorded (lock version 1, or a lock written without the command line); the value cannot be compared |
| thread count, times, host, output directory | - | - | not recorded |

Any other key present on one side only is an error.

### Equivalent back ends (`lock diff`)

`native-index.md` defines two pairs of implementations of the same search: Bowtie 1
(`program: "bowtie"`) and the in-process FM-index, Jellyfish (`program: "jellyfish"`) and the
in-process k-mer scan (both `program: "upl-index"`); `native-fold.md` a third, `RNAfold`
and the in-process folder (`program: "upl-fold"`, same `parameters`). A run with `--backend external` and one
with `--backend native` therefore differ in `backends` although nothing that decides the
result differs. `lock diff` separates the two cases:

| Case | Class | Code |
|---|---|---|
| a `backends` entry of the same label (back end and measurements) has `program` of one such pair on the two sides, **and** both locks record `output.sha256` and `output.rows` and they are equal: its differences in `program`, `version`, `index` and every field of `index` except `index.built_from.fasta` / `.gtf` | note, *same result expected* | `W0762` |
| the same change of back end, but the output checksums differ or one side records no `output` (lock version 1) | error (a real difference; with `E0762` for the table) | `E0761` |
| in such an entry: `parameters`, `index_verified`, `index.built_from.fasta` / `.gtf`; any other pair of programs (`bowtie2`, `blastn`, another version of the same program, another index of the same program) | error | `E0761` |

The exit code of `lock diff` counts errors only, so two runs that differ by an equivalent
back end and wrote the same table compare as `equivalent` (exit 0). `run --locked` does not
apply this rule: there a change of back end is `E0761` before anything runs (section 2,
step 3), because the table of the run does not exist yet and the lock holds the run to what
was recorded. Tests: `crates/uprobe-cli/tests/lock_diff_backend.rs`.

## 4. Lock files of version 1

Version 1 (before `--locked`) has no `source`, `output` and `platform`. Such a file is
accepted everywhere:

- `lock diff` compares the keys both have; the three missing ones are notes (`W0761`), the
  version a note (`W0760`).
- `run --locked` compares everything version 1 records (compiler, plan, reference, plugins,
  back ends) with the same classes; the protocol file hash and the probe table cannot be
  verified and are reported as notes. The run then writes a version 2 lock into the output
  directory (replacing the version 1 file when that is the one in the output directory).
- `lock verify` has nothing to verify (`E0763`, exit 1).

A `lock_version` above 2 is refused (`E0760`; exit 2 from `lock diff` and `lock verify`).
