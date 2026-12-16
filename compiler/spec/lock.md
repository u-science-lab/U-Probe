# The lock file `<protocol>.lock.json`

`uprobe-upl run` writes it next to the probe table and `summary.json` (name in
`summary.json` `output_files.lock`). It records what the result depends on besides the UPL
text, so that a run can be recognised as repeatable or not: the reference files, the compiler,
the plan, the plugins. It is written for every run that reaches binding, with or without a
reference. One JSON object, keys sorted, two-space indent.

| Key | Content |
|---|---|
| `lock_version` | `1` |
| `protocol` | protocol name |
| `compiler` | `uprobe-upl <version>` |
| `plan.sha256` | SHA-256 of the printed plan that was executed (`uprobe-upl plan`), after optimisation |
| `plan.passes` | the optimisation passes applied, in order (`[]` with `--no-opt`) |
| `reference` | `null` when the protocol declares none; otherwise the object below |
| `reference.name` | the `reference NAME` of the protocol |
| `reference.registry` | path of the `--genomes` file |
| `reference.fasta`, `reference.gtf` | `path` (as the registry gives it, relative ones resolved against the registry file), `size` (bytes), `sha256`, `checksum_scope` |
| `reference.transcripts` | per gene target: `{selection, chosen_by, ids}`, the transcripts the windows were cut from |
| `plugins` | one entry per bound plugin: `name`, `version`, `sha256` of its executable |
| `backends` | one entry per index searched (empty list when none; `kmer_count(scope: locus)` has an entry with `index.scope: "locus"`, `index.path: null` and the FASTA identity, `align.md` 2): `backend` (`transcriptome/end_to_end`, `transcriptome/local`, `genome/local`, `kmer/<k>`), `measures`, `program`, `version` (as the program reports it), `index` (`path`, `files` with sizes, `sha256` over the index files, `built_from`: the FASTA / GTF identity recorded in `<index>.upl.json`, or null), `index_verified` (the record matches the bound reference). `fold` (`RNAfold`) and `cross_hybridization` (`blastn`) have entries with `backend`, `program`, `version`, `parameters`, and `index: null`. A search answered in process (`--backend native` or `auto`, `native-index.md`) has `program: "upl-index"`, `version: "<crate version> (index format <N>)"`, and for the FM-index an `index` object with, besides the keys above, `index: "native"`, `format_version`, `parameters` (`sa_rate`, `rank_block_rows`, `bases`, `records`, `fragments`) and `source` (size and SHA-256 of the FASTA indexed, read from the index header); an in-process k-mer count has `index: {index: "native-kmer:<K>[:stranded][:locus]", scope: "genome" or "locus", command, path: null, built_from: {fasta}}` |

`checksum_scope` is `full` (SHA-256 of the whole file) for files up to 256 MiB, and
`head-tail-1MiB` above: SHA-256 over the first MiB followed by the last MiB (read with
`size`). The same head-tail hash keys the GTF cache (`summary.md` 4a). The `reference` object
without `transcripts` and `registry` is repeated in `summary.json` `reference`.

Two runs with equal `plan.sha256`, equal reference checksums and equal plugin hashes give the
same table, whichever back end (`program`) answered the searches of Bowtie 1 and Jellyfish:
the in-process back ends return the same hits and counts (`native-index.md` 5). The lock file is a record: this version does not read it back
(`run --locked` is not implemented).

Not recorded: the `.fai` index and the GTF cache (derived from the files above), `mask:` files,
the machine.
