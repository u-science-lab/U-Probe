# Alignment back ends

`mapped_genes`, `mapped_sites`, `kmer_count`, `fold` and `cross_hybridization` are answered by external programs, run as
child processes with the parameters of U-Probe 0.7.0. This file says what is run, where the
indexes live, how results are made reproducible, and what an in-process back end has
to reproduce to replace each program. Three have such a back end: the Bowtie 1 search of
`mapped_genes(method: end_to_end)` and the Jellyfish counts of `kmer_count`
(`native-index.md`), and the RNAfold energies of `fold` (`native-fold.md`);
`--backend native|external|auto` chooses (section 5).

## 1. Layers

| Layer | Where | Role |
|---|---|---|
| `upl-align::tools` | `Tools` | finds programs in `UPL_TOOLS_DIR`, then `PATH`; versions; `E0750` text |
| `upl-align::search` | traits `Searcher` (`search(index, queries, params) -> Hits`) and `KmerCounter` (`max_counts`) ; `Bowtie`, `Bowtie2`, `Jellyfish` | one child process per call; queries are written to its standard input by a thread and hits parsed from its standard output line by line: no temporary file at all |
| `upl-align::index` | `Reference`, `Kind`, `build`, `freshness`, `identity` | 0.7.0 layout, building, the `<index>.upl.json` record |
| `upl-align::gtf` | `write_transcripts`, `GeneTable` | `transcript.fa` byte-identical to 0.7.0; gene names, biotypes, transcripts |
| `upl-align::native` | `Native` (a `Searcher`), `NativeKmers` (a `KmerCounter`), `Backend` | the in-process back ends of `upl-index` behind the same traits: the same `Hits` and counts as `Bowtie` and `Jellyfish` |
| `upl-exec::align` | `Context` | binding (back end, programs, indexes, freshness), per-run cache of hits by sequence, genes / copies / expression rules, `pool_limit`, `avoid_clusters` |

## 2. Commands

| Measurement | Command | Index |
|---|---|---|
| `mapped_genes(method: end_to_end, mismatches: N)` | `bowtie -f -v N -a -p T --suppress 5,6,7 [--norc\|--nofw] INDEX -` | `bowtie_transcript/<stem>` |
| `mapped_genes(method: local)` | `bowtie2 -x INDEX -U - --no-hd -k 100 --very-sensitive-local [--norc\|--nofw] -p T` | `bowtie2_transcript/<stem>` |
| `mapped_sites` | the same, both strands | `bowtie2_genome/<stem>` |
| `kmer_count(k:, strand:)` | `jellyfish query INDEX -s /dev/stdin` | `jf_genome/<stem>.k<K>.jf` (canonical, `strand: both`) or `.k<K>.stranded.jf` |
| `kmer_count(k:, strand:, scope: locus)` | `jellyfish count -m K -s SIZE -t T [-C] --if locus_kmers.fa -o locus_kmers.jf FASTA`, then the query above on `locus_kmers.jf` | none (temporary) |

`scope: locus` is 0.7.0 `locus_only: true` (`attributes/__init__.py`, `locus_kmer_index`):
`locus_kmers.fa` lists every distinct candidate sequence of at least K bases and its reverse
complement (records `>i` and `>ir`, in table order; both strands because a stranded index holds
a k-mer as written on the forward strand); `SIZE` is max(1000000, 2 x the k-mers listed);
`-C` for `strand: both`. Jellyfish reads the listed k-mers first and counts only those over
the whole FASTA, so a listed k-mer has the count of the genome-wide index (0 when the genome
lacks it) and the two scopes give the same column; they share the cache of counts within a
run. One pass over the FASTA per evaluation of the measurement (once for a protocol whose
candidates are all measured before the first filter; the second pass of `--raw` counts again).
The files are written to `.upl-locus-kmers-<pid>-<n>/` under the output directory of the run
(the system's temporary directory when the library is called without one) and removed after
the query, also when it fails. The counts do not depend on `--threads` (`-t` only). A per-attribute
`size` of the YAML is not carried (0.7.0 passes it as `-s`; the counts do not depend on it).
The lock file lists the search under `backends` with `program: jellyfish`, its `version`,
`index: {index: "jellyfish:<K>[:stranded]:locus", scope: "locus", command, path: null,
built_from: {fasta}}`.

`strand: sense` is `--norc`, `antisense` `--nofw`; for `kmer_count`, `antisense` asks the
stranded index for the reverse complement. `-p` comes from `--threads`.

## 3. Indexes

Root: `index_dir` of the registry entry, else the directory of the FASTA; an entry of
`indexes:` (`bowtie_transcript: /path/prefix`) is used as given and never built.
`uprobe-upl reference build NAME --genomes FILE [--index bowtie,bowtie2,bowtie2-genome,
jellyfish[:K[:stranded]]] [--protocol FILE.upl]` writes `transcript.fa` and runs
`bowtie-build` / `bowtie2-build` / `jellyfish count -m K [-C]`. A complete index is left
alone. `--index native[:transcriptome|genome]` builds the in-process FM-index
(`upl_transcript/<stem>.fmi`, `upl_genome/<stem>.fmi`) under the same rules: lock, temporary
name, `<index>.upl.json`, on-demand building during `run`, `E0751` / `E0752`.
`--backend native|auto` makes `native` stand for `bowtie` in the default list and in the
list derived from `--protocol`, and leaves out the Jellyfish tables.

Building during `run`. A YAML protocol run with the `uprobe` profile (the default for YAML)
builds a missing index the plan needs before the first measurement, as `uprobe run` does: the
same command, the same place and layout (so that 0.7.0 finds and reuses it), one log line
before (`building the bowtie2 index of the genome of reference ... (missing): PATH`) and one
after. `run --build-missing` asks for the same in UPL mode or with `--profile upl`; without
it a missing index is `E0751`, which names the `reference build` command. An index under
`indexes:` is never built. Every build (here and in `reference build`) holds
`.<name>.build.lock` next to the index (created exclusively, holding the process id; a lock
whose process no longer runs on the machine is taken over) and writes under the temporary
name `.<name>.<pid>.tmp*`, renamed when the builder succeeds: a second run that needs the same
index waits and then uses it, and an interrupted build leaves nothing a later run would read
as an index. 0.7.0 guards neither (PB-37). Not as 0.7.0: `align_index` and `jellyfish` of
the registry entry are not consulted (0.7.0 refuses an attribute whose aligner the entry
does not enable; here the index is built). Checked on the synthetic reference: `transcript.fa` and the Bowtie / Bowtie 2 index
files are byte-identical to those 0.7.0 builds; 0.7.0 runs all 97 protocols on indexes built
here without rebuilding or adding a file, and gives its golden tables; this compiler gives
identical tables on indexes built by 0.7.0.

Next to each index built here, `<index>.upl.json` records size and SHA-256 of the FASTA and
GTF. At binding: record equal to the bound reference -> verified; record different -> `E0752`;
no record (0.7.0 or hand-built) -> used, `index_verified: false` in the lock file, and `W0750`
when the index is older than the reference files. A transcriptome index without a record
(Bowtie, Bowtie 2 or native) must also name its records after the annotation
(`<gene_id>_<transcript_id>`, as `transcript.fa`): its names are read once (`bowtie-inspect
-n`, `bowtie2-inspect -n`, the native header; the result kept in `<index>.upl.names.json`,
keyed by the sizes and times of the index files and the GTF's identity), and an index with a
record that names no gene (one built from a plain transcriptome FASTA) is `E0755`; when the
inspect program is missing, `W0752` and the index is used. The lock file lists program, version and
index identity per back end (`lock.md`).

## 4. Once per sequence, and determinism

Hits are cached for the whole run per (index, mode, strand) and sequence: a sequence is
searched once however many rows, measurements with the same parameters, or evaluations
(candidates, then `finalize`) read it. All measurements of a plan batch that share an index
and parameters go to the program in one call.

Results do not depend on `--threads`, on the other sequences of the call, or on the plan:

* hits are keyed by read name, never by output position (Bowtie writes in completion order);
* Bowtie (`-a -v`) is exhaustive; its hits are sorted (record, offset, strand);
* Bowtie 2 is not exhaustive and seeds its pseudo-random choices from read name, sequence
  and qualities, not from the thread or the position of the read: each read is named from its
  own sequence, so a sequence has one answer per index (`mapped_genes`: the sequence itself;
  `mapped_sites`: `s` and the first 20 hex digits of its SHA-1, the names U-Probe gives since
  #58, so that both report the same alignments in the same order);
* Jellyfish queries are exact look-ups.

Tests: tables with 1 and 4 threads are byte-equal for 11 protocols; the hits of each
sequence are equal for a forward batch (1 thread), the reversed batch (4 threads) and a
prefix of it.

## 5. In-process back ends

`run --backend native|external|auto` (default `native`; `external` is the behaviour of U-Probe 0.7.0)
chooses per search:

| Search | `external` | `native` | `auto` |
|---|---|---|---|
| `mapped_genes(method: end_to_end)` | Bowtie 1 | the FM-index `upl_transcript/<stem>.fmi` (built on demand under the rules of section 3, else `E0751`) | the native index when it exists; else Bowtie 1 when its index exists and `bowtie` is installed; else the native index when it may be built (`--build-missing`, the `uprobe` profile); else Bowtie 1 (and its `E0750` / `E0751`) |
| `kmer_count(scope: locus)` | `jellyfish count --if` | one pass over the FASTA in process | in process |
| `kmer_count` (genome-wide) | the Jellyfish table | one pass over the FASTA in process, no table | the Jellyfish table when it exists and `jellyfish` is installed, else in process |
| `mapped_genes(method: local)`, `mapped_sites` | Bowtie 2 (the same with `search: budgeted`) | exhaustive local alignment on the FM-index (`upl_transcript/<stem>.fmi`, `upl_genome/<stem>.fmi`; `native-local.md`): a superset of Bowtie 2's hits, so the counts can differ; with `search: budgeted` a search with bounded work per sequence (`native-local.md` 6), at Bowtie 2's speed or faster, that may miss sites | the native index when it exists; else Bowtie 2 when its index exists and `bowtie2` is installed; else the native index when it may be built |
| `fold(s, at:)` | `RNAfold` (section 7) | `upl-fold` in process (`native-fold.md`) | in process |
| `cross_hybridization` (optimiser) | blastn (section 7) | blastn, with the note `W0751`; in process only with `search: exhaustive` (`cross-hybridization.md`) | blastn, as `native` |

The tables, `summary.json` (the `aligner` of the off-target statistics stays the 0.7.0 name
of the attribute's aligner) and every detail column are the same with either back end; the
lock file names the one that answered (`lock.md`). The alignment suite runs with both
(`tests/align.rs`: 148 protocols, all exact with the programs; with `--backend native` 128
exact and the 20 that search with local alignment different by the extra hits and the order
of sites listed in `native-local.md` 5).
`cross_hybridization` runs blastn under every back end (`search: seeded`, the default);
`cross_hybridization(search: exhaustive)`, an opt-in under any back end, finds every
conflict of blastn and more, and changes 11 of the 20 tables with the step
(`cross-hybridization.md` 7).
Definition of the hit set and of the counts, the index format, algorithms, limits and the
evidence of equality: `native-index.md`.

What an in-process back end must reproduce, per program:

* **Bowtie `-v N -a`**: every end-to-end placement with at most N mismatches (N <= 3), on
  both strands unless restricted; `N` in the reference never matches; mismatch count per
  placement. Exhaustive, so an FM-index with backtracking or a k-mer seed index with
  pigeonhole seeds (N+1 pieces) and verification gives the same set. This is the easy one,
  and the bulk of the run time. **Built**: `native-index.md`.
* **Jellyfish**: counts of k-mers over `ACGT` (k up to 32 in 0.7.0 use), canonical or
  stranded; k-mers with other letters are absent; the measurement is the maximum over the
  k-mers of the sequence, 0 when shorter than k. A sorted array or hash of 2-bit k-mers
  reproduces it exactly; reading existing `.jf` files needs their header and hash layout.
  **Built** as a scan of the FASTA for the k-mers asked (both scopes); no genome-wide table
  is written and `.jf` files are not read (`native-index.md` 4).
* **Bowtie 2 `--very-sensitive-local -k 100`**: not reproducible by specification. The set
  of alignments depends on its seed length and interval (`-L 20 -i S,1,0.50`), re-seeding
  (`-R 3`), extension limit (`-D 20`), local scoring (`--ma 2 --mp 6,2 --rdg 5,3 --rfg 5,3`,
  minimum score `G,20,8`), soft clipping, and the pseudo-random choice among seed hits. An
  in-process back end would define its own semantics (for instance: every local alignment
  scoring at least `20 + 8 ln(L)` found from exact seeds of 20 nt) and be validated as a
  documented difference, with the gene set, not the placement list, as the contract.

## 6. Not implemented

An in-process back end for Bowtie 2 local alignment (section 5, last item). `reference
build` on a bgzipped FASTA is not checked; the in-process k-mer scan refuses a compressed
FASTA.

## 7. Programs without an index: `fold` and `cross_hybridization`

| What | Command | Module |
|---|---|---|
| `fold(s, at:)` | `RNAfold --noPS --jobs=T -T TEMP`, sequences on standard input one per line, two output lines per sequence | `upl-align::fold`, `upl-exec::optimise` |
| `cross_hybridization(...)` | `blastn -task blastn-short -word_size 4 -query FA -subject FA -dust no -soft_masking false -evalue 1000000 -max_target_seqs N -outfmt "6 qseqid sseqid pident length qstart qend sstart send"` | `upl-align::blast`, `upl-exec::optimise` |

**`fold`.** 0.7.0 calls the ViennaRNA library: `RNA.fold_compound(seq, md).mfe()` with the
default model details and `md.temperature` set to `temperature_c` (37 C when the protocol has
none); the sequence is upper-cased, `T` read as `U`, every other letter replaced by `A`; the
value is minus the energy, rounded to 2 decimals. Every one of these settings is the default
of the `RNAfold` program or its `-T` option, so the program is driven as it is: no library
binding, no helper. Energies are integers of 0.01 kcal/mol inside ViennaRNA and `RNAfold`
prints two decimals, so the values are equal to those of 0.7.0, not merely within a bound
(checked: 1232 sequences of 1-200 nt at eight temperatures between 0 and 72.25 C, largest
difference 0; in the differential test the 18 protocols with a `fold` measurement, largest
difference 0). One process per
measurement and temperature folds the distinct sequences not folded yet; `--jobs` keeps the
output in input order. DNA parameters are not used by 0.7.0 and not here. With `--backend
native` or `auto` the same energies come from the in-process folder (`native-fold.md`): no
program is needed.

**`cross_hybridization`.** The distinct listed sequences are written as `>o0`, `>o1`, ... in
the order 0.7.0 meets them, to one temporary FASTA that is both query and subject (BLAST
reads the subject more than once: a pipe cannot serve; 0.7.0 does the same) and removed after
the call; hits are read from standard output instead of `-out`. The selection is
`process/cross_hybridization.py` step for step: units are the first rows of each (target,
oligo tuple); an HSP counts when it is on opposite strands and meets identity, length and
coverage (the larger share of either sequence); it is a conflict between every pair of units
holding the two sequences except inside one oligo or inside an `allow` pair; units are
removed by highest degree (or largest target first), ties to the later unit. The report
(`input_units`, `conflicts_before`, ...) is `summary.json` `optimizer.cross_hybridization`.
blastn answers under every `--backend` (`native` and `auto` add the note `W0751`). With
`search: exhaustive` (default `search: seeded`, blastn-short) the HSPs come from the in-process search of
`cross-hybridization.md` instead (no blastn needed; more conflicts); the selection is the
same code.

**`isoform_coverage`** needs no program: binding collects every annotated transcript of each
gene target as spliced RNA (0.7.0 `load_evaluation_transcripts`), and the step counts, per
transcript, the final units whose binding pattern occurs in it (the window, or the bound
layout parts with the parts between them as spacers of their length). Report:
`optimizer.isoform_coverage`, with the 0.7.0 statuses and reasons.

Both programs and their versions are in the lock file (`backends`, `index: null`).

Expression tables of a `sample` whose name ends in `.gz` (any case) are read through gzip,
several members included: the rule of 0.7.0 `read_table`.
