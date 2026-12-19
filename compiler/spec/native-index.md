# In-process search back ends (`upl-index`)

Two searches of U-Probe are exactly defined, so they can be answered inside the compiler
with the results of the external program on every input:

- **A. Exhaustive mismatch search**: `mapped_genes(method: end_to_end, mismatches: N)`,
  which U-Probe 0.7.0 runs as `bowtie -f -v N -a [--norc|--nofw]` on the transcriptome.
- **B. k-mer counts**: `kmer_count`, which 0.7.0 runs as `jellyfish count [-C] [--if]` and
  `jellyfish query`.

Crate `upl-index` implements both and knows nothing of U-Probe; `upl-align::native` puts
them behind the back-end traits (`Searcher`, `KmerCounter`), so that hits and counts reach
the code that turns them into genes, strands, copies and detail columns exactly as the
programs' output does. Bowtie 2 local alignment (`mapped_genes(method: local)`,
`mapped_sites`) has its own in-process search on the same index, defined differently from
Bowtie 2 and documented in `native-local.md`.

Dependencies added: `libsais-sys` 0.2 (MIT OR Apache-2.0; raw bindings that compile the C
library libsais by Ilya Grebnov, Apache-2.0, into the binary; built without OpenMP) for
suffix-array construction, `memmap2` 0.9 (MIT OR Apache-2.0) for memory mapping, and
`libc` 0.2 (MIT OR Apache-2.0, already a dependency of `memmap2`) for the size of the
machine's memory. A C compiler is needed to build; nothing is needed at run time.

## 1. Switching back ends

```
uprobe-upl run ... --backend external|native|auto        # default: native
uprobe-upl reference build NAME -g genomes.yaml --index native[:transcriptome|genome]
uprobe-upl reference build NAME -g genomes.yaml --backend native [--protocol P]
uprobe-upl reference build NAME -g genomes.yaml --index native:genome -t 8 --memory 8G
```

`native` is the default (it was `external` until 2026-12-16); `--backend external` gives the
behaviour of `uprobe run`. The choice is made per
search (table in `align.md` 5): `native` uses the FM-index for the Bowtie 1 search and for
local alignment (the transcriptome index for `mapped_genes`, the genome index for
`mapped_sites`; `native-local.md`) and the scan for k-mer counts; `auto` takes the native index when it exists, else the Bowtie index
when it exists and `bowtie` is installed, else the native index when the run may build it,
and counts k-mers in process unless a genome-wide Jellyfish table exists. A missing native
index is built during the run when the external ones would be (`--build-missing`, always
for the `uprobe` profile), else `E0751` names the command. `W0751` (a Bowtie 2 search left
external) is no longer emitted.

The index is `upl_transcript/<stem>.fmi` (or `upl_genome/<stem>.fmi`) under the index root
of the reference (`align.md` 3), or the path given as `indexes: {upl_transcript: PATH}`.
Building holds the same lock, writes under a temporary name and leaves `<index>.upl.json`
(FASTA, GTF and `transcript.fa` identity) as for the other indexes; a record of other files
is `E0752`. The lock file names the back end of every search, the index format version, its
parameters and its checksum (`lock.md`).

`native:genome` builds the same index over the genome FASTA; `mapped_sites` reads it
(k-mer counts use the scan, section 4).

## 2. The hit set (A)

Checked against Bowtie 1.3.1; every rule below is what the program does, found by
experiment where the manual is silent.

**Reference**, as `bowtie-build` reads a FASTA file:

- a line that begins with `>` starts a record; its name is the line up to the first white
  space;
- `A C G T` in either case are bases;
- `B D H K M N R S V W X Y` in either case and `-` are gaps: each takes a position, and no
  hit covers one;
- every other byte of a sequence line (other letters, digits, punctuation, blanks, `\r`)
  is skipped and takes no position;
- a record with no byte of sequence disappears and its header line is joined to the next
  one (Bowtie reports the hits of the next record under the joined name, up to its first
  white space); a record of only skipped bytes or only gaps has no hit and joins nothing.

**Read**, as Bowtie reads a FASTA read: `A C G T` in either case are bases; any other
letter and `.` are `N`; every other byte is dropped.

**Hits.** A read of `L` bases has a hit at offset `p` of a record on the forward strand
when the `L` positions from `p` are all bases of that record (no gap, not beyond its end,
never across two records) and differ from the read at no more than `N` positions; on the
reverse strand, the same for the reverse complement of the read, reported at the same
leftmost offset. `N` in a read differs from every base. The mismatch count is the number of
differing positions. A read equal to its reverse complement has both hits at each place.
`--norc` (`strand: sense`) keeps the forward hits, `--nofw` the reverse ones.

**Outside the definition**, as Bowtie:

| Input | Bowtie 1.3.1 | Native |
|---|---|---|
| `-v` above 3 | refused | refused (`MAX_MISMATCHES`); the checker allows 0 to 3 |
| read of fewer than 2 bases with `-v 1`, fewer than 4 with `-v 2` | exits with an error: the whole call fails | the whole call fails |
| read of fewer than 4 bases with `-v 3` | no hit, no error | no hit |
| empty read | not sent | no hit |
| read longer than 1,024 bases | hits beyond the bound appear, with mismatch descriptors of byte 0 (seen at 1,500 and 2,500 bases with `-v 1`): not a defined set | the defined set, for any length |
| reference with `#`, or `>` inside a sequence line | hits of the record are dropped (`#`) / not examined | the index build refuses the file |
| reference without any base | `bowtie-build` fails | an index with no hit |

Reads of 4 to 300 bases are in the property test, 301 to 1,024 in `long_reads_as_bowtie`.

## 3. The index (A)

**Text.** The maximal runs of bases (fragments) are concatenated into one text over `ACGT`
of `n` bases; gaps and record boundaries are not in the text but in a fragment table
(start in the text, record, offset in the record). A placement found in the text is a hit
when it lies inside one fragment, checked after locating: what Bowtie does with its own
joined reference. Spurious matches across a junction cost a little search time and never
reach the result.

**Structure.** A bidirectional FM-index: the Burrows-Wheeler transform of the text and of
the reversed text. Each is stored in blocks of 192 rows = 64 bytes (one cache line): four
32-bit counters (`A C G T` before the block) and 48 bytes of 2-bit symbols; the single
end marker is kept by its row number. A rank query for all four bases reads one block.
The suffix array of the text is sampled every `sa_rate` rows (default 16, 32-bit values);
the reversed text needs no samples. Both strands are searched by searching the read and
its reverse complement, so the reference is indexed once.

**Size and the trade-offs.**

| Part | Bytes per base | Trade-off |
|---|---|---|
| two transforms with counters | 2 x 1/3 | smaller blocks (more counters) would speed ranks little: a block is one cache miss either way |
| suffix-array samples | 4 / `sa_rate` = 0.25 | locating a row walks `sa_rate` steps on average, one cache miss each; `sa_rate` 32 saves 0.125 n and doubles the locate time, which matters only for reads with very many hits |
| names, fragments | per record / per fragment | |

About 0.92 n bytes plus the tables: 1.0 byte per base measured on a transcriptome of 418,774
records (Bowtie 1: 1.2 bytes per base there).

**Construction.** The FASTA is read (in pieces, not mapped) into 2 bits per base. The
sizes of all sections are known then, so the file is laid out at once and each section
written when it is made, the header (with the two end-marker rows) last. Two ways to the
suffix order, chosen by a memory budget (`BuildOptions::memory`; `reference build
--memory 8G`; default `$UPL_INDEX_MEMORY`, else half of the machine's memory, or of the
Linux control group's limit when lower):

- *In memory*, when the budget allows it: the text is unpacked to one byte per base;
  libsais builds the suffix array (32-bit entries up to 2^31 - 2 bases, 64-bit above); the
  transform is packed (threaded), written, and the samples taken; the same for the reversed
  text. Peak: the text plus one suffix array plus one transform, about 6 bytes per base up
  to 2.1 Gb, 10 above (31 GB for hg38). libsais runs on one thread here (no OpenMP, to keep
  the build portable); `--threads` speeds only the packing.
- *In parts* (`upl-index/src/blockwise.rs`), otherwise: the blockwise suffix sorting of
  Kärkkäinen (2007), as `bowtie-build` does it. The suffixes are split into rounds by
  their first `k` bases (`k` up to 12; the text read as padded with `A`, which keeps the
  order), each round as many suffixes as the budget leaves room for (16 bytes each, 20
  counted). The threads scan the packed text together and drop each position of the round
  into the bucket of its `k`-mer (the counts of a first scan give the places); the buckets
  are cut into pieces, each sorted by one thread by 32-base words, runs of equal words
  again at the next word, down to 1,024 bases; runs still equal there are ordered by a
  difference cover of period 1,024 (63 sampled residues: `0..32` and the multiples of 32),
  whose suffix ranks come from libsais on the string of the names of the sampled
  1,024-base windows (6% of the text, 32-bit integers; the names come from the same
  rounds). Each round is streamed out in order: transform blocks, samples, end-marker row.
  Memory: the packed text (n / 4), the cover ranks (n / 4; n / 2 while they are built), 64
  MB per `k`-mer count table, and the round. Any suffix sort gives the same suffix array,
  so the file is the one of libsais, byte for byte (property test
  `build::tests::parts_give_the_file_of_libsais`, the Bowtie property test, and the mouse
  and human genomes in section 7). The floor is about 0.6 n plus a round: below 2 GB the
  rounds get small and the scans many.

**File** (format version 2, little-endian, sections aligned to 64 bytes; layout in
`upl-index/src/file.rs`): a 320-byte header with magic `UPLFMIDX`, format version and
byte-order mark, `n`, the two end-marker rows, `sa_rate`, rows per block, the numbers of
records and fragments, the base counts, the size and SHA-256 of the FASTA indexed (the
checksum of the lock file and of the GTF cache: whole file up to 256 MiB, first and last
MiB above), the offset and size of the seven sections, and the file size; then record names,
name ends, fragments, the two transforms, the samples, and the text 2-bit packed (n / 4
bytes; local alignment reads the reference there). Version 1 had no text; its files are
refused and built again. It is used memory-mapped: opening
costs nothing, pages are read as searches touch them and are shared between processes. A
file of another format version, truncated, or whose header does not describe it is refused
(`E0752` at binding). Big-endian targets do not build.

**Search.** For at most `N` mismatches the read is cut into `N + 1` parts of near-equal
length. A hit has an exactly matching part (pigeonhole); it is assigned to its leftmost
one, `j`, which is the same as saying that every part left of `j` holds a mismatch. For each
`j` whose part has no `N`: match part `j` exactly, extend to the right end with at most
`N - j` mismatches, then to the left with at least one mismatch in each part and at most
`N` in all, trying the four bases at each position (one block read per boundary of the
interval gives the four children at once) and cutting a branch when its interval is empty
or the mismatches still owed exceed the budget. Each hit is reached once, by one `j` and
one path, so the search needs no set of seen hits and returns exactly the defined set:
pruning removes only branches that cannot become hits. The rows found are located and
placed in fragments.

Queries are independent. Threads take batches of 32 from a shared counter, each query's
hits are sorted by (record, offset, strand), and reference names are numbered in sorted
order as for Bowtie's output: the result does not depend on the thread count (tested with
1, 3 and 4 threads).

## 4. k-mer counts (B)

Checked against Jellyfish 2.3.1.

**Definition.** The k-mers of the FASTA are the windows of `k` consecutive bases of a
record: a line that begins with `>` starts a record and no window spans two records; line
feeds are ignored, and so is a run of carriage returns right before or after one; `A C G T`
in either case are bases; any other byte (`N`, IUPAC codes, digits, blanks, a carriage
return inside a line) ends the window. All 255 byte values other than the line feed were
checked at the start, in the middle and at the end of a line. The stranded count of a k-mer
is the number of windows equal to it; the canonical count (`-C`, `strand: both`) the number
equal to it or to its reverse complement, a window that is its own reverse complement
counting once. The measurement is the highest count among the k-mers of the sequence, 0
when it is shorter than `k`, undefined when one of its windows holds another letter
(`align.md` 2); `strand: antisense` asks for the reverse complement of the sequence.

`jellyfish count --if LIST` (0.7.0 `locus_only`) counts only the listed k-mers, with these
same counts, so `scope: locus` and the genome-wide table give one column, and one
implementation serves both.

**Algorithm.** The distinct k-mers of the sequences asked (canonical forms for `-C`) go
into an open-addressing table of 128-bit keys. The FASTA is memory-mapped and cut into
pieces at arbitrary bytes (8 per thread, at least 1 MiB); each thread rolls the forward and
reverse-complement k-mer over a piece and looks every window up, adding to an atomic
counter of the slot. A piece first walks back to collect the `k - 1` bases before its first
byte (stopping at a header or a window end) and counts the windows that end inside it, so
each window is counted by exactly one piece: the counts do not depend on the thread count
or the piece size (unit-tested with pieces of 1 to 64 bytes).

**Genome-wide table: not built.** A native table of all k-mers of a genome would repeat
Jellyfish's (gigabytes for k = 18 on a human genome) to save a scan of seconds. The scan
answers both scopes: with `--backend native` a genome-wide `kmer_count` needs no table at
all, and with `auto` an existing Jellyfish table is used (a query of milliseconds) and the
scan otherwise. A k-mer count is also an exact-match count in an FM-index of the genome,
but each occurrence must still be located to discard matches across fragment junctions,
which for repeat k-mers (10^5 to 10^6 occurrences each in a human genome) is slower than
the scan; `native:genome` is therefore built on request but not read by `kmer_count`.

Limits: `k` from 1 to 63 (0.7.0 uses up to 35); a plain FASTA (a gzip file is refused); one
pass over the FASTA per evaluation of the measurement, as `jellyfish count --if`.

## 5. Evidence of equality

All of it runs in `cargo test --workspace` when the programs are installed; without them
each test prints `SKIPPED: ...` on standard error and passes.

| What | Where | Size |
|---|---|---|
| hit sets equal Bowtie's on random references (repeats, homopolymers, tandem repeats, palindromes, mutated and reverse-complemented copies, gap runs of `N` and IUPAC codes, lower case, skipped bytes, empty records, many short records, random line widths) and random reads (4 to 300 bases; drawn from the reference with 0 to 3 substitutions, `N` and other letters, dropped bytes, lower case; palindromes, homopolymers, random), for `-v` 0 to 3 and three strand options; seeded | `upl-index/tests/bowtie.rs` | default 40 references, 33,600 searches (read, `-v`, strands), 427,212 hits; run once with `UPL_INDEX_CASES=120`: 100,800 searches, 1,151,128 hits, all equal |
| short reads: error or no hit as Bowtie, lengths 1 to 6, `-v` 0 to 3 | same | 24 cases |
| long reads (301 to 1,024 bases, with `N`, against a mutated reverse-complement copy), `-v` 0 to 3 | same | 72 searches |
| 64-bit suffix arrays: forced on a quarter of the references of the property test; the index file equals the 32-bit one byte for byte | same | 10 references, 5 files compared |
| k-mer counts equal Jellyfish's on random FASTA files (the same structure, with `\r` and blanks), k in 2 ... 63, canonical and stranded, genome-wide and with `--if`; seeded | `upl-index/tests/jellyfish.rs` | default 40 references, 38,400 counts; run once with `UPL_INDEX_CASES=300`: 288,000 counts (204,516 above zero), all equal |
| pieces count each window once (pieces of 1, 2, 3, 7, 64 bytes; headers that look like sequence; CRLF) | `upl-index/src/kmer.rs` | unit test |
| the back ends behind the traits: equal `Hits` values from `Native` and `Bowtie` (names, order, ends), equal `max_counts` from `NativeKmers` and `Jellyfish`, 1,502 queries of 18 to 60 nt on the off-target reference | `upl-align/tests/native.rs` | 12 searches, 4 tables |
| the alignment suite with `--backend native` | `upl-exec/tests/align.rs` | UPL profile: 148 protocols; the 128 that do not search with local alignment exact, as with the programs; the 20 that do differ (`native-local.md` 5). YAML mode, `uprobe` profile: the same split. 69 of the protocols search end to end and 13 count k-mers (80 use at least one in-process back end); the others check that nothing else moves |
| the lock file names the back end; `auto` picks the native index; local searches in process | same | |
| local alignment: Bowtie 2's alignments among the native loci | `native-local.md` 5 | |
| equality at scale: the sorted hit lists of Bowtie and of the native search for 50,000 20-mers on the synthetic transcriptomes, `-v 2` and `-v 3` | section 7 (by hand, `upl-index-bench`) | up to 73,540,685 hits in one comparison, identical |

What changed while proving it, each a difference the tests found: `X` is a gap for
bowtie-build; an empty record's name is joined to the next; skipped bytes take no position;
reads of fewer than 4 bases fail with `-v 2` (not fewer than 3); Jellyfish ignores carriage
returns next to a line feed but ends the window at one inside a line.

## 6. What stays external, and why

- **Bowtie 2 local alignment** is not reproduced: its alignments are the outcome of a
  heuristic (seed length and interval, re-seeding, extension limits, a pseudo-random choice
  among seed hits; `align.md` 5). The in-process local search answers an exact definition
  whose hits contain Bowtie 2's, with documented differences (`native-local.md`).
- **blastn** (`cross_hybridization`): not a search of the reference; it stays the default
  (`search: seeded`) under every back end. `search: exhaustive` opts into an in-process
  exhaustive search that finds every conflict blastn finds and more (`cross-hybridization.md`). **RNAfold** (`fold`) is
  not one either; it has its own in-process back end, `native-fold.md`.
- Building `transcript.fa` was already in process.

## 7. Scale and timing

Measured 2026-12-15 on an Apple M-series laptop (18 cores, 64 GB, macOS, arm64), release
build, Bowtie 1.3.1 and Jellyfish 2.3.1, files in the page cache. References from
`tools/gen_perf_ref.py`: the default one (`.perf`: 64,001 transcripts, 54.3 Mb of
transcriptome, 36 Mb genome) and `--genes 130000 --out .perf/big` (418,774 transcripts,
349.3 Mb of transcriptome: the scale of GENCODE's 385,659 transcripts; 231 Mb genome). Reads:
50,000 distinct 20-mers tiled over the transcripts of the 20 target genes, which is what a
20-gene smFISH design searches. Tool: `cargo run --release -p upl-index --example
upl-index-bench` (its header gives the commands); Bowtie wrote to `/dev/null`.

**Index build** (`reference build perf --index native|bowtie -t 8`; the native time includes
writing `transcript.fa` from the GTF, which ran first):

| Reference | | Native | Bowtie 1 (`bowtie-build --threads 8`) |
|---|---|---|---|
| 54.3 Mb transcriptome | time | 3.8 s | 25.9 s |
| | peak memory | 0.37 GB | 0.45 GB |
| | index size | 54 MB | 74 MB |
| 349.3 Mb transcriptome | time | 19.1 s | 138.6 s |
| | peak memory | 2.25 GB (6.4 bytes per base) | 1.36 GB |
| | index size | 348 MB (1.0 byte per base) | 430 MB |
| 231 Mb genome (`native:genome`) | time, peak, size | 10.0 s, 1.36 GB, 209 MB | not built |

**Search**, 50,000 20-mers, `-v 2`, both strands:

| Reference | Hits | Native, 1 thread | Native, 8 threads | Bowtie 1, 1 thread | Bowtie 1, 8 threads |
|---|---|---|---|---|---|
| 54.3 Mb | 10,059,505 | 8.9 s | 1.05 s | 20.5 s | 2.85 s |
| 349.3 Mb | 60,174,772 | 44.9 s | 6.4 s | not run | 19.5 s |

Peak memory of the native search on the large reference: 1.4 GB (the mapped index and 60
million hits in memory); Bowtie 3.0 GB. Opening the index: 1 to 2 ms.

**Equality at this scale** (sorted hit lists compared with `cmp`): on the 54.3 Mb
reference, 50,000 random 20-mers with `-v 2`: 73,540,685 hits, identical; the first 3,000
reads of the set above with `-v 2` and `-v 3`: 599,584 and 829,921 hits on the small
reference, 3,395,928 and 5,058,485 on the large one, identical each time; native results
with 1 and 8 threads identical.

**The whole run** (`uprobe-upl run -p .perf/big/smfish20.yaml -t 8 --timings`, 20 genes,
62,195 candidates, large reference):

| | `--backend external` | `--backend native` |
|---|---|---|
| wall time | 34.8 s | 12.5 s |
| step `target_mapped_genes` | 32.2 s (program 12.4 s, parsing its 60 million lines 15.1 s) | 11.8 s (search 6.5 s, no parsing) |
| peak memory | 6.1 GB | 3.9 GB |
| table | 672 probes | byte-identical |

**k-mer counts**, k = 18, canonical, the 49,963 windows of 38 nt of a 50 kb locus (the
Oligopaint measurement), genome FASTA scanned once:

| Genome | Native, 1 thread | Native, 8 threads | `jellyfish count --if` + `query`, 1 thread | 8 threads |
|---|---|---|---|---|
| 36 Mb | 0.37 s | 0.07 s | 2.5 + 0.25 s | 0.34 + 0.25 s |
| 231 Mb | 2.3 s | 0.35 s | 14.8 + 0.26 s | 2.3 + 0.23 s |

Counts of the 49,963 queries identical on both genomes, and with 1 and 8 threads.

**Extrapolation to the human references** (not measured: no human genome on this machine):

- Transcriptome (GENCODE v47, about 400 Mb): build about 25 s and 2.6 GB; index about
  0.4 GB. The synthetic large reference costs Bowtie 19.5 s for 50,000 reads at 8 threads,
  the real run 17.4 s for 46,298 (`real-genome.md`), so the workloads are close: expect the
  search near 6 s and the 20-gene run near 8 s instead of 18.9 s. The real machine is
  x86-64: the default Rust target has no POPCNT instruction, which the rank query uses
  three times per word; build with `RUSTFLAGS="-C target-cpu=x86-64-v2"` (or `native`)
  there. Its effect is not measured.
- Genome k-mer scan (3.1 Gb): linear in the file, so about 30 s on one thread and 5 s on
  eight with the file in the page cache; a cold read of 3.1 GB is added otherwise. The
  Oligopaint run spends most of its 73.8 s in `jellyfish count --if`.
- Genome FM-index: measured since, below.

**Genome index builds** (`upl-index-bench build FASTA OUT -p 8 [--memory B]`, by hand,
2026-12-16, Apple M-series laptop, 18 cores, 64 GB, shared: load average 15 to 30 from
other jobs; peak = `/usr/bin/time -l` peak memory footprint; `cmp` of the two files):

| Genome | Bases | In memory (libsais, 64-bit) | In parts, `--memory 8G` | Files |
|---|---|---|---|---|
| mouse GRCm39 (Ensembl primary assembly) | 2.65 G | 308 s wall, 296 + 70 s CPU, 27.0 GB | 149 s wall, 829 + 4 s CPU, 8.4 GB | identical (3.1 GB) |
| human hg38 (UCSC, with alternate contigs) | 3.05 G | 259 s wall, 298 + 27 s CPU, 31.0 GB | 192 s wall, 1,067 + 6 s CPU, 8.6 GB | identical (3.6 GB) |

The table uses decimal GB. The parts builds peaked at 7.8 GiB (mouse) and
8.0 GiB (hg38) in binary units, the units used by `--memory 8G`.

Mouse with `--memory 4G -p 4`: 314 s wall, 988 s CPU, 4.5 GB, identical (the budget is
met to about 5%; the fixed part, 0.6 n, is half of it there). In parts the work is about
3 times the CPU of libsais, spread over the threads: faster
than libsais (one thread) from about 4 threads, slower below (`reference build` defaults
to `-t 1`: give `-t`). On the cluster: `tools/real_genome_local.sbatch`.

**To check on the human genome** (the machine of `real-genome.md`; `tools/real_genome_parity.sbatch`
has the paths):

```
uprobe-upl reference build hg38 -g genomes.yaml --index native -t 8          # time, memory, size
uprobe-upl run -p smfish20.yaml -g genomes.yaml -o out-ext -t 8 --timings --backend external
uprobe-upl run -p smfish20.yaml -g genomes.yaml -o out-nat -t 8 --timings --backend native
cmp out-ext/smfish_stellaris_probes.tsv out-nat/smfish_stellaris_probes.tsv
uprobe-upl run -p oligopaint.yaml -g genomes.yaml -o op-ext -t 8 --timings --backend external
uprobe-upl run -p oligopaint.yaml -g genomes.yaml -o op-nat -t 8 --timings --backend native
cmp op-ext/oligopaint_probes.tsv op-nat/oligopaint_probes.tsv
# every hit, not only the table: reads.fa = the candidate 20-mers, one record each
cargo run --release -p upl-index --example upl-index-bench -- search \
    INDEXDIR/upl_transcript/STEM.fmi reads.fa -v 2 -p 8 --hits native.hits
bowtie -f -v 2 -a -p 8 --suppress 5,6,7 INDEXDIR/bowtie_transcript/STEM reads.fa bowtie.out
awk -F'\t' '{n=($5==""?0:split($5,a,","));print $1"\t"$2"\t"$3"\t"$4"\t"n}' bowtie.out | LC_ALL=C sort > bowtie.norm
LC_ALL=C sort native.hits | cmp - bowtie.norm
uprobe-upl reference build hg38 -g genomes.yaml --index native:genome -t 8   # 64-bit path, ~31 GB (in parts below the budget)
UPL_INDEX_CASES=300 cargo test -p upl-index --release                        # with the cluster's Bowtie 1.2.2, Jellyfish 2.2.10
```

The last line matters: the rules of section 2 were found on Bowtie 1.3.1 and Jellyfish
2.3.1, and the cluster has 1.2.2 and 2.2.10.

## 8. Limits

| | Limit |
|---|---|
| reference size | 4,294,967,294 bases outside gaps (32-bit samples and counters); 32-bit suffix array up to 2,147,483,645 bases, 64-bit above (built on the mouse and human genomes: section 7) |
| build memory | in memory 6 to 10 bytes per base; in parts about 0.6 n plus the round (`--memory`; peak within the budget on the two genomes of section 7) |
| records | 2^32 - 1 |
| read length | any; property-tested to 300, and Bowtie itself is reliable only to 1,024 |
| mismatches | 0 to 3, substitutions only |
| k | 1 to 63 |
| byte order | little-endian hosts |
| reference content | `#` or an inner `>` in a sequence line is refused at build |

## 8. Bowtie versions

Equality is defined against Bowtie 1.3.1. One difference with Bowtie 1.2.2 was found on
Sherlock (job 56015622): for a letter other than `A C G T N` in a *read* (`K`, `R`, ...),
1.2.2 reports hits as if the letter were a base (read `AANAAAAAAKAAAAAAAAAAA`, `-v 1`:
17 hits with one mismatch), while 1.3.1 and the native index count it as `N`, a mismatch.
The property test leaves such letters out of reads when the installed Bowtie is older
than 1.3. With `--backend external` the result for such reads therefore depends on the
installed Bowtie; with `--backend native` it does not.

Jellyfish: equality is defined against 2.3.1. With Jellyfish 2.2.10 and the default counter
width (job 56017965, a 2.6 kb reference, `-m 2`, not canonical): `GG` occurs 227 times
(counted independently position by position, and by 2.2.10 itself with `-c 16`), and
2.2.10 reports 99, that is 227 - 128, with one or two threads and with either hash size.
The fifteen other 2-mers, `CC` with 215 among them, are right. The cause inside Jellyfish
was not looked for, and whether longer k-mers are affected is not known. U-Probe and the
external back end call `jellyfish count` with the default width, so on such an
installation a count of 128 or more may come out too low; the native back end does not
depend on the installed version. The property test passes `-c 16` to a Jellyfish older
than 2.3.

A second difference with 2.2.10 (job 56020325, an 8 kb reference with odd bytes, `-m 2`,
`-c 16`): `TT` is counted 705 times by 2.2.10 (the same with 1, 2 and 4 threads) and 706
times by 2.3.1 and the scan. Counting position by position gives 705 when every byte other
than a base ends a window, and 706 when a carriage return next to a line feed is ignored
as section 5 states; so 2.2.10 appears to end a window at the carriage return of a
`\r\n` line ending (inferred from the counts, not from its source). On a FASTA file with
Windows line endings an old Jellyfish would then miss the k-mers that span two lines. The
property test skips references that contain a carriage return for a Jellyfish older than
2.3.
