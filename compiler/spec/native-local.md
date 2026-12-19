# In-process local alignment (`upl-index::local`)

`mapped_genes(method: local)` and `mapped_sites` search with Bowtie 2 in local mode
(`bowtie2 --very-sensitive-local -k 100`, `align.md` 5). Bowtie 2's alignments are the
outcome of heuristics (seeds of 20 bases at an interval, re-seeding, extension limits, a
pseudo-random choice among seed hits), so no other program can give its output. The native
back end does not try to: it answers an exactly defined search with Bowtie 2's scoring,
exhaustive and deterministic, whose hits contain Bowtie 2's (section 4). This file defines
it, proves what it finds, and lists where it differs from Bowtie 2. `search: budgeted`
(section 6) is an opt-in that bounds the work per read instead, as Bowtie 2 does: it is as
fast as Bowtie 2 or faster and gives up completeness, but stays deterministic and reports
real alignments only. Nothing of Bowtie 2's
source was read or translated; its behaviour was taken from its manual and from black-box
runs of bowtie2 2.5.5.

## 1. Scoring (as Bowtie 2 local mode, measured)

For a read of `L` bases (quality `~`, as U-Probe writes them):

| | Value | Checked on bowtie2 2.5.5 |
|---|---|---|
| match | +2 (`--ma 2`) | 30M: AS 60 |
| mismatch | -6 (`--mp 6,2` at quality 40) | |
| `N` in the read or the reference | -1 (`--np 1`) | 60M with one reference `N`: AS 117 |
| gap of `k` bases, in read or reference | -(5 + 3k) (`--rdg 5,3 --rfg 5,3`) | 30M2D30M: AS 109 |
| soft clip | 0 | 10S32M8S: AS 64 |
| minimum score `T(L)` | `floor(20 + 8 ln L)` (`--score-min G,20,8`; Bowtie 2 accepts the floor) | 26 nt: 46 accepted |
| `N` ceiling | `floor(0.15 L)` | 100 nt: 15 reference `N` accepted, 16 not |

An alignment is a local alignment of the read (any substring of it, the rest soft-clipped)
to a substring of one record on one strand (the read or its reverse complement against the
forward record), scored as above; reference positions in a gap of the index (a run of `N`
or another non-base letter, `native-index.md` 3) are `N`. It **qualifies** when its score
is at least `T(L)`; a read with more than `floor(0.15 L)` `N` has none.

## 2. Loci: the result of a search

Per read, strand and record, the **loci** are taken greedily: the best qualifying
alignment, then the best one whose reference span does not overlap a span taken, and so on
until none qualifies. "Best" is the highest score, then the smallest reference end, then the
smallest read end; within one end cell the path is fixed by a match column before a gap in
the read before a gap in the reference, a gap opened before one extended, and the shortest
alignment (no leading cells of score 0). The CIGAR is that path with the clips.

The search reports the loci of all strands and records in one order: score (high first),
record (FASTA order), forward strand first, reference end, read end. The order and the
result do not depend on the thread count.

**The cap.** With a cap of `k` loci (U-Probe: `k = 100`, as `-k 100`), let `n(m)` be the
number of seed occurrences the search with seeds of `m` bases locates for the read (both
strands searched; per window of `m` read bases without `N`, its occurrences in the text not
preceded by the read base before the window, section 3).

- When `n(s) <= 4k` (`s` the seed length of section 3), the first `k` loci of the search,
  in the order above, are reported.
- Else (a read of repeats) the read is first searched with longer seeds: for the budgets
  `b_i = 4k * 8^i`, `i = 0, 1, 2`, while `b_i < n(s)`, the seed length `m_i` is the shortest
  `m > s` with `n(m) <= b_i` (the read length when none). The searches with seeds of `m_i`
  bases (same scoring, bands of section 3 around their anchors, greedy loci and order;
  without the one-mismatch anchors) are run in turn, longest seed first; the first that
  finds at least `k` loci gives its first `k`. When none does, the first `k` of the full
  search are reported if `n(s) <= b_2 = 4k * 64` (25,600 for `k = 100`); above, the loci of
  the search with seeds of `m_2` bases (fewer than `k`).

The capped result is deterministic and independent of the thread count. Its loci are
qualifying alignments scored as above, each overlapped (same record and strand) by a locus of
the uncapped search with a score at least its own: the bands of a longer seed are bands of
the full search. A read that reports fewer than `k` loci reports every locus of the uncapped
search when `n(s) <= b_2`; above, only those the search with seeds of `m_2` bases reaches
(copies sharing an exact run of `m_2` bases with the read, and what their bands hold). The
last budget bounds the work of a read: the full search of a read of repeats below the cap
was most of the time of a capped search on a genome (a read with a 17-base run of `A`, or a
SINE, locates `10^5` to `10^6` seed occurrences for 4 to 33 loci), and the searches with
`m_2` reach nearly all of those loci (mouse genome, 5,000 reads of 30 to 120 bases, against
the rule without the last budget: 36 reads change, 6 of them from `k` loci to fewer; 543 of
134,472 loci are not reported; of the 123,649 Bowtie 2 alignments, 10 lose the native locus
that overlapped them with a score at least theirs and 95 gain one). The capped loci are not
always the `k` best of the uncapped search: certifying those
for a read of `10^5` copies means aligning every copy, which was 95% of the time of a capped
search on a genome. An exact top `k` with early stopping was tried first: every alignment of
score at least `S` holds an exact run that grows as `S` nears the perfect score (counting the
`N` of the read and the gaps of the reference it can meet), so seeds of that run find all of
them and the search can stop when `k` loci reach `S`. The `k`-th best score of a read of
repeats is too far below the perfect one (on the mouse genome, for half of the reads at the
cap about 30 or more below, where the run is about a fifth of the read), so those seeds still
occur `10^4` to `10^6` times; it saved 15% of the time.

The search looks for loci only in the bands of section 3; inside a band the alignment is
optimal (banded Smith-Waterman with affine gaps, Gotoh). Section 3 says which alignments
are therefore certain to be found.

## 3. Seeds, bands, and what is certain to be found

**Anchors.** An anchor is a diagonal (reference offset minus read offset) on which the
read and one fragment agree on an exact run of at least `s(L)` bases. They are found on the
FM-index: every window of `s` read bases without `N` is matched exactly; an occurrence
preceded by the read base before the window is skipped (the previous window covers it, on
the same diagonal), the others are located, and each diagonal is checked against the text
(2-bit packed in the index, format version 2) for a run of `s` in one fragment. Whole-read
placements with at most one mismatch (the end-to-end search of `native-index.md` 3) are
anchors too.

**Seed length.** Let `K0(L)` be the least length of the longest exact run of any
qualifying alignment without `N` of a read of `L` bases: an alignment of score `S >= T`
with `M` matched columns and `b` breaks (mismatches, gap opens) has its matches in at most
`b + 1` runs, so its longest run is at least `ceil(M / (b + 1))`; minimising over the
feasible `(M, b, mismatch count)` gives `K0` (`guaranteed_run`, checked against an
enumeration of every break pattern up to four breaks in the unit tests):

| L | 22-26 | 27-29 | 30-31 | 32-35 | 36-40 | 50 | 60 | 80-120 |
|---|---|---|---|---|---|---|---|---|
| K0 | 22-23 | 13 | 14 | 10 | 9 | 7 | 6 | 5 |

The seed length is `s(L) = K0(L)` when `13 <= K0(L) < 16`, else 16 (reads of fewer than
22 bases have no qualifying alignment).

**Bands.** An alignment of score `>= T` has at most `G(L) = max(0, floor((2L - T - 5) / 3))`
gap bases (each gap costs at least 5 + 3 per base, and the matches give at most 2L), so it
stays within `G` diagonals of any of its cells (30 nt: 2; 60 nt: 15; 120 nt: 59). Anchors
of one record and strand are merged into the bands `[d - G, d + G]` (touching bands merged);
each band is searched alone, over the reference it can reach.

**Guarantee.** A qualifying alignment that contains an exact run of `s(L)` read bases lies
in the band of that run's diagonal, so the search finds it or a better one overlapping its
span (below). Hence:

- reads of 22 to 31 bases: **every** qualifying alignment without `N` is found (its
  longest run is at least `K0(L) = s(L)`);
- all reads: every qualifying alignment with an exact run of 16 bases, or a whole-read
  placement with at most one mismatch, is found. Bowtie 2 in this mode (`-L 20 -N 0`, plus
  its end-to-end exact and one-mismatch pass) only reports alignments it reached from an
  exact 20-base seed or such a placement, so its alignments are within reach.

The greedy step keeps this: an alignment `a` in band `B` is either overlapped by a locus of
score at least its own taken in `B` before it, or is still available when the best remaining
score drops to its own, and then a locus of score at least `score(a)` is taken that overlaps
it or is `a` itself.

Exhaustive anchors for reads above 31 bases would need 5- to 10-base seeds (the table):
on a genome every 6-mer occurs about 10^6 times, so the search would be a full dynamic
programme over the genome per read. A BWT-SW style search (dynamic programming over the
suffix trie) has the same cost at these thresholds (`T` is about half the perfect score).
The 16-base floor is the price of a practical search; it is still below Bowtie 2's 20.

**Speed.** Each band is first bounded, then scored without traceback, and the loci are
taken lazily over all bands of the read at once: a band (or the part of one between loci) is
queued under the bound of its score, scored when it comes first, re-scored only when a locus
taken since overlaps it, and traced when it comes first with its score. The search stops at
the cap, so a read of a repeat does not trace its thousands of copies.

- *The bound* is the best chain of ungapped pieces on the band's diagonals, rows
  increasing, where a move to a diagonal 1, 2 or more away costs 8, 11 or 14 (the least gap
  of that shift) whatever the rows it skips. Every alignment of the band is such a chain, so
  its score is at most the bound. No cell depends on its left neighbour, so the rows run in
  8-bit lanes (16-bit above 120 bases). On the mouse genome it rejects 98% of the bands
  that hold no qualifying alignment, so only a fifth of the bands are scored.
- *The score* is computed in 16 bits row by row: the diagonal and the gap in the reference
  in a vectorized loop, the gap in the read from a running maximum (`e(t) = max over u < t
  of (H0(u) + 3u) - 3t - 5`, with `H0` the row before the gap in the read: equal to the
  usual recurrence, unit test).
- With several threads, reads are taken in decreasing order of their seed occurrences (in
  windows that do not overlap), so that a read of repeats does not end the run alone.
- An anchor whose read span lies inside one fragment needs no check of its run.
- *Locate* walks `LF` from each occurrence to a sampled suffix-array row (16 rows apart:
  about 8 steps, each a cache and TLB miss). A walk stops early on a row that is itself
  being located: its position plus the steps taken is the answer (after the first step any
  such row is found by a merge, the rows of one base before stepping to increasing rows;
  after later steps, rows of the windows of at least 32 occurrences). In a run of `A` of the
  text every occurrence of a window of `A` is one step from the next, so the run is walked
  once (a read with a 17-base run of `A` on the mouse genome: 1.2 million rows located, a
  quarter of them walked). The walks are interleaved 32 at a time and the memory of each
  next step is prefetched; the text the bands read is prefetched when the diagonals are
  known, and decoded 32 bases per word.
- The bound runs in whole lanes of 16 with the mismatch cost of each reference column taken
  from a table (no branch on `N` in the lanes), and the trace of a locus is computed only
  over the rows up to its last cell and the columns up to its end (the cells after it do not
  change it).
- With a cap, the seeds of `s` bases are counted first (windows of `s + 1` bases); the
  occurrences of every longer seed only for a read above `4k`.
- A locus is traced only over the diagonals within `floor((2e - S - 5) / 3)` of its end
  cell's diagonal (`e` its read end, `S` its score: an alignment ending there with score `S`
  has at most that many gap bases), in 16-bit lanes with the traceback bits written without
  branches; the fragment of a located occurrence is found by binary search; `K0(L)` is a
  table. These change no result (the loci of the 5,000 mouse reads and 2,000 transcriptome
  reads of section 6 are identical byte for byte) and save 10 to 40% of the CPU time.

Where the time goes (mouse genome, 500 reads of 30 to 120 bases, cap 100, one thread, 2.9 s):
the bound 47% (735,000 bands, 1 to 3 µs each: `L` rows of `2G + 1` cells, about one cycle per
cell), locate 12%, scoring 13%, tracing 10%, counting seed occurrences 5%, reading the text
4%. The search is exhaustive, so its work grows with the copies a read's seeds reach: 63%
of the bands come from reads whose copies are diverged repeats rejected by the bound, and a
read at the cap bounds every copy its seeds reach to pick the `k` best (37% of the bands
qualify, for 14,250 loci reported). Bowtie 2 bounds its work per read instead (`-D 20 -R 3`)
and spends about 0.8 ms of CPU per read here; the native search about 5 ms (4 ms after the
exact savings above); `search: budgeted` (section 6) about 0.7 ms.
## 4. Differences from Bowtie 2

- **More hits.** Bowtie 2 gives up on reads and seeds (effort limits, `-D 20 -R 3`, random
  seed choice); the native search does not. Extra loci are mostly secondary copies of
  repeats and gapped or clipped alignments Bowtie 2 did not extend. Reads Bowtie 2 leaves
  unaligned are sometimes aligned.
- **One locus where Bowtie 2 reports several.** Bowtie 2 may report overlapping alignments
  of a read on the same strand (different clips or gap placements); here overlapping spans
  are one locus, the best.
- **The cap.** Both report 100 alignments per read; above that the two choices differ
  (Bowtie 2: random among those it found; here: section 2, the best loci of the search
  with the longest seeds that finds 100). Bowtie 2's alignments are within reach of the
  uncapped search only; with the cap the native loci of a read of repeats are those of
  copies sharing long exact runs with it.
- **`N` ceiling.** Applied to the read's `N` only. Bowtie 2 also counts reference `N` (in
  a window around the alignment) and drops alignments over too many; the native search
  keeps them, scored -1 per `N` (an alignment over `k` reference `N` scores at most
  `2L - 3k`, so `k <= (2L - T) / 3`: 48 at 100 nt where Bowtie 2 allows 15).
- **`--gbar`** (no gap within 4 bases of a read end) is not applied: in local mode a clip
  always scores at least as well as such a gap, so no locus is affected.
- **Equal scores.** Where Bowtie 2 and the native search pick different alignments of equal
  score for one locus, spans and CIGARs differ.

## 5. Evidence

| What | Where | Size |
|---|---|---|
| minimum scores, `N` ceilings, `K0`, seed lengths, bands; the bound `K0` is exact (enumeration of break patterns) | `upl-index/src/local.rs` unit tests | |
| the banded programme equals full Smith-Waterman (Gotoh, written independently) | same | 400 random cases |
| the fast score equals the traced one | same | 3,000 random cases |
| clips, gaps and `N` score as Bowtie 2 (10S32M8S 64, 60M with an `N` 117, 30M2D30M 109) | same | |
| indexed search equals a scan of the text with the same seeds (three option sets: 16/13, 12/10, 20 without one-mismatch anchors; half the references with runs of `A` and `CA`, whose seeds locate by linked walks); reads of at most 31 bases without `N` on gapless references equal whole-record Smith-Waterman with the greedy loci | `upl-index/tests/bowtie2.rs` | default 30 references: 4,500 searches |
| thread count does not change results; a cap of 1, 3, 10 keeps the loci of its definition (section 2: the seed occurrences counted on the text, the searches with longer seeds run uncapped, the last budget) and each capped locus is overlapped by an uncapped one of at least its score (references with tandem and inverted repeats, runs of `A`, `N`, three strand options) | same | 4 references, 480 reads, 1,440 capped searches; 290 above the cap, 46 from a longer seed, 32 from the last one (seeds above the last budget) |
| the bound of a band is at least its score (8 and 16 bits, `N`, gaps, windows) | `upl-index/src/local.rs` unit tests | 6,000 random bands |
| every Bowtie 2 alignment (`--very-sensitive-local -k 100`, three strand options) is overlapped by a native locus on the same record and strand with a score at least its own; random references and reads with planted mismatches, indels, `N`, flanks that force clips | same | `UPL_INDEX_CASES=60` (release): 10,800 searches, 34,398 Bowtie 2 alignments, all found, 14,370 with the same score; 1,004 native loci overlap no Bowtie 2 alignment (668 reads); 368 reads Bowtie 2 leaves unaligned are aligned |
| the back end behind the `Searcher` trait: Bowtie 2's local alignments among the native ones on the off-target reference (reads below both caps) | `upl-align/tests/native.rs` | 1,502 queries, three strand options |
| the alignment suite with `--backend native` | `upl-exec/tests/align.rs` | 148 protocols: 128 exact; 20 search with local alignment and differ (list `LOCAL_DIFFERS`, table below); YAML mode with the `uprobe` profile the same 20 |

The 20 protocols of the suite that change with `--backend native` (cells of the columns
compared that differ from the golden tables of U-Probe 0.7.0, which ran bowtie2):

| Protocol | Cells differing | Columns | Why |
|---|---|---|---|
| bt2_both, bt2_sense, probe_bt2_antisense, two_attrs | 16-18 of 2,232-3,348 | genes, genes_off_targets | one more off-target gene (e.g. `PARA3`) on a few rows |
| copies_bt2 | 38 of 1,260 | genes, genes_off_targets | same |
| expr_bt2, expr_tx_bt2 | 37 of 2,448; 60 of 2,720 | genes, off targets, unexpressed, hit transcripts | same, and the detail columns that list them |
| long_bt2_both, long_bt2_sense | 70 of 2,096; 638 of 20,240 | genes, genes_off_targets | same |
| sites_30, sites_50, sites_probe, sites_mrna | 24-120 of 330-1,240 | sites, sites_num | one more site on some rows; sites listed in the native order (score, then record, strand, end) |
| otp_dense, otp_two_attrs | 1 of 288; 2 of 300 | sites | order of sites only |
| otp_default, otp_one_target, otp_range | 14-27 of 279-1,458 | sites, sites_num, off_target, target_ratio | more sites, so the derived columns |
| pipe_bt2 | 78 rows become 73 | (table) | more off-target hits: 2,232 candidates pass the filters instead of 2,279 |
| fold_double_hyb_rca | 1,023 of 2,328 | most | an off-target filter on the arm removes other candidates, so other probes are chosen |

At scale (`upl-index-bench sample` / `local --compare`, by hand, 2026-12-16, Apple M-series
laptop shared with other jobs, load average 11 to 40; bowtie2 2.5.5 `-p 8`, native `-p 8`;
the two native binaries run alternately, Bowtie 2 between them, wall time and user CPU).
Before: the parent commit; after: this one. Bowtie 2 indexes built from the same reference
(`upl-index-bench fasta`).

| Reference | Reads (30-120 nt) | Bowtie 2 | Native, cap 100, before | after | Native, no cap, before / after |
|---|---|---|---|---|---|
| human transcriptome GRCh38 (Ensembl 113 cDNA + ncRNA, 597 Mb) | 2,000 | 0.74-0.95 s (1.0-1.25 s CPU) | 0.64-0.78 s (4.8-4.9 s CPU) | 0.57-0.63 s (4.4-4.75 s CPU) | |
| mouse genome GRCm39 (2.65 Gb) | 500 | 0.47-0.52 s (0.35-0.39 s CPU + 0.33 s sys, mostly loading the index) | 1.43-1.99 s (5.7-6.1 s CPU) | 0.34-0.37 s (2.3-2.65 s CPU) | 20.6 s / 15.1 s (158 / 113 s CPU), 3,023,151 loci, identical |
| mouse genome GRCm39 | 5,000 | 0.94-1.03 s (4.15 s CPU) | 11.7 s (92 s CPU) | 2.96-3.21 s (23-25 s CPU) | |

Uncapped, every Bowtie 2 alignment is found (mouse: 13,377 of 13,377; transcriptome: 40,119
of 40,119). With the cap the results equal the parent's except the reads of section 2's last
budget: mouse 500 reads, 1 read (33 loci to 32); transcriptome, 1 read (20 to 17); mouse
5,000 reads, 36 reads (above). On the mouse genome the native search is faster in wall time
for a few hundred reads only because Bowtie 2 loads its index each run; in CPU it spends 5 to
7 times Bowtie 2's (section 3, where the time goes), so it is not faster than Bowtie 2 on a
genome at equal threads for larger read sets.

Native index builds: transcriptome 38 s, 3.7 GB peak, 716 MB file; mouse genome 302 s
(64-bit suffix array path), 25.3 GB peak, 3.1 GB file. The peak is the 64-bit suffix array
of libsais (8 bytes per base) beside the text (1 byte per base). With a memory budget
below that (`reference build --memory 8G`, or a machine with less than twice that memory)
the suffixes are sorted in parts instead (`native-index.md` section 3, *Construction*): the
same file, byte for byte, in 7.8 GB on the mouse genome and 8.0 GB on hg38 (section 7 of
`native-index.md`). The cluster check: `tools/real_genome_local.sbatch` (it also builds
the hg38 index in 8 GB and compares it).

### hg38 cluster results

Sherlock job 56136894, 2026-12-16, ran `tools/real_genome_local.sbatch` with
2,000 probes of 30–120 nt sampled from hg38 and eight threads. Peak memory is
maximum resident set size in decimal GB (multiply the logged KB by 1,024 and
divide by 10⁹). The log omitted user CPU time for Bowtie 2.

| Search | Wall (s) | User (s) | Peak (GB) |
|---|---:|---:|---:|
| Bowtie 2 2.5.4 `-p 8` | 3.85 | — | 3.81 |
| Native, cap 100 | 2.42 | 14.88 | 3.17 |
| Native budgeted, cap 100 | 0.86 | 2.92 | 2.47 |

The uncapped native run including comparison took 795.74 s wall and found all
49,997 Bowtie 2 alignments (0 missed). The budgeted comparison found 18,119
and missed 31,878. Budgeted search trades recall for speed and lacks the
exhaustive search guarantee (section 6).

The in-memory index build took 467.40 s wall and peaked at 30.00 GB
(29,297,264 KB). With `--memory 8G` it took 401.01 s wall and peaked at
7.74 GB (7,556,436 KB). The index sections were byte-identical.

The separate local-alignment tests against Bowtie 2 2.5.4 passed (3 passed,
0 failed, 43.66 s). The comparison line was:

```text
local search vs bowtie2 (100 references):   with the same score: 23238,   with the same span and score: 12837, bowtie2 alignments: 54147, bowtie2 alignments found: 54147, bowtie2 loci (overlapping alignments merged): 13611, native hits: 16076, native hits bowtie2 lacks: 1615, reads: 18000, reads bowtie2 leaves unaligned, native aligns: 605, reads with such hits: 1121
```

## 6. Budgeted search (`search: budgeted`)

`mapped_genes(method: local, search: budgeted)` and `mapped_sites(s, search: budgeted)`
(default `search: exhaustive`, the search of sections 2 and 3) run a search whose work per
read is bounded, as Bowtie 2's is. It is meant for screening many candidates on a genome,
where the exhaustive search spends 5 times Bowtie 2's CPU time; the checker notes every use
(`W0019`), and `search: budgeted` with `method: end_to_end` is `E0528` (that search is always
complete). Bowtie 2 (`--backend external`, or `auto` without a native index) runs the same
command either way. The YAML front end has no key for it (as for `cross_hybridization`'s
`search`): a YAML protocol always searches exhaustively. In Rust:
`LocalOptions { search: LocalSearch::BUDGETED, .. }`; the bench takes `--budgeted` or
`--budget PER_SEED,LONGEST,SAMPLED[,INTERVAL]`.

**Definition.** Scoring, the minimum score `T(L)`, the seed length `s(L)` and the loci and
their order are those of sections 1 to 3. For a read of `L` bases, on each strand searched:

1. *Seeds.* At every read offset `p` that is a multiple of `i = 4` (`BUDGET_INTERVAL`), the
   seed is the shortest window `[p, e)` of `s` to 32 bases (`BUDGET_LONGEST`) without `N`
   that occurs at most 128 times in the text (`BUDGET_PER_SEED`). Every occurrence of every
   seed is an anchor (an occurrence preceded by the `i` read bases before the window, when
   offset `p - i` has a seed, is skipped: that seed ends no later, so it covers the occurrence
   on the same diagonal). An offset whose window of `s` bases occurs more than 128 times is
   *frequent*; its longest window that does (at most 32 bases) is kept.
2. *Bands.* For each anchor (record, diagonal `d`), `u` is the best score of an ungapped
   local alignment of the read on `d`; the anchor's band is `[d - w, d + w]` with
   `w = max(0, floor((2L - max(u, T) - 5) / 3))`, the most gap bases of an alignment scoring
   at least `max(u, T)` (at most section 3's `G`). Touching bands of one record and strand are
   merged, keeping the highest `u`.
3. *Choice.* The bands are taken by `u`, highest first (then record, strand, diagonal). A
   band with `u >= T` is traced at once (its best alignment qualifies); one with `u < T` is
   bounded and, if the bound reaches `T`, scored. The choice stops when `k` bands qualify
   (the cap, 100 in U-Probe) or after 20 bands in a row that do not (`BUDGET_FAILURES`, the
   analogue of Bowtie 2's `-D`).
4. *Repeats.* When fewer than `k` bands qualified and the read has frequent offsets, up to
   200 occurrences (`BUDGET_SAMPLED`) of the frequent windows are added as anchors: longest
   window first, then forward strand, offset; per window its suffix-array rows in order,
   skipping those of its seed and those preceded by the read base before the window, at most
   800 rows examined in all. Step 3 runs again over all bands (bands already scored are not
   scored twice).
5. *Loci.* The greedy loci of section 2 over the bands that qualified, first `k` in the
   order of section 2.

**What it guarantees.**

- *Real alignments.* Every locus is a qualifying alignment (score at least `T(L)`, scored as
  in section 1, its CIGAR exact), and is overlapped on the same record and strand by a locus
  of the exhaustive search with a score at least its own: every anchor is an exact run of at
  least `s` bases, so an anchor of the exhaustive search, and each band lies within that
  anchor's exhaustive band.
- *Deterministic.* Every choice above is fixed by the read and the index (no random
  choice, no dependence on time or on other reads); the result does not depend on the thread
  count or on the other reads of the run.
- *Found.* Let `A` be a qualifying alignment that holds, on one diagonal `d`, an exact copy
  of a seed, and is either ungapped or scores at least `u(d)`, the best ungapped score on
  `d`. `A` lies in its anchor's band (`w(d)` bounds the gap bases of a score `>= u(d)`), and the search reports a
  locus overlapping `A` with a score at least `score(A)` whenever its band is scored, which
  is certain when the choice does not stop at the cap (fewer than `k` bands qualify) and
  `u(d) >= T`: those bands come first and each qualifies. So below the cap every ungapped
  qualifying alignment through a seed is found; in particular a read that matches the
  reference end to end, when its first `min(32, L)` bases occur at most 128 times. A gapped
  `A` with `u(d) < T` is found only if the choice has not stopped on 20 failures before its
  band. An alignment holds a seed when it holds an exact run covering `[p, e*(p))`, the
  seed at a multiple `p` of 4: an exact run of at least `m + 3` bases suffices when its
  windows of `m` bases (`s <= m <= 32`) occur at most 128 times.
- *Not guaranteed.* Alignments without such a run (diverged copies, reads of 22 to 31 bases
  whose qualifying alignments have runs of 13 to 18 bases, which the exhaustive search finds
  by section 3), copies of repeats beyond the 200 occurrences sampled, gapped alignments
  after 20 failed bands, and which `k` loci a read of more than `k` reports.

**Choice of the budgets** (mouse genome, 5,000 reads of 30 to 120 bases, cap 100, `-p 8`,
user CPU; recall: the Bowtie 2 alignments of the reads where Bowtie 2 reports fewer than
100, overlapped by a native locus). Seeds at every offset (`i = 1`): 3.7 s, 90.6%; `i = 2`:
3.2 s, 90.5%; `i = 3`: 2.9 s, 90.4%; `i = 4`: 2.7 s, 89.9% (per seed 64) or 90.3% (128, the
default) or 90.0% (256); `i = 6`: 2.5 s. 32 seed occurrences: 87.2%. Without the sampled
repeats, reads at the cap fall from 1,113 to about 710. The time hardly depends on the other
budgets: what is left is mostly locating the seeds, tracing the loci reported and the
planning of the seeds.

**Measurements** (2026-12-16, about 21:00 Pacific; Apple M-series laptop shared with other
jobs, load average 11 to 12; bowtie2 2.5.5 `--very-sensitive-local -k 100 -p 8`, native
`-p 8`, cap 100; the three run alternately, three rounds; wall time, user CPU, system CPU.
Both include loading the index):

| Reference, reads | Bowtie 2 | Native exhaustive | Native budgeted |
|---|---|---|---|
| mouse genome GRCm39, 5,000 reads | 1.05-1.10 s (3.99-4.20 s CPU + 0.43-0.53 s sys) | 2.61-2.77 s (19.9-21.1 s CPU) | 0.50-0.53 s (3.45-3.63 s CPU + 0.22-0.24 s sys) |
| human transcriptome, 2,000 reads | 0.82-0.84 s (1.10-1.13 s CPU) | 0.32 s (2.22-2.29 s CPU) | 0.12-0.13 s (0.72-0.78 s CPU) |
| mouse genome, 500 reads, no cap | | 11.9 s (86.6 s CPU) | 0.17 s (0.98 s CPU) |
| transcriptome, 2,000 reads, no cap | | 4.27 s (29.0 s CPU) | 0.21 s (1.45 s CPU) |

Recall (same runs; an alignment counts as found when a native locus of the same read, record
and strand overlaps it; all found ones also had a locus of at least their score but 2 to 75
of the mouse ones). "Below the cap": reads for which the reference reports fewer than 100,
where the cap does not choose among the alignments.

| | Mouse, 5,000 reads, cap 100 | Transcriptome, 2,000 reads, cap 100 |
|---|---|---|
| Bowtie 2 alignments below its cap, found by budgeted | 14,318 of 15,849 (90.3%) | 25,293 of 25,538 (99.0%) |
| the same, found by exhaustive | 14,481 (91.4%) | 25,391 (99.4%) |
| all Bowtie 2 alignments, found by budgeted / exhaustive | 54,221 / 51,290 of 123,649 (43.9% / 41.5%) | 33,875 / 33,875 of 41,738 (81.2%) |
| exhaustive loci below the cap found by budgeted | 12,843 of 15,729 (81.7%) | 25,246 of 25,552 (98.8%) |
| reads with as many loci as exhaustive (min with 100) | 4,613 of 5,000 | 1,942 of 2,000 |
| reads at 100 loci: exhaustive, budgeted | 1,182, 1,113 | 179, 163 |
| reads Bowtie 2 aligns without a budgeted locus | 0 | 0 |

Without the cap (budgeted then stops on 20 failed bands only): mouse 500 reads, 8,562 of
Bowtie 2's 13,377 alignments found (64.0%; below Bowtie 2's cap 1,313 of 1,377, 95.4%;
exhaustive: all); transcriptome, 38,724 of 41,738 (92.8%; exhaustive: all). Above the cap the
fraction of all Bowtie 2 alignments mostly measures which 100 of a repeat's copies each
search picks, for both native searches.

Evidence: `upl-index/tests/budgeted.rs` (4 random references with a unit copied 150 to 400
times with changes, 150 reads each, three strand options, no cap and caps 100 and 3): the same
loci with 1, 3 and 8 threads; every locus rescored from its CIGAR on the reference equals its
score and reaches `T(L)`; every locus overlaps an exhaustive locus of at least its score; the
134 exact end-to-end matches whose first 32 bases occur at most 128 times are all found;
7,339 of 7,642 exhaustive loci (no cap) overlapped; 106 capped searches.
`upl-check/tests/negative.rs`: `E0528`, `W0019`.
