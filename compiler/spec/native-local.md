# In-process local alignment (`upl-index::local`)

`mapped_genes(method: local)` and `mapped_sites` search with Bowtie 2 in local mode
(`bowtie2 --very-sensitive-local -k 100`, `align.md` 5). Bowtie 2's alignments are the
outcome of heuristics (seeds of 20 bases at an interval, re-seeding, extension limits, a
pseudo-random choice among seed hits), so no other program can give its output. The native
back end does not try to: it answers an exactly defined search with Bowtie 2's scoring,
exhaustive and deterministic, whose hits contain Bowtie 2's (section 4). This file defines
it, proves what it finds, and lists where it differs from Bowtie 2. Nothing of Bowtie 2's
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
record (FASTA order), forward strand first, reference end, read end. With a cap of `k` loci
(U-Probe: `k = 100`, as `-k 100`) the first `k` in this order are reported. The order and
the result do not depend on the thread count.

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

**Speed.** Each band is first scored without traceback (32-bit, row-wise with the gap in
the read added in a second pass; equal to the traced programme, unit test), and the loci are
taken lazily over all bands of the read at once: a band (or the part of one between loci) is
queued under its best score, re-scored only when a locus taken since overlaps it, and traced
when it comes first. The search stops at the cap, so a read of a repeat does not trace its
thousands of copies.

## 4. Differences from Bowtie 2

- **More hits.** Bowtie 2 gives up on reads and seeds (effort limits, `-D 20 -R 3`, random
  seed choice); the native search does not. Extra loci are mostly secondary copies of
  repeats and gapped or clipped alignments Bowtie 2 did not extend. Reads Bowtie 2 leaves
  unaligned are sometimes aligned.
- **One locus where Bowtie 2 reports several.** Bowtie 2 may report overlapping alignments
  of a read on the same strand (different clips or gap placements); here overlapping spans
  are one locus, the best.
- **The cap.** Both report 100 alignments per read; above that the two choices differ
  (Bowtie 2: random among those it found; here: the order of section 2).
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
| indexed search equals a scan of the text with the same seeds (three option sets: 16/13, 12/10, 20 without one-mismatch anchors); reads of at most 31 bases without `N` on gapless references equal whole-record Smith-Waterman with the greedy loci | `upl-index/tests/bowtie2.rs` | default 30 references: 4,500 searches |
| thread count does not change results; a cap of 1, 3, 10 keeps the first loci of the uncapped list (references with tandem and inverted repeats) | same | 4 references, 480 reads |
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
laptop shared with other jobs, load average 30 to 50; bowtie2 2.5.5 `-p 8`, native `-p 8`):

| Reference | Reads (30-120 nt) | Bowtie 2 | Native, cap 100 | Native, no cap | Bowtie 2 alignments found (uncapped) |
|---|---|---|---|---|---|
| human transcriptome GRCh38 (Ensembl 113 cDNA + ncRNA, 597 Mb) | 2,000 | 6.0 s | 2.2 s | 8.5 s, 675,778 loci | 40,119 of 40,119 (39,914 same score) |
| mouse genome GRCm39 (2.65 Gb) | 500 | 0.6 s | 11.3 s | 41 s, 3,023,151 loci | 13,377 of 13,377 (12,984 same score) |

Native index builds: transcriptome 38 s, 3.7 GB peak, 716 MB file; mouse genome 302 s
(64-bit suffix array path), 25.3 GB peak, 3.1 GB file. On the genome the time goes to reads
of repeats (127 of 500 have more than 100 loci): the search scores every band before it can
take the first locus. The cluster check: `tools/real_genome_local.sbatch`.
