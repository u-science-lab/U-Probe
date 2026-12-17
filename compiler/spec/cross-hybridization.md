# In-process `cross_hybridization` search (`upl-align::xhyb`)

U-Probe 0.7.0 finds cross-hybridisation in a probe set with `blastn -task blastn-short` of
the listed sequences against themselves (`align.md` 7). The compiler does the same under
every `--backend` (`native`, the default, `auto` and `external`). A step that says
`search: exhaustive` opts into an answer in process, without BLAST: an exhaustive and
deterministic search with blastn-short's scores.

```
cross_hybridization(oligos: [probe], search: exhaustive)   # default: search: seeded
```

It is not the default because its results differ: the 80 %/10 filter of the step was
calibrated to the alignments blastn's seeded search reports, and the exhaustive search flags
some twelve times as many pairs with it (section 6). A thermodynamic criterion is to replace
the filter; until then blastn stays the reference.

The search is not an imitation of BLAST: it has no word seeds, no X-drop and no e-value
statistics. It finds every alignment of a class defined below, which contains every HSP
BLAST can report; so every conflict blastn finds is found (tested against BLAST+ 2.17.0,
section 6), and more: the alignments BLAST's seeds and X-drop happen to miss. The tables of
protocols with `cross_hybridization(search: exhaustive)` therefore differ from those of
0.7.0 (section 7). Every other search keeps its rules (`align.md` 5, `native-index.md`).

## 1. What the HSPs decide

`upl-exec::optimise` (`Programs::cross_hybridization`) keeps an HSP of sequences `a`, `b` when

1. it pairs them on opposite strands;
2. its identity as BLAST prints it (`pident`, three decimals) is at least `identity`
   (default 80 %);
3. its length in columns, gap columns included, is at least `min_length` (default 10);
4. it covers at least `coverage` of `a` or of `b` (default 0 %).

A kept HSP is a conflict between every pair of units holding `a` and `b`, unless both of its
ends lie inside an allowed pair of parts (`allow:`), or it joins a sequence with itself in one
oligo. Conditions 4 and the `allow` exemption depend only on the HSP's span (its ranges on
`a` and `b`), and both are monotone: an HSP over a larger span is never less of a conflict.
So what the decision needs from the search is, for every pair of sequences, the **largest
spans** of alignments passing 1-3. Neither the score nor the e-value of an HSP is read.

Hence the best alignment of a pair does not suffice: it may fail the identity (a long
alignment at 75 %) while a shorter one elsewhere passes, or lie inside an allowed pair while
another does not. Waterman-Eggert suboptimal alignments do not suffice either: BLAST's
X-drop extension crosses valleys and reports alignments that are not locally optimal
(`MMMMM XX MMMMMMM` as one HSP of 12/14 although `MMMMMMM` alone scores more), and such an
HSP may be the only one of the pair that is long enough. The class must contain every
alignment an extension can give.

## 2. The class: extension-maximal alignments

Scores are blastn-short's (`blastn -task blastn-short`, BLAST+ 2.17.0; checked on 646,291 HSPs:
`score = identical - 3 mismatches - 5 gap openings - 2 gap columns`): an identical column
scores 1, a mismatch -3, a gap of `k` columns -(5 + 2k). A column with a letter other than
`ACGT` scores -1 here (BLAST: `N` -2, the two-fold codes -1, never more); it is identical when
the letters are equal, as BLAST counts `N`/`N`.

An alignment of `a` with the reverse complement of `b` belongs to the class when

- it begins and ends with an identical `ACGT` column, and
- some point of it (the **anchor**) splits it into two non-empty halves such that each half,
  read from the anchor outward, ends at a running score strictly higher than at every earlier
  point, the anchor (0) included. Equivalently: read from its outer end inward, the running
  score of each half is positive at every point (a gap's opening charged at its first column
  in that direction).

**Every HSP BLAST reports is in the class.** BLAST's gapped extension starts at a point of the
alignment and extends to each side by dynamic programming, keeping on each side the endpoint
of highest score: every point the traceback passes on that side was reached earlier and
scored less, and of equal maxima BLAST keeps the nearer one (checked: `MMMMMM XX MMMMM` is
reported as two HSPs, not as one of equal score). The halves of the reported alignment are
those two extensions. Whatever the seed, the X-drop or the e-value, a reported HSP is the
result of such an extension, and its ends are identical columns (all 646,291 HSPs of the
check above begin and end with one). What is not assumed: where BLAST starts its
extensions, how far X-drop lets them run, which seeds it finds.

**What the class adds.** Any alignment an extension to the maximum could give from any point
inside it: BLAST starts only at its seeds and gives up at X-drop. Examples (tests in
`xhyb.rs`): `MMMMMM XX MMMMM` (11 of 13 identical) is in the class with the anchor between
the two mismatches (halves 3 and 2), while BLAST, starting from a seed in either run, stops
before the mismatches. `MMM XXX MMMMMMMMM` (12 of 15) is not: no point splits it into two
halves that rise to their ends.

**Score.** Each non-empty half scores at least 1, so every alignment of the class scores at
least 2. No other score threshold is applied (section 3).

## 3. The e-value cutoff

`-evalue 1000000` keeps an HSP of raw score `S` when `E = K m' n' exp(-lambda S) <= 10^6`,
`m'` the effective length of the query and `n'` that of the search space. Fitted from the
output (bit score `(lambda S - ln K) / ln 2` and e-value against `S`): `lambda = 1.372`,
`K = 0.716` for reward 1, penalty -3, gap 5/2, and with `-subject` holding the whole set the
search space grows with the total length of the set (200 oligos of about 12 kb: `m' n'`
about 10^5). The cutoff is

    S_E = ln(K m' n' / 10^6) / lambda.

`S_E <= 1` while `m' n' <= 10^6 exp(lambda) / K = 5.5 * 10^6`, e.g. 1,000 oligos of 40 nt
(`n'` under 40 kb, `m'` under 40): the cutoff asks for **any positive score**. It reaches 2 at
`m' n'` = 2.2 * 10^7 (some 5,000 oligos of 60-80 nt), 3 at 8.6 * 10^7 and 4 at 3.4 * 10^8. In
the 646,291 HSPs of section 2 the largest e-value is 2,898 and the smallest score 4: below
some 10^4 oligos BLAST's word of 4 identical columns asks more than its e-value. The native
search applies no cutoff: every alignment of the class scores at least 2, and keeping
alignments of lower score than BLAST would can only add conflicts, never lose one.

## 4. The search

For every pair `i <= j` of the distinct sequences (`i = j` included: a sequence with its own
reverse complement), `xhyb::spans(a, rc(b))`:

1. **Left halves.** A dynamic programme over the cells of the `(|a|+1) x (|b|+1)` matrix
   keeps, per cell and gap state (arrived by a diagonal column, a gap in `b`, a gap in `a`),
   every path that begins with an identical column at any cell and whose running score is
   positive at every cell after its start: (start cell, identical columns, columns, score).
2. **Right halves.** The same on the reversed sequences: paths read from their end.
3. **Join.** At every cell, every left half arriving with every right half leaving: the
   alignment passes when `columns >= min_length` and
   `10^6 * identical - (floor(10^4 identity) - 5) * columns >= 0` (identity printed to three
   decimals at least `identity`: lenient by at most 10^-4 percent; the optimiser then applies
   its own filter to the printed value). One identical column alone is a left half of one
   column.
4. **Largest spans.** Of the passing alignments, the spans no other contains, each with the
   identity and length of one alignment over it (the most identical). They are written as
   opposite-strand HSPs of query `i`, subject `j` (`sstart > send`), which the optimiser reads
   as it reads BLAST's (one orientation per pair: the optimiser's conflicts and exemptions are
   symmetric).

Pruning, each exact for the largest spans:

- a half is dropped when another half arriving at the same cell in the same gap state bounds
  it from every side: start no later on both sequences, at least as many columns, at least
  the score, at least the identity margin `10^6 identical - threshold * columns`. Whatever
  follows the dropped half follows the other too, passes when it passes (identity, length,
  positive running score) and spans at least as much;
- a half is dropped when it could not reach the identity even if every column that can still
  follow were identical.

Nothing else is pruned: there is no k-mer prefilter (a qualifying alignment need not share a
word of more than 4 identical columns with anything, and nearly every pair of oligos shares
one) and no band.

Pairs are spread over the run's threads (`--threads`) by rows; the result is sorted by pair
and span, so it does not depend on the thread count. Cost: two passes over `|a| x |b|` cells
per pair, a few nanoseconds per empty cell; all pairs `O(N^2 L^2)`.

## 5. The `search` argument, back ends and lock file

`search` is an enumeration, `seeded` (the default) or `exhaustive`. `seeded` is
blastn-short as in U-Probe 0.7.0 (a seeded heuristic), so it runs blastn; the value names
the kind of search, not the program (`upl.md` D14). The back end does not change it:

| `--backend` | `search: seeded` (default) | `search: exhaustive` |
|---|---|---|
| `native` (default) | blastn, as 0.7.0 (`align.md` 7), with the note `W0751` | in process, no note |
| `auto` | blastn, with `W0751` | in process |
| `external` | blastn, no note | in process |

`W0751` says the step runs on blastn although an in-process back end was asked, and why (the
filter is calibrated to blastn; the exhaustive search finds more conflicts). Without blastn
the error `E0750` names `search: exhaustive` as the in-process alternative and says its
results differ. A step with `search: exhaustive` needs no program.

The lock file records the search that ran: the `cross_hybridization` entry has
`"search": "seeded"` with `program: "blastn"`, or `"search": "exhaustive"` with
`{"program": "upl-align", "version": "<crate version> (exhaustive blastn-short scoring)",
"parameters": "exhaustive: ...", "index": null}`. A lock file written with one search does not
verify a run with the other (`E0761`, `lock.md`). The time is counted in `summary.json`
`external_programs` as for the other in-process back ends. The YAML front end has no key for
the argument: YAML protocols run on blastn.

## 6. Evidence

- `upl-align` `xhyb::tests::the_programme_finds_what_enumeration_finds`: on 400 random pairs
  of 2-5 nt over the alphabets `AC`, `ACG`, `ACGT`, `ACN`, with identities 50-100 % and
  minimum lengths 1-5, the largest spans equal those of a brute force that enumerates every
  path between every pair of substrings and every anchor and checks section 2 literally
  (halves scored from the anchor outward, a gap's opening at its column nearest the anchor).
- `upl-align/tests/xhyb.rs` against `blastn` 2.17.0 (skipped, with a message, without it): sets
  of 90 oligos of 20-120 nt (random; pieces of the complement of earlier oligos with
  substitutions and indels; homopolymer and dinucleotide runs; `N`; hairpins), four filters
  (80 %/10, 100 %/6, 90 %/12, 70 %/8). Every opposite-strand HSP of BLAST that passes the
  filter lies within a span the native search reports for the same pair. Three sets:
  18,222 such HSPs over 5,412 (pair, filter) cases, all covered; the native search finds
  11,328. By filter, per set of 4,095 pairs:

  | filter | blastn pairs | native pairs |
  |---|---|---|
  | 80 %, 10 | 66-116 | 640-954 |
  | 100 %, 6 | 1,253-1,601 | 1,264-1,608 |
  | 90 %, 12 | 21-35 | 38-75 |
  | 70 %, 8 | 211-354 | 1,320-1,805 |

  The extras are alignments BLAST does not reach: it extends only from words of 4 identical
  columns and stops at the highest score from that word, so of `MMMMMM XX MMMMM` it reports
  the two runs, each too short for `min_length`. At 100 % identity there are almost none.
- `UPL_XHYB_SETS=N` compares more sets.

Speed (Apple M-series, 18 cores, release build; random oligos, default filter;
`cargo test --release -p upl-align --test xhyb -- --ignored --nocapture speed`, with
`UPL_XHYB_LONG=1` for 80-120 nt). blastn (`-subject`, one thread) for comparison:

| oligos | native, 18 threads | native, 1 thread | blastn |
|---|---|---|---|
| 200 of 20-60 nt | 0.04 s | 0.9 s | 4.3 s |
| 1,000 of 20-60 nt | 1.7 s | 15.4 s | 109 s |
| 5,000 of 20-60 nt | 51 s | | not run (about 45 min by the quadratic growth) |
| 200 of 80-120 nt | 0.7 s | | |
| 1,000 of 80-120 nt | 19.5 s | | |

The cost grows with the number of pairs times the product of the lengths: double the
length, four times the time.

**How many more conflicts.** With the default filter the native search finds a qualifying
alignment in 6.6 % of the pairs of random 20-60-mers (blastn: 0.5 %) and in 54 % of the pairs
of random 80-120-mers (blastn: 4.7 %), some twelve times as many: alignments near the filter's limits,
of the kind of `MMMMMM XX MMMMM` (section 2). With the default filter the optimiser therefore
removes much more, the more so the longer the oligos; `identity: 90 %` or more, or a larger
`min_length`, brings the numbers close to blastn's (90 %/12: about twice; 100 %/6: almost
none more, table above).

## 7. Protocol tables

`tests/align.rs` runs the 148 protocols of the alignment suite with each back end; with the
default `search: seeded` the tables of the protocols with the step are the same under
`external` and `native` (the native suite differs only where local alignment is searched,
`native-local.md`). `cross_hybridization_protocols_with_the_exhaustive_search` runs the 20
protocols with the step again with `--backend external`, each step given `search: exhaustive`: 11 differ, all through
`cross_hybridization`; the test requires of them that the same units enter the step, that at
least blastn's conflicts are found and that the optimised and unoptimised plans agree. 9 are
unchanged (`opt_all_isoforms`,
`opt_fixture`, `opt_larger_region`, `opt_no_homogeneity`, `xhyb_coverage_60`,
`xhyb_empty_section`, `xhyb_identity_100`, `xhyb_min_len_6`, `xhyb_padlock`). The 11:

| protocol | conflicts (blastn) | units kept of input (blastn) | rows (U-Probe) |
|---|---|---|---|
| `iso_with_xhyb` | 239 (28) | 43 of 107 (86) | 24 (24) |
| `opt_short_windows` | 2 (0) | 8 of 10 (10) | 3 (3) |
| `step_cross_hyb` | 64 (3) | 34 of 58 (56) | 34 (56) |
| `xhyb_hcr_allowed_pool` | 708 (703) | 1 of 38 (1) | 1 (1) |
| `xhyb_hcr_allowed_unit` | 545 (543) | 6 of 38 (6) | 6 (6) |
| `xhyb_hcr_parts` | 70 (12) | 18 of 38 (28) | 18 (28) |
| `xhyb_hcr_whole` | 1,451 (1,432) | 1 of 54 (1) | 1 (1) |
| `xhyb_larger_region` | 158 (18) | 38 of 84 (69) | 38 (69) |
| `xhyb_no_overlap_step` | 11,542 (2,690) | 222 of 663 (442) | 222 (442) |
| `xhyb_opposite` | 72 (17) | 31 of 59 (44) | 31 (44) |
| `xhyb_panel_sorted` | 557 (41) | 54 of 164 (133) | 29 (30) |

In 3 of them (`xhyb_hcr_*` but `parts`) only the report differs (conflicts,
`allowed_interaction_count`); in `iso_with_xhyb` and `opt_short_windows` the same number of
rows, other units.
