# `W0610` on a real transcriptome: what a 14-nt threshold means on hg38

`W0610` (`encoding.md` 7, `upl.md` 21.5) warns when an auxiliary sequence shares an exact
run of 14 nt or more with a transcript of the reference, in either orientation. On the
human reference 27 of 30 generated 20-nt readouts trigger it. This note measures how long a
run a sequence shares with the human transcriptome by chance, and proposes a rule. Measured
2026-12-21 with the compiler as it then was (a fixed 14 nt); the rule was implemented on
2026-12-22 (`encoding.md` 7, `upl.md` D96 and D97; "Implemented" below). Nothing here was
tested in a lab.

## What was measured

- Reference: GRCh38 primary assembly with the Ensembl 113 GTF, as `uprobe-upl genome add`
  registers it; its transcriptome is the `transcript.fa` the compiler writes next to the
  reference files (387,944 records, 564,119,462 bases).
- `measure.py` (numpy, no code shared with the compiler): per query, the longest exact run
  shared with any record, the query as written or its reverse complement.
  `summarise.py` makes `summary.tsv` from its two outputs.
- Queries: 1,000 random 20-mers and 1,000 random 30-mers (uniform bases, kept when GC is
  40-60 %, seed 610), and the 116 sequences of 14 nt or more in
  `stdlib/encoding/components.tsv` (96 readout probes, 10 HCR initiators, 10 HCR
  hairpins). Four more rows (`extra`) are the sequences of an earlier run of the compiler
  on this reference, kept as a check: the script gives the longest runs the compiler
  reported (16, 16, 15 and 30 nt).
- Files: `longest_run.tsv` (one row per query), `distinct_kmers.tsv` (distinct k-mers of
  the transcriptome over both strands, k = 14..20), `summary.tsv`.

```
measure.py --transcripts transcript.fa --components ../../../stdlib/encoding/components.tsv --out .
summarise.py .
```

## Result

Fraction of the sequences that a threshold of k nt would warn (longest shared run >= k):

| Set | n | mean / max longest | >=14 | >=15 | >=16 | >=17 | >=18 | >=19 | >=20 |
|---|---|---|---|---|---|---|---|---|---|
| random 20-mers, observed | 1,000 | 14.5 / 19 | 0.833 | 0.487 | 0.173 | 0.052 | 0.010 | 0.004 | 0.000 |
| random 20-mers, chance (uniform) | | 16.0 | 1.000 | 0.998 | 0.731 | 0.231 | 0.048 | 0.008 | 0.001 |
| random 20-mers, chance (occupancy) | | | 0.990 | 0.755 | 0.293 | 0.072 | 0.014 | 0.002 | 0.000 |
| random 30-mers, observed | 1,000 | 15.4 / 19 | 0.978 | 0.784 | 0.401 | 0.142 | 0.038 | 0.010 | 0.000 |
| random 30-mers, chance (uniform) | | 16.8 | 1.000 | 1.000 | 0.981 | 0.601 | 0.192 | 0.048 | 0.011 |
| random 30-mers, chance (occupancy) | | | 1.000 | 0.976 | 0.646 | 0.229 | 0.060 | 0.014 | 0.003 |
| stdlib readouts, 15 nt (seqFISH+) | 64 | 13 / 15 | 0.250 | 0.047 | 0 | 0 | 0 | 0 | 0 |
| stdlib readouts, 20 nt (MERFISH 2016) | 16 | 16 / 17 | 1.000 | 0.938 | 0.562 | 0.125 | 0 | 0 | 0 |
| stdlib readouts, 30 nt (MERFISH 2015) | 16 | 14 / 17 | 0.875 | 0.375 | 0.125 | 0.062 | 0 | 0 | 0 |
| stdlib HCR initiators, 18 nt | 10 | 15 / 17 | 1.000 | 0.600 | 0.200 | 0.100 | 0 | 0 | 0 |
| stdlib HCR hairpins, 72 nt | 10 | 17 / 20 | 1.000 | 1.000 | 0.800 | 0.700 | 0.200 | 0.100 | 0.100 |
| all stdlib sequences | 116 | | 0.569 | 0.345 | 0.181 | 0.095 | 0.017 | 0.009 | 0.009 |

(Standard-library rows: median in place of the mean. Longest runs below 12 nt were not
resolved.)

The two chance rows are for a random sequence of length L against N = 564,119,462 bases
read on both strands:

- **uniform**: every position an independent uniform base. Expected number of shared
  k-runs `E = (L - k + 1) * 2N / 4^k`, `P(longest >= k) = 1 - exp(-E)`. Expected longest
  run 16.0 nt (L = 20) and 16.8 nt (L = 30).
- **occupancy**: the measured fraction `f` of all 4^k k-mers that occur in the
  transcriptome (0.485 at k = 14, 0.209 at 15, 0.067 at 16, 0.018 at 17, 0.0048 at 18,
  0.0012 at 19, 0.0003 at 20), `P = 1 - (1 - f)^(L - k + 1)`.

What it shows:

1. At 14 nt the warning is the expected state on this reference: 83 % of random 20-mers,
   98 % of random 30-mers, 57 % of the published sequences. Half of all possible 14-mers
   occur in the transcriptome.
2. The observed runs are shorter than the uniform model says (mean 14.5 against 16.0),
   because the transcriptome repeats itself: 337 million distinct 20-mers over both
   strands for 1,128 million positions. The uniform model on the total size is therefore
   a safe upper bound; the occupancy model is close (within a factor 1.5 from 16 nt up).
3. The length of the sequence matters as much as the threshold: at 17 nt, 5 % of random
   20-mers and 14 % of random 30-mers.
4. Published sequences are not better than random at 14 to 17 nt, and none of the 96
   readouts and 10 initiators reaches 18 nt. The longest run of all is 20 nt, in a 72-nt
   hairpin (B5 H1).

## Proposal (implemented 2026-12-22)

Candidates:

| Rule | For | Against |
|---|---|---|
| A higher fixed threshold (17 or 18 nt) | one number; small change | wrong at both ends: on a 100-kb reference a 14-nt run is far above chance (E = 0.005) and would no longer be reported; on a genome-size reference 18 nt is chance again; ignores the length of the sequence (item 3) |
| **Threshold from the size of the reference and the length of the sequence** | the warning means the same on every reference: "more than a random sequence of this length would share"; a redesign can remove it; small fixtures keep 14 nt | two inputs instead of one; the number in the message changes from run to run |
| Always report the longest run, warn only above the chance expectation | nothing is hidden | as a line per sequence it is the noise the warning has now (16 lines for a 16-bit design); useful as one summary line and in `summary.json` |
| A thermodynamic criterion (the run, or the best local duplex, bound above some fraction at the hybridisation conditions) | the question that matters: a 14-nt AT-rich run does not hold at 37 C in formamide, a 17-nt GC-rich run does | needs the conditions of the step the sequence is used in (a design-level oligo has none stated); exact runs are the wrong search for it (mismatched duplexes bind too), so it is the indexed off-target search of `thermo.md` 12 applied to auxiliary sequences: a new feature, not a threshold. Not measured here |

**Recommended rule.** For a sequence of length L and a transcriptome of N bases:

```
k(L, N) = the smallest k >= 14 with (L - k + 1) * 2N / 4^k <= 0.05, at most L
```

`W0610` fires when the longest shared run is at least `k(L, N)`; the message states the
run, the threshold and that it depends on the reference size. One line per run, and an
entry per sequence in `summary.json`, give the longest run of every checked sequence
whether or not it warns (the third candidate, without its noise).

| N | L = 20 | L = 30 | L = 72 |
|---|---|---|---|
| 100 kb (test fixtures) | 14 | 14 | 14 |
| 1 Mb | 15 | 15 | 16 |
| 4.6 Mb | 16 | 16 | 17 |
| 35 Mb | 17 | 18 | 19 |
| 564 Mb (this reference) | 18 | 19 | 21 |

On this reference that warns 1.0 % of the random 20-mers and 1.0 % of the random 30-mers
(the bound is 5 %; the difference is item 2), none of the standard-library sequences of 18
nt or more (the 20- and 30-nt readouts, the initiators, the hairpins),
and still the 30-nt poly(T) anchor (30 nt shared) and any sequence copied from a
transcript. "At most L" matters for the 15-nt seqFISH+ readouts: no k up to 15 meets the
level there (`2N / 4^15` = 1.05), so their threshold is the whole sequence, and the 3 of
the 64 that occur whole in a transcript (R76, R163, R331 in `longest_run.tsv`) are still
reported: 3 of the 116 sequences, where 14 nt reported 66. (An earlier version of this
paragraph said none of the 116.) 14 nt stays the threshold while
`N <= 0.05 * 4^14 / (2 * (L - 13))`: 958 kb for a 20-mer, 394 kb for a 30-mer, 113 kb for
a 72-nt hairpin.

### Implemented

`upl_exec::reference_check::threshold` is `k(L, N)` with the level as the constant
`CHANCE_LEVEL` = 0.05, not a protocol setting; `N` is the sum of the lengths of the
transcripts the check reads (564,119,462 on this reference, the number above). `W0610`,
the hit counts of `accept reference_hits` and `W0611` use it. Each check prints one line
and writes `reference_check` in `summary.json`: for every checked sequence the longest
run, where it is, the threshold and `N`. Checked on this reference with the compiler:

- the 116 standard-library sequences as design-level oligos: thresholds 15 (15 nt), 18
  (18 and 20 nt), 19 (30 nt) and 21 (72 nt); the longest runs are those of
  `longest_run.tsv`; reported: the three 15-nt readouts above, nothing else;
- `examples/merfish.upl`: no warning, largest run 16 nt (RS0015);
  `examples/seqfish_plus_codebook.upl`: no warning, largest run 14 nt;
- `examples/accepted_hits.upl`: the poly(T) anchor shares 19 nt or more with 7,865
  transcripts (30 nt at most) and is accepted; the 36-nt amplifier strand shares 15 nt at
  most, under its threshold of 20 nt, so its `accept reference_hits` was `W0611` and the
  example no longer carries it.
- the test references of the repository have 390 to 23,551 transcript bases: 14 nt for
  every sequence up to 297 nt, so nothing changes there.

The points that were open when this note was written, and how they were settled:

- **The level 0.05 is a choice the data do not make.** 0.3 gives 17 nt for a 20-mer here
  (5 % of random 20-mers warned, 2 of the 16 20-nt readouts), 0.05 gives 18 (1 %, none of
  them), 0.01 gives 19. Settled: 0.05, as a named constant.
- **It changes more than the warning.** `W0611` (an acceptance that accepts nothing) and
  the transcript counts of `accept reference_hits` in `summary.json` are defined by the
  same threshold; a clause that was needed at 14 nt becomes "unnecessary" for most
  sequences on a large reference. Settled: one threshold for all three; the line of
  `W0611` gives the run that fell short and the threshold.
- **"Exactly as before on the fixtures"** holds: the largest test reference has 23,551
  transcript bases, far below the 113 kb at which a 72-nt hairpin leaves 14 nt.
- A 16- or 17-nt exact run with an abundant transcript goes unwarned on a large
  reference. That is the honest consequence of "chance level", and the reason the longest
  run is always recorded; whether such a run matters is the thermodynamic question,
  which this rule does not answer.
