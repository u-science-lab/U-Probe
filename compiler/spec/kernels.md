# Native sequence kernels (`upl-seq`)

The measurements of `upl.md` section 9 that need neither reference data nor an external program
are pure functions of the crate `compiler/crates/upl-seq`. Each one reproduces U-Probe 0.7.0;
where this document says "0.7.0" it means the Python code under `uprobe/core` at the given
file and line. Where the UPL specification and 0.7.0 differ, the kernel follows the numbers of
0.7.0 and the difference is listed in section 6.

Kernels take bytes (`&[u8]`) and are defined on any text, as the Python functions are. A UPL
sequence (`Seq`: upper-case `ACGTRYSWKMBDHVN`, possibly empty) is one such text; lower case and
`U` occur only in the parity tests.

## 1. Reference data and tolerance

Golden values are written by the Python functions themselves:

```sh
# once: the reference environment (not checked in)
uv venv compiler/.ref-venv --python 3.12
VIRTUAL_ENV=$PWD/compiler/.ref-venv uv pip install -r requirements.txt
VIRTUAL_ENV=$PWD/compiler/.ref-venv uv pip install --no-deps -e .
# regenerate compiler/crates/upl-seq/tests/golden/*.tsv (about 1 s)
compiler/.ref-venv/bin/python compiler/tools/gen_seq_golden.py
# compare
cd compiler && cargo test -p upl-seq -- --nocapture
```

All commands run from the repository root. The header of every golden file records the
versions (Python 3.12.13, primer3-py 2.4.0, U-Probe 0.7.0, pandas 3.0.6) and the seed
(20261214). The sequence set (`seqs.tsv`, 2,540 sequences) holds 2,000 random sequences of
10-120 nt with GC drawn from 10-90 %, 144 of 55-66 nt, and edge cases: the empty sequence,
1-9 nt, homopolymers, repeats, self-complementary sequences, sequences with `N`, lower case,
mixed case, `U`, and ambiguity codes. Tm is computed for every sequence and method under three
conditions drawn from the grid below and one drawn from continuous ranges, and for 20 sequences
under the whole grid of the fields the method reads.

| Field | Grid |
|---|---|
| temperature (read by no Tm method) | 37, 47, 60 C |
| sodium | 50, 115, 300, 390, 1000 mM |
| magnesium | 0, 1.5, 10 mM |
| dNTP | 0, 0.6, 1 mM |
| probe | 0.25, 5, 50, 500 nM |
| formamide | 0, 10, 30, 50 % |

Result of `cargo test -p upl-seq` (macOS arm64, rustc 1.94). Integers, booleans and sequences
are compared for equality, and so are floating-point values: every float kernel is asserted
**bit-identical** to the value U-Probe computed (`to_bits` equality, not a tolerance).

| Kernel | Cases | Result | libm functions called |
|---|---|---|---|
| `rc` (0.7.0 form and UPL form), `length`, `self_match` | 2,540 each | exact | - |
| `reverse` / `concat` / slice | 2,441 / 2,356 / 7,320 | exact | - |
| `gc` | 2,539 (+ the empty sequence) | bit-identical | none |
| `base_fraction` | 4,982 | bit-identical | none |
| `max_homopolymer` / `max_window_count` | 5,161 / 5,097 | exact | - |
| `matches` | 99,021 (39 patterns x 2,539 sequences) | exact | - |
| `spread` | 1,646 | bit-identical | none |
| `rna_dna_dg37` | 7,521 | bit-identical | `log` |
| `tm` `primer3` | 24,560 | bit-identical | `log`; `log10` above 60 nt |
| `tm` `multi_padlock_design` | 14,960 | bit-identical | `log`, `log10` |
| `tm` `merfish_design` | 10,560 | bit-identical | `log` |
| `tm` `oligominer` | 11,760 | bit-identical | `log` |

The Tm cases cross sodium, magnesium, dNTP, probe concentration and formamide (the grid above
and continuous random conditions). DMSO is not a case: `cal_temp` always passes
`dmso_conc=0`, and `Tm - 0 * dmso_fact` is `Tm` exactly.

Every kernel performs the IEEE 754 operations of the Python path in the same order, and
`sqrt` is correctly rounded on every platform. What IEEE 754 does not fix is libm: `log`
(natural logarithm) and `log10`. Python (`math.log`, `math.log10`, and the C code of
primer3) and Rust (`f64::ln`, `f64::log10`) both call the platform libm, so on one machine
the two sides agree; the golden files, however, were written on macOS arm64. On that
platform the test asserts bit equality for every kernel. On another platform bit equality is
asserted for the kernels that call no libm function, and the five that call `log` / `log10`
are allowed 16 units in the last place against the golden files (`LIBM_ULPS` in
`tests/golden.rs`): one unit in the last place of a logarithm reaches the Tm through a
division and the subtraction of 273.15.

`primer3` is compiled C (`oligotm.c`). primer3-py's arm64 wheels are built with
floating-point contraction (the C default `-ffp-contract=on`), so each `a + b * c` of the
formula is one fused multiply-add: `dS + 0.368 (N-1) ln(salt)`, `dS + 1.987 ln(C/4e9)` and
`Tm + (0.453 GC/N - 2.88) [formamide]`; in the GC% formula above 60 nt the formamide term,
`16.6 log10(salt)` and `41 (GC/N)`. The kernel calls `mul_add` at exactly these places (found
by trying all combinations against 40,000 primer3-py results: only all-fused matches every
one). Without them 111 of the 409 tables differed in the last digit of a Tm (up to 1.1e-13 C;
most visibly with formamide, where the third fused term is not zero).

### 1.1 `primer3`: fused or separate multiply-add, by architecture

The six expressions of `oligotm.c` that the arm64 build contracts (`a + b * c` as one fused
multiply-add, one rounding instead of two):

| Function | C source | Fused operation |
|---|---|---|
| `oligotm` | `delta_S = delta_S + 0.368 * (len - 1) * log(K_mM / 1000.0)` | `fma(0.368 * (len - 1), log(..), delta_S)` |
| `oligotm` | `delta_H / (delta_S + 1.987 * log(DNA_nM / 4000000000.0)) - T_KELVIN` (1e9 if symmetric) | `fma(1.987, log(..), delta_S)` |
| `oligotm` | `ret.Tm += (0.453 * GC_count / len - 2.88) * formamide_conc` | `fma(0.453 * GC / len - 2.88, formamide, Tm)` |
| `long_seq_tm` | `81.5 - dmso_conc * dmso_fact + (0.453 * GC_count / len - 2.88) * formamide_conc` | `fma(.., formamide, 81.5)` |
| `long_seq_tm` | `+ (16.6 * log10(salt_conc / 1000.0))` | `fma(16.6, log10(..), sum)` |
| `long_seq_tm` | `+ (41.0 * (GC_count / len))` | `fma(41.0, GC / len, sum)` |

Nothing else can be contracted: the other products end in a division or a call
(`0.453 * GC / len - 2.88`, `120 * sqrt(..)`, `- (600.0 / len)`), and `dmso_conc * dmso_fact`
is 0, which leaves the sum unchanged fused or not.

A build without FMA instructions rounds the product and the sum separately, in source order.
The kernel has both evaluations, `tm_primer3_with(seq, conditions, fused)`; `tm_primer3` and
`tm` take the choice from `primer3_fma()`:

| `target_arch` | Default (`PRIMER3_FMA_DEFAULT`) | Why |
|---|---|---|
| `aarch64` | fused | FMA is in the base instruction set; clang (`-ffp-contract=on`) and GCC (`-ffp-contract=fast`) contract. |
| `x86_64`, `x86` | not fused | The manylinux wheel is built by GCC for baseline x86-64 (SSE2, no `-march`): there is no FMA instruction to contract into, whatever the CPU it runs on, and SSE2 doubles have no excess precision. (32-bit x87 builds would differ again; not supported.) |
| other | fused | GCC contracts wherever FMA is in the base instruction set (ppc64le, s390x, riscv64gc). Not verified. |

The environment variable `UPL_TM_FMA=1` (fused) or `UPL_TM_FMA=0` (not fused) overrides the
default; it is read once per process, and any other value is ignored.

The two evaluations differ by at most 2 units in the last place of the temperature in kelvin
(1.14e-13 C): over 8,900 cases (2-90 nt, four conditions) 1,859 differ, 1,001 of 5,900 on the
nearest-neighbour formula and 858 of 3,000 on the GC% formula, 1,149 of them by one unit in
the last place of the Celsius value (`tm::tests::primer3_fused_and_plain_stay_close`).

Verification status:

- Fused (arm64): bit-identical to primer3-py 2.4.0 on macOS arm64 (golden files, 24,560 cases).
- Not fused: bit-identical, on all 8,900 cases above, to `seqtm` of the same `oligotm.c`
  compiled on macOS arm64 with `cc -O2 -ffp-contract=off` (Apple clang 21); four of them are
  pinned in `tm::tests::primer3_fused_and_plain_bits`. So the kernel does compute the
  uncontracted C expressions.
- **x86-64 path derived by reasoning about the GCC baseline build; unverified locally; needs
  the remote x86 check** against the manylinux wheel. Two things that check can still show:
  a wheel built with other flags, and glibc `log` / `log10` results that differ from macOS
  libm in the last place (both are within 1 ulp but neither is correctly rounded), which no
  choice of contraction repairs and which the 16-ulp tolerance above covers.

## 2. Sequence operations

| Operation | Definition | 0.7.0 |
|---|---|---|
| `Seq::new` | letters `ACGTRYSWKMBDHVN` only; empty allowed | no sequence type |
| `rc` | reversed, each letter complemented: A-T, C-G, R-Y, K-M, B-V, D-H; S, W, N unchanged | `reverse_complement`, `utils.py:41-51`, table `utils.py:25-38` |
| `reverse` | reversed | `[::-1]` |
| `s[a .. b]` | 1-based, both ends included; a negative position `p` is `n + p + 1`; error if a position is 0, lies outside `1 .. n`, or the start is after the end | Python slices (0-based, clipped) |
| `a + b` | concatenation | `+` |

`reverse_complement_text` is the U-Probe function on raw text (`utils.reverse_complement`
since #58): IUPAC codes and `U` are complemented with their case kept, every other character
is left as it is (0.7.0 turned everything outside `ACGTNacgtn` into NUL). The golden test
checks it on all sequences and checks that `Seq::rc` gives the same sequence.

## 3. Composition and comparison

| Kernel | Formula | 0.7.0 |
|---|---|---|
| `gc(s)` | (count of `G` + count of `C`) / length | `cal_gc_content`, `_attributes.py:578-579`; unrounded (`attributes/__init__.py:261-264`) |
| `length(s)` | number of letters | `Series.str.len()`, `attributes/__init__.py:268-269` |
| `base_fraction(s, bases, positions)` | count of letters in `bases` / number of selected letters | `composition.py:71-78` |
| `max_homopolymer(s, bases, positions)` | longest run of equal letters whose letter is in `bases`; 0 if none | `composition.py:81-92` |
| `max_tandem_repeat(s, unit)` | the most whole copies in a row of one unit of `k` letters, `k` in `unit`, whose letters are `A`, `C`, `G`, `T` (case ignored) and not all equal; 1 if such a unit occurs but none is followed by itself; 0 if there is none (`upl.md` 9) | none: not in 0.7.0 |
| `max_window_count(s, bases, window, positions)` | highest count of `bases` in `window` consecutive selected letters; if at most `window` letters are selected, their count | `composition.py:95-109` |
| `self_match(s)` | number of pairs (i, j), 0-based, with `s[i..i+4] == rc07(s)[j..j+4]` and `i + j + 2 != length` | `self_match`, `_attributes.py:400-410` (same code at `utils.py:61-71`) |
| `spread(m1, m2)` | `\|m1 - m2\|` | `difference`, `attributes/__init__.py:99-104` |
| `spread(m1, ..., mk)`, k >= 3 | max - min; NaN if a value is NaN or infinite | `tm_diff`, `attributes/__init__.py:290-294` |

Selection by `positions` (`composition._part`, `composition.py:61-68`): the sequence is first
put in upper case with `U` read as `T`; a position `p <= 0` is `n + p + 1`; the selected letters
are Python `seq[max(start, 1) - 1 : max(end, 0)]`, so positions outside the sequence are
clipped. `bases` is read as `composition._bases` does (`composition.py:21-34`): any case, `U` as
`T`, repeats ignored.

Surprises:

- `gc` ignores case (since #57; 0.7.0 counted upper-case `G` and `C` only). An `N` counts in
  the length. The empty sequence raises `ZeroDivisionError` in U-Probe; the kernel gives NaN.
- `base_fraction`, unlike `gc`, is case-insensitive and reads `U` as `T`, so
  `base_fraction(s, "GC")` and `gc(s)` differ on lower case.
- `base_fraction` is NaN when the positions select nothing: an empty sequence, a start beyond
  the end, or positions of different signs that cross (`[3, -4]` on 4 nt). `max_homopolymer` and
  `max_window_count` give 0 there.
- `positions` with one sign must be ordered; with different signs they are accepted unchecked
  (`composition.py:45`).
- `max_homopolymer`: a run of `N` (or any other letter) is a run, but is never counted, since
  the letter is not in `bases`; it does break the runs around it.
- `self_match` leaves out the pairs with `i + j + 2 == length`. The pair of a 4-mer with its own
  site is `i + j + 4 == length`, so a self-complementary 4-mer (`ACGT`, `GATC`) **is** counted
  against itself, and the pairs left out are those two positions further on. This looks like an
  off-by-two; U-Probe documents and keeps it (#57), and it is reproduced.
- `self_match` ignores case (since #57) and compares letters: an IUPAC code pairs with its
  complement code (`R` with `Y`), `N` with `N`. The value is an integer; 0.7.0 then calls `.round(2)`, which changes nothing.
- `spread`: `difference` is plain IEEE (`inf - 1 = inf`), `tm_diff` first reads infinite values
  as missing. The kernel follows `difference` for two values and `tm_diff` for more; they agree
  on finite values, and no Tm method returns an infinite value for valid conditions.
  `tm_diff` exists only when all Tm attributes share method and conditions.

## 4. Base patterns (`matches`)

The grammar of `upl.md` section 9. A pattern is parsed and compiled to a non-deterministic
automaton (a repeat `{n,m}` is expanded: `n` copies, then `m - n` optional copies or a loop) and
simulated on all states at once: time is proportional to sequence length times pattern size,
with no backtracking. Limits: a repeat count is at most 10,000 and a compiled pattern at most
200,000 instructions (`E`: "the pattern is too large"). Errors carry the offset in the pattern.

A pattern letter matches one sequence letter that is A, C, G or T (either case) and is in the
code's set; any other sequence letter (`N`, `R`, `U`, ...) matches nothing. `^` and `$` belong
to one branch.

0.7.0 has regular expressions (`apply_sequence_filter`, `process/sequence_filter.py:5-26`,
`re.IGNORECASE`, `str.contains`). The golden values come from that function, given the regular
expression a base pattern stands for (each code written as its character class).

Surprises:

- 0.7.0 drops a row whose sequence is empty or blank before any pattern is tried: an empty
  sequence fails every `sequence_pattern` filter. The kernel evaluates the pattern
  (`matches("", "^N{0,}$")` is true); empty sequences are left out of the golden comparison.
- 0.7.0 strips white space around the sequence and ignores case; the kernel also ignores case
  (a UPL sequence has none).
- Python's backtracking engine takes exponential time on patterns such as `(A*)*C` (the first
  version of the generator did not finish on a 120-nt poly-A). The kernel does not.

## 5. Melting temperature and duplex energy

Units of the kernels are those of 0.7.0: sodium, magnesium, dNTP in mmol/l, probe in nmol/l,
formamide in % (v/v). `temperature` is read by no Tm method.

### 5.1 `tm`, method `primer3`

Mirrors `cal_temp` (`_attributes.py:412-423`): `primer3.calc_tm(seq, mv_conc, dv_conc,
dntp_conc, dna_conc, formamide_conc, dmso_conc=0, tm_method="santalucia",
salt_corrections_method="santalucia")`, with `formamide_conc = formamide_pct * 10 * 1.1334 /
45.041` mol/l (`hybridization.py:51`, `tm_arguments`, `hybridization.py:93-99`). primer3-py
calls libprimer3 `seqtm` (`oligotm.c`, primer3-py 2.4.0), with `max_nn_length = 60`.

With `Na' = sodium + 120 sqrt(magnesium - dntp)` (mmol/l; see surprises), `N` the length, `GC`
the number of G and C, `F` the formamide molarity:

- `N <= 60` (`oligotm`): `dH`, `dS` are sums over the dinucleotides of the table below, plus a
  term for each end (A or T: dH +2.3 kcal/mol, dS +4.1 cal/K/mol; G or C: dH +0.1, dS -2.8),
  plus dS -1.4 if the oligo is self-complementary. Then `dS' = dS + 0.368 (N - 1) ln(Na' /
  1000)` and

  `Tm = dH / (dS' + 1.987 ln(probe / d)) - 273.15 + (0.453 GC / N - 2.88) F`

  with `d = 4e9` (probe in nmol/l, so C/4 in mol/l), or `d = 1e9` for a self-complementary
  oligo. The table is held as integers (dH in -100 cal/mol, dS in -0.1 cal/K/mol) and summed
  exactly.
- `N > 60` (`long_seq_tm`): `Tm = 81.5 + (0.453 GC / N - 2.88) F + 16.6 log10(Na' / 1000) +
  41 GC / N - 600 / N`.

SantaLucia 1998 (PNAS 95:1460), as in `oligotm.c` (`DH_x_y`, `DS_x_y`), -dH kcal/mol / -dS
cal/K/mol, first base in the row:

| | A | C | G | T |
|---|---|---|---|---|
| A | 7.9 / 22.2 | 8.4 / 22.4 | 7.8 / 21.0 | 7.2 / 20.4 |
| C | 8.5 / 22.7 | 8.0 / 19.9 | 10.6 / 27.2 | 7.8 / 21.0 |
| G | 8.2 / 22.2 | 9.8 / 24.4 | 8.0 / 19.9 | 8.4 / 22.4 |
| T | 7.2 / 21.3 | 8.2 / 22.2 | 8.5 / 22.7 | 7.9 / 22.2 |

Surprises:

- **More than 60 nt is another formula.** It has no probe concentration and no nearest
  neighbours. At the step from 60 to 61 nt the value jumps (by -2.6 to +4.7 C in six examples tried);
  padlock arms,
  MERFISH encoding probes with flanks and any `tm` of a whole oligo above 60 nt are on the GC%
  formula.
- **A letter other than A, C, G, T/U gives NaN** (since #57: `cal_temp` upper-cases, reads `U`
  as `T` and returns NaN before primer3-py, which raises `ValueError` on such a letter and
  stopped the whole 0.7.0 run). The kernel returns NaN, as the formula methods do.
- **Fewer than 2 nt gives -999999.9999** (`OLIGOTM_ERROR`) as an ordinary number, which passes
  any upper Tm bound. Negative magnesium or dNTP give the same. The kernel returns the same
  number (`PRIMER3_ERROR_TM`); the executor should read it as undefined.
- **Formamide is rounded to single precision.** primer3-py stores `formamide_conc` in a C
  `float` (`thermoanalysis.pxd:75`), so the molarity loses digits before libprimer3 uses it. The
  kernel does the same; without it the largest error against the golden data is 6.1e-7 C (at
  50 %), with it 1.1e-13 C.
- Magnesium counts only above the dNTP concentration (`divalent_to_monovalent`): with
  `magnesium <= dntp` it adds nothing, and with `magnesium = 0` dNTP is ignored. The 0.7.0
  default `dntp_mM: 0.6` therefore has no effect unless magnesium is declared.
- A self-complementary oligo of even length uses `probe` instead of `probe / 4` and 1.4 cal/K/mol
  less entropy: its Tm is not comparable with that of its neighbours.
- GC is counted for the formamide term only; the term is linear in the molarity with slope
  `0.453 GC/N - 2.88` C per mol/l, about 0.61-0.72 C per %.

### 5.2 `tm`, method `multi_padlock_design`

`cal_temp_multi_padlock_design`, `_attributes.py:436-456`. Reads sodium, magnesium, probe,
formamide.

`Tm = 1000 dH / (dS + 1.9872 ln(probe * 1e-9)) - 273.15 + 16.6 log10(Na / 1000 + 3.795
sqrt(Mg / 1000)) - 0.72 formamide_pct`, with `dH = 0.6 + sum`, `dS = -9.0 + sum` over the
dinucleotides of Sugimoto et al. 1996 (Nucleic Acids Res 24:4501) as tabulated in
Moldia/multi_padlock_design `lib/screenseq.py` (`SUGIMOTO_1996_NN`, `_attributes.py:428-434`),
dH kcal/mol / dS cal/K/mol:

| | A | C | G | T |
|---|---|---|---|---|
| A | -8.0 / -21.9 | -9.4 / -25.5 | -6.6 / -16.4 | -5.6 / -15.2 |
| C | -8.2 / -21.0 | -10.9 / -28.4 | -11.8 / -29.0 | -6.6 / -16.4 |
| G | -8.8 / -23.5 | -10.5 / -26.4 | -10.9 / -28.4 | -9.4 / -25.5 |
| T | -6.6 / -18.4 | -8.8 / -23.5 | -8.2 / -21.0 | -8.0 / -21.9 |

Surprises: the sequence is upper-cased and `U` read as `T`; any other letter, or the empty
sequence, gives NaN (not an error). One nucleotide **is** accepted and gives the initiation
term alone (-308.9 C under the 0.7.0 default conditions). The probe concentration enters as C, not C/4. dNTP is not read. The
terms are added in sequence order with `+=`.

### 5.3 `tm`, method `oligominer`

`cal_temp_oligominer`, `_attributes.py:486-510`. Reads sodium, probe, formamide.

`dH`, `dS`: sums of SantaLucia 1998 (the table of 5.1 with the signs reversed,
`SANTALUCIA_1998_NN`, `_attributes.py:462-467`, Biopython `DNA_NN3`), plus per end A/T (2.3,
4.1) or G/C (0.1, -2.8) (`_attributes.py:468`). `dS' = dS + 0.368 (N - 1) ln(Na / 1000)`,
`k = probe - probe / 2` nmol/l,

`Tm = round(1000 dH / (dS' + 1.987 ln(k * 1e-9)) - 273.15, 2) - 0.65 formamide_pct`.

Surprises: the rounding to 2 decimals happens **before** the formamide term, so the result is
not a 2-decimal number (`55.099999999999994`). `round` is Python's: nearest 2-decimal number to
the exact binary value, ties to even; the kernel uses Rust's `{:.2}` formatting, which rounds
the same way. Fewer than 2 nt or a letter other than A, C, G, T/U: NaN. No symmetry term,
unlike `primer3`. Magnesium and dNTP are not read.

### 5.4 `tm`, method `merfish_design`

`cal_temp_merfish_design`, `_attributes.py:513-536`. Reads sodium and probe only.

`dH = sum + 0.2 + 2.2 per end A/T`, `dS = sum - 5.7 + 6.9 per end A/T + 0.368 (N - 1)
ln(Na / 1000)` over SantaLucia & Hicks 2004 (`SANTALUCIA_2004_NN`, `_attributes.py:472`: the
1998 table with AA and TT -7.6 / -21.3), `Tm = 1000 dH / (dS + 1.9872 ln(probe * 1e-9)) -
273.15`.

Surprises: no formamide, magnesium or dNTP term at all: a declared `formamide` changes
nothing. C, not C/4. NaN as for `oligominer`.

### 5.5 `rna_dna_dg37`

`cal_rna_dna_dg37`, `_attributes.py:558-573`, with `sequence_of='probe'`: the sum over the
dinucleotides of `s` (read as the DNA probe 5'->3') of the Oligostan table (`OLIGOSTAN_DG37`,
`_attributes.py:543-546`; Tsanov et al. 2016, `Oligostan.r`), minus `ln(0.115) * -0.175 - 0.2`
(a constant: the result is the sum minus 0.1785 kcal/mol). kcal/mol, first base in the row:

| | A | C | G | T |
|---|---|---|---|---|
| A | -0.2 | -1.5 | -0.9 | -1.0 |
| C | -1.0 | -2.2 | -1.2 | -1.4 |
| G | -0.8 | -2.4 | -1.5 | -1.0 |
| T | -0.3 | -1.4 | -1.0 | -0.4 |

0.7.0 `sequence: target` reverse-complements first; in UPL that is `rna_dna_dg37(rc(s))`, and
the golden test checks both forms.

A sequence with a letter other than A, C, G, T/U has no value (NaN, since #57; 0.7.0 added 0
for such a dinucleotide, which made a probe with `N` look less stable). Fewer than 2 nt: NaN. There is no initiation or
terminal term and no dependence on any condition.

### 5.6 Summation

`merfish_design`, `oligominer` and `rna_dna_dg37` add their terms with Python's built-in
`sum`, which since CPython 3.12 is compensated (Neumaier). The kernel does the same
(`py_sum`), and is bit-identical to Python 3.12. Under Python 3.10 or 3.11, which U-Probe also
supports, the same protocol gives values that differ by up to about 1e-12 (seen: 5.7e-13
kcal/mol, 9.1e-13 C). `multi_padlock_design` uses `+=` and is not affected.

### 5.7 Not native

`fold` (0.7.0 `fold_score`, `cal_target_fold_score`, `_attributes.py:581-598`) and the legacy
`blocks` (`cal_target_blocks`, `_attributes.py:600-604`) need ViennaRNA. The crate exposes
`fold` and `blocks` returning `Err(NotNative { needs: ExternalTool::ViennaRna })`, and
`kernel(name)` / `MEASUREMENTS`, which class every measurement of section 9 as `Native`,
`External(ViennaRna)` or `Reference`. `fold` is implemented by the RNAfold back end
(`align.md` 7); `blocks` is not (`python-behaviours.md` 40). 0.7.0 reads
`T` as `U`, replaces every other letter by `A`, catches every exception and returns NaN, and
rounds to 2 decimals.

## 6. Differences between `upl.md` and 0.7.0

| # | `upl.md` | 0.7.0 | Kernel |
|---|---|---|---|
| 1 | `rc` is IUPAC-aware (section 7). | IUPAC-aware since #58 (0.7.0: letters other than `ACGTN` became NUL). | `Seq::rc` as specified; `reverse_complement_text` is the U-Probe function on raw text (case kept). Equal. |
| 2 | `tm` `primer3` reads sodium, magnesium, dntp, probe, formamide (section 9). | Above 60 nt the probe concentration is not read and the formula changes. | As 0.7.0. The specification should say so, or `check` should warn when the static length exceeds 60 nt. |
| 3 | A measurement may be undefined; nothing is said for `tm`. | NaN on `N`/ambiguity codes with every method (since #57; 0.7.0 `primer3` stopped the run); under 2 nt `primer3` gives -999999.9999. | NaN and the sentinel. The executor maps both to "undefined". |
| 4 | `formamide` is a `float` 0-1; concentrations are quantities (mol/l in the checker). | Percent, mmol/l, nmol/l. | 0.7.0 units. Converting `0.07 * 100` in binary gives 7.000000000000001: the executor must convert from the literal's decimal text to reproduce 0.7.0. Done: the plan carries the text (`plan.md` 7, exact decimals) and `upl-exec` converts from it. |
| 5 | `dntp` defaults to 0 mM (section 12). | 0.6 mM. | No default in the kernel; `Conditions::LEGACY_0_7` holds the 0.7.0 values. The two agree whenever magnesium is 0. |
| 6 | `self_match`: `float`, "4-mer pairs between `s` and its reverse complement". | An integer count that leaves out the diagonal `i + j + 2 == length`; case ignored. | As U-Probe, returned as an integer. |
| 7 | `gc`: `float` 0-1. | Case ignored (since #57); error on the empty sequence. | As U-Probe; NaN for empty (a 0-nt site part can reach it). |
| 8 | `base_fraction`: `float` 0-1; `positions` clipped. | NaN when nothing is selected. | As 0.7.0. |
| 9 | `bases`: distinct letters from `ACGT`. | Any case, `U`, repeats. | `Bases::parse` as 0.7.0; the checker is stricter. |
| 10 | `matches`: base patterns; ambiguous sequence bases match nothing. | Regular expressions, case-insensitive; empty sequences always fail the filter. | As specified; equal to 0.7.0 on the equivalent regular expression for non-empty sequences. |
| 11 | `spread`: max - min; with two, `\|m1 - m2\|`. | Two code paths that differ on infinite values. | Section 3. |
| 12 | `rna_dna_dg37`: "RNA/DNA duplex energy at 37 C". | Unknown letters add 0; under 2 nt NaN. | As 0.7.0. |
| 13 | Slices are 1-based, inclusive, checked. | Python slices. | As specified (no 0.7.0 counterpart). |
| 14 | `oligominer`: nothing on rounding. | Rounded to 2 decimals before the formamide term. | As 0.7.0. |
