# In-process folding (`upl-fold`)

`fold(s, at:)` is minus the minimum free energy (MFE) of `s` folded as RNA at the
temperature of the conditions, which U-Probe 0.7.0 gets from ViennaRNA with its default
model and `align.md` 7 gets from `RNAfold --noPS -T TEMP`. The MFE under a fixed energy
model is exactly defined, so it can be computed inside the compiler with the value of the
program on every input: crate `upl-fold` does, and its energies equal those of `RNAfold`
2.8.0 to the 0.01 kcal/mol (section 6), not merely within a bound.

The crate is written from the published model (Turner 2004 nearest-neighbour rules as the
NNDB states them; Mathews et al. 2004, PNAS 101:7287; Lu et al. 2006, NAR 34:4912; the
`dangles = 2` treatment of Lorenz et al. 2011, AMB 6:26). No ViennaRNA source code or
parameter file was read, copied or translated: `RNAfold` and `RNAeval` were used only as
black boxes, to compare energies of whole sequences and of single loops (`RNAeval -v`
prints the energy of each loop). Where the program was found to use a value the NNDB tables
do not give, the value is listed in section 4 with what was observed.

## 1. Switching back ends

```
uprobe-upl run ... --backend external|native|auto        # default: external
```

| `fold(s, at:)` | `external` | `native` | `auto` |
|---|---|---|---|
| answered by | `RNAfold` (`align.md` 7) | `upl-fold`, in process | `upl-fold`, in process |

`native` and `auto` need no program for `fold`. The tables and `summary.json` are the same
with either back end. The lock file entry (`backend: "fold"`) has `program: "upl-fold"` and
`version: "<crate version> (model of RNAfold 2.8.0: Turner 2004, dangles 2)"`; `parameters`
stays the text of the external entry, since it names the model, which is the same. `lock
diff` treats `RNAfold` and `upl-fold` as equivalent implementations (`lock.md` 3,
"Equivalent back ends"). The in-process folder is not a program: its time is not in
`summary.json` `external_programs`.

## 2. The model

Input: the sequence as 0.7.0 gives it to ViennaRNA (upper case, `T` read as `U`, every
letter other than `ACGU` read as `A`; `upl_fold::encode`, the same as `upl_align::fold::
rna_text`). Allowed pairs: `CG GC AU UA GU UG`. A hairpin has at least 3 unpaired bases; an
interior loop (bulges included) at most 30 unpaired bases on its two sides together (the
recursion does not consider larger ones; `RNAeval` evaluates them, the MFE never contains
them). Lonely pairs are allowed; no G-quadruplexes; the molecule is linear. The energy of a
structure is the sum of the energies of its loops; the empty structure has energy 0, so the
MFE is at most 0. Energies are integers of 0.01 kcal/mol.

Notation: a pair `(i, j)` with `i < j`; for a closing pair the mismatch is `x = i + 1`,
`y = j - 1`; an inner pair `(k, l)` is seen from the loop as `(l, k)` with `x = l + 1`,
`y = k - 1`. "AU penalty" is the terminal AU/GU penalty, applied to pairs `AU UA GU UG`.

**Hairpin loop** closed by `(i, j)`, `u = j - i - 1` unpaired bases:

- a special loop (the closing pair and the loop, `u` = 3, 4 or 6, NNDB lists): its tabulated
  energy, nothing else;
- `u = 3`: initiation(3) + AU penalty;
- `u > 3`: initiation(u) + hairpin mismatch(`(i, j)`, x, y), where the hairpin mismatch is
  the terminal mismatch + the UU or GA first-mismatch bonus (not AG) + the GG first-mismatch
  bonus + the AU penalty, held as one table entry (section 3).

**Interior loop** closed by `(i, j)` with inner pair `(k, l)`, `u1 = k - i - 1`,
`u2 = j - l - 1`:

- `u1 = u2 = 0`: stack(`(i, j)`, `(k, l)`);
- one side 0 (bulge of `u`): initiation(u) + stack(`(i, j)`, `(k, l)`) when `u = 1`, else
  initiation(u) + AU penalty of both pairs;
- 1 x 1, 1 x 2, 2 x 2: the NNDB tables (they include the AU/GU closure); a 2 x 1 loop is
  looked up as the 1 x 2 loop seen from the inner pair;
- otherwise: initiation(u1 + u2) + min(3.0, 0.6 |u1 - u2|) + mismatch(`(i, j)`, x, y) +
  mismatch(`(l, k)`, x', y'), with the 1 x n table when a side has 1 base (AU/GU closure
  only), the 2 x 3 table for 2 x 3 loops, the generic table for the rest (AU/GU closure plus
  first-mismatch bonuses).

**Multibranch loop** closed by `(i, j)` with branches `(k, l)`: a + c (branches + 1) +
b (unpaired), with a = 9.3, b = 0, c = -0.9 kcal/mol at 37 C; + AU penalty and
exterior mismatch of the closing pair seen from inside (x = i + 1, y = j - 1) + AU penalty
and exterior mismatch of each branch with its neighbours `k - 1` and `l + 1`.

**Exterior loop**: per helix `(i, j)`, AU penalty + the terminal mismatch with `i - 1` and
`j + 1` when both exist, else the 5' dangle of `i - 1` or the 3' dangle of `j + 1`, whichever
exists, else nothing.

These are the `dangles = 2` rules: the neighbours of a helix count on both sides whether or
not they are paired, as mismatch energies when both exist, in exterior and multibranch
loops alike. Initiation for more than 30 unpaired bases (hairpins; bulges and interior loops
never exceed 30 in the MFE): initiation(30) + trunc(lxc ln(u / 30)), lxc = 1.75 RT = 107.856
at 37 C (R = 1.98717 cal/mol/K), scaled with the temperature.

Not in the model, although Turner 2004 has them, because `RNAfold` does not apply them
(checked: every hairpin of 3 to 6 bases with every closing pair, in a context of `GG` 5' of
it, at 0, 37, 60 and 100 C): the special GU closure, the C3 and all-C loop penalties, the
special C bulge and the degeneracy term of 1-base bulges, coaxial stacking.

## 3. Temperature

Every parameter has a free energy at 37 C (dG) and an enthalpy (dH). At `T` degrees Celsius
the value used is

```
trunc(dH - (dH - dG) * (T + 273.15) / (37 + 273.15))
```

computed in double precision and truncated toward zero, for each table entry as stored:
composite entries (the hairpin, interior, 1 x n and 2 x 3 mismatch tables, which sum a
terminal mismatch, bonuses and penalties) are summed at 37 C and for the enthalpy, then
rescaled once, not term by term (the difference is a rounding of 0.01 kcal/mol, and it is
observable). After rescaling, dangles and exterior / multibranch mismatches above 0 are set
to 0. The asymmetry cap (3.0) and the multibranch b (0) do not change with temperature;
lxc is multiplied by `(T + 273.15) / 310.15`. `-T` receives the temperature as written by
`{:?}` (`37.0`, `37.5`), so both sides use the same double.

## 4. Parameters, and the values RNAfold uses that NNDB does not give

`params.rs` is generated by `tools/gen_fold_params.py` from the NNDB text files of the
Turner 2004 set (`parameter_tables/turner_2004_rnastructure/`, downloaded by the script):
Watson-Crick and GU stacks, terminal mismatches, dangles, 1 x 1, 1 x 2 and 2 x 2 loops, the
loop initiation table (hairpin, bulge and interior by size up to 30), triloops, tetraloops,
hexaloops, each for dG and dH (the enthalpies of tetraloops and hexaloops are on the NNDB
"Special Hairpin Loops" page, not in a text file). The scalars come from the NNDB pages:
AU/GU end penalty +0.5 / +3.7 (the page's 0.45 / 3.72 written to one decimal, as the text
files are), asymmetry +0.6 / +3.2, AU/GU closure of interior loops +0.7 / +5.0, UU or GA
first mismatch of hairpins -0.9 / -5.8, GG first mismatch -0.8 / 0, and the internal-loop
first-mismatch bonuses.

The script applies the following values, found by comparison with `RNAfold` / `RNAeval`
2.8.0 (per-loop energies at 0, 25, 37, 60 and 100 C, from which the enthalpy of a single
table entry follows), where the NNDB derivation gives another number. All are in kcal/mol.

| # | Where | NNDB derivation | RNAfold | Observed how |
|---|---|---|---|---|
| 1 | multibranch loops, dG37 a, b, c | the NNDB page gives the logarithmic efn2 model (9.25, 0.91, -0.63, strain 3.14) | 9.3, 0, -0.9 (linear; the values RNAstructure's dynamic programming uses with this set) | loops of 3, 4 and 5 branches and 3 to 17 unpaired bases |
| 2 | multibranch loops, dH of a and c | none (NNDB: 38.9 and -11.9 for the log model) | a: +30.0, c: -2.2, b: 0 | the same loops at 25, 60 and 100 C |
| 3 | asymmetry of interior loops | 0.6 per base, no cap | capped at 3.0, at every temperature | 1 x 20, 2 x 30, 5 x 26 loops |
| 4 | generic interior loops, first-mismatch bonus GG and UU (dG) | -1.2 and -0.7 | -1.0 and -0.6 | least squares over all closing pairs and mismatches, residual 0 |
| 5 | generic interior loops, dH of AU/GU closure + bonus for AG and GG first mismatches | 5.0 - 3.4 = 1.6; 5.0 + 2.8 = 7.8 | 1.7 and 7.9 | implied enthalpy from 4 temperatures |
| 6 | 2 x 3 loops, bonus GG and UU (dG) | -0.8 and -0.4 | -0.7 and -0.3 | as 4 |
| 7 | 2 x 3 loops, GA first mismatch on AU and GU closing pairs (R-Y orientation) | dG -1.2 (5'RG/3'YA), dH -10.9 | dG -1.1 (the Y-R value), and closure + bonus dH -5.8 (not 5.0 - 10.9 = -5.9 nor 5.0 - 8.6 = -3.6); the -1.2 / -10.9 term is applied to GC closing pairs only | as 4 and 5 |
| 8 | 2 x 3 loops, dH of closure + AG bonus on UA and UG | 5.0 - 5.7 = -0.7 | -0.6 | as 5 |
| 9 | hairpin mismatch, closing UA with x = A, y = G (dG) | terminal mismatch -1.1 + AU penalty +0.5 = -0.6 | -0.5 (the same terminal mismatch in exterior and multibranch loops keeps -1.1) | every hairpin of 4 to 60 bases with every closing pair and mismatch |
| 10 | hairpin mismatch, closing CG with x = G, y = C (dH) | -5.6 (the NNDB terminal mismatch) | +5.6 (the same table entry used in exterior and multibranch loops keeps -5.6) | as 5 |
| 11 | hairpin mismatch table | separate terms | the AU penalty is part of the stored entry (rescaled with it) | rescaled term by term, 48 of the 64 AU/GU entries come out 0.01 off at one of 0, 25, 60, 100 C |
| 12 | dangles, exterior and multibranch mismatches | no rule | at most 0 after rescaling | dangles turning positive above about 70 C |

Rows 1 to 10 are values that only ViennaRNA's own tables hold (as far as the public NNDB
data goes); each is used as observed rather than taken from the file. Rows 11 and 12 are
rules of the program, not values. Row 1 is the linear multibranch model generally used for
dynamic programming with the Turner 2004 set; it is not on the NNDB page.

## 5. The recursion

Zuker's recursion over the loop decomposition of section 2, filled for `i` from the 3' end
and `j` upward (`mfe.rs`):

- `C[i][j]`, `(i, j)` paired: min(hairpin; interior loop + `C[k][l]` over the inner pairs
  with at most 30 unpaired bases; multibranch closing + min over `u` of `M[i+1][u-1] +
  M[u][j-1]`);
- `M[i][j]`, part of a multibranch loop with at least one branch: min(`M[i+1][j]`,
  `M[i][j-1]`, `C[i][j]` + branch terms, min over `k` of `M[i][k-1] + M[k][j]`);
- `F[j]`, the exterior loop of the first `j` bases: min(`F[j-1]`, min over `k` of
  `F[k] + C[k][j-1]` + exterior helix terms with the neighbours that exist).

The MFE is `F[n]`. Time O(n^3) (O(n^2 x 30^2) for interior loops), memory O(n^2); a batch is
folded on the threads of the run, sequences in parallel. Only the energy is computed (no
traceback): `fold` reads nothing else. `Model::eval` gives the energy of a given structure,
loop by loop as `RNAeval -d2`, for the tests.

The crate is compiled with `opt-level = 3` in debug and test builds as well
(`[profile.dev.package.upl-fold]` in the workspace manifest).

## 6. Evidence

| What | Where | Size |
|---|---|---|
| MFE equals `RNAfold --noPS -T TEMP` and `Model::eval` of RNAfold's structure equals RNAfold's energy, for random sequences: 20-200 nt (4 % of 200-500 nt), GC 10-90 %, low complexity (homopolymer runs, tandem repeats of 1-6 nt), palindromes with a loop and mutations, chains of hairpins; at 0, 25, 30, 37, 37.5, 42, 47, 60, 65 and 72.25 C; seeded | `upl-fold/tests/rnafold.rs` | default 600 sequences per temperature (6,000); run once with `UPL_FOLD_CASES=10000`: 100,000 (sequence, temperature) pairs, all equal |
| every length 1-40 of 7 repeated units (A, G, GC, AU, GU, GGAAACC, CCCCGGGG) at 37 and 60 C | same | 560 |
| the energy of each loop (`RNAeval -v`) during calibration: every hairpin of 3 to 6 bases with each closing pair, every 1 x 1, 1 x 2, 2 x 1, 2 x 2 loop and short bulge with every pair of pairs, generic loops up to 17 x 14, multibranch and exterior loops with every neighbour, at 0, 25, 37, 60 and 100 C; per-loop comparison on suboptimal structures (`RNAsubopt -e 3`) of random sequences at 0 to 100 C | by hand (section 4) | about 40,000 loops per temperature, all equal |
| `fold` measurements of the alignment suite with `--backend native` | `upl-exec/tests/align.rs` | the 18 protocols with `fold`, equal to the golden tables |
| `NativeFold` gives the values `RNAfold` prints (NaN for the empty sequence) | `upl-align/src/fold.rs` | unit test |

**Speed** (`cargo run --release -p upl-fold --example upl-fold-bench`, Apple M-series laptop,
18 cores; RNAfold 2.8.0 from bioconda), 2026-12-16; energies equal in every run:

| Batch | upl-fold, 1 thread | upl-fold, 18 threads | RNAfold `--jobs=1` | RNAfold `--jobs=18` |
|---|---|---|---|---|
| 20,000 random sequences of 40-120 nt (1.59 Mnt), 37 C | 28.3 s | 2.5 s | 50.2 s | 5.8 s |
| 2,000 random sequences of 400-500 nt (0.90 Mnt), 60 C | 237.0 s | 29.4 s | 241.6 s | 20.6 s |

At probe lengths the folder is about twice as fast as the program; at 400-500 nt it is as
fast on one thread and slower in parallel (memory bandwidth of the O(n^2) tables).

## 7. Not covered

DNA parameters (0.7.0 does not use them), other `dangles` settings, salt corrections other
than ViennaRNA's default (none), constraints, partition functions and structures. Other
versions of ViennaRNA may differ (`real-genome.md` used `RNAfold` 2.5.1; the equality here
is checked against 2.8.0).
