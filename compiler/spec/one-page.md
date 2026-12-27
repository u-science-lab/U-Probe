# UPL in one page

UPL describes an oligonucleotide probe design. A file is a list of declarations in any order;
line breaks do not matter; `//` starts a comment. Full specification: `upl.md`.

The compiler has two front ends: it reads UPL (`.upl`) and U-Probe protocol YAML (`.yaml`,
`.yml`) alike. `uprobe-upl check|explain|plan|run` take either; a YAML protocol is checked by
the same rules, its diagnostics point at the YAML file, and `run` writes the table of
`uprobe run` (`yaml.md`). This page is about UPL; `uprobe-upl migrate FILE.yaml` shows the UPL
of a YAML protocol.

```ebnf
File   = "protocol" IDENT [STRING] { Decl } .
Decl   = "reference" Name
       | "extern" IDENT "{" { ("measure" IDENT Params "->" Type | "step" IDENT Params) { Flag } } "}"
       | "targets" "{" { ("gene" Name | "region" STRING | "sequence" Name "=" STRING
                          | "transcript" Name "=" STRING "of" Name) { "with" IDENT Name } } "}"
       | "table" IDENT "(" IDENT ":" Type { "," IDENT ":" Type } ")" [ "shared" ]
                 "{" { Name "=" "[" Cells "]" } "}"      (* a column may also be "text" *)
       | "conditions" IDENT Args | "sample" IDENT Args
       | "experiment" "{" ["target" IDENT] ["hybridize" IDENT {"," IDENT} "at" IDENT] ["wash" "at" IDENT] "}"
       | "site" "=" "windows" Args
       | "part" IDENT "=" Expr | "oligo" IDENT [Per] "=" Expr | "modify" IDENT Args
       | "measure" IDENT "=" Call
       | "require" Cond
       | "select" "{" { Call } "}"
       | "emit" IDENT { "," IDENT }
       | "summary" Args .
Per    = "per" ("design" | "target" | "row" "of" IDENT) .
Type   = ("seq" | "int" | "float" | UNIT) [ "[" [INT] "]" ] .   Name = IDENT | STRING .
Call   = [ IDENT "." ] IDENT Args .   Args = "(" [ Arg { "," Arg } ] ")" .   Arg = [ IDENT ":" ] Value .
Value  = Expr [ ".." Expr ] | IDENT QUANTITY [ ".." QUANTITY ] | IDENT ("ascending"|"descending")
       | "[" [ Value { "," Value } ] "]" | "{" [ Name ":" Value { "," Name ":" Value } ] "}" .
Expr   = Unary { "+" Unary } .   Unary = ["-"] Postfix .
Postfix= Primary { "." IDENT | "[" Expr [ ".." Expr ] "]" } .
Primary= IDENT | "site" | Call | STRING | INT | FLOAT | QUANTITY | "(" Expr ")" .
Cond   = And { "or" And } .  And = Not { "and" Not } .  Not = ["not"] Atom .
Atom   = "(" Cond ")" | Expr [ ("<"|"<="|">"|">="|"==") Expr | "in" Expr ".." Expr ] .
```

`Cells` are strings, numbers (optionally `-`) and `[...]` lists of cells, separated by commas.
`targets` needs at least one target, a table at least one column and one row. `from "source"`
may follow a declaration (not `targets`, `select`, `emit`, `summary`), a target, a table row, an
argument or a select step; it records where a value comes from and changes nothing.

Rules that are easy to get wrong:

- Quantities carry units: `20 nt`, `37 C`, `390 mM`, `2.6 nM`, `-33 kcal/mol`; `10 %` = `0.10`.
  Every length in nucleotides needs `nt`; counts are plain integers. `tm >= 37` is an error.
- `gc` and `base_fraction` are fractions (0 .. 1): `require gc in 40 % .. 60 %` or `0.40 .. 0.60`;
  `gc in 40 .. 60` is an error (`E0219`: no value can satisfy it), a bound every value satisfies
  a warning (`W0015`), with or without a `from` source.
- A target is a gene (`gene RAC1`), a region, a literal `sequence`, or one annotated transcript:
  `transcript RAC1_skip = "ENST00000348035" of RAC1` (name, `transcript_id` with or without
  version, the gene it belongs to; `E0607`/`E0608` at run when the annotation disagrees). Two
  transcripts of one gene are two targets, each tiled over its own spliced sequence (`mrna`,
  `cds`) with its own table row and output rows. `transcripts:` is for `gene` targets only
  (`mane`, `canonical` or a list without one: `E0537`). Gene-level measurements take `RAC1` as the own gene: `mapped_genes`,
  `offtarget_*` and `specificity` do not tell whether a probe also binds the other isoform:
  `subject_bound(probe, on: sibling_targets())` does (`upl.md` 9.1);
  `isoform_coverage` counts, per transcript of the gene, the units that match it exactly.
- Exon-exon junctions (`upl.md` 9.2): `junction_distance(site.up) == 0 nt` puts the boundary
  after `site.up` on a junction, `junction_overhang(site) >= 10 nt` asks for a junction inside
  the window with 10 nt on each side (`== 0 nt`: none inside). `absent_from: sibling_targets()`
  counts only the junctions the other isoform targets do not have (same junction = same donor
  and acceptor). Needs one spliced transcript per target: `transcript` targets, or `gene`
  targets with `transcripts: mane | canonical | [ids]` (`E0546`, `E0547`); not available on a
  reference registered from a transcriptome FASTA (`E0614`).
  `transcript` and `of` are not reserved.
- Each target normally binds its own table row. Two targets on one row that gives a sequence
  to an emitted oligo draw `W0013`; write `table t(...) shared { ... }` when the sharing is
  meant (a common amplifier). A row no target binds draws `W0014`.
- A `sample` file is looked up next to the protocol file already by `check` (`E0518` missing,
  `E0519` wrong columns or non-numeric values).
- Arguments shown as `name = value` below have that default and may be omitted; `name?` may be
  omitted (feature off); all others are required. Defaults are constants, never guessed.
- `site` is the window on the target, sense strand; its parts are `site.NAME`. A probe that
  binds RNA is `rc(site)`.
- Everything is 1-based. Slices are inclusive: `site[1 .. 13]`, last 13 nt `site[-13 .. -1]`.
  List elements: `code.readouts[1]` is the first. `cycle(list, k)` counts round the list:
  `cycle(code.readouts, index + 1)`. `distinct(list, index)` is `cycle` that never wraps: no
  two units share an element, and `select` must bound the units (`take_evenly(N)`; `E0576`,
  `E0577`). There is no remainder operator; the function is `mod(a, n)`.
- Choice and repetition are expressions (`upl.md` 19): `if COND then A else B` (both
  branches; in parentheses when it is an operand), `repeat(s, 3)`,
  `join(for k in 1 .. 3: rc(cycle(code.readouts, index + k)))`. Counts and bounds are constant
  ints; a condition compares ints (`mod(index, 2) == 1`) or a measurement (`tm > 60 C`).
- `TABLE.column` reads the row the target binds with `with TABLE ROW`.
- `extern P { measure f(s: seq, at: conditions, w: nt = 2 nt, mode: a | b = a) -> C  step g(by: measure, n: int) }`
  declares functions of plugin `P` (flags after a signature: `heavy`, `reference`, `per_target`); call them as
  `P.f(...)` in `measure` (extra argument `on_error: fail | drop`, default `drop`) and `P.g(...)` in `select`.
- A `text` column (`dye: text`, cells are strings) is read only as the name of a modification:
  `modify probe(three_prime: fluorophore(colour.dye))` gives each target the dye of its row.
- `int` and unit columns (`n: int`, `min_tm: C`) are per-target numbers: allowed as slice positions, select-step
  arguments and the right side of a `require` comparison; not in `windows` or measurement arguments.
- `index` (1, 2, 3, ... along each target after selection) may be used in `part`/`oligo` only;
  nothing that depends on it can be measured for `require` or `select`.
- `experiment { target rna  hybridize probe at hyb  wash at hyb_wash }` (each line optional,
  any order; `probes` = every emitted oligo; several oligos: `hybridize odd, even at hyb`) gives the thermodynamic calls their `at:`,
  `target:`, `wash:` and `oligos:` when the call leaves them out. `target` is inferred from the
  source (mrna/cds/utr: rna, genome: dna, literal: write it). `target cdna` (never inferred;
  spliced sources only, E0540): probes on first-strand cDNA, the reverse complement of the
  window as DNA; the binding part is `site` without `rc`, scored DNA/DNA; W0023 when an
  oligo `hybridize` names has the target's own strand (sense on rna, rc on cdna; spliced sources),
  and, with no oligo named, when every emitted oligo is one sense copy of the window on rna. A site is bound only if bound at
  the hybridisation and still at the wash.
- Measurement functions are called only in `measure`; `require` and `select` use the names.
- A measurement may be a formula over other measurements (`upl.md` 22):
  `measure score = weight / (1 + flags)`. Operators `+ - * /`, unary `-`, parentheses;
  operands are names of numeric measurements, numbers, quantities and number columns of a
  table (`panel.max_tm - tm`: the cell of the target's row), nothing else (no calls of
  measurement functions: `E0890`). Units are checked (`E0891`): same dimension under
  `+`/`-` (`tm_gap + 2 C`, not `+ 2`), a quantity times or over a plain number keeps its
  unit, a quantity over its own dimension is a float; no ratio of temperatures. int/int
  is a float. A zero divisor or an undefined operand gives an undefined value (fails every
  comparison, ranks last); a constant zero divisor is `E0892`. `count` followed by a
  parenthesised list of conditions, written as in `require` and separated by commas, is
  the number of them that hold (an int; a bool is not a number). Flags are soft when they
  are counted and not required: rank with `take_best(n, by: score descending)`.
  Arithmetic stands only in `measure` (`E0894`).
- In a measure expression (`upl.md` 22.6): `abs(x)`; `min(a, b)` / `max(a, b)` of two or more
  values; and `min(E)` / `max(E)` of ONE value, which reduce `E` over the elements of the
  list columns it names: `measure gap = min(abs(lig_pos - base_panel.at), otherwise: 1_000_000 nt)`
  is the distance to the nearest of the target's listed positions (`require gap >= 75 nt`).
  A number column may be a list of any length, `at: nt[]` (rows `[[310, 742]]`, `[[]]`);
  `otherwise:` is the value for an empty list (without it: undefined, `W0045`). A list
  column outside a reduction is `E0896`; two list columns in one reduction have one length
  per row (`E0897`); a `T[]` column is read nowhere else (`E0899`).
- `max_tandem_repeat(site, unit: 3 nt .. 4 nt)` is the most whole copies in a row of any
  3- or 4-nt motif (`require repeats < 3`: no such motif three times); homopolymers are not
  counted (`max_homopolymer` does), `N` ends a repeat, `unit` is 2 nt or more.
- `take_best(1, by: score descending, per: KEY)` and `take_evenly(n, per: KEY)` select within
  the units of a target that share the value of the measurement `KEY` (an `int`, a `bool` or
  a whole-nt position; a `float` is `E0507`). One probe per junction:
  `measure junction = nearest_junction(site.up)` (the position of the junction
  `junction_distance` measures to), then `per: junction`. A step with `per:` gives `distinct`
  no bound (`E0576`).
- All `require`s apply first; `select` steps then run top to bottom.
- Every `oligo` must be listed in `emit`. Use `part` for named pieces.
- `uprobe-upl check FILE` reports every static error with a code, a span and often a fix;
  `uprobe-upl explain FILE --json` shows every resolved default and static length.
  Unused `measure` (not in `summary` columns), `part`, `table` and `sample` are warnings.
- Keywords cannot be names: `protocol extern reference targets gene region sequence with table
  conditions sample site part oligo modify measure require select emit summary from and or not
  in ascending descending if then else for`.
- Design-level oligos (`upl.md` 21) are built once, not per window:
  `oligo amplifier per design = ...`, `oligo readout_probe per row of readout = readout.arm`
  (every row, bound or not), `oligo primer per target = "..." + panel.tag`. No `site`, no
  `index`, no measurement inside (`E0562`, `E0563`); templates, `join`, `repeat`, `if` work.
  Not in `emit` (`E0565`); written to `<protocol>_design_oligos.tsv`, not to the probe table.
  A probe reads one by name like a part (`rc(readout_probe)`). `measure m = tm(readout_probe,
  at: hyb)` is then a measurement of that oligo (sequence-only functions: `gc tm fold
  hairpin_dg dimer_dg duplex_dg bound_fraction ...`, `E0566`), and `require m >= 50 C` a design-level check: an
  instance that fails stops `run` (`E0568`), nothing is filtered. `modify` applies as to any
  oligo. `per`, `design`, `target`, `row`, `element`, `of` are not reserved.
- A set every unit draws from (stems, barcodes) is checked as a set (`upl.md` 21.9):
  `oligo stem per element of stems.seq = stems.seq` is one oligo per sequence of a `seq` /
  `seq[n]` column; `measure x = cross_dg(stem, with: rc(stem), at: hyb)` is, for each one, the
  most stable duplex with the **other** instances (column `x.partner` names which);
  `require x >= -4 kcal/mol` stops `run` on a failing instance (`E0568`). The units draw with
  `part s = distinct(stems.seq, index)`: a list in the target's row is distinct within the
  target, a column of a table no target binds is distinct through the design.
  `table stems = orthogonal(count: 24, length: 10 nt, k: 5, seed: 1) as seq` generates one.
- A table sequence or design-level oligo that is meant to share runs with the transcriptome
  (a poly(T) anchor, a published amplifier) says so where it is declared:
  `oligo anchor per design = repeat("T", 30) accept reference_hits "binds poly(A) by design"`;
  on a table, `} accept reference_hits "reason" from "..."` (`upl.md` 21.8). The reason is
  required (`E0570`); not on a `part` or a per-window oligo (`E0571`). `run` still searches
  and prints the count instead of `W0610`; a clause that accepts nothing is `W0611`. The
  threshold of the check is 14 nt on a small reference and grows with the reference and
  the sequence (18 nt for a 20-mer on the human transcriptome; `encoding.md` 7).
  `accept` and `reference_hits` are not reserved.
- A template names an expression with typed parameters (`upl.md` 20):
  `template tailed(binding: seq, arm: seq, copies: int) = binding + join(for k in 1 .. copies: "TT" + arm)`,
  called as `tailed(rc(site), code.arm, copies: 2)` (sequences by position, the rest by name,
  no defaults). The body reads only its parameters: `site`, `index` and table columns are
  passed as arguments. A call is the body written out; no recursion. Libraries may hold
  templates and `import` brings them in.

Functions (`s` = a sequence expression; `L` = a length such as `20 nt`):

```
windows(SOURCE, length: L | L .. L, step = 1 nt, parts?: [name L, name L .. L, ...])
  SOURCE: mrna(transcripts = all) | cds(transcripts = all) | utr(transcripts = all)
          genome(masked = keep, mask?: "file.bed") | literal()
  transcripts: all | canonical | mane | ["ENST..."]        masked: keep | drop
conditions N(temperature: C, sodium: mM, probe: nM, magnesium = 0 mM, dntp = 0 mM, formamide = 0 %)
  temperature, sodium, probe: needed only by the measurements that read them
sample N(file: "path", ids: ["col"], value: "col", min_value: x, level = genes, absent = count,
         min_fraction_of_target?: x)                         level: genes | transcripts; absent: count | ignore
modify OLIGO(five_prime?: END, three_prime?: END, internal?: [ITEM, ...])      one per oligo; upl.md 7.1
  END:  phosphate | hydroxyl | fluorophore(NAME) | quencher(NAME) | label(NAME) | anchor(NAME)
        | blocker(NAME)   (3' end only)
  ITEM: on a base:      fluorophore(NAME, at: P, of?: PART) | quencher(NAME, at: P, of?: PART)
                        | label(NAME, at: P, of?: PART) | nucleotide(NAME, at: P, of?: PART)
        between bases:  spacer(NAME, after: P, of?: PART) | phosphorothioate(after: P, of?: PART)
                        | disulfide(after: P, of?: PART)
  NAME: "free text" or TABLE.column of a `text` column (a dye per target); kinds are a closed list
  P:    n | [n, m, ...] | every(n, start = 1) | each("T") (at: only) | boundary(A, B) (after: only)
        1-based; `after: 3` is the bond between bases 3 and 4; of: PART counts inside a part the
        oligo concatenates; every(4) = 1, 5, 9, ...; each("T") = every T
  measurements treat a modified oligo as unmodified DNA, except nucleotide("LNA") in a duplex of
  two DNA strands (duplex_dg / bound_fraction with target dna or cdna, dimer_dg, cross_dg,
  cross_bound, dimer_limit: scored with LNA parameters, upl.md 7.2); a nucleotide or spacer
  that is not scored draws W0026 on a thermodynamic measurement, LNA that cannot be placed
  in the measured part W0040; output column `OLIGO.modifications`: JSON records, one per site,
  {"probe", "type", "position": "5prime" | "3prime" | "internal", "name"?, "at_base"? | "after_base"?}
rc(s)  reverse(s)                                            -> seq
list[i]  cycle(list, k)                                      -> element (1-based; cycle wraps round)
distinct(list, index)                                        -> seq (element `index`; never wraps: E0576, E0577)
repeat(s, n)  mod(value, n)                                 -> seq (s n times); int (0 .. n - 1); n a constant int >= 1
gc(s)  base_fraction(s, bases: "A", positions?: a .. b)      -> float 0-1
length(s)  start(site)  end(site)                            -> nt
max_homopolymer(s, bases = "ACGT", positions?:)  max_window_count(s, bases:, window: L, positions?:)  -> int
max_tandem_repeat(s, unit: L | L .. L)                       -> int (most whole copies in a row of one unit of
                                                                 that length, L >= 2 nt; homopolymers not counted)
tm(s, at: CONDITIONS, method = primer3)                      -> C
  method: primer3 | multi_padlock_design | merfish_design | oligominer; all read sodium and probe
fold(s, at: CONDITIONS)  rna_dna_dg37(s)                     -> kcal/mol   (fold reads temperature)
self_match(s)                                                -> float
duplex_dg(s, at:, target:)  hairpin_dg(s, at:)  dimer_dg(s, with?: OLIGO, at:)   -> kcal/mol
bound_fraction(s, at:, target:, wash?: CONDITIONS)           -> float 0-1   target: rna | dna
cross_dg(s, with: SEQ, at:)  cross_bound(s, with: SEQ, at:)  -> kcal/mol; float 0-1
  design-level oligos only: each instance against the other instances of its level (21.9)
complex_fraction(c, without?: STRAND, at:)  complex_dg(c, without?: STRAND, at:)  -> float 0-1; kcal/mol
  c: a declared `complex NAME(strands: [target, OLIGO, ...], helices: [pair(a, b), ...],
  junction: E from "source")`; states = the declared helices, all or none; uncalibrated: W0035 (23)
complex_occupancy(c, at:, then?: [CONDITIONS, ...], dilution?: d)  -> float 0-1          (23.5)
  one helix between two oligos: `strands: [CARRIER, NAME * n]` = n identical independent sites;
  on `conditions`: `strands: {CARRIER: 1 uM, NAME: 4 uM}`, `probe` for a strand without an entry;
  occupancy = root of the mass balance, complex_fraction = occupancy^n; then: the lowest step
  at totals / d; an equilibrium, no kinetics: W0038
  nearest-neighbour model (thermo.md); at, target, wash: from `experiment` when left out
offtarget_dg(s, at:, target:, wash?:, scope?: transcriptome | genome, exclude = own_gene, min_bound = 1 %)  -> kcal/mol
offtarget_load(s, at:, target:, wash?:, scope?:, exclude = own_gene, expression?: SAMPLE, min_bound = 1 %) -> float
specificity(s, at:, target:, wash?:, scope?:, expression: SAMPLE, min_bound = 1 %)        -> float 0-1
  sites bound >= min_bound on the native index (thermo.md 12); exclude: own_gene | none
  all three: seed = exact | one_mismatch, seed_floor = 12 nt (10-64; >= 12 with one_mismatch)
junction_distance(site | site.PART, absent_from?: OTHERS)    -> nt (end of the part to the nearest junction; 0 = on it;
                                                                 undefined when the target has no junction that counts)
junction_overhang(site | site.PART, absent_from?: OTHERS)    -> nt (shorter side of the best junction inside; 0 = none inside)
nearest_junction(site | site.PART, absent_from?: OTHERS)     -> nt (position of the junction junction_distance measures
                                                                 to: names the junction, for `per:`; undefined likewise)
  OTHERS: sibling_targets() | sibling_transcripts() | transcript("ID", of: GENE), one or a list: junctions
  that those transcripts also have do not count (upl.md 9.2); source mrna or cds, one transcript per target
subject_mismatches(s, on: SUBJECTS, target?:)                -> int (fewest mismatches; length(s) without a subject)
subject_dg(s, on: SUBJECTS, at:, target?:)                   -> kcal/mol <= 0 (most stable duplex on a subject)
subject_bound(s, on: SUBJECTS, at:, target?:, wash?:)        -> float 0-1 (bound fraction at that site)
  s: the oligo, never the site (E0550). SUBJECTS: one or a list, strongest binding wins:
  rna(SEQ) | dna(SEQ) | dsdna(SEQ)        SEQ: "ACGT..." or TABLE.column (seq, seq[n]); as written / as written / both strands
  target(NAME) | transcript("ID", of: GENE) | sibling_targets() | sibling_transcripts()   read by target: (rna: as written;
    dna: both strands; cdna: the reverse complement, one DNA strand, and then `s` is the sense sequence)
  a target is never its own subject; no index; same duplex model as offtarget_* (upl.md 9.1)
mapped_genes(s, method: end_to_end | local, mismatches: 0-3 (end_to_end only), strand: sense | antisense | both,
             exempt?: copies(kmer = 30 nt, shared = 0.5), binding?: [site.a, site.b + site.c], max_gap?: L,
             expression?: SAMPLE, search = exhaustive)       -> int (genes with a site, target included)
  search (local only): exhaustive | budgeted (bounded work per sequence, may miss sites: W0019)
mapped_sites(s, search = exhaustive)  kmer_count(s, k = 35 nt, strand = both)  -> int  strand: both | sense | antisense
                 optional scope: genome | locus (locus: count only the candidates' k-mers, no index)
spread(m1, m2, ...)                                          -> max - min, type of m1
lookup(s, {"AT": 1.0, "GC": 0.1}, otherwise: 0.5)            -> float (keys: ACGT, one length = length of s; E0895)
abs(x)  min(a, b, ...)  max(a, b, ...)                       -> type of the values (measure expressions only, 22.6)
min(E, otherwise?: v)  max(E, otherwise?: v)                 -> E over the elements of the list columns it names
matches(s, "PATTERN")                                        -> bool
  PATTERN: bases and IUPAC codes (S = G/C, N = any of ACGT), x{n} x{n,} x{n,m}, ( ), |, ^ and $ at the
  ends; not a regex: "A{5}|T{5}|C{5}|G{5}", "^S{2}", "^N{1,}$" (no ambiguous base)
select steps:
  spacing(L, prefer?: m)                       min gap between kept sites, first fit from the 5' end
  pool_limit(m, max_per_gene: n, rank?: [m asc|desc]) m: mapped_genes measurements; rank: visiting order
  cross_hybridization(oligos: [...], identity = 80 %, coverage = 0 %, min_length = 10 nt,
                      strategy = by_degree, search = seeded, allow = [])
                                                             strategy: by_degree | by_larger_region
                                                             search: seeded (blastn) | exhaustive (in process, more conflicts)
                                                             allow: [within_unit(a, b), across_pool(a, b)]
  dimer_limit(oligos: [...], at:, wash?:, max_bound = 1 %, strategy = by_degree, allow = [])
  offtarget_pool(m, max_probes = 2.0, min_value?: x, rank?: [m asc|desc])
                                                             m: offtarget_load or specificity; summed bound
                                                             fraction per off-target transcript <= max_probes
                                                             pairs whose DNA/DNA duplex is bound >= max_bound
                                                             (at hyb and wash); removal as cross_hybridization
  take_evenly(n?, per_target?: {GENE: n}, per?: KEY)        KEY: a discrete measurement; n per target and value of KEY
  take_uniform(n?, per_target?:, by: {m: weight}, seed: n, normalize = minmax, iterations = 1000)
                                                             normalize: minmax | zscore | none
  take_best(n?, per_target?:, by: m asc|desc or [m asc|desc, ...], per?: KEY)   the n best per target (and
                                                             value of KEY); ties: 5'-most;
                                                             filters only, kept units keep their order
  avoid_clusters(m, on_target: {"chr:s-e": ["chr:s-e"]}, density = 0.0001, upstream = 1_000_000 nt,
                 downstream = 1_000_000 nt, overlap_target = true)   m: mapped_sites or [m1, m2]; genome source only
  order(m ascending, n descending)             isoform_coverage(min_probes = 1)   (last; evaluation only)
import panel, hyb from "lab/common.upl"       names of tables, conditions, constant parts and extern
  blocks declared in a file that starts with `library NAME` (path relative to this file)
relax when count < N { level { require m in a .. b } level { require g <= 2  spacing(L) } }
  N: int or an int table column. After select, a target with fewer than N units is designed again
  with level 1, if still short with level 2, ... (cumulative; at most 8). A level restates, one per
  line, a `require` that is a bound on one measurement (replaces the one of the same form) or
  `spacing(L)`; it may only loosen (checked). Units of earlier levels are kept, the level fills.
  Output column `relaxed` (0 = as written). Only with select steps spacing, take_evenly, take_best,
  order, isoform_coverage. `relax`, `when`, `count`, `level` are not reserved.
summary(columns = every numeric measurement, stats = [count, mean, std, min, max], report = none,
        embed_raw = false)                     report: rna | dna | none; stats also: median q25 q75 range
```

Complete example (HCR v3 split-initiator pairs):

```upl
protocol hcr_v3 "HCR v3.0 split-initiator probe pairs"
reference hg38          // optional when every target is a `sequence` and nothing reads a reference
targets {
  gene GAPDH with amplifier B1
  gene ACTB with amplifier B2
}
table amplifier(init_odd: seq, spacer_odd: seq, spacer_even: seq, init_even: seq) {
  B1 = ["GAGGAGGGCAGCAAACGG", "AA", "TA", "GAAGAGTCTTCCTTTACG"]
  B2 = ["CCTCGTAAATCCTCATCA", "AA", "AA", "ATCATCCAGTAAACCGCC"]
} from "insitu_probe_generator v0.3.2"
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 4 nM, formamide: 30 %)
  from "Choi 2018, SI S2.1"
site = windows(mrna(transcripts: mane), length: 52 nt,
               parts: [left 25 nt, gap 2 nt, right 25 nt])
part odd_binding = rc(site.left)
part even_binding = rc(site.right)
oligo probe_odd = amplifier.init_odd + amplifier.spacer_odd + odd_binding
oligo probe_even = even_binding + amplifier.spacer_even + amplifier.init_even
measure odd_tm = tm(odd_binding, at: hyb)
measure even_tm = tm(even_binding, at: hyb)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense,
                             binding: [site.left, site.right])
require genes <= 1
require odd_tm >= 37 C and even_tm >= 37 C
select {
  spacing(2 nt) from "Choi 2018 SI probe tables"
  take_evenly(20)
  order(genes ascending)
}
emit probe_odd, probe_even
summary(columns: [odd_tm, even_tm, genes], report: rna)
```
