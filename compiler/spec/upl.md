# UPL language specification (M0 draft)

Status: draft for review. UPL (`*.upl`) is the source language of the U-Probe compiler
(`compiler/DESIGN.md`, section 3). This document fixes the syntax and static semantics that the
parser and checker (M1) are written against. It covers everything a U-Probe 0.7.0 protocol can
express; `yaml-mapping.md` gives the key-by-key correspondence and `examples/` the nine bundled
templates. Section 13 records where this document departs from the strawman in DESIGN.md.

## 1. Lexical structure

Source is UTF-8. Outside string literals only ASCII is allowed. White space (space, tab, CR, LF)
separates tokens and is otherwise insignificant: **the grammar is not line-sensitive**, so text may
be re-wrapped freely.

| Token | Rule |
|---|---|
| Comment | `//` to the end of the line. No block comments. |
| `IDENT` | `[A-Za-z_][A-Za-z0-9_]*`, not a keyword. Case-sensitive. |
| `INT` | `[0-9][0-9_]*` (`_` is a digit separator: `1_000_000`). No sign; `-` is an operator. |
| `FLOAT` | `INT "." [0-9]+ [exp]` or `INT exp`, with `exp = ("e"\|"E") ["+"\|"-"] [0-9]+`. |
| `QUANTITY` | `INT` or `FLOAT`, optional spaces or tabs (no line break), then a unit from the closed list below, longest match, not followed by an identifier character. One token. Canonical form: one space (`37 C`, `10 %`). |
| `STRING` | `"` ... `"` on one line; escapes `\"` and `\\` only. |
| Punctuation | `( ) [ ] { } , : = . .. + - < <= > >= ==` |

Keywords (reserved): `protocol reference targets gene region sequence with table conditions
sample site part oligo modify measure require select emit summary from and or not in mod
ascending descending`.

Units (closed list):

| Unit | Dimension | Notes |
|---|---|---|
| `nt` | length | nucleotides; also base pairs and genomic distances |
| `C` | temperature | degrees Celsius |
| `M`, `mM`, `uM`, `nM` | concentration | converted to one scale for comparison |
| `kcal/mol` | energy | |
| `%` | none | `N %` is the float `N/100`; `40 %` and `0.40` are the same value |

Unit words are not reserved: they are recognised only directly after a number.

**Sequence literals** are `STRING` tokens used where a sequence is expected. Allowed letters:
upper-case IUPAC DNA codes `ACGTRYSWKMBDHVN`. `U`, lower case, white space and synthesis notation
(`/5Phos/`, `*`) are errors. All other strings (file paths, transcript ids, regular expressions,
names, provenance) are uninterpreted text.

`Name = IDENT | STRING` is used for things named by the outside world (genome, gene, table row):
`GAPDH`, `"HLA-A"`, `"Nkx2-1"`.

## 2. Grammar (EBNF)

`{x}` zero or more, `[x]` optional, `|` alternative. Terminals are quoted or upper-case tokens.

```ebnf
File       = "protocol" IDENT [ STRING ] { Decl } .
Decl       = Reference | Targets | Table | Conditions | Sample | Site | Part | Oligo | Modify
           | Measure | Require | Select | Emit | Summary .

Reference  = "reference" Name [ From ] .
Targets    = "targets" "{" Target { Target } "}" .
Target     = ( "gene" Name | "region" STRING | "sequence" Name "=" STRING )
             { "with" IDENT Name } [ From ] .
Table      = "table" IDENT "(" Column { "," Column } ")" "{" Row { Row } "}" [ From ] .
Column     = IDENT ":" ( "seq" | "int" | "float" ) [ "[" INT "]" ] .
Row        = Name "=" "[" Cell { "," Cell } "]" [ From ] .
Cell       = STRING | [ "-" ] ( INT | FLOAT ) | "[" Cell { "," Cell } "]" .
Conditions = "conditions" IDENT Args [ From ] .
Sample     = "sample" IDENT Args [ From ] .
Site       = "site" "=" Call [ From ] .
Part       = "part" IDENT "=" Expr [ From ] .
Oligo      = "oligo" IDENT "=" Expr [ From ] .
Modify     = "modify" IDENT Args [ From ] .
Measure    = "measure" IDENT "=" Call [ From ] .
Require    = "require" Cond [ From ] .
Select     = "select" "{" { Call [ From ] } "}" .
Emit       = "emit" IDENT { "," IDENT } .
Summary    = "summary" Args .

From       = "from" STRING { "from" STRING } .

Call       = IDENT Args .
Args       = "(" [ Arg { "," Arg } ] ")" .
Arg        = [ IDENT ":" ] Value [ From ] .
Value      = Expr [ ".." Expr ]                       (* expression or range *)
           | IDENT QUANTITY [ ".." QUANTITY ]         (* part specification: name, length *)
           | IDENT ( "ascending" | "descending" )     (* sort key *)
           | "[" [ Value { "," Value } ] "]"          (* list *)
           | "{" [ Name ":" Value { "," Name ":" Value } ] "}" .   (* map *)

Expr       = Term { "+" Term } .
Term       = Unary { "mod" Unary } .
Unary      = [ "-" ] Postfix .
Postfix    = Primary { "." IDENT | "[" Expr [ ".." Expr ] "]" } .
Primary    = IDENT | "site" | Call | STRING | INT | FLOAT | QUANTITY | "(" Expr ")" .

Cond       = AndCond { "or" AndCond } .
AndCond    = NotCond { "and" NotCond } .
NotCond    = [ "not" ] Atom .
Atom       = "(" Cond ")" | Expr [ CmpOp Expr | "in" Expr ".." Expr ] .
CmpOp      = "<" | "<=" | ">" | ">=" | "==" .
```

Parsing notes (the grammar is LL(2) with these rules):

1. A `Call` is an `IDENT` directly followed by `(`.
2. In `Value`, an `IDENT` followed by `ascending`/`descending` is a sort key; an `IDENT`
   followed by a `QUANTITY` is a part specification; otherwise the `IDENT` starts an `Expr`.
3. In `Cond`, a `(` at the start of an `Atom` always opens a `Cond`.
4. `{` after `:` or inside a list is a map; `{` after `targets`, a table header or `select` is a
   block.
5. Positional arguments come before named ones. No trailing commas.
6. `File` may hold at most one each of `Reference`, `Targets`, `Site`, `Select`, `Emit`,
   `Summary`, and must hold `Reference`, `Targets`, `Site` and `Emit`.

Canonical form (`uprobe fmt`): declarations in the order of the `Decl` production, two-space
indentation inside braces, one space around binary operators and after `,` and `:`, quantities
with one space, numbers as written.

## 3. Types

| Type | Values | Notes |
|---|---|---|
| `seq` | nucleotide sequence, 5'->3' | carries a static length interval `[min, max]` nt |
| `int`, `float` | numbers | `int` converts to `float` implicitly; nothing else converts |
| `length`, `temperature`, `concentration`, `energy` | quantities | a number with a dimension; comparing or mixing two dimensions, or a quantity with a bare number, is an error |
| `bool` | | only from comparisons and bool measurements |
| `string` | text | file paths, ids, patterns |
| `T[n]`, list of `T` | | `[a, b]`; table columns declare the element count |
| `range of T` | `a .. b`, both ends included | both ends have the same type; `a <= b` when both are literals |
| `map of T` | `{name: value}` | keys are targets or measurements, as the parameter says |
| `table` | rows of declared, typed columns | every row has every column |
| `site` | the window on the target, with named parts | `site` is a `seq`; `site.<part>` is a `seq` |
| `oligo` | a `seq` that is synthesised | may carry modifications |
| `unit` | the oligos named by `emit`, one per candidate | selected, numbered and reported together |
| `measurement` | a named column over candidates | scalar type as given by its function, plus detail columns |
| `conditions`, `sample` | records | referenced by name |
| enumeration | a bare word from a fixed list | e.g. `mane`, `sense`; decided by the parameter type |

Rules for quantities: every length, position distance and k-mer size in nucleotides carries `nt`;
counts (mismatches, probes, iterations) are `int`; fractions and percentages are `float`.

## 4. Names and scope

- One file is one protocol. There is one flat protocol namespace holding the names declared by
  `table`, `conditions`, `sample`, `part`, `oligo` and `measure`, plus the keyword `site`
  and the predefined name `index`. Declaring a name twice, or declaring `index`, is an error.
- Declarations are order-free. References form a directed acyclic graph; a cycle is an error.
- Built-in functions are a separate namespace, used only in call position, so
  `measure gc = gc(site)` is legal. Keywords cannot be used as names, argument names or
  enumeration words (hence `file:` and `genes`, not `table:` and `gene`). Enumeration words are looked up only where a parameter of
  that enumeration type is expected. Argument names belong to the function called.
- Targets and table rows are `Name`s in their own namespaces (targets; rows per table).
- `site.<part>`: a part declared by `parts:` of `windows`. `<table>.<column>`: the cell of the
  row that the current target binds with `with <table> <row>`.
- `index` is the 0-based number of the unit within its target, counted along the target after
  `select` has run (0.7.0 `probe_index`).

## 5. Protocol, reference, targets, tables

Excerpt:

```upl
protocol hcr_v3 "HCR v3.0 split-initiator pairs"
reference hg38

targets {
  gene GAPDH with amplifier B1
  gene "HLA-A" with amplifier B2
  region "chr19:10000001-10050000"
  sequence reporter = "ACGTTGCAACGT"
}

table amplifier(init1: seq, spacer1: seq, readouts: seq[4]) {
  B1 = ["GAGGAGGGCAGCAAACGG", "AA", ["ACGT", "CCGT", "GGTT", "TTAA"]]
} from "Choi 2018, SI"
```

- `protocol NAME [description]`: the name prefixes the output files.
- `reference`: a key of the reference registry (0.7.0 `genomes.yaml`). The registry is not part
  of the language.
- `gene`: annotation gene name (not id), case-sensitive. `region`: `"chrom:start-end"`, 1-based,
  both ends included, reference (+) strand. `sequence NAME = "..."`: a literal target, RNA sense;
  when `NAME` is an annotation gene id, off-target counting treats that gene as the target.
- `with TABLE ROW` binds one row of a table to the target; at most one row per table per target.
- A table declares its columns with types; each row lists one cell per column, in order. A
  column `seq[4]` holds a list of exactly four sequences.

## 6. Windows: the `site` declaration

`site = windows(SOURCE, length: ..., step: ..., parts: [...])`

| Parameter | Type | Meaning |
|---|---|---|
| (first) | source | where windows come from, see below |
| `length` | `length` or range of `length` | window length; with a range every length is produced at every start. Optional when `parts` is given and all part lengths are fixed (then the sum). |
| `step` | `length`, >= 1 nt | distance between window starts. Required. |
| `parts` | list of part specifications | optional; contiguous named parts, 5'->3', each `name LENGTH` or `name MIN .. MAX` (0 nt allowed). Every combination of part lengths that sums to a window length is one candidate. |

Sources:

| Source | Targets | Windows |
|---|---|---|
| `genome(masked: keep \| drop, mask: "file")` | `region` | the region, + strand. `drop` skips windows with a soft-masked or `N` base, and with a base in `mask` (BED, or FASTA of soft-masked loci); `mask` is optional and needs `drop`. `keep` reads masked bases as upper case. |
| `mrna(transcripts: T)` | `gene` | exon features: 5' UTR + CDS + 3' UTR |
| `cds(transcripts: T)` | `gene` | CDS features (exons for genes without CDS) |
| `utr(transcripts: T)` | `gene` | UTR features; never spliced |
| `literal()` | `sequence` | for protocols whose targets are all literal sequences |

`T` is `all` (union of all transcripts on the merged exon model; windows do not cross splice
junctions), `canonical` (tag `Ensembl_canonical`), `mane` (`MANE_Select`, else
`Ensembl_canonical`; the fallback is recorded in the lock file), or a list of transcript id
strings (version optional; each target needs exactly one). With one transcript per target, `mrna`
and `cds` tile the spliced sequence. `sequence` targets are always tiled over their own sequence,
whatever the source. `site` is the window in the target's sense orientation.

## 7. Sequence expressions: `part` and `oligo`

`part NAME = Expr` names a sequence; `oligo NAME = Expr` names a sequence that is synthesised.
Both must have type `seq`. Operators and functions:

| Form | Type | Meaning |
|---|---|---|
| `"ACGT"` | `seq` | literal |
| `a + b` | `seq`, or `int` | concatenation; integer addition |
| `a mod n` | `int` | remainder, `n` a positive `int` literal; result in `0 .. n-1` also for negative `a` |
| `-a` | `int`, `float`, quantity | negation |
| `rc(s)` | `seq` | reverse complement (IUPAC-aware) |
| `reverse(s)` | `seq` | reversed, not complemented (0.7.0 `[::-1]`) |
| `s[a .. b]` | `seq` | bases `a` to `b`, **1-based, both included**; negative positions count from the 3' end (`s[-13 .. -1]` = last 13 nt). `a`, `b` are `int` literals (optionally negated). |
| `list[i]` | element | **0-based** element of a table list column; `i` is an `int` expression |
| `site.p`, `t.c` | `seq` / column type | site part; table cell of the current target's row |
| `index` | `int` | unit number within the target, section 4 |

`mod` binds tighter than `+`; unary `-` tighter than `mod`. There are no other operators, no
conditionals and no user functions.

A `part` or `oligo` whose expression depends on `index` (directly or through another name) is
*index-dependent*: it is built after selection. An index-dependent name must not be read by a
`require`, by a select step, or by a measurement that one of them reads.

Modifications are declared separately and never appear in sequences:

```upl
modify padlock(five_prime: phosphate, internal: [phosphorothioate(after: 3)])
modify probe(three_prime: fluorophore("Quasar 670"))
```

| Parameter | Value |
|---|---|
| `five_prime`, `three_prime` | `phosphate`, `hydroxyl` or `fluorophore("dye name")` |
| `internal` | list of `disulfide(after: N)` and `phosphorothioate(after: N)`; `N` (`int`) is the 1-based base after which the bond lies, `1 <= N < length` |

`modify` names an `oligo` (not a `part`); one `modify` per oligo; one modification per site.

## 8. Conditions and samples

```upl
conditions hyb(temperature: 37 C, sodium: 390 mM, magnesium: 0 mM, dntp: 0 mM,
               probe: 2.6 nM, formamide: 10 %)
sample hela(file: "quant.sf", level: transcripts, ids: ["Name"], value: "TPM",
            min_value: 1, min_fraction_of_target: 0.05, absent: count)
```

`conditions` fields, all optional in the declaration: `temperature` (`temperature`, 0-100 C),
`sodium` (monovalent cations, > 0), `magnesium` (divalent, >= 0), `dntp` (>= 0), `probe` (per
oligo, > 0), all `concentration`; `formamide` (`float`, 0-1, % v/v). **There are no default
values**: a measurement that reads a field its conditions do not declare is an error (the fields
each method reads are listed in section 9). A protocol may declare several conditions.

`sample` fields: `file` (path; TSV, CSV, GCT, may be `.gz`), `level` (`genes` | `transcripts`:
what the rows are), `ids` (list of id column names; exactly one for `transcripts`), `value` (column name), `min_value`
(`float`), `absent` (`count` | `ignore`): all required; `min_fraction_of_target` (`float`, 0-1)
optional. A sample affects only the `mapped_genes` measurements that name it in `expression:`.

## 9. Measurements

`measure NAME = fn(args)` adds a column `NAME` over candidates. The first argument, `s`, is any
`seq` expression (`site`, `site.left`, a part, an oligo, `rc(site)`). Each measurement function
may be called only in a `measure` declaration. "Opt." marks optional parameters; all others are
required.

| Function (0.7.0 type) | Result | Parameters |
|---|---|---|
| `gc(s)` (`gc_content`) | `float` 0-1 | |
| `length(s)` (`length`) | `length` | |
| `base_fraction(s, bases:, positions:)` | `float` 0-1 | `bases`: string of `ACGT`; `positions` (opt.): range of `int`, 1-based from the 5' end, negative from the 3' end, clipped to the sequence |
| `max_homopolymer(s, bases:, positions:)` | `int` | as above; `bases: "ACGT"` = any base |
| `max_window_count(s, bases:, window:, positions:)` | `int` | `window`: `length` >= 1 nt |
| `tm(s, at:, method:)` (`annealing_temperature`) | `temperature` | `at`: conditions; `method`: `primer3` \| `multi_padlock_design` \| `merfish_design` \| `oligominer` |
| `fold(s, at:)` (`fold_score`) | `energy` >= 0 | minus the minimum free energy of `s` folded as RNA; reads `temperature`; 2 decimals |
| `rna_dna_dg37(s)` | `energy` | RNA/DNA duplex energy at 37 C with `s` read as the DNA probe 5'->3'; for a sense sequence pass `rc(...)` |
| `self_match(s)` | `float` | 4-mer pairs between `s` and its reverse complement |
| `mapped_genes(s, method:, mismatches:, strand:, exempt:, binding:, max_gap:, expression:)` | `int` | see below |
| `mapped_sites(s)` | `int`, 0-100 | genome sites of `s`, local alignment on both strands, at most 100 reported; detail `.sites` |
| `kmer_count(s, k:, strand:)` | `int` | highest genome count among the `k`-mers of `s` (0 if shorter than `k`); `k`: `length`; `strand`: `both` (canonical) \| `sense` \| `antisense` |
| `spread(m1, m2, ...)` (`difference`, `tm_diff`) | type of `m1` | max - min of two or more measurements of one type; with two, `\|m1 - m2\|` |
| `matches(s, pattern)` (`sequence_pattern`) | `bool` | whether the regular expression `pattern` (string, case-insensitive, unanchored) matches `s` |
| `start(s)`, `end(s)` (`target_start`, `target_end`) | `length` | 1-based position of the first / last base of `site` or a site part along the target |

Conditions fields read by `tm`: `primer3`: sodium, magnesium, dntp, probe, formamide;
`multi_padlock_design`: sodium, magnesium, probe, formamide; `merfish_design`: sodium, probe;
`oligominer`: sodium, probe, formamide. Declared fields that a method does not read are allowed.

`mapped_genes` counts the distinct genes with a site in the transcriptome, the target included.

| Parameter | Type | Meaning |
|---|---|---|
| `method` | `end_to_end` \| `local` | `end_to_end`: every site within `mismatches` substitutions, no indels, exhaustive (0.7.0 `aligner: bowtie`). `local`: local alignment heuristic, at most 100 hits (`bowtie2`). |
| `mismatches` | `int` 0-3 | required with `end_to_end`, forbidden with `local` |
| `strand` | `sense` \| `antisense` \| `both` | orientation of the sites counted, relative to `s` |
| `exempt` (opt.) | `copies(kmer: length, shared: float)` | a gene with a transcript holding at least `shared` (0 < x <= 1) of the target's distinct `kmer`-mers (12-32 nt) is not counted unless it is protein-coding; listed in `.copies` |
| `binding` (opt.) | list of 2 or more `seq` | units of several oligos: `s` must be `site`; each entry is a site part or a `+` of adjacent parts in order (`[site.arm5 + site.arm3, site.primer]`), no part twice. Each entry is searched on its own; a gene counts when every entry has a site on one of its transcripts. Needs `end_to_end`. |
| `max_gap` (opt.) | `length` >= 0 nt | with `binding`: the sites must also lie on one strand, not overlapping, within this distance |
| `expression` (opt.) | sample | off-target genes below the sample's thresholds are not counted; listed in `.unexpressed` |

Detail columns (output only, not usable in expressions): `.off_targets`, `.copies`,
`.unexpressed`, `.hit_transcripts` (sample of level `transcripts`); `mapped_sites`: `.sites`.

A measurement on an index-dependent sequence is itself index-dependent (section 7).

## 10. Requirements and selection

`require Cond` keeps a candidate only if `Cond` holds. All requirements are applied, as one
conjunction, before `select`. In `Cond`, names are measurements (not index-dependent); both sides
of a comparison have the same type; `x in a .. b` means `a <= x and x <= b`; a bare `Expr` atom
must be `bool`. A candidate whose measurement is undefined fails every comparison on it.

`select { ... }` runs its steps **top to bottom**, each per target unless stated; a step may
appear more than once. Without `select`, every candidate that passes the requirements is emitted.
After the last step, units are numbered (`index`) along each target, index-dependent parts and
measurements are built, and the table is written in the order the last step left it.

| Step (0.7.0 name) | Parameters | Effect |
|---|---|---|
| `avoid_clusters(m, on_target:, density:, upstream:, downstream:, overlap_target:)` (`avoid_otp`) | `m`: a `mapped_sites` measurement; `on_target`: map target -> list of region strings; `density`: `float`; `upstream`, `downstream`: `length`; `overlap_target`: `true`\|`false` (0.7.0 `avoid_target_overlap`) | For each target in the map, removes units whose off-target genome hits cluster with other units' hits (hits per nt within the search range >= `density`). Targets not in the map are untouched. Needs `genome` source. Adds `on_target`, `off_target`, `target_ratio`. |
| `spacing(gap, prefer:)` (`remove_overlap`) | `gap`: `length` >= 0 nt; `prefer` (opt.): numeric measurement, lowest wins | Visits candidates by start along the target and keeps one when it starts more than `gap` after the end of the last kept one (first fit from the 5' end). Among candidates of one start: lowest `prefer`, else the shortest. Identical sequences of a target are one oligo, kept once. |
| `pool_limit(m..., max_per_gene:)` (`off_target_pool`) | one or more `mapped_genes` measurements; `max_per_gene`: `int` >= 0 | Visits units in the current order and drops a unit when one of its off-target genes is already hit by `max_per_gene` kept units. |
| `cross_hybridization(identity:, coverage:, min_length:, strategy:, oligos:, allow:)` | `identity`, `coverage`: `float` 0-1; `min_length`: `length` >= 4 nt; `strategy`: `by_degree` \| `by_larger_region`; `oligos`: list of oligos or parts; `allow` : list of `within_unit(a, b)` / `across_pool(a, b)`, `a`, `b` oligos or parts | Whole set. Aligns the listed sequences against each other's reverse complements and removes units until no pair meets all three minima, except alignments lying inside an allowed pair of sequences. |
| `take_evenly(count, per_target:)` (`equal_space`) | `count` (opt.): `int` >= 1; `per_target` (opt.): map target -> `int`; at least one of the two | Keeps that many units at evenly spaced ranks along the target (first and last kept); fewer candidates: all kept, target status `partial`. A target with no number keeps all. |
| `take_uniform(count, per_target:, by:, normalize:, iterations:, seed:)` (`homogeneity`) | `count`, `per_target` as above, both opt.; `by`: map measurement -> weight (`float` >= 0, one > 0); `normalize`: `minmax` \| `zscore` \| `none`; `iterations`: `int` >= 0; `seed`: `int` >= 0 | Keeps the units whose weighted measurements are least dispersed. |
| `order(m ascending, n descending, ...)` (`sorts`) | one or more sort keys | Stable sort of the whole table by the keys, in order. |
| `isoform_coverage(min_probes:)` | `int` >= 1 | Evaluation only: removes nothing. Reports, per target, the share of annotated isoforms bound by at least `min_probes` final units. Must be the last step; needs a `gene` source. |

`true` and `false` are enumeration words of `bool` parameters, not expressions.

## 11. Output, summary and provenance

`emit a, b` names the oligos that are synthesised. Together they are the unit: one row of
`probes.tsv` holds one unit, with a column for every emitted oligo, every `part` and every
`measure` (and its detail columns), plus the standard position columns. An `oligo` not named by
`emit` is an error.

`summary(columns: [...], stats: [...], report: rna | dna | none, embed_raw: true | false)`:
`columns` are measurements summarised in `summary.json`; `stats` is a list from `count mean std
min max median q25 q75 range`; `report` selects the HTML report; `embed_raw` embeds the raw
candidate table. All four are required when `summary` is present; without it only the mandatory
part of `summary.json` is written.

`from "<source>"` may follow a declaration, a target, a table row, an argument or a select step
(grammar: `From`). It has no effect on the design. The compiler keeps every source with the
value it is attached to in the plan (`uprobe explain`), the lock file and `summary.json`. Repeat
`from` to give several sources. Text that explains rather than cites belongs in a comment.

## 12. Static checks

All of these are reported by `uprobe check` with no reference data. Each has a stable code
(assigned in M1).

Syntax and names
1. The file parses; required declarations are present, single ones are not repeated.
2. Every name resolves in its namespace (protocol names, functions, parameters, enumeration
   words, targets, table rows and columns, site parts); misses get a nearest-name suggestion.
3. No duplicate declaration, parameter, target, table row, column or map key.
4. The reference graph of `part`, `oligo` and `measure` has no cycle.
5. Every `oligo` is emitted; every emitted name is an `oligo`; `modify` names an `oligo`.

Types and units
6. Every argument has the parameter's type; required parameters are present; positional
   arguments precede named ones.
7. Quantities have the expected dimension; no bare number where a quantity is expected and the
   reverse; comparisons have equal types on both sides.
8. Numeric literals are inside the stated bounds (`mismatches` 0-3, `kmer` 12-32 nt, fractions
   0-1, `gap` >= 0, ...); literal ranges are not reversed.
9. Table rows have one cell per column, of the column's type and element count.
10. Sequence literals use the allowed alphabet.

Sequences and lengths
11. Part lengths can sum to a window length; `length` is given unless all parts are fixed.
12. Slice bounds lie inside the minimum static length of the sliced sequence; `a <= b` after
    resolving negative positions.
13. A list index is provably in `0 .. n-1` (by interval arithmetic over `+` and `mod`; `index`
    is `>= 0`), else an error.
14. `binding` entries are adjacent site parts in order, each part at most once, at least two.
15. A table read by an expression is bound, with an existing row, by every target.
16. `modify`: one modification per site; `after` is below the minimum static oligo length.
17. `allow` pairs of `cross_hybridization` name oligos, or parts that are concatenation operands
    of an emitted oligo (so that their span in the oligo is known).

Consistency
18. Target kind fits the source (`gene` with `mrna`/`cds`/`utr`, `region` with `genome`,
    `literal()` only with `sequence` targets).
19. A measurement declares, through its `at:` conditions, every field its method reads.
20. `mismatches` if and only if `method: end_to_end`; `binding` needs `end_to_end` and `site`;
    `max_gap` needs `binding`; `mask` needs `masked: drop`.
21. No index-dependent name is read by `require` or a select step.
22. Select steps: `avoid_clusters` takes a `mapped_sites` measurement and a `genome` source;
    `pool_limit` takes `mapped_genes` measurements; `prefer`, `by` and sort keys are numeric
    measurements; map keys of `per_target` and `on_target` are declared targets;
    `isoform_coverage` is last.
23. Regular expressions of `matches` compile.

Warnings (not errors): a `measure` that nothing reads and `summary` does not list; a lower-is-
better measurement (`fold`, `self_match`, `kmer_count`, `mapped_genes`) sorted `descending`;
`pool_limit` together with `require m <= 1` on the same measurement (no effect); `mapped_genes`
with `method: local` on a sequence whose maximum length is below 22 nt (never aligns);
`strand: both` or `antisense` on a sense sequence such as `site`.

### Known only after binding to a reference

Reported by `uprobe run` (or `uprobe check --bind`) before any search starts, with the same
diagnostic type:

- the reference exists in the registry and has the indexes and back ends the plan needs;
- each `gene` is in the annotation; each has the tag or transcript id that `transcripts` asks
  for; each `region` lies inside its chromosome; a `sequence` name matches a gene id or not;
- the lengths of transcripts and regions, hence the number of windows per target and whether a
  target has any window at all;
- whether the reference or `mask` has masked bases on the targets' chromosomes;
- the sample table exists, has the named columns, and its ids match the `level`;
- gene biotypes (for `exempt`), isoform sets (for `isoform_coverage`);
- every measurement value, hence every `require` outcome and every selection result.

## 13. Decisions

Where the strawman (DESIGN.md 3.2-3.4) was ambiguous or could not express 0.7.0:

| # | Decision | Reason |
|---|---|---|
| D1 | The grammar is not line-sensitive; every declaration starts with a keyword. | Re-wrapped text must parse the same way; no statement terminators needed. |
| D2 | Records and steps use one call syntax, `name(arg, key: value)`: `conditions hyb(...)`, `sample s(...)`, `spacing(3 nt)`, instead of the strawman's `conditions hyb { field value }` and keyword statements in `select`. | One argument grammar and one argument checker for functions, records and steps; steps such as `cross_hybridization` have six options. |
| D3 | `targets { gene X  region "..."  sequence N = "..." }` with an explicit kind, instead of bare names. | A region or `HLA-A` is not an identifier; the kind is checked against the source without the reference. |
| D4 | Tables declare typed columns in the header, rows are `Name = [cells]`; list columns are `seq[n]`. | The strawman kept column names in a comment. MERFISH and seqFISH+ need a list of readouts per target. |
| D5 | A table is always bound with `with`, also when it has one row per target. | No implicit lookup by target name; a missing binding is a static error. |
| D6 | Exactly one `site` per protocol; `site` is a keyword. | 0.7.0 has one `extracts.target_region`. |
| D7 | Named sub-sequences are flat `part` declarations; 0.7.0 `probe.part` becomes `probe_part`. Nested templates become `+` of parts and literals. | No nested scopes; a part can be shared by two oligos (0.7.0 already allows cross-probe reads). |
| D8 | No `unit` declaration: the oligos named by `emit` are the unit. | 0.7.0 has one unit per candidate (all top-level probes); a second name for it adds nothing. |
| D9 | Sequence positions are 1-based inclusive (`s[1 .. 13]`), list elements 0-based (`list[i]`). | Positions follow every coordinate U-Probe prints; list elements are chosen by `index` arithmetic (`(index + 1) mod 4`), which is 0-based like `index` and the 0.7.0 `probe_index` column. The two forms differ syntactically (`..`). |
| D10 | Remainder is `mod`, not `%`. | `%` is the percent unit. |
| D11 | `index` may be used in any `part`/`oligo`; the rule is that nothing before or during selection may read an index-dependent name. | Same effect as the strawman's "only inside emit-time expressions", stated as a checkable dependency rule. |
| D12 | A measurement has one scalar value plus output-only detail columns. | `require genes <= 1` stays simple; `_off_targets`, `_copies` etc. remain in the table. |
| D13 | Measurement functions are called only in `measure`; `require` reads names. | One way to write a filter; every filtered quantity is a column. |
| D14 | Aligners are not named. `mapped_genes(method: end_to_end \| local)`, `mapped_sites`, `kmer_count` and `cross_hybridization` state the search; the back end is chosen at binding and recorded in the lock file. `threads`, `size`, `locus_only` and `aligner` are not in the language. | DESIGN.md section 6: the same plan runs on external tools or built-in search; results must not depend on the machine. |
| D15 | Conditions have no default field values and no override syntax; a second `conditions` is declared instead. | No hidden defaults; the 0.7.0 legacy PCR defaults (50 mM, 0.6 mM dNTP, 50 nM) were a recurring source of wrong Tm. |
| D16 | A sample is named in `expression:` of each `mapped_genes` that uses it. | 0.7.0 applies the table to every `mapped_genes` attribute implicitly. |
| D17 | `rna_dna_dg37` has no `sequence:` option; pass `rc(...)` for a sense sequence. | The language has `rc`; the option existed because attributes could only name columns. |
| D18 | `spread` replaces `difference` and the automatic `tm_diff` column. | One function; nothing is added to the table unasked. |
| D19 | `sequence_pattern` filters are `matches` measurements with `require not m`. | Filters are requirements on measurements, without a second filter kind. |
| D20 | `start(s)`/`end(s)` expose `target_start`/`target_end`. | The MiP-seq template filters on `target_start`; raw column names are not in scope otherwise. |
| D21 | Source `exon` is dropped (it equals `cds` in 0.7.0); `literal()` is added for protocols without gene or region targets. | 0.7.0 warns that `exon` means CDS. |
| D22 | `isoform_coverage` is written as the last select step although it removes nothing. | It is requested where the selection is described and evaluated on its result. |
| D23 | `take_uniform` requires `seed`; all options of all steps are required unless marked optional. | Deterministic output is a goal; explicit files are easier to review than remembered defaults. |
| D24 | `from` attaches to declarations, targets, rows, arguments and steps, not to sub-expressions; several sources repeat `from`. | Keeps expression precedence free of provenance; a comma would be ambiguous in argument lists. |
| D25 | `summary` has one `stats` list for all columns. | Per-column statistics and visualisations belong to the report, a non-goal of the first version. |
