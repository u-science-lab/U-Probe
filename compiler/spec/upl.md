# UPL language specification (M0 draft)

Status: draft for review. UPL (`*.upl`) is the source language of the U-Probe compiler
(`compiler/DESIGN.md`, section 3). This document fixes the syntax and static semantics that the
parser and checker (M1) are written against. It covers everything a U-Probe 0.7.0 protocol can
express; `yaml-mapping.md` gives the key-by-key correspondence and `examples/` the nine bundled
templates. Section 12 lists every default, section 14 records where this document departs from the
strawman in DESIGN.md, section 15 defines measurements and selection steps implemented outside the
compiler (plugins), section 16 relaxation for targets with too few probes (`relax`) and section 17
points to `import` (`import.md`), section 18 the `experiment` block, section 19
conditionals and compile-time repetition, section 22 measure expressions: arithmetic
over measurements and table columns, and section 23 complexes of more than two strands.

## 1. Lexical structure

Source is UTF-8. Outside string literals only ASCII is allowed (comments included). White space (space, tab, CR, LF)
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
| Punctuation | `( ) [ ] { } , : = . .. + - * / < <= > >= == -> \|` (`->` and `\|` occur only in `extern` signatures; `*` and `/` are operators of a `measure` expression, section 22) |

Keywords (reserved): `protocol extern reference targets gene region sequence with table conditions
sample site part oligo modify measure require select emit summary from and or not in
ascending descending if then else for`.

Units (closed list):

| Unit | Dimension | Notes |
|---|---|---|
| `nt` | length | nucleotides; also base pairs and genomic distances |
| `C` | temperature | degrees Celsius |
| `M`, `mM`, `uM`, `nM`, `pM` | concentration | converted to one scale for comparison |
| `kcal/mol` | energy | |
| `%` | none | `N %` is the float `N/100`; `40 %` and `0.40` are the same value |

Unit words are not reserved: they are recognised only directly after a number, and as type names
in a table header or an `extern` signature (`min_tm: C`, `-> kcal/mol`).

Contextual words: `step`, `heavy` and `per_target` have a meaning only inside an `extern` block
(section 15) and are ordinary identifiers everywhere, also inside the block (a parameter may be
called `step`). `reference` is a keyword everywhere; inside an `extern` block it is the flag
(parsing note 7). `relax`, `when`, `count` and `level` have a meaning only in a `relax`
declaration (section 16), which is recognised by the two words `relax when` where a declaration
starts; they stay ordinary identifiers (`measure count = ...` is legal). `join` is a word
only in `join(for` (section 19), `repeat` and `mod` are function names: none of the three is
reserved. `count (` is the count of conditions only as an operand of a `measure` expression
(section 22, parsing note 14). `template` is a word only in `template NAME (` where a declaration starts
(section 20); it stays an ordinary identifier (`part template = ...` is legal). `accept` and
`reference_hits` are words only in the clause `accept reference_hits "reason"` that closes an
`oligo` or a `table` declaration (section 21.8); a table, part or oligo may carry either name.

**Sequence literals** are `STRING` tokens used where a sequence is expected. Allowed letters:
upper-case IUPAC DNA codes `ACGTRYSWKMBDHVN`. `U`, lower case, white space and synthesis notation
(`/5Phos/`, `*`) are errors. All other strings (file paths, transcript ids, regular expressions,
names, provenance) are uninterpreted text.

`Name = IDENT | STRING` is used for things named by the outside world (genome, gene, table row):
`GAPDH`, `"HLA-A"`, `"Nkx2-1"`.

## 2. Grammar (EBNF)

`{x}` zero or more, `[x]` optional, `|` alternative. Terminals are quoted or upper-case tokens.

```ebnf
File       = ( "protocol" | "library" ) IDENT [ STRING ] { Decl } .   (* library: import.md *)
Decl       = Import | Extern | Reference | Targets | Table | Conditions | Sample | Experiment
           | Site | Template | Part | Oligo | Modify | Measure | Require | Select | Relax | Emit
           | Summary .

Import     = "import" IDENT { "," IDENT } "from" STRING .         (* import.md *)
Extern     = "extern" IDENT "{" { ExternSig } "}" .
ExternSig  = "measure" IDENT "(" Params ")" "->" RetType { Flag }
           | "step" IDENT "(" Params ")" { Flag } .
Params     = [ Param { "," Param } ] .
Param      = IDENT ":" PType [ "=" Default ] .
PType      = "seq" | "int" | "float" | "bool" | UNIT | "conditions" | "measure"
           | IDENT "|" IDENT { "|" IDENT } .          (* a closed set of two or more words *)
RetType    = "int" | "float" | "bool" | UNIT .
Default    = IDENT | [ "-" ] ( INT | FLOAT | QUANTITY ) .
Flag       = "heavy" | "reference" | "per_target" .
UNIT       = "nt" | "C" | "M" | "mM" | "uM" | "nM" | "pM" | "kcal/mol" .

Reference  = "reference" Name [ Args ] [ From ] .     (* Args: an inline reference, min_intron *)
Targets    = "targets" "{" Target { Target } "}" .
Target     = ( "gene" Name | "region" STRING | "sequence" Name "=" STRING
             | "transcript" Name "=" STRING "of" Name )       (* contextual words; section 5.1 *)
             { "with" IDENT Name } [ From ] .
Table      = "table" IDENT "(" Column { "," Column } ")" [ "shared" ] "{" Row { Row } "}"
             [ Accept ] [ From ] .
Column     = IDENT ":" ( "seq" | "int" | "float" | "text" | UNIT ) [ "[" [ INT ] "]" ] .
Row        = Name "=" "[" Cell { "," Cell } "]" [ From ] .
Cell       = STRING | [ "-" ] ( INT | FLOAT ) | "[" [ Cell { "," Cell } ] "]" .
Conditions = "conditions" IDENT Args [ From ] .
Sample     = "sample" IDENT Args [ From ] .
Experiment = "experiment" "{" { ExpItem } "}" .        (* section 18; contextual words *)
ExpItem    = "target" IDENT | "salt_model" IDENT | "hybridize" IDENT { "," IDENT } "at" IDENT
           | "wash" "at" IDENT .
Site       = "site" "=" Call [ From ] .
Template   = "template" IDENT "(" Params ")" "=" Expr .     (* section 20; contextual word *)
Part       = "part" IDENT "=" Expr [ From ] .
Oligo      = "oligo" IDENT [ Per ] "=" Expr [ Accept ] [ From ] .
Per        = "per" ( "design" | "target" | "row" "of" IDENT
                   | "element" "of" IDENT "." IDENT ) .   (* section 21; contextual words *)
Accept     = "accept" "reference_hits" STRING .       (* section 21.8; contextual words *)
Modify     = "modify" IDENT Args [ From ] .
Measure    = "measure" IDENT "=" Expr [ From ] .         (* a Call, or arithmetic: section 22 *)
Require    = "require" Cond [ From ] .
Select     = "select" "{" { Call [ From ] } "}" .
Relax      = "relax" "when" "count" "<" Expr "{" Level { Level } "}" .
Level      = "level" "{" { ( "require" Cond | Call ) [ From ] } "}" .
Emit       = "emit" IDENT { "," IDENT } .
Summary    = "summary" Args .

From       = "from" STRING { "from" STRING } .

Call       = [ IDENT "." ] IDENT Args .                (* optional plugin namespace *)
Args       = "(" [ Arg { "," Arg } ] ")" .
Arg        = [ IDENT ":" ] Value [ From ] .
Value      = Expr [ ".." Expr ]                       (* expression or range *)
           | IDENT QUANTITY [ ".." QUANTITY ]         (* part specification: name, length *)
           | IDENT ( "ascending" | "descending" )     (* sort key *)
           | "[" [ Value { "," Value } ] "]"          (* list *)
           | "{" [ Name ":" Value { "," Name ":" Value } ] "}" .   (* map *)

Expr       = If | Sum .
If         = "if" Cond "then" Expr "else" Expr .      (* section 19 *)
Sum        = Term { ( "+" | "-" ) Term } .
Term       = Unary { ( "*" | "/" ) Unary } .           (* "-", "*", "/": section 22 *)
Unary      = [ "-" ] Postfix .
Postfix    = Primary { "." IDENT | "[" Expr [ ".." Expr ] "]" } .
Primary    = IDENT | "site" | Call | Count | Join | STRING | INT | FLOAT | QUANTITY | "(" Expr ")" .
Count      = "count" "(" Cond { "," Cond } ")" .      (* section 22; parsing note 14 *)
Join       = "join" "(" "for" IDENT "in" Expr ".." Expr ":" Expr ")" .   (* section 19 *)

Cond       = AndCond { "or" AndCond } .
AndCond    = NotCond { "and" NotCond } .
NotCond    = [ "not" ] Atom .
Atom       = "(" Cond ")" | Expr [ CmpOp Expr | "in" Expr ".." Expr ] .
CmpOp      = "<" | "<=" | ">" | ">=" | "==" .
```

Parsing notes (the grammar is LL(2) with these rules):

1. A `Call` is an `IDENT` directly followed by `(`, or `IDENT . IDENT (` (a function of a plugin,
   section 15); the second form is accepted wherever a call is, and is meaningful in `measure`
   and `select`.
2. In `Value`, an `IDENT` followed by `ascending`/`descending` is a sort key; an `IDENT`
   followed by a `QUANTITY` is a part specification; otherwise the `IDENT` starts an `Expr`.
3. In `Cond`, a `(` at the start of an `Atom` always opens a `Cond`.
4. `{` after `:` or inside a list is a map; `{` after `targets`, a table header or `select` is a
   block.
5. Positional arguments come before named ones. No trailing commas.
6. `File` may hold at most one each of `Reference`, `Targets`, `Experiment`, `Site`, `Select`,
   `Relax`, `Emit`, `Summary`, and must hold `Reference`, `Targets`, `Site` and `Emit`.
7. Inside `extern NAME { ... }` a signature starts with `measure IDENT (` or `step IDENT (`;
   `step`, `heavy` and `per_target` are plain identifiers recognised by position. After a
   signature the word `reference` is the flag: no declaration can stand inside the braces. The
   one exception serves error recovery: `reference` followed by a string, or by an identifier
   other than `step`, `heavy`, `per_target`, cannot continue a block, so it is read as the
   `reference NAME` declaration and the block is reported as unclosed.
8. `if` starts an `Expr` and nothing smaller: the `else` branch is an `Expr`, so it takes
   everything up to the end of the enclosing expression, and a conditional that is an operand
   of `+`, of a slice or of a comparison is written in parentheses. `else if` chains follow
   from the grammar.
9. `join ( for` starts a `Join`; `join (` followed by anything else is an ordinary `Call`
   (there is no function `join`, so it is reported as unknown).
10. `template IDENT (` where a declaration starts is a `Template`; no declaration starts with
   an identifier otherwise, so no text that parsed before is read differently. The
   parameters use the `Param` production of `extern`; what a template parameter may be is a
   static rule (section 20.2), not syntax. A template has no `from`.

11. `transcript` is a word only where a target starts, and `of` only after the id string of
   that target. Neither is reserved: a table, column, row, part or target may be called
   `transcript` or `of` (`sequence transcript = "ACGT"`, `gene X with t transcript`). Inside
   `targets { }` nothing else starts with an identifier (before this rule an identifier
   there was `E0010`), so **no protocol that parsed before is read differently**.

12. `per` after the name of an `oligo` starts a `Per` clause (section 21); `per`, `design`,
   `target`, `row`, `element` and `of` are words only there. None is reserved: before this rule only
   `=` could follow the name, so **no protocol that parsed before is read differently**.
   A `part` has no `Per` clause.

13. `accept` after the expression of an `oligo` (or of a `part`, where the checker refuses
   it: `E0571`), after the closing `}` of a `table` or after `as readout` / `as seq` of a
   generated table starts an `Accept` clause (section 21.8): the word `reference_hits` and a string
   follow, then the `from` clauses. Neither word is reserved. An identifier in that place
   started no declaration before this rule (it was `E0012`), so **no protocol that parsed
   before is read differently**; `part accept = "ACGT"` and `table reference_hits(...)`
   stay legal.

14. In the expression of a `measure`, outside every argument list, `count (` starts a
   `Count`; everywhere else `count (` is an ordinary `Call` (there is no function `count`,
   so it is reported as unknown, as before). `*` binds tighter than `+` and `-`, unary `-`
   tighter than `*`; operators of one level group from the left (`a - b - c` is
   `(a - b) - c`, `a / b * c` is `(a / b) * c`). `-`, `*` and `/` between two operands
   were syntax errors before this rule and `measure NAME =` was followed by a call only,
   so **no protocol that parsed before is read differently**. The grammar accepts the
   operators in every `Expr`; outside a `measure` expression they are a static error
   (`E0894`, section 22).

15. In the expression of a `measure`, `min (`, `max (` and `abs (` are the functions of
   section 22.6, and their arguments are operands of the expression: `count (` starts a
   `Count` in them, as outside. The three words are not reserved and are no measurement
   functions (`measure min = gc(site)` is legal). A call of one of them was the unknown
   function of `E0301` before this rule, a column type `T[]` and an empty list cell `[]`
   were syntax errors (`E0010`, `E0023`), so **no protocol that checked before is read
   differently**.

Canonical form (`uprobe fmt`): declarations in the order of the `Decl` production, two-space
indentation inside braces, one space around binary operators and after `,` and `:`, quantities
with one space, numbers as written. The layout rules (line breaking, comments, `from`) are in
`format.md`.

## 3. Types

| Type | Values | Notes |
|---|---|---|
| `seq` | nucleotide sequence, 5'->3' | carries a static length interval `[min, max]` nt; a table `seq` column has the interval over all rows of the table, a conditional the interval that holds both branches (section 19) |
| `int`, `float` | numbers | `int` converts to `float` implicitly; nothing else converts |
| `length`, `temperature`, `concentration`, `energy` | quantities | a number with a dimension; comparing or mixing two dimensions, or a quantity with a bare number, is an error |
| `bool` | | only from comparisons and bool measurements |
| `string` | text | file paths, ids, patterns |
| `T[n]`, list of `T` | | `[a, b]`; table columns declare the element count |
| `range of T` | `a .. b`, both ends included | both ends have the same type; `a <= b` when both are literals |
| `map of T` | `{name: value}` | keys are targets or measurements, as the parameter says |
| `table` | rows of declared, typed columns | every row has every column; a column is `seq`, `int`, `float` or a unit (`min_tm: C`: plain numbers in that unit, read as a quantity), optionally a list `T[n]`, or for a number column a list of any length `T[]` (section 22.6); or `text` (a string per row, read only as the name of a modification, section 7.1) |
| `site` | the window on the target, with named parts | `site` is a `seq`; `site.<part>` is a `seq` |
| `oligo` | a `seq` that is synthesised | may carry modifications (section 7.1) |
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
  `measure gc = gc(site)` is legal. Templates (section 20) are in the protocol namespace, not
  in this one: `template gc(...)` is an error (`E0877`), and so is a template called like a
  part. Keywords cannot be used as names, argument names or
  enumeration words (hence `file:` and `genes`, not `table:` and `gene`); the two exceptions are the argument names `with:` and `then:` (D140). Enumeration words are looked up only where a parameter of
  that enumeration type is expected. Argument names belong to the function called.
- Plugins (`extern NAME`) are a namespace of their own, used only before the `.` of a call:
  `NAME.function(...)`. A plugin may share its name with a protocol name or a built-in. The
  functions of one plugin (measurements and steps together) are one namespace.
- Targets and table rows are `Name`s in their own namespaces (targets; rows per table).
- `site.<part>`: a part declared by `parts:` of `windows`. `<table>.<column>`: the cell of the
  row that the current target binds with `with <table> <row>`.
- `index` is the number of the unit within its target, counted along the target after `select`
  has run: **1 for the first unit**, then 2, 3, ... (0.7.0 `probe_index` + 1).
- The loop variable of `join(for K in ...)` (section 19) is a local name: an immutable
  `int`, in scope in the body of that `join`. It hides nothing: a variable called like a
  protocol name, like `index` or like the variable of an enclosing `join` is an error.
- The parameters of a `template` (section 20) are the other local names, in scope in its
  body. The body is a scope of its own: it sees its parameters, the loop variables of its
  own `join`s and the templates of its file, and nothing else, not `site`, not `index`, not
  a name of the protocol. So a parameter may be called like a protocol name; inside a body a
  loop variable may not be called like a parameter.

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
  of the language; which file it is is decided by the command line (`--genomes FILE`, else
  `$UPL_GENOMES`, else `./genomes.yaml`, else the user's `~/.config/uprobe/genomes.yaml`;
  `yaml.md` 4). For one-off use the reference can name its files instead, an **inline
  reference**: `reference mm39(fasta: "mm39.fa", gtf: "mm39.gtf", index_dir: "idx")`. The
  arguments are named strings: `fasta` (required), `gtf` (needed by `gene` targets and
  transcriptome searches), `index_dir` (where the indexes are; default next to the FASTA, as
  for a registry entry). Relative paths are relative to the directory of the protocol file.
  `NAME` names the reference in the output (lock file, `summary.json`, messages). The checker
  warns `W0016`: a protocol that names files runs only where they are; register them
  (`uprobe-upl genome add`) for a protocol meant to be shared. An inline reference reads no
  registry; its lock file has `reference.registry: null`. YAML has no counterpart (`genome:`
  is always a registry key), so `migrate` never writes one. One more named argument is a
  setting, not a file: `min_intron: N nt`, the shortest gap between two exons that the
  junction measurements take for an intron (section 9.2; default 20 nt). It may stand alone,
  on a reference of the registry (`reference hg38(min_intron: 30 nt)`, which is not an inline
  reference and has no `W0016`), or next to the files. `min_intron` is a word only as that
  argument name. The declaration is **optional exactly when nothing reads a reference**: every
  target is a `sequence`, the source is `literal()`, and no built-in measurement or step that
  needs the reference (`mapped_genes`, `mapped_sites`, `kmer_count`, `avoid_clusters`,
  `isoform_coverage`) and no external function with the flag `reference` is used. Otherwise a
  missing `reference` is `E0517`, with one label per construct that needs it. A declared but
  unused `reference` is allowed and is not bound.
- `gene`: annotation gene name (not id), case-sensitive. `region`: `"chrom:start-end"`, 1-based,
  both ends included, reference (+) strand. `sequence NAME = "..."`: a literal target, RNA sense;
  when `NAME` is an annotation gene id, off-target counting treats that gene as the target.
- `transcript NAME = "ID" of GENE`: one annotated transcript as a target of its own
  (section 5.1). `NAME` names the target everywhere a target is named; `ID` is the
  `transcript_id` of the annotation, version optional; `GENE` is the gene name the transcript
  belongs to.
- `with TABLE ROW` binds one row of a table to the target; at most one row per table per target.
  Several targets may bind the same row. When that row gives a `seq` column to an emitted oligo
  (directly or through a `part`), the targets get the same sequence there, which is right for a
  common amplifier and wrong for a barcode: the checker warns (`W0013`) unless the table says
  that sharing is meant, with the word `shared` between the column list and the rows:
  `table amplifier(init: seq) shared { B1 = [...] }`. `shared` is a word only at that place (it
  is not reserved; a table, column or row may be called `shared`). Rows shared only for their
  number columns (a count or threshold for several genes) are not reported. A row that no
  target binds is reported as `W0014` (not for a table that no target binds or that nothing
  reads, which has `W0003`, nor for rows that come from an imported library).
- A table declares its columns with types; each row lists one cell per column, in order. A
  column `seq[4]` holds a list of exactly four sequences. Number columns are `int`, `float` or a
  unit: `table panel(count: int, min_tm: C, gap: nt)` holds plain numbers (`[24, 47.5, 2]`) and
  `panel.min_tm` is a temperature. Number columns are **per-target parameters**; where they may
  be read is stated in sections 7, 10 and 22.6.
- A number column may hold a list of any length: `table base_panel(at: nt[])` with the rows
  `RAC1 = [[310, 742]]` and `UAP1 = [[]]`; a row may have no element. Such a list is read
  by the reductions `min(...)` and `max(...)` of a measure expression (section 22.6) and
  nowhere else (`E0899`); a list that is indexed, cycled or drawn from states its length
  (`seq[4]`), and `seq[]` and `text[]` do not exist (`E0899`).
- A `text` column holds one string per row: `table colour(dye: text) { red = ["ATTO 647N"] }`.
  It is read in one place, as the name of a modification (`fluorophore(colour.dye)`, section
  7.1), which makes that name a per-target parameter; anywhere else it is an error (`E0558`),
  and so is a list `text[n]`. `text` is not reserved: a table, column, row or part may be
  called `text`.

### 5.1 Transcript targets

A `gene` target is a gene: its windows come from the transcripts `transcripts:` chooses, the
same choice for every gene. A design that tells two splice isoforms of one gene apart (one
padlock per isoform-specific junction, one probe set per isoform) needs each isoform as a
target of its own: its own windows, its own table row, its own rows in the output.

```upl
targets {
  transcript RAC1_incl = "ENST00000356142" of RAC1 with isoform A
  transcript RAC1_skip = "ENST00000348035.9" of RAC1 with isoform B
  gene GAPDH with isoform C                    // gene and transcript targets may be mixed
}
site = windows(mrna(transcripts: mane), length: 40 nt)    // `transcripts:` is for GAPDH only
```

**Name.** `NAME` is the target: the `target` column of the table, the key in `summary.json`
and the lock file, the key of `per_target:` maps, what `with` binds. It is a `Name` in the
namespace of targets, so two targets with one name are `E0107` whatever their kinds
(`gene RAC1` beside `transcript RAC1 = ...` included). The name is required: the id says
nothing to a reader, and a name the protocol chooses does not change when the annotation
moves to the next version of the transcript.

**Id.** The `transcript_id` of the annotation, matched as `transcripts: [ids]` matches:
as written; else, written without a version, the transcript whose id it is without its `.N`
version. The id is a string without white space (`E0539`).
The same id twice is `E0115`, also when one of the two is written without its version
(`"ENST1"` and `"ENST1.4"`; two different versions are two ids). At binding: an id the
annotation does not have, an id without version that fits several versions, or an id
annotated under two gene names is `E0607` (with the transcripts of `GENE` as a hint).

**Version.** The version of a transcript in the annotation is the `.N` its `transcript_id`
ends with (GENCODE, RefSeq), else its attribute `transcript_version` (Ensembl, whose ids
carry none). An id written with a version is held to it: `"ENST00000356142.3"` names version
3 and nothing else. When the annotation has the transcript in another version, or gives no
version for it, binding stops with `E0609`, which names what the annotation has; the
transcript is never taken silently in the version at hand, because another version may have
other exons. An id written without a version takes the transcript the annotation has, and
the lock file records the version that was resolved (`lock.md` 1). The same rule holds
wherever a transcript id is written: `transcripts: [ids]` and `transcript("ID", of: GENE)`
(D93).

**Gene.** `of GENE` is required. It is the target's **own gene** for every gene-level
measurement below, known without the reference, and it is checked: when the annotation gives
the transcript to another gene, binding stops with `E0608`. (A transcript id is an opaque
number; one wrong digit names a transcript of another gene, and without the stated gene the
run would design probes for it under the name the protocol chose.) `E0607` and `E0608` are
invalid targets like an unknown gene: the run stops at `validate_targets`, or skips the
target with `W0601` under `--continue-invalid`.

**Windows.** A transcript target needs the source `mrna`, `cds` or `utr` (check 18) and is
tiled over its own transcript, exactly as a gene target with one chosen transcript is:
`mrna()` over its exons joined 5'->3' (windows cross the junctions), `cds()` over its CDS
joined (its exons when it has no CDS), `utr()` over each of its UTR lines at least as long as
the window, never spliced. `start`, `end` and `spacing` count along that sequence. The
`transcripts` column holds the id as the annotation writes it. `transcripts:` of the source
chooses among the transcripts of `gene` targets and **does not apply to a transcript target**
(not `mane`, not a list): the target is its own choice. A choice (`canonical`, `mane`, a
list) written in a protocol that has no `gene` target would choose nothing, which is an
error (`E0537`; the default written out, `transcripts: all`, is accepted); in a mixed
protocol it applies to the gene targets, and a listed id must still belong to one of them
(`E0605`).

**Several targets of one gene.** Two transcripts of one gene are two targets. A `gene`
target and transcript targets of the same gene may also stand side by side. Shared exons are
then tiled once per target, and the same window is a candidate of each of them, with its own
row; nothing in this version removes or marks such a window. A probe meant to tell the
isoforms apart is placed on what the isoforms do not share and measured against the other
one. The junction measurements place it (section 9.2): with `absent_from:
sibling_targets()` they count only the exon-exon junctions that the other isoform targets
do not have, `junction_overhang(site, ...)` giving the bases of the window on the shorter
side of such a junction and `junction_distance(site.part, ...)` the distance from a part
boundary to the nearest one, so no coordinate has to be found outside the protocol (a
per-target number and a `require` on `start`/`end` still work). The measurements against
named subjects measure it (section 9.1): `subject_mismatches`, `subject_dg` and
`subject_bound` of the probe `on: sibling_targets()`, or on `sibling_transcripts()` for
every other annotated transcript of the gene, say how well it pairs with the other isoform,
and a `require` on them removes the windows that bind it. What these numbers do not capture stays the user's to show: a
subject measurement is one oligo on one site as one helix, so the cooperative binding of
two padlock arms, a looped-out exon between two matching arms, and the discrimination of a
ligase or polymerase at a mismatch are not in it (section 9.1, "What the numbers do not
say"); a junction is a position in the annotation, not evidence that the transcript is
expressed; and `isoform_coverage` (below) reports exact matches only.

**What the gene-level measurements say for a transcript target.** They are the measurements
of a gene target whose gene is `GENE`; none of them looks at which transcript of the own
gene a site lies on:

| Construct | For a transcript target |
|---|---|
| `mapped_genes` | counts genes, the own gene (`GENE`) included: a site on the other isoform is a site on the own gene and adds nothing, so `require genes <= 1` reads as for a gene target. `.off_targets` lists genes other than `GENE`. **It does not say whether the probe also binds another transcript of `GENE`.** `exempt: copies()` compares other genes with the windows of this target; `expression:` thresholds (`min_fraction_of_target`) use the abundance of `GENE` (with `level: transcripts`, the sum over its transcripts), not of the one transcript |
| `mapped_sites`, `kmer_count` | genome measurements: unchanged |
| `offtarget_dg`, `offtarget_load`, `offtarget_pool` | `exclude: own_gene` (the default) leaves out every transcript of `GENE`, the other isoform included: binding to it is **not** counted as off-target. `exclude: none` counts every site, the target's own included |
| `specificity` | the on-target load is the load on all transcripts of `GENE`; a probe that binds both isoforms equally is not less specific by this number |
| `spacing`, `take_evenly`, `take_uniform`, `take_best`, `relax` | per target, along the target's own spliced sequence; two transcript targets of one gene are selected independently and may keep the same window |
| `pool_limit` | per target; the off-target genes of a unit are genes other than `GENE` |
| `cross_hybridization`, `dimer_limit` | whole set, sequences only: unchanged. Two units with the same site are not a conflict (their oligos are identical, not complementary) |
| `isoform_coverage` | per target, over every annotated transcript of `GENE` (the targeted one included): `isoform_probe_counts` gives, per transcript, how many final units of this target have their binding region in it exactly. For a target meant to be isoform-specific a count above 0 on another transcript is the finding. With a transcript target the step must be able to read the oligos (`E0538`, check 48) |
| `avoid_clusters` | needs the `genome` source: not available (`E0508`) |
| `uprobe-upl audit` | probes are placed on the target's transcript; the off-target requirements have the meaning above |
| `uprobe-upl conditions --protocol` | the on-target sites and the abundance of a target named in the table are those of `GENE` |

Whether a probe binds the other isoform is asked with the measurements against named
subjects (section 9.1): `subject_bound(probe, on: sibling_targets())` is the bound fraction
of the probe on the other `transcript` targets of `GENE`, `on: sibling_transcripts()` on
every other annotated transcript of `GENE`. Where a window lies relative to the exon-exon
junctions of its transcript, and which of them another isoform does not have, is asked with
the junction measurements (section 9.2).

**Identity.** The plan holds the name, the id as written and the gene. The lock file holds,
per transcript target, the id the annotation resolved it to and its version, the gene,
the exons and a checksum of the sequence the windows were cut from (`lock.md` 1), so a locked
run against an annotation in which the transcript changed stops before any window is cut.

## 6. Windows: the `site` declaration

`site = windows(SOURCE, length: ..., step: ..., parts: [...])`

| Parameter | Type | Meaning |
|---|---|---|
| (first) | source | where windows come from, see below |
| `length` | `length` or range of `length` | window length; with a range every length is produced at every start. Optional when `parts` is given and all part lengths are fixed (then the sum). |
| `step` | `length`, >= 1 nt | distance between window starts. Default `1 nt`. |
| `parts` | list of part specifications | optional; contiguous named parts, 5'->3', each `name LENGTH` or `name MIN .. MAX` (0 nt allowed). Every combination of part lengths that sums to a window length is one candidate. |

Sources:

| Source | Targets | Windows |
|---|---|---|
| `genome(masked: keep \| drop, mask: "file")` | `region` | the region, + strand. `drop` skips windows with a soft-masked or `N` base, and with a base in `mask` (BED, or FASTA of soft-masked loci); `mask` is optional and needs `drop`. `keep` (the default) reads masked bases as upper case. |
| `mrna(transcripts: T)` | `gene`, `transcript` | exon features: 5' UTR + CDS + 3' UTR |
| `cds(transcripts: T)` | `gene`, `transcript` | CDS features (exons for genes without CDS) |
| `utr(transcripts: T)` | `gene`, `transcript` | UTR features; never spliced |
| `literal()` | `sequence` | for protocols whose targets are all literal sequences |

`T` (default `all`) is `all` (union of all transcripts on the merged exon model; windows do not cross splice
junctions), `canonical` (tag `Ensembl_canonical`), `mane` (`MANE_Select`, else
`Ensembl_canonical`; the fallback is recorded in the lock file), or a list of transcript id
strings (version optional, and checked when written: section 5.1, `E0609`; each `gene` target needs exactly one). With one transcript per target, `mrna`
and `cds` tile the spliced sequence. `T` chooses for `gene` targets only: a `transcript` target
is always tiled over its own transcript (section 5.1). `sequence` targets are always tiled over their own sequence,
whatever the source. `site` is the window in the target's sense orientation.

## 7. Sequence expressions: `part` and `oligo`

`part NAME = Expr` names a sequence; `oligo NAME = Expr` names a sequence that is synthesised.
Both must have type `seq`. Operators and functions:

| Form | Type | Meaning |
|---|---|---|
| `"ACGT"` | `seq` | literal |
| `a + b` | `seq`, or `int` | concatenation; integer addition |
| `-a` | `int`, `float`, quantity | negation |
| `rc(s)` | `seq` | reverse complement (IUPAC-aware) |
| `reverse(s)` | `seq` | reversed, not complemented (0.7.0 `[::-1]`) |
| `s[a .. b]` | `seq` | bases `a` to `b`, **1-based, both included**; negative positions count from the 3' end (`s[-13 .. -1]` = last 13 nt). `a`, `b` are `int` literals (optionally negated) or `int` table columns (`s[1 .. panel.len]`, the value of the target's row). With a column, the static length is the range over **all rows** of the table, and every row has to give a valid slice (two columns of one table are taken from the same row). |
| `list[i]` | element | element `i` of a table list column, **1-based**; `i` is a constant `int` expression in `1 .. n`. A `seq` has no `[i]`: one base is `s[i .. i]` |
| `cycle(list, k)` | element | element `((k - 1) mod n) + 1` of a list of `n` elements, for any `int` `k` (also `k <= 0`): `cycle(l, 1)` is the first element, `cycle(l, n + 1)` the first again |
| `distinct(list, index)` | `seq` | element `index` of a list of sequences, and an error where `cycle` would begin again: no two units share an element. `list` is a `seq[n]` column (no two units of a target) or a `seq` / `seq[n]` column of a table no target binds (no two units of the design). The second argument is `index`. Section 21.9 |
| `site.p`, `t.c` | `seq` / column type | site part; table cell of the current target's row |
| `index` | `int` | unit number within the target, section 4 |
| `if c then a else b` | `seq`, or `int` | conditional, section 19 |
| `mod(a, n)` | `int` | remainder of `a` by the constant `n`, in `0 .. n - 1`, section 19 |
| `repeat(s, n)` | `seq` | `s` concatenated `n` times, `n` a compile-time `int`, section 19 |
| `join(for k in a .. b: e)` | `seq` | `e` for `k = a, ..., b`, concatenated, section 19 |

Unary `-` binds tighter than `+`. There are no other operators (no subtraction, no
multiplication; the remainder is the function `mod`), no loops other than `join` over a
constant range (section 19, decisions D35-D42). A `template` (section 20) names an expression
with parameters; a call of one is the expression written out. Every position in UPL is
1-based: slices, list elements, `index`, `positions:`, `start`/`end`, regions.

A `part` or `oligo` whose expression depends on `index` (directly or through another name) is
*index-dependent*: it is built after selection. An index-dependent name must not be read by a
`require`, by a select step, or by a measurement that one of them reads.

### 7.1 Modifications: `modify`

Modifications are declared separately and never appear in sequences. A `modify` says what
is attached to an oligo and where, by chemical kind and position; the sequence of the oligo
is unchanged by it.

```upl
modify padlock(five_prime: phosphate, internal: [phosphorothioate(after: 3)])
modify probe(three_prime: fluorophore("Quasar 670"))
modify imager(five_prime: anchor("acrydite"), three_prime: blocker("inverted dT"),
              internal: [fluorophore(colour.dye, at: each("T"), of: dye_track),
                         nucleotide("LNA", at: every(4), of: arm),
                         spacer("hexaethylene glycol", after: boundary(arm, dye_track))])
```

`modify OLIGO(five_prime?: END, three_prime?: END, internal?: [ITEM, ...])` names an `oligo`
(not a `part`); one `modify` per oligo. A `modify` belongs to the oligo it names and to no
other: an oligo that concatenates a modified oligo (`oligo b = a + tail`) reads the sequence
of `a` and none of its modifications, and is written unmodified unless it has a `modify` of
its own, which states every modification it carries. An emitted or design-level oligo
without a `modify` that concatenates an oligo with one, directly or through a part, is
reported (`W0033`); `rc(a)`, a slice of `a` and a branch of a conditional are not the
modified oligo and are not reported. The kinds are a closed list; the `NAME` of a
particular dye, label or group within a kind is free text:

| Kind | Stands | What it is | Thermodynamic measurements |
|---|---|---|---|
| `phosphate`, `hydroxyl` | an end | the end group | unmodified DNA |
| `fluorophore(NAME)` | an end; a base (`at:`) | a fluorescent dye | unmodified DNA |
| `quencher(NAME)` | an end; a base (`at:`) | a quencher | unmodified DNA |
| `label(NAME)` | an end; a base (`at:`) | a label that is not a dye (a hapten, a click handle) | unmodified DNA |
| `anchor(NAME)` | an end | a group that attaches the oligo to a gel, a surface or another molecule | unmodified DNA |
| `blocker(NAME)` | the 3' end | a group that keeps the 3' end from being extended or ligated | unmodified DNA |
| `nucleotide(NAME, at:)` | a base | a modified nucleotide in place of the one written (LNA, 2'-O-methyl); the sequence column keeps the base letter | `nucleotide("LNA")`: scored with LNA parameters where both strands are DNA (section 7.2), elsewhere unmodified DNA with `W0026`; any other name: unmodified DNA, which is wrong for it: `W0026` |
| `spacer(NAME, after:)` | between two bases | a non-nucleotide spacer; it adds no base and no position | unmodified DNA, which is wrong for it: `W0026` |
| `phosphorothioate(after:)`, `disulfide(after:)` | between two bases | the linkage between the two bases | unmodified DNA |

`END` is one of the kinds that stand at an end, without `at:`, `after:` or `of:`; `ITEM` is
one of the kinds that stand on a base or between two bases, with its position. `NAME` is a
string, or a `text` column of a table (`TABLE.column`, section 5): the name of the target's
row, so that the targets of one protocol carry different dyes. A name is not empty, has no
tab or other control character and no space at either end (`E0560`). The compiler does not
interpret it and knows no vendor's catalogue: a code such as `/5Phos/` is not a kind, and in
a sequence it is rejected as before (check 10).

**Positions.** Everything is 1-based, counted from the 5' end. `at:` names bases; `after:`
names the bond after a base (`after: 3` lies between bases 3 and 4). Without `of:` positions
count along the oligo; with `of: PART` along that part, where `PART` is a `part` (or an
`oligo`) that the oligo's expression concatenates, directly or inside another such part
(`oligo o = head + tail` with `part tail = linker + arm` has the regions `head`, `tail`,
`linker` and `arm`; the operands of `repeat` and `join` count, a branch of a conditional or
an argument of `rc` does not: `E0554`). A part that occurs several times carries the
modification at each occurrence.

| Position | `at:` (bases) | `after:` (bonds) |
|---|---|---|
| `N` | base `N` | the bond after base `N` |
| `[N, M, ...]` | these bases | these bonds |
| `every(n, start = 1)` | bases `start`, `start + n`, `start + 2n`, ... to the end of the oligo or part (`every(4)`: 1, 5, 9; `every(4, start: 4)`: 4, 8, 12) | the bonds after these bases (`every(1)`: every linkage) |
| `each("T")` | every base that is one of the letters (`each("CT")`: every C and every T) | not available |
| `boundary(A, B)` | not available | the bond between `A` and `B`, where `B` follows `A` directly in the oligo (each place where it does); without `of:` |

`N`, `n` and `start` are `int` literals of at least 1. A bond exists between two bases of
the oligo: the last base of the oligo has none after it, and with `of: PART` the bonds are
those inside the part (the bond after its last base is `boundary(PART, NEXT)`).

**What is checked** (check 16). Positions are checked against static lengths, as slices are
(section 19 for a conditional: the interval of both branches):

- A base `N` is at most the minimum static length of the oligo or part; a bond `N` is below
  it; `start` of `every` likewise (`E0409`).
- One modification per site: each end once, each base once, each bond once (`E0408`). Where
  two rules can be evaluated (literal positions and `every` in an oligo or part whose place
  is static; `each` on a sequence that does not depend on the window or on `index`: a
  literal, a table column, for every row a target binds) the sites are compared. Where they
  cannot (`each` on a sequence cut from the window, a part behind an operand of variable
  length) two modifications of the same kind of site whose regions can overlap are an error
  unless they are `each` rules on different letters (`E0557`): the compiler does not leave
  a collision to be found per candidate.
- A rule names at least one site: an `each` whose letters do not occur in a sequence known
  to the checker, for some target, is an error (`E0556`). On a sequence cut from the window
  the number of sites is that of the candidate and may be zero; `base_fraction` and
  `matches` constrain it like any other property of the sequence.
- `boundary(A, B)`: both are regions of the oligo and `B` follows `A` directly somewhere
  (`E0555`).
- A kind stands only where the table above says: `five_prime`, `three_prime` and `internal`
  each take their own kinds, and a kind written elsewhere is answered with its place
  (`E0310`: `blocker(...)` is a value of `three_prime`, `anchor(...)` of the two ends,
  `nucleotide(...)` of `internal`). In its place a kind has the position argument it needs
  and no other (`E0559`): `fluorophore` in `internal` with `at:`, at an end without; `each`
  not in `after:`, `boundary` not in `at:` and not with `of:`.
- A `text` column is read only as a `NAME` (`E0558`).

**Measurements.** A measurement reads the sequence, and of the modifications only LNA
(section 7.2). For the kinds that attach something to an end, a base or a linkage,
measuring the unmodified DNA of the same sequence is the usual approximation and is not
reported. For a `nucleotide` (LNA raises the melting temperature by several degrees per
substitution) and a `spacer` (the duplex is interrupted) it is a real inaccuracy. The
compiler has parameters for one case, `nucleotide("LNA")` in a duplex of two DNA strands,
and no correction for anything else: a thermodynamic measurement (`tm`, `fold`,
`rna_dna_dg37`, `duplex_dg`, `hairpin_dg`, `dimer_dg`, `bound_fraction`, `offtarget_dg`,
`offtarget_load`, `specificity`, `subject_dg`, `subject_bound`, the complex measurements)
or the step `dimer_limit` that reads an oligo with a `nucleotide` or a `spacer`, or a part
that carries one (the `of:` part, a part a literal position falls in), and does not score
it, is reported with `W0026`. The value is still computed and still filters. The warning
is not given for a part of the oligo that the modification does not touch, nor for another
oligo that is built from the same part without a `modify`.

### 7.2 LNA in measurements

`nucleotide("LNA", at: ...)`, with the name written as the literal `"LNA"`, is scored with
the nearest-neighbour parameters of `thermo.md` 18 where they apply. Any other name, and a
name read from a table column, is not LNA to the compiler.

**Which positions a measured sequence carries.** A `modify` places LNA on an oligo; a
measurement reads an expression. The LNA positions of the expression follow from what it
names:

| Measured expression | Its LNA |
|---|---|
| an `oligo` | the positions of its own `modify`; none without one, also when it concatenates a modified oligo (section 7.1) |
| a `part` that oligos concatenate (a region in the sense of `of:`: directly or inside another part, an operand of `repeat` or `join`) | the positions of each such oligo that fall inside the part, counted from the part's first base. Every occurrence in every declared `oligo` (emitted or design-level), with a `modify` or without, must give the same positions; otherwise the part has none that can be stated (`W0040`) |
| a `part` that no oligo concatenates | those of its own expression, by these rules |
| `a + b`, `repeat(a, n)` | those of the operands, each in its place |
| `a[i .. j]` | those of `a` that fall inside the slice |
| `if c then a else b` | those of the branch taken |
| `rc(a)` | none of its own: it is the complementary strand, another molecule. The LNAs of `a` are then *opposite* its bases, and a measurement that pairs the sequence with its perfect complement (`duplex_dg`, `bound_fraction`) scores them on that complement: `duplex_dg(rc(a))` is the duplex `duplex_dg(a)` is, and has its value. `rc(rc(a))` is `a` |
| `reverse(a)`, any other function of a sequence with LNA | not defined: `W0040` |
| a literal, a table cell, `site`, a site part | none |

"The same positions" is decided before the run, on the rules: each rule (`N`, `[N, ...]`,
`every(n, start)`, `each("...")`) is moved to the first base of the part (`at: [3, 25]`
along an oligo whose first part has 20 bases is base 3 of that part and base 5 of the
next), and two occurrences agree when they are left with the same rules. A rule that
counts from before the part (positions along the oligo, or `of:` a part that contains the
measured one) can be moved only over operands of static length; behind an operand of
variable length the positions cannot be placed in the part alone (`W0040`: state them with
`of:` the part, or measure the oligo). `each` needs no place and is never unplaced. The
positions are evaluated per row with the rules the `modifications` column is written
from, so the mask of an oligo and its column agree.

A measurement whose LNA cannot be placed is scored as unmodified DNA, as before, and says
so (`W0040`); the compiler does not choose one of the oligos.

**Where the LNA is scored.**

| Measurement | With LNA on a measured sequence |
|---|---|
| `duplex_dg`, `bound_fraction` with `target: dna` or `cdna` | the duplex is scored with the LNA parameters. `bound_fraction` sets it against the DNA hairpin of the probe, as before (flag `lna_hairpin_as_dna` when the probe carries LNA) |
| `dimer_dg`, `cross_dg`, `cross_bound` | the best duplex of the two strands, each with its own LNA; the search ranks with the LNA terms |
| `dimer_limit` | the emitted oligos it reads, each with the positions of its own `modify`; a listed part is its stretch of that oligo. The same letters with other LNAs are another molecule |
| `duplex_dg`, `bound_fraction` with `target: rna` | no parameters exist for LNA opposite RNA: the value is that of unmodified DNA, the flag `lna_hybrid_standin` is recorded, `W0026` says so |
| `hairpin_dg`, `fold` | scored as DNA; `W0026` |
| `tm`, `rna_dna_dg37` | their own formulas, without an LNA term; `W0026` |
| `offtarget_dg`, `offtarget_load`, `specificity` | the search, its recall bound and the energies of the sites are those of unmodified DNA (`thermo.md` 18.6); `W0026` |
| `subject_dg`, `subject_bound` | scored with the model of the off-target search: unmodified DNA; `W0026` |
| `complex_fraction`, `complex_dg`, `complex_occupancy` | every helix as unmodified DNA; `W0026` (D144) |

A measurement that scores its LNA draws no warning. What the parameters do not cover
depends on the candidate (an LNA in a terminal pair, next to a loop, opposite another LNA)
and on the conditions (salt away from 1 M Na+, the default DNA set): it is recorded per
measurement as `lna_*` flags in the lock file (`thermo.md` 18.3), as every other
approximation is. A sequence that is no piece of an oligo with LNA is measured as it was,
bit for bit, and a protocol without `nucleotide("LNA")` has the plan, the lock and the
table it had.

**Limits of the model** (`thermo.md` 18.7): the parameters are those of Owczarzy et al.
2011 for 1 M Na+, validated on 8 and 10 bp duplexes; their accuracy drops when a strand
is 50 % LNA or more; the salt and formamide terms are the stand-ins of DNA duplexes.

**Tools.** `plan` marks each measurement that carries a mask (`LNA of OLIGO placed`) or
reads LNA as DNA (`LNA scored as DNA (reason)`), and `plan --json` holds the masks
(`plan.md`). The lock records the parameter sets, the measurements and the flags
(`lock.md`). `audit` evaluates the measurements as a run does, masks included.
`conditions` has no LNA terms: it scores every oligo as unmodified DNA and prints `W0026`
when the protocol reads an oligo with LNA. `explain` shows the `modify` as declared and
says nothing about scoring.

**Output** (section 11): a modified oligo has the column `OLIGO.modifications` after its
sequence column.

A design-level oligo (section 21) is modified the same way; its modifications are written to
the column `modifications` of the second table (section 21.3).

`oligo NAME per design | per target | per row of TABLE | per element of TABLE.COLUMN = Expr`
declares an oligo that is not built per candidate: section 21.

## 8. Conditions and samples

```upl
conditions hyb(temperature: 37 C, sodium: 390 mM, magnesium: 0 mM, dntp: 0 mM,
               probe: 2.6 nM, formamide: 10 %)
sample hela(file: "quant.sf", level: transcripts, ids: ["Name"], value: "TPM",
            min_value: 1, min_fraction_of_target: 0.05, absent: count)
```

`conditions` fields: `temperature` (`temperature`, 0-100 C), `sodium` (monovalent cations, > 0),
`magnesium` (divalent, >= 0), `dntp` (>= 0), `probe` (per oligo, > 0), all `concentration`;
`formamide` (`float`, 0-1, % v/v). `magnesium`, `dntp` and `formamide` default to zero;
`temperature`, `sodium` and `probe` have **no default**: a measurement that reads one of them
from conditions that do not declare it is an error (the fields each method reads are listed in
section 9). A protocol may declare several conditions.

`strands: {OLIGO: concentration, ...}` gives named oligos a concentration of their own
(each > 0; a key that is no declared oligo is `E0590`). Only the complex measurements read
it (section 23.5); a strand without an entry is at `probe`, and every other measurement
reads `probe` as before. `uprobe-upl conditions` ignores it and says so (`W0039`).

`sample` fields: `file` (path; TSV, CSV, GCT, may be `.gz`), `ids` (list of id column names;
exactly one for `transcripts`), `value` (column name), `min_value` (`float`): required; `level`
(`genes` | `transcripts`: what the rows are; default `genes`), `absent` (`count` | `ignore`: whether
an off-target gene missing from the table counts; default `count`); `min_fraction_of_target`
(`float`, 0-1) optional. A sample affects only the `mapped_genes` measurements that name it in `expression:`.
A relative `file` is relative to the directory of the protocol file. When a UPL protocol is read
from a file, the table is looked at by every command, `check` included (section 13, check 35): a
missing file is `E0518`; a header without the `ids` or `value` columns, or a value column that
is not numeric, is `E0519`; both at the `file:` argument.

## 9. Measurements

`measure NAME = fn(args)` adds a column `NAME` over candidates (`fn` may be a function of a
plugin, `plugin.fn`, section 15). `measure NAME = EXPR`, with arithmetic over the names of
other measurements and of number columns of a table, adds a column computed from them (section 22). The arguments of a measurement function are constants of the protocol:
a number read from a table column is not accepted there (`E0412`); it is an operand of a measure expression (section 22.6). The first argument, `s`, is any
`seq` expression (`site`, `site.left`, a part, an oligo, `rc(site)`). Each measurement function
may be called only in a `measure` declaration. A parameter is required unless it is marked
"opt." (leaving it out switches the feature off) or has a default (section 12).

| Function (0.7.0 type) | Result | Parameters |
|---|---|---|
| `gc(s)` (`gc_content`) | `float` 0-1 | |
| `length(s)` (`length`) | `length` | |
| `base_fraction(s, bases:, positions:)` | `float` 0-1 | `bases`: non-empty string of distinct letters from `ACGT`; `positions` (opt.): range of `int`, 1-based from the 5' end, negative from the 3' end, clipped to the sequence |
| `max_homopolymer(s, bases:, positions:)` | `int` | as above; `bases: "ACGT"` = any base |
| `max_window_count(s, bases:, window:, positions:)` | `int` | `window`: `length` >= 1 nt |
| `max_tandem_repeat(s, unit:)` | `int` >= 0 | the most whole copies of one unit of `unit` nt that stand directly one after another in `s`; `unit`: `length` >= 2 nt, or a range of them (`3 nt .. 4 nt`: the most over every unit length of the range). Below |
| `tm(s, at:, method:)` (`annealing_temperature`) | `temperature` | `at`: conditions; `method`: `primer3` \| `multi_padlock_design` \| `merfish_design` \| `oligominer` |
| `fold(s, at:)` (`fold_score`) | `energy` >= 0 | minus the minimum free energy of `s` folded as RNA; reads `temperature`; 2 decimals |
| `rna_dna_dg37(s)` | `energy` | RNA/DNA duplex energy at 37 C with `s` read as the DNA probe 5'->3'; for a sense sequence pass `rc(...)` |
| `self_match(s)` | `float` | 4-mer pairs between `s` and its reverse complement |
| `mapped_genes(s, method:, mismatches:, strand:, exempt:, binding:, max_gap:, expression:, search:)` | `int` | see below |
| `mapped_sites(s, search:)` | `int`, 0-100 | genome sites of `s`, local alignment on both strands, at most 100 reported; detail `.sites`; `search` as for `mapped_genes` |
| `kmer_count(s, k:, strand:, scope:)` | `int` | highest genome count among the `k`-mers of `s` (0 if shorter than `k`); `k`: `length`; `strand`: `both` (canonical) \| `sense` \| `antisense`; `scope` (optional): `genome` (as when absent: the genome-wide index of the reference) \| `locus` (only the k-mers of the candidates are counted, in one pass over the FASTA per evaluation, in a temporary index; no index of the reference is needed). The counts are the same for both scopes |
| `spread(m1, m2, ...)` (`difference`, `tm_diff`) | type of `m1` | max - min of two or more measurements of one type; with two, `\|m1 - m2\|` |
| `lookup(s, values, otherwise:)` | `float` | the number the map `values` gives for the sequence `s`, `otherwise` for a sequence that is not a key; `values`: `{"AT": 1.0, "GC": 0.1}`, keys of one length, the length of `s` (section 22.3) |
| `matches(s, pattern)` (`sequence_pattern`) | `bool` | whether the base pattern `pattern` (below) occurs in `s` |
| `junction_distance(s, absent_from:)` | `length` >= 0 nt | distance from the boundary after the last base of `s` (`site` or a site part) to the nearest exon-exon junction of the target's transcript; 0 nt: the boundary is a junction; undefined for a target without one. `absent_from` (opt.): which junctions count. Section 9.2 |
| `junction_overhang(s, absent_from:)` | `length` >= 0 nt | for the junction inside `s` (`site` or a site part) that leaves the most on both sides, the shorter side; 0 nt when no junction lies inside `s`. Section 9.2 |
| `nearest_junction(s, absent_from:)` | `length` >= 1 nt | which junction `junction_distance` measures to: its position on the target (the last base before it); undefined for a target without one. Names the junction, so that a step can select `per:` junction (section 10). Section 9.2 |
| `start(s)`, `end(s)` (`target_start`, `target_end`) | `length` | 1-based position of the first / last base of `site` or a site part along the target |
| `duplex_dg(s, at:, target:)` (`duplex_dg`) | `energy` | nearest-neighbour free energy of `s` (the probe, 5'->3') paired with its perfect complement at `at`; `target`: `rna` (RNA/DNA hybrid) \| `dna` \| `cdna` (first-strand cDNA: DNA/DNA, as `dna`). Section 18 |
| `hairpin_dg(s, at:)` (`hairpin_dg`) | `energy` <= 0 | most stable hairpin of `s` as DNA at `at` (salt, temperature; formamide not modelled); 0 when none is stable. No `target:` (`E0532`) |
| `bound_fraction(s, at:, target:, wash:)` (`bound_fraction`) | `float` 0-1 | two-state fraction of perfect targets bound by probe `s` at `at` and its `probe` concentration, the probe's own hairpin competing (`thermo.md` 11); with `wash` (opt.): the smaller of the fractions at `at` and at `wash` |
| `dimer_dg(s, with:, at:)` (`dimer_dg`) | `energy` <= 0 | most stable duplex of `s` with itself, or with the oligo or part `with` (opt.) of the same unit, DNA/DNA at `at`; 0 when none |
| `offtarget_dg(s, at:, target:, wash:, scope:, exclude:, min_bound:, seed:, seed_floor:)` | `energy` <= 0 | lowest free energy of the off-target sites bound at `min_bound` or more (`thermo.md` 12); 0 when none |
| `offtarget_load(s, at:, target:, wash:, scope:, exclude:, expression:, min_bound:, seed:, seed_floor:)` | `float` >= 0 | summed bound fraction of the off-target sites, weighted by `expression` (`thermo.md` 12) |
| `specificity(s, at:, target:, wash:, scope:, expression:, min_bound:, seed:, seed_floor:)` | `float` 0-1 | on-target load over on- plus off-target load (`thermo.md` 12) |
| `subject_mismatches(s, on:, target:)` | `int` >= 0 | fewest mismatches of the oligo `s` on the subjects `on` (section 9.1) |
| `subject_dg(s, on:, at:, target:)` | `energy` <= 0 | free energy of the most stable duplex of the oligo `s` on the subjects `on` at `at`; 0 when none (section 9.1) |
| `subject_bound(s, on:, at:, target:, wash:)` | `float` 0-1 | bound fraction of the oligo `s` at its most stable site on the subjects `on` (section 9.1) |

Conditions fields read by `tm`: `primer3`: sodium, magnesium, dntp, probe, formamide;
`multi_padlock_design`: sodium, magnesium, probe, formamide; `merfish_design`: sodium, probe;
`oligominer`: sodium, probe, formamide. Declared fields that a method does not read are allowed.

Base patterns (`matches`) are strings in a small language of their own, not regular expressions:

```ebnf
Pattern = Branch { "|" Branch } .
Branch  = [ "^" ] Item { Item } [ "$" ] .
Item    = ( BASE | "(" Group ")" ) [ Repeat ] .
Group   = Items { "|" Items } .          Items = Item { Item } .
Repeat  = "{" INT "}" | "{" INT "," "}" | "{" INT "," INT "}" .
BASE    = one of A C G T R Y S W K M B D H V N .
```

A `BASE` matches one sequence base that is A, C, G or T and belongs to the code's set (`S` = G or
C, `B` = not A, `N` = any of the four). A sequence base that is itself ambiguous (`N`, `R`, ...)
matches nothing. `{n}` repeats the preceding base or group exactly `n` times, `{n,}` at least `n`
(`n >= 0`), `{n,m}` between `n` and `m`. `^` and `$` tie a branch to the 5' and 3' end of `s`;
without them the branch may occur anywhere. Examples: `"A{5}|T{5}|C{5}|G{5}"` (a run of five),
`"^S{2}"` (starts with two G/C), `"CCAN{6}TGG"`, `"^N{1,}$"` (only definite bases, i.e. no `N`).

**`max_tandem_repeat(s, unit:)`** (D163) answers "is a short motif repeated in a row"
with one number, for every motif at once: `require repeats < 3` with
`measure repeats = max_tandem_repeat(site, unit: 3 nt .. 4 nt)` is "no 3-4 nt motif three
times in a row". For a unit length `k`:

- A **unit** is `k` consecutive bases of `s`, each one of A, C, G, T (lower case is read
  as upper case), that are **not all the same base**. A run of one base is a homopolymer,
  whatever unit length it is read in; `max_homopolymer` measures it, in bases, and a
  protocol that limits both states both. A unit that is itself a repeat of a shorter
  motif is a unit: `ACACACACACAC` is `ACAC` three times (and `AC` six times).
- The **copies** of the unit that starts at position `i` are counted block by block:
  the unit itself is 1, and each following block of `k` bases that equals it adds 1.
  Only whole copies count (`ACGACGAC` holds `ACG` twice), and the count is taken at
  every position, so the phase does not matter (`CGACGACGA` holds `CGA` three times).
- The value is the largest count over every position and every unit length of `unit`;
  it is 1 when `s` holds a unit and none is followed by a copy, and **0** when `s` holds
  no unit at all: it is shorter than the smallest unit length, or every window of a unit
  length has an ambiguous base (`N`) or is one base repeated.

An ambiguous base is part of no unit, so it ends a repeat. `unit: 1 nt` is refused
(`E0207`): a unit of one base is a homopolymer by definition. The measurement is `cheap`
and `native`, linear in the length of `s` for each unit length, and is available for
design-level oligos (section 21.4). The pattern language of `matches` has no
back-reference (`E0510`), so the same statement there is one branch per motif (60 for
3 nt, 252 for 4 nt).

`mapped_genes` counts the distinct genes with a site in the transcriptome, the target included.
The target's own gene is the gene of a `gene` target, the stated gene of a `transcript` target
(section 5.1: sites on another transcript of that gene are sites on the own gene), and for a
`sequence` target the gene whose id is the target's name, if any.

| Parameter | Type | Meaning |
|---|---|---|
| `method` | `end_to_end` \| `local` | `end_to_end`: every site within `mismatches` substitutions, no indels, exhaustive (0.7.0 `aligner: bowtie`). `local`: local alignment heuristic, at most 100 hits (`bowtie2`). |
| `mismatches` | `int` 0-3 | required with `end_to_end`, forbidden with `local` |
| `strand` | `sense` \| `antisense` \| `both` | orientation of the sites counted, relative to `s` |
| `exempt` (opt.) | `copies(kmer: length, shared: float)`, defaults `30 nt`, `0.5` | a gene with a transcript holding at least `shared` (0 < x <= 1) of the target's distinct `kmer`-mers (12-32 nt) is not counted unless it is protein-coding; listed in `.copies` |
| `binding` (opt.) | list of 2 or more `seq` | units of several oligos: `s` must be `site`; each entry is a site part or a `+` of adjacent parts in order (`[site.arm5 + site.arm3, site.primer]`), no part twice. Each entry is searched on its own; a gene counts when every entry has a site on one of its transcripts. Needs `end_to_end`. |
| `max_gap` (opt.) | `length` >= 0 nt | with `binding`: the sites must also lie on one strand, not overlapping, within this distance |
| `expression` (opt.) | sample | off-target genes below the sample's thresholds are not counted; listed in `.unexpressed` |
| `search` | `exhaustive` \| `budgeted` | local alignment only (`budgeted` with `end_to_end` is `E0528`). `exhaustive` (default): every qualifying alignment the seeds reach (`native-local.md` 3). `budgeted`: the in-process search bounds its work per sequence, like Bowtie 2, and may miss sites in repeats and alignments without a long exact run (`native-local.md` 6; note `W0019`); about 6 times faster on a genome. Bowtie 2 (`--backend external`) runs the same either way |

Detail columns (output only, not usable in expressions): `.off_targets`, `.copies`,
`.unexpressed`, `.hit_transcripts` (sample of level `transcripts`); `mapped_sites`: `.sites`.

A measurement on an index-dependent sequence is itself index-dependent (section 7).

### 9.1 Measurements against named subjects

The off-target measurements search the whole reference and count by gene. These three
measure one oligo against molecules the protocol names, the **subjects**: another isoform,
a family member, a miRNA relative, a vector, a pseudogene. They need no index.

```upl
measure leak   = subject_bound(probe, on: sibling_targets())            // the other isoform
measure near   = subject_mismatches(rc(site), on: rna(relatives.avoid)) // a sequence per target
measure vector = subject_dg(probe, on: dsdna("GGATCC...AAGCTT"))        // a given duplex DNA
measure both   = subject_bound(arm_3, on: transcript("ENST00000348035", of: RAC1))
require leak <= 5 %          // must not bind
require near >= 3            // at least three mismatches to the nearest relative
require both >= 90 %         // must also bind
```

**The oligo.** `s` is the oligo as synthesised, 5'->3': a probe, an arm, `rc(site)`. It is
never the site. The measurements have no `strand:` argument because there is one reading:
the oligo binds where it pairs, antiparallel, that is where a subject strand holds the
reverse complement of `s`. Passing the sense sequence is the one mistake to make, and it is
reported: when every piece of the site in `s` is in sense orientation and a subject is a
single strand of the same sense (an `rna(...)`, or a subject read from a target or from the
reference with `target: rna`), the call is an error (`E0550`, check 49) with the fix
`rc(...)`. With `target: cdna` the rule is the same and the orientations are the other way
round (below).

**Subjects.** `on:` is required and takes one subject or a list. A subject says what
molecule it is; a bare sequence is not accepted (`E0200`).

| Subject | The molecule | Strands the oligo may pair with |
|---|---|---|
| `rna(SEQ)` | the RNA `SEQ`, 5'->3' as written (in DNA letters) | as written; RNA/DNA parameters |
| `dna(SEQ)` | the single DNA strand `SEQ`, 5'->3' as written | as written; DNA/DNA parameters |
| `dsdna(SEQ)` | the double-stranded DNA of which `SEQ` is one strand | both; DNA/DNA parameters |
| `target(NAME)` | the sequence of the target `NAME` of this protocol: the literal of a `sequence` target, the region of a `region` target (+ strand), each chosen transcript of a `gene` target and the transcript of a `transcript` target as full spliced sequences 5'->3' (whatever the source: `cds()` and `utr()` choose windows, not the molecule) | by `target:` (below) |
| `transcript("ID", of: GENE)` | the transcript `ID` of the annotation, full spliced sequence; no target is needed. `ID` and `GENE` as for a `transcript` target (section 5.1): the id as written or without its version, a written version checked (`E0609`), the gene required and verified | by `target:` |
| `sibling_targets()` | for a `transcript` target: every other `transcript` target of the protocol that states the same gene. Nothing for another kind of target | by `target:` |
| `sibling_transcripts()` | for a `gene` or `transcript` target: every transcript the annotation has for its gene other than the ones the target is tiled over. Nothing for another kind of target | by `target:` |

`SEQ` is a sequence literal or a `seq` or `seq[n]` column of a table (`TABLE.column`: the
value of the candidate's target; a list gives one subject per element; an empty sequence
gives none). It is a constant of the target and never depends on the candidate (`E0551`).
One element of a list column (`TABLE.column[2]`) cannot be named in this version, although
it is a constant: a list column is read whole (`E0551`, which says so).

`target:` (`rna` | `dna` | `cdna`) says what a subject read from a target or from the
reference is: `rna`, the sequence is an RNA, read as written with the RNA/DNA parameters;
`dna`, it is a double-stranded DNA, read on both strands with the DNA/DNA parameters;
`cdna`, it is the first-strand cDNA of that transcript, one DNA strand, the reverse
complement of the spliced sequence, with the DNA/DNA parameters. Left out, it comes
from the `experiment` block or the source, as for the other thermodynamic measurements
(section 18); when neither says it and such a subject is named, the call is an error
(`E0531`). It does not apply to `rna`, `dna` and `dsdna`, which say it themselves.

**Subjects on a cDNA target.** Under `experiment { target cdna }` (section 18) the probes
are hybridised to reverse-transcribed cDNA, so a transcript named as a subject is met as
its cDNA:

```upl
experiment {
  target cdna
  hybridize padlock at hyb
}
part arm_3 = site[1 .. 15]                                   // sense: the padlock binds cDNA
// The other isoform, as its first-strand cDNA: the reverse complement of ENST00000348035,
// one DNA strand, DNA/DNA parameters. `arm_3` is in sense, so it is the probe side.
measure leak = subject_bound(arm_3, on: transcript("ENST00000348035", of: RAC1))
measure sibs = subject_mismatches(arm_3, on: sibling_targets())   // each sibling's cDNA
measure mir  = subject_dg(rc(site), on: rna(relatives.avoid))     // a given RNA: unchanged
```

| Subject under `target: cdna` | The molecule | Strands |
|---|---|---|
| `transcript(...)`, `target(...)`, `sibling_targets()`, `sibling_transcripts()` | the first-strand cDNA of each transcript: the reverse complement of its full spliced sequence, a single DNA strand | that strand only; DNA/DNA parameters |
| `rna(SEQ)`, `dna(SEQ)`, `dsdna(SEQ)` | as in the table above: they say what they are | unchanged |

The same-sense mistake is the inverse one: a cDNA is the antisense of the transcript, so
the copy of the subject is `rc(site)`. When every piece of the site in `s` is a reverse
complement and a subject is read from a target or the reference with `target: cdna`, the
call is `E0550`; when `s` is written `rc(X)` the fix is `X`. The sense sequence against a
given `rna(...)` stays `E0550` whatever the target type: an RNA is an RNA. In the lock and
in `summary.json` such a subject is labelled `first-strand cDNA of transcript ID` (or `of
target NAME (ID)`), `molecule: dna`, `strands: as_written`, with the checksum of the cDNA
sequence. `cdna` needs a spliced-RNA source (`E0540`, section 18), so a `sequence` or
`region` target is never read this way.

A subject is a sequence, not a set of candidates. All subjects are read when the plan is
bound to the reference, before any window is cut, so two targets may name each other and
nothing depends on the order of the targets.

**A target is never its own subject.** On the candidates of target `X`, `target(X)` gives
nothing, and so does `transcript(...)` when it names the transcript of the `transcript`
target `X`. `on: [target(A), target(B), target(C)]` therefore reads "each of the three
against the other two". A sequence named twice for one target is one subject. A measurement
that has no subject for any target of the protocol is an error (`E0552`); a target without
a subject gets the values below.

**Values.** Over the subjects of the candidate's target, the strongest binding:

| Measurement | Value | Without a subject |
|---|---|---|
| `subject_mismatches` | the fewest mismatching positions when the reverse complement of `s` and a subject strand are laid on each other without gaps, the shorter over its whole length on the longer; the minimum over placements, strands and subjects. A letter outside `ACGT` on either side is a mismatch. No placement overhangs: a 20-nt probe that pairs with a 21-nt subject over 19 nt with 2 mismatches and has its last base beyond the subject's end is not laid that way, so the value is that of the best placement that fits (14 in the miR-16 / miR-195 case), while `subject_dg` of the same pair shows strong binding (about -17 kcal/mol): for subjects about as long as the oligo, read `subject_mismatches` together with `subject_dg` or `subject_bound`, or measure a part of the oligo that fits inside the subject | the length of `s` |
| `subject_dg` | the free energy at `at` of the most stable duplex of `s` anywhere on a subject strand, loops and mismatches included; the minimum over strands and subjects; 0 when no duplex is more stable than the free strands | 0 kcal/mol |
| `subject_bound` | the bound fraction of that most stable site at `at` and its `probe` concentration, the probe's own hairpin competing; with `wash`, the smaller of the fractions at the hybridisation and at the wash; the maximum over strands and subjects | 0 |

The duplex model, its loop limit, its salt correction and the bound fraction are those of
the off-target measurements (`thermo.md` 12, 15): for a probe and a transcript on which both
apply, `subject_dg` is the energy `offtarget_dg(exclude: none)` reports for the probe's most
stable site on that transcript (tested). The off-target recall finds a site only from an
exact seed and only above `min_bound`; the subject search has neither, so it also gives the
energy of a site the recall leaves out. `subject_dg` and `subject_bound` are undefined (and
fail every comparison) for an `s` with a letter outside `ACGT`.

**What the numbers do not say.** One number is one oligo on one site as one helix.

- `subject_bound` is the strongest site of a subject, not the sum over its sites.
- Two arms of a padlock are measured one at a time. The cooperative binding of both arms of
  one molecule across its backbone is not modelled: `subject_bound(arm_3, ...)` above 0 with
  `subject_bound(arm_5, ...)` at 0 does not say that the padlock stays on the subject, and
  measuring `arm_5 + arm_3` as one oligo measures a helix across the nick, with the loop
  limit of the model (6 nt), not a padlock.
- Ligation is not modelled: neither whether two arms end next to each other on the subject
  nor how strongly a ligase discriminates against a mismatch at the junction. A terminal
  mismatch lowers the duplex energy by its nearest-neighbour term and nothing more.
  `subject_mismatches` of a short arm end (`arm_3[-8 .. -1]`) says whether the bases at the
  junction match; it does not say whether the ligase joins them.
- Structure of the subject, competition between subjects and their abundance are not
  modelled.

**Cost.** `subject_mismatches` is of the class of `fold`, `subject_dg` and `subject_bound`
of the class of an alignment (`plan.md` 1): time proportional to the length of the oligo
times the total length of the subjects, per distinct sequence. The filters are ordered as
for every other measurement, cheap ones first.

### 9.2 Positions relative to exon-exon junctions

A window of a spliced transcript may cross the places where two exons were joined. Two
measurements say where `site`, or a part of it, lies relative to those junctions, so that a
ligation site can be put on one, a probe can be made to span one, and windows can be kept
off them, without a position computed outside the compiler.

```upl
site = windows(mrna(), length: 40 nt, parts: [up 20 nt, down 20 nt])
measure to_junction = junction_distance(site.up)     // the boundary between `up` and `down`
measure across      = junction_overhang(site)
measure specific    = junction_distance(site.up, absent_from: sibling_targets())

require to_junction == 0 nt       // 1. the part boundary is a junction (a padlock nick)
require to_junction <= 6 nt       //    ... or within 6 nt of one
require across >= 10 nt           // 2. the window spans a junction, >= 10 nt on each side
require across == 0 nt            //    no junction inside the window
require specific == 0 nt          // 3. on a junction the other isoform target does not have
```

**Junctions.** A target has junctions when it is tiled over one spliced transcript: a
`transcript` target, or a `gene` target for which `transcripts:` chose exactly one
transcript, with the source `mrna` or `cds`. Its junctions are the boundaries between
consecutive segments of that sequence that have an intron between them in the genome (two
segments that abut have none). Along the target a junction lies *between* two bases: after
base `p` and before base `p + 1`, in the positions of `start` and `end`. With `cds()` the
junctions are those between CDS segments, which are junctions of the exons.

**The argument.** `s` is `site` or a site part (`E0545`), as for `start` and `end`: the
measurement is about a position on the target, not about a sequence. With `s` on the bases
`a .. b` of the target:

| Measurement | Value |
|---|---|
| `junction_distance(s)` | the smallest `\|p - b\|` over the junctions `p` that count: the distance, in bases, from the boundary after the last base of `s` to the nearest junction, on either side. 0 nt: `s` ends exactly at a junction. **Undefined** when the target has no junction that counts, so every comparison on it fails (section 10) |
| `junction_overhang(s)` | over the junctions that count and lie inside `s` (`a <= p < b`: at least one base of `s` on each side), the largest `min(p - a + 1, b - p)`: the shorter of the two sides, for the junction that leaves the most. 0 nt when no junction lies inside `s`; never undefined |
| `nearest_junction(s)` | the `p` that `junction_distance(s)` is taken to: the position on the target, as `start` and `end` count, of the last base before the nearest junction that counts; of two junctions at one distance the one further 5'. **Undefined** exactly when `junction_distance(s)` is |

**Which junction.** A junction has no name in an annotation, but on one target it has one
position, so `nearest_junction` names it (D161): two candidates of a target have the same
value exactly when their nearest junction is the same one. With a bound on the distance
that is smaller than half the gap between two junctions (`require to_junction <= 6 nt`
where exons are longer than 12 nt) every candidate has the value of the one junction it
lies at, and a selection step takes its number per junction (section 10):

```upl
measure to_junction = junction_distance(site.up, absent_from: sibling_targets())
measure junction = nearest_junction(site.up, absent_from: sibling_targets())
require to_junction <= 6 nt
select { take_best(1, by: homodimer descending, per: junction) }
```

The value is a position, so it also gives the signed offset of the boundary from the
junction (`measure offset = lig_pos - junction`, section 22). It counts the junctions
`absent_from` leaves, like the other two, and reads the same recorded set
(`reference.junctions` of the lock).

Each value is an extremum over the junctions, so a bound on it is an exact statement about
them: `junction_distance(s) <= k` holds exactly when some junction lies within `k` bases of
the end of `s`, `junction_overhang(s) >= k` exactly when some junction has at least `k`
bases of `s` on each side, `junction_overhang(s) == 0 nt` exactly when `s` lies within one
exon. The boundary between two parts is the end of the first, so no second form is needed
for it; the boundary before the first base of the window is not addressed in this version.
A split pair is written with both: `junction_overhang(site) >= 12 nt` and
`junction_overhang(site.left) == 0 nt` asks for a pair around a junction whose left half
lies on one exon.

**Which junctions count: `absent_from`.** Without the argument every junction of the
target's transcript counts. `absent_from:` leaves out the junctions that named transcripts
also have, and takes the transcript-shaped subjects of section 9.1, one or a list:

| `absent_from:` | The transcripts whose junctions do not count |
|---|---|
| `sibling_targets()` | for a `transcript` target: the transcripts of the other `transcript` targets that state the same gene. None for a `gene` target |
| `sibling_transcripts()` | every other transcript the annotation has for the target's gene |
| `transcript("ID", of: GENE)` | that transcript (id and gene as for a subject: `E0553`, `E0620`, `E0621`); it is left out for the target whose own transcript it is, so one list serves several targets |

**The same junction** is the same intron: the same contig and strand, the same last exon
base before it (the donor, in the genome) and the same first exon base after it (the
acceptor). A junction of the target that shares only one side with a junction of the other
transcript (an alternative donor or acceptor; the exon before or after a skipped exon) is
another junction and counts. In an exon-skipping pair all three junctions count: the two
around the included exon for the including isoform, the one that joins its neighbours for
the skipping isoform. An intron the other transcript retains has no junction there, so the
junction of the spliced isoform counts; the retained side has nothing to count (its
specific sequence is the intron, not a junction). Identity is a statement about the
annotation, not about sequence: two different junctions can read the same for several bases
when the exons that follow start alike. Whether the probe binds the other isoform is
measured (section 9.1), not implied.

`absent_from` names transcripts, not targets of this candidate: as for subjects, a target
is never compared with its own transcript.

**Minimum intron length.** A gap between two consecutive segments counts as an intron,
and the boundary as a junction, when it is at least `min_intron` long in the genome: 20 nt
unless the `reference` declaration states another value (`reference hg38(min_intron: 30 nt)`,
section 5; a whole number of nt, 1 or more, else `E0200`). The length of a gap is the number
of genome bases between the two segments. Segments that abut (0 nt) never have a junction;
`min_intron: 1 nt` counts every other gap, as the compiler did before the setting existed.

An annotation holds gaps that are not introns. Ensembl 113 for GRCh38 has 79 of 1 to 19 nt
among its 1,776,466 exon-exon gaps (57 of 1 to 5 nt, 32 of them of 1 nt; 22 of 6 to 19 nt):
those in protein-coding transcripts (46) mark a translational frameshift or a correction of
the genome sequence (for example in OAZ3 and FOXO6), the others are gaps in the alignment
of pseudogenes and a few lncRNA models. Their ends are not splice sites (5 of the 50
distinct ones read GT..AG or GC..AG), and the mature RNA most likely still has the bases
the annotation leaves out. The spliceosome needs more than that: the shortest introns
documented as spliced are around 30 nt, and from 30 nt up the annotated gaps mostly have
canonical ends (10 of 20 distinct ones at 30 to 34 nt, 21 of 29 at 35 to 39 nt, 99 % at 65
to 99 nt). The default lies below every such intron and below the 26-nt intron of XBP1 that
IRE1 removes (not spliceosomal, and a real junction of the spliced mRNA, annotated in
ENST00000344347); the 19 gaps of 20 to 29 nt that remain are that one and 18 in
pseudogene and processed-transcript models.

A gap shorter than `min_intron`:

- **is no junction for either measurement, under any `absent_from`.** The two segments
  around it are one exon: `junction_distance` is taken to the nearest junction that is
  left, `junction_overhang` of a window across the gap is 0 nt unless another junction
  lies inside it, and a target all of whose gaps are short has none (`W0606`).
- **does not change the windows.** `mrna()` and `cds()` cut the same windows from the same
  sequence as before, the annotated one, which lacks the bases of the gap; the window
  columns (`segment`, `genome_start`, `genome_end`) still show two segments. So a window
  across the gap now passes `junction_overhang == 0 nt` and is designed against a sequence
  that, for a frameshift device, the mature RNA does not have (the RNA has the skipped
  base; the probe meets it with a one-base bulge). The measurements do not remove such
  windows; a protocol that must not have them says so with the position the warning
  gives, for a gap after base 260: `require end(site) <= 260 nt or start(site) > 260 nt`.
- **is reported.** Binding prints one warning for the run (`W0607`) that lists, per
  target, each gap left out: its position on the target, its genome coordinates as a
  junction is written, and its length. No warning without such a gap.
- **is recorded.** The lock has `reference.min_intron` when the protocol states the
  value or when a gap was left out, and `reference.excluded_gaps` with the gaps per target
  in the second case (`lock.md` 1). A run that states nothing and meets no short gap has
  neither key: its lock is the lock it had before the setting existed. `explain` shows the
  value and whether it was written (`explain.md`), `fmt --explicit` writes the default
  on the `reference` of a protocol with a junction measurement, and the plan carries the
  value when it is written (`plan.md` 7).

`E0614` (below) is unchanged: it asks whether the annotation has any gap at all between two
exons, which tells a genome annotation from a transcriptome.

**Where the measurements are rejected.** A measurement is taken for every target, so every
target must have an exon structure:

| Case | Result |
|---|---|
| source `utr`, `genome` or `literal`; a `sequence` or `region` target | `E0546` at check: no junctions exist there |
| a `gene` target with `transcripts: all`, written or by default | `E0547` at check. The merged exon model has no window across a junction and no position that belongs to one transcript, so both measurements would be constant; choose one transcript (`mane`, `canonical`, a list) or name it as a `transcript` target. A protocol of `transcript` targets only is accepted with `mrna()` as it stands |
| a `gene` target for which `canonical` or `mane` finds several tagged transcripts | `E0613` at binding (stopped at `validate_targets`) |
| a reference whose annotation has no intron in any transcript, which is what `genome add --transcriptome` registers (every record a single-exon transcript on a contig of its own) | `E0614` at binding. Without it `junction_overhang == 0 nt` would pass windows that do cross a junction in the genome |
| a target whose transcript has one exon, or of whose junctions `absent_from` leaves none | not an error: `junction_distance` is undefined and `junction_overhang` 0 nt for that target, and binding says so with one warning per target and setting (`W0606`) |

**Plan.** Both are `cheap` measurements of the back end `native`: they compare two integers
per candidate with a short sorted list per target, and read nothing but the positions that
`extract` defines. No window source restricted to junctions exists: the pass `filters`
(`plan.md` 4) puts a requirement on them with the other cheap filters, before every fold
and every alignment, and a sequence is built only in front of the first measurement that
reads it, so the candidates that reach an expensive measurement are already the junction
windows. `examples/isoform_padlock.upl` plans as

```
n0   extract  site[40] = windows(mrna(transcripts: all), length: 40 nt, step: 1 nt); parts site.up[20], site.down[20]
n1   measure  to_junction: length = junction_distance(site.up, absent_from: sibling_targets())  [cheap; native; ...]
n2   filter   to_junction == 0 nt  [waits for to_junction (n1)]
n3   measure  genes: int = mapped_genes(site, method: end_to_end, ...)  [align; transcriptome/end_to_end; ...]
```

Enumerating the windows of a transcript costs one row per start and layout; of a 10 kb
transcript with one layout that is 10,000 rows, each removed by `n2` after one comparison.

**Lock.** The junctions that count are recorded per `absent_from` setting and target
(`lock.md` 1, `reference.junctions`), each with its position on the target and its genome
coordinates. `sibling_transcripts()` makes the result depend on every transcript of the
gene; a locked run against an annotation in which one of them gained or lost the junction
stops before any window is cut.

## 10. Requirements and selection

`require Cond` keeps a candidate only if `Cond` holds. All requirements are applied, as one
conjunction, before `select`. In `Cond`, names are measurements (not index-dependent); both sides
of a comparison have the same type; `x in a .. b` means `a <= x and x <= b`; a bare `Expr` atom
must be `bool`. A candidate whose measurement is undefined fails every comparison on it.

The checker knows the range of each built-in measurement and compares constant bounds with it
(check 34):

| Measurement | Range | Reported |
|---|---|---|
| `gc`, `base_fraction` | 0 .. 1 | `E0219`, `W0015` |
| `max_homopolymer`, `max_tandem_repeat`, `max_window_count`, `mapped_genes`, `kmer_count` | 0 and above | `E0219`, `W0015` |
| `mapped_genes` of `site` or a site part, when the own gene is certain to be counted (below) | 1 and above | `E0219`, `W0015` |
| `mapped_sites` | 0 .. 100 | `E0219`, `W0015` |
| `fold` | 0 kcal/mol and above | `E0219`, `W0015` |
| `hairpin_dg`, `dimer_dg` | 0 kcal/mol and below | `E0219`, `W0015` |
| `bound_fraction`, `specificity` | 0 .. 1 | `E0219`, `W0015` |
| `offtarget_dg` | 0 kcal/mol and below | `E0219`, `W0015` |
| `offtarget_load` | 0 and above | `E0219`, `W0015` |
| `subject_mismatches` | 0 and above | `E0219`, `W0015` |
| `subject_dg` | 0 kcal/mol and below | `E0219`, `W0015` |
| `subject_bound` | 0 .. 1 | `E0219`, `W0015` |
| `spread` | 0 and above; of fractions 0 .. 1 | `E0219`, `W0015` |
| `count(c1, ..., cn)` (section 22.2) | 0 .. n | `E0219`, `W0015` |
| `junction_distance`, `junction_overhang` | 0 nt and above | `E0219`, `W0015` |
| `nearest_junction` | 1 nt and above | `E0219`, `W0015` |
| `length` | 1 nt and above | `E0219` only (`W0101`/`W0102` of the plan decide the rest from the static lengths) |
| `tm` | -100 C .. 200 C (what is plausible) | `E0219` only |

`require gc in 40 .. 60` is therefore an error: a fraction is never 40. A percentage is written
with its unit or as a fraction, `gc in 40 % .. 60 %` or `gc in 0.40 .. 0.60` (`40 %` is the
`float` 0.40, section 1). `rna_dna_dg37`, `duplex_dg`, `self_match`, `start`, `end` and external measurements
have no known range.

`mapped_genes` counts the target's own gene (section 9), so the count of a window of the
target is never 0 and `require genes <= 0` or `genes < 1` removes every candidate. The
checker says so (`E0219`; `genes >= 1` is `W0015`) only where the own site is certain to be
found: the measured sequence is `site` or a site part; the source is `mrna`, `cds` or `utr`
and every target is a `transcript` target or a `gene` target tiled over one transcript
(`transcripts: canonical`, `mane` or a list; with `all` a window of the merged exon model
need not lie on any one transcript); the search is `method: end_to_end` with `strand: sense`
or `both`, without `binding`. Everywhere else (a `sequence` or `region` target, an oligo or
`rc(site)` as the sequence, `strand: antisense`, `method: local`, `binding`) the range
starts at 0. (A window with an `N` of the reference can still miss its own site; such a
window is no probe.)

`select { ... }` runs its steps **top to bottom**, each per target unless stated; a step may
appear more than once. Parameters are required unless marked opt. or given a default in section 12. Without `select`, every candidate that passes the requirements is emitted.
After the last step, units are numbered (`index`, from 1) along each target, index-dependent parts and
measurements are built, and the table is written in the order the last step left it.

| Step (0.7.0 name) | Parameters | Effect |
|---|---|---|
| `avoid_clusters(m, on_target:, density:, upstream:, downstream:, overlap_target:)` (`avoid_otp`) | `m`: a `mapped_sites` measurement, or a non-empty list of them whose hits are pooled (`[sites_a, sites_b]`, one per oligo of the unit); `on_target`: map target -> list of region strings; `density`: `float`; `upstream`, `downstream`: `length`; `overlap_target`: `true`\|`false` (0.7.0 `avoid_target_overlap`) | For each target in the map, removes units whose off-target genome hits cluster with other units' hits (hits per nt within the search range >= `density`). Targets not in the map are untouched. Needs `genome` source. Adds `on_target`, `off_target`, `target_ratio`. |
| `spacing(gap, overlap:, prefer:)` (`remove_overlap`) | `gap`: `length` >= 0 nt, or `overlap`: `length` >= 0 nt, exactly one of the two; `prefer` (opt.): numeric measurement, lowest wins | Visits candidates by start along the target and keeps one when it starts more than `gap` after the end of the last kept one (first fit from the 5' end); `overlap: o` is a gap of `-o`: a kept window may share up to `o` nt with the last kept one (0.7.0 negative `location_interval`). Among candidates of one start: lowest `prefer`, else the shortest. Identical sequences of a target are one oligo, kept once; it occupies all its sites (with `overlap`, as 0.7.0, each site is checked against the nearest kept site that starts before its end plus the gap). |
| `pool_limit(m..., max_per_gene:, rank:)` (`off_target_pool`) | one or more `mapped_genes` measurements; `max_per_gene`: `int` >= 0; `rank` (optional): list of sort keys `[m ascending, n descending]` | Visits the units of each target from best to worst and drops a unit when one of its off-target genes is already hit by `max_per_gene` kept units. Best to worst is the order of `rank` (stable, each key in its own direction, undefined values last), or the current order without `rank`. The kept units stay in the order they had: `rank` decides who is kept, never where a row stands. |
| `cross_hybridization(identity:, coverage:, min_length:, strategy:, search:, oligos:, allow:)` | `identity`, `coverage`: `float` 0-1; `min_length`: `length` >= 4 nt; `strategy`: `by_degree` \| `by_larger_region`; `search`: `seeded` (default; blastn-short as in U-Probe 0.7.0, so it runs blastn, under every back end) \| `exhaustive` (in process, every conflict of blastn and more, `cross-hybridization.md`); `oligos`: list of oligos or parts; `allow` : list of `within_unit(a, b)` / `across_pool(a, b)`, `a`, `b` oligos or parts | Whole set. Aligns the listed sequences against each other's reverse complements and removes units until no pair meets all three minima, except alignments lying inside an allowed pair of sequences. |
| `dimer_limit(oligos:, at:, wash:, max_bound:, strategy:, allow:)` (no 0.7.0 name) | `oligos`: list of oligos or parts (default from `experiment`, section 18); `at`, `wash` (opt.): conditions (default from `experiment`); `max_bound`: `float` above 0, at most 1; `strategy`, `allow`: as `cross_hybridization` | Whole set. The thermodynamic successor of `cross_hybridization`: for every pair of listed sequences of the pool (a sequence with itself included) the most stable DNA/DNA duplex (`thermo.md` 4) at `at`; a pair conflicts when the bound fraction of that duplex at the `probe` concentration is at least `max_bound` (and, with `wash`, also at the wash). Removes units as `cross_hybridization`; same report, with the pairs evaluated and the time. |
| `offtarget_pool(m, max_probes:, min_value:, rank:)` (no 0.7.0 name) | `m`: an `offtarget_load` or `specificity` measurement; `max_probes`: `float` >= 0; `min_value` (opt.): `float` >= 0, needs `expression` on `m`; `rank` (opt.): sort keys | Whole set. Visits the units as `pool_limit`; drops a unit when it would raise the summed bound fraction of the kept units on an off-target transcript above `max_probes` (`thermo.md` 12). |
| `take_evenly(count, per_target:, per:)` (`equal_space`) | `count` (opt.): `int` >= 1; `per_target` (opt.): map target -> `int`; at least one of the two; `per` (opt.): a discrete measurement, the group (below) | Keeps that many units at evenly spaced ranks along the target (first and last kept); fewer candidates: all kept, target status `partial`. A target with no number keeps all. |
| `take_uniform(count, per_target:, by:, normalize:, iterations:, seed:)` (`homogeneity`) | `count`, `per_target` as above, both opt.; `by`: map measurement -> weight (`float` >= 0, one > 0); `normalize`: `minmax` \| `zscore` \| `none`; `iterations`: `int` >= 0; `seed`: `int` >= 0 | Keeps the units whose weighted measurements are least dispersed. |
| `take_best(count, per_target:, by:, per:)` (no 0.7.0 name) | `count`, `per_target` as for `take_evenly`, at least one of the two; `by`: one sort key (`by: m ascending`) or a non-empty list of them (`by: [m ascending, n descending]`), numeric measurements; `per` (opt.): a discrete measurement, the group (below) | Per target, keeps the `count` best units: best to worst is the order of the keys (each in its own direction, undefined values last); units equal on every key are ranked by their start along the target, then by their candidate number (extraction order), so the choice never depends on the order the table is in. The step only removes: the kept units stay in the order they had (`order` afterwards to sort them). Fewer candidates: all kept, target status `partial`. A target with no number keeps all. Identical oligos at several sites are separate units here: put `spacing` first, which keeps each once. |
| `order(m ascending, n descending, ...)` (`sorts`) | one or more sort keys | Stable sort of the whole table by the keys, in order. |
| `isoform_coverage(min_probes:)` | `int` >= 1 | Evaluation only: removes nothing. Reports, per target, the share of annotated isoforms bound by at least `min_probes` final units. Must be the last step; needs a `gene` source. A unit binds an isoform when the binding region of its oligos occurs in it exactly; the step reads that region from the oligo expressions (`rc(site)` or `rc(site.PART)` operands, directly or through a `part`; with a transcript target also `rc` of a concatenation of whole parts, `rc(site.a + site.b)`) and reports `insufficient_data` when it cannot (check 48: `W0021`, with a transcript target `E0538`). For a `transcript` target: over the transcripts of its gene (section 5.1). |

`true` and `false` are enumeration words of `bool` parameters, not expressions.

**Groups within a target: `per:`** (D162). `take_best` and `take_evenly` select per
target. With `per: KEY` they select per target *and value of `KEY`*: the units of a target
that have one value of the measurement `KEY` are a group, and the step does within each
group what it does within a target without the argument.

```upl
measure junction = nearest_junction(site.up, absent_from: sibling_targets())
select { take_best(1, by: [lig_class descending, homodimer descending], per: junction) }
```

"One probe per junction" of a target with several junctions; `per: exon_class` with a
`count(...)` or `lookup` measurement groups by a class the protocol defines.

- **The key** names a measurement that is discrete and row-wise (check 77): an `int`, a
  `bool`, or a length that is a whole number of nt by construction, which is a position
  or length a built-in function gives (`start`, `end`, `length`, `junction_distance`,
  `junction_overhang`, `nearest_junction`, a `spread` of them) or arithmetic over such
  values, whole literals and table columns whose cells are all whole numbers, with `+`,
  `-`, `*`, `abs`, `min`, `max` (not `/`).
  A `float`, a temperature, an energy, a concentration and a length that may be
  fractional are `E0507`: equal values of a computed fraction are an accident, and a
  class is written with `count` or `lookup`. The key is not index-dependent (`E0506`:
  groups exist before the units are numbered) and not a measurement of a design-level
  oligo (`E0569`).
- **The number** is that of the target, for every group of it: `count`, the target's
  `per_target:` entry or its table cell (`take_best(panel.per_junction, by: ..., per:
  junction)`). A group with at most that many units keeps them all.
- **The groups** are the values that occur among the units that reach the step. The units
  whose key is undefined are one group. A value that no unit has is no group: the step
  cannot know that a junction is left without a probe, so with `per:` a target has no
  requested number, its status is `ok` when it has a unit, and `summary.json` reports no
  shortfall for the step; whether every junction has its probe is read from the key
  column of the table.
- **Order.** The step only removes: the kept units stay in the order the table had, also
  for `take_evenly`, whose ranks are taken along the target within each group. Ties of
  `take_best` are decided as without `per:`.
- **`distinct`** (section 21.9). A count per group bounds a group, not a target, so a step
  with `per:` gives no static bound on the units of a target: `distinct(list, index)`
  needs a step without `per:` after it (`take_best(1, by: ..., per: junction)` then
  `take_evenly(4)`), or it is `E0576`.
- **`relax`** (section 16). The threshold of `relax` stays a count per target. A level
  fills within the groups: a group with more rows than its number keeps the units of the
  earlier levels and takes what is missing from the new candidates, as a target does
  without `per:`.
- `take_uniform` has no `per:` (`E0302`): its search and its report in `summary.json`
  are those of U-Probe 0.7.0, per target. `spacing`, `pool_limit` and the whole-set steps
  have none either; a spacing per group is not a spacing along the target.

**Per-target parameters.** An `int` or quantity column of a table may be written (a) as a slice
position (section 7), (b) wherever a select step takes an `int`, `float` or quantity
(`take_evenly(panel.count)`, `spacing(panel.gap)`), (c) on the right-hand side of a
comparison in `require`, the bounds of `in` included (`require tm >= panel.min_tm`), and
(d) as an operand of a measure expression (`measure room = panel.max_tm - tm`, section
22.6), which is also where a list column of numbers is read. The value
is that of the row the candidate's target binds; the table must be bound by every target
(check 15). Types and units are checked as for a literal, and the stated bounds of a parameter
are checked for every row. A number column is not accepted on the left of a comparison (name
the expression in a `measure`), as an
argument of a measurement function, `conditions`, `sample`, `modify` or `summary` (`E0412`), nor as an
argument of `windows(...)` or its source in this version (`E0411`: windows are produced once,
with the same lengths for every target; a part length `parts: [name TABLE.column]` included,
which the parser reports with the same code). `int` columns may also be used in `int` arithmetic of
a `part` or `oligo` (`cycle(code.readouts, code.offset + 1)`); a list index `list[i]` stays a
constant.

## 11. Output, summary and provenance

`emit a, b` names the oligos that are synthesised per candidate. Together they are the unit:
one row of `probes.tsv` holds one unit, with a column for every emitted oligo, every `part`
and every `measure` (and its detail columns), plus the standard position columns. An `oligo`
built per candidate that `emit` does not name is an error (`E0104`). A design-level oligo
(`oligo NAME per ...`, section 21) is synthesised too, once per instance and not per unit:
it is not named by `emit` (`E0565`) and is written to the second table,
`<protocol>_design_oligos.tsv` (section 21.3), not to `probes.tsv`; neither is a part or a
measurement that only design-level oligos read.

`summary(columns: [...], stats: [...], report: rna | dna | none, embed_raw: true | false)`:
`columns` are measurements summarised in `summary.json`; `stats` is a list from `count mean std
min max median q25 q75 range`; `report` selects the HTML report; `embed_raw` embeds the raw
candidate table. `summary` and each of its arguments are optional (defaults in section 12): without it, every
numeric measurement is summarised and no HTML report is written.

Provenance columns. For every unit the executor adds, after `start`, `end` and `index`, where
the window comes from in the reference. `start` / `end` are always the position on the target
model: the literal sequence, the region, the merged exon (or CDS) model of the gene in 5'->3'
order, or the spliced transcript when one transcript is tiled.

| Column | Sources | Content |
|---|---|---|
| `transcripts` | `mrna` `cds` `utr` | transcript ids the window lies on, sorted, joined by `;` |
| `segment` | `mrna` `cds` `utr` | `chrom:start-end(strand)` of the annotation segment, GTF chromosome name; several joined by `;` in 5'->3' order on a spliced transcript |
| `segment_start`, `segment_end` | `mrna` `cds` `utr` | 1-based inclusive position within `segment` |
| `chrom`, `strand` | `genome` `mrna` `cds` `utr` | FASTA sequence name; `+` or `-` |
| `genome_start`, `genome_end` | `genome` `mrna` `cds` `utr` | smallest and largest reference coordinate covered, 1-based inclusive |

Multi-site units. `spacing`, `take_evenly`, `take_uniform`, `cross_hybridization` and
`dimer_limit` keep a unit that occurs at several sites of its target once (identical windows
of a tandem or internal repeat; for the last three: identical emitted oligos). When a kept unit
binds several sites, the table ends with two more columns, as `avoid_clusters` adds its own:
`n_sites` (`int`, the number of distinct sites) and `sites` (`start-end;...` along the target,
sorted; a unit with one site lists its own). They are absent when no kept unit binds two
sites; `summary.json` then has no `multi_site_oligos` warning either. The steps that keep one
row per unit (`take_uniform`, `cross_hybridization`, `dimer_limit`) also list on that row the
transcripts of all rows of the unit.

Modifications. An emitted oligo with a `modify` has one more column, `OLIGO.modifications`,
directly after the column `OLIGO`; the sequence column is the plain sequence as before. The
column and its content are those U-Probe writes for the `modifications` of a probe, with one
more key for the sites on a base: a cell is a JSON array (keys in the order below, separated by `, ` and `: ` as
U-Probe writes them) with one record per modified site of that row's oligo, the 5' end first, the
internal sites in 5'->3' order (a base before the bond after it), the 3' end last.

| Key | Content |
|---|---|
| `probe` | the name of the oligo |
| `type` | the kind (section 7.1): `phosphate`, `fluorophore`, `nucleotide`, ... |
| `position` | `5prime`, `3prime` or `internal` |
| `name` | the name within the kind, for the kinds that have one; from a `text` column, the value of the target's row |
| `at_base` | `internal`, on a base: its number, 1-based from the 5' end of the oligo |
| `after_base` | `internal`, between two bases: the number of the base before the bond |

`[{"probe": "padlock", "type": "phosphate", "position": "5prime"}, {"probe": "padlock",
"type": "phosphorothioate", "position": "internal", "after_base": 3}]`. Positions are those
of the row's own oligo: a rule (`every`, `each`, `of:`, `boundary`) is written out site by
site, so a row whose sequence has no base that a rule names has no record for that item.
The column is written at `emit` from the finished oligos; it is not a column of the plan,
no measurement or step reads it, and `explain` lists the `modify` it comes from.

`summary.json` has the key `modifications`: per modified oligo the entries as declared
(`position`; `type`; `name`, or `name_from` for a `text` column; for an internal entry
`rule`, the position argument in canonical text, and `of`) and `units`, the number of rows
that carry at least one site of the entry. The key is absent without a `modify`.

A YAML protocol run for the `uprobe` profile is not changed by this: its table is built
from the named columns of `uprobe run` (`yaml.md`) and has no `.modifications` column, as
before.

Design-level oligos (section 21) are not columns of `probes.tsv` and are not named by `emit`:
a protocol that declares one gets a second table, `<protocol>_design_oligos.tsv` (section
21.3). A protocol without one writes no such file.

`literal()` adds none; a literal target next to gene targets has empty cells. The number of
transcripts is the number of ids in `transcripts`. The run also writes `<protocol>.lock.json`
(`lock.md`).

`from "<source>"` may follow a declaration, a target, a table row, an argument or a select step
(grammar: `From`). It has no effect on the design. The compiler keeps every source with the
value it is attached to in the plan (`uprobe explain`), the lock file and `summary.json`. Repeat
`from` to give several sources. Text that explains rather than cites belongs in a comment.

## 12. Defaults

A default is a constant of this specification. It never depends on the machine, the reference,
the source kind or another argument. `uprobe explain` shows every resolved default and
`uprobe fmt --explicit` writes them into the file. These, with the second table below, are
all the defaults; every other parameter is required, or optional in the sense that leaving it out switches a feature off.

| Where | Parameter | Default | 0.7.0 |
|---|---|---|---|
| `windows` | `step` | `1 nt` | same |
| `mrna`, `cds`, `utr` | `transcripts` | `all` | same |
| `genome` | `masked` | `keep` | same |
| `conditions` | `magnesium` | `0 mM` | same |
| `conditions` | `dntp` | `0 mM` | **0.6 mM** (legacy PCR value; all templates set 0) |
| `conditions` | `formamide` | `0 %` | same |
| `sample` | `level` | `genes` | same |
| `sample` | `absent` | `count` | same |
| `tm` | `method` | `primer3` | same |
| `max_homopolymer` | `bases` | `"ACGT"` | same |
| `copies` | `kmer`, `shared` | `30 nt`, `0.5` | same |
| `every` | `start` | `1` | (no 0.7.0 form) |
| `kmer_count` | `k` | `35 nt` | same |
| `kmer_count` | `strand` | `both` | same |
| `avoid_clusters` | `density` | `0.0001` | same |
| `avoid_clusters` | `upstream`, `downstream` | `1_000_000 nt` each | same |
| `avoid_clusters` | `overlap_target` | `true` | same |
| `cross_hybridization` | `identity`, `coverage` | `80 %`, `0 %` | same |
| `cross_hybridization` | `min_length` | `10 nt` | same |
| `cross_hybridization` | `strategy` | `by_degree` | same |
| `cross_hybridization` | `search` | `seeded` | same (0.7.0 has only blastn-short) |
| `mapped_genes`, `mapped_sites` | `search` | `exhaustive` | 0.7.0 runs Bowtie 2 (budgeted by its own design) |
| `cross_hybridization` | `allow` | `[]` | same |
| `dimer_limit` | `max_bound` | `1 %` | (no 0.7.0 step) |
| `dimer_limit` | `strategy` | `by_degree` | (no 0.7.0 step) |
| `dimer_limit` | `allow` | `[]` | (no 0.7.0 step) |
| `offtarget_dg`, `offtarget_load` | `exclude` | `own_gene` | (no 0.7.0 attribute) |
| `offtarget_dg`, `offtarget_load`, `specificity` | `min_bound` | `1 %` | (no 0.7.0 attribute) |
| `offtarget_dg`, `offtarget_load`, `specificity` | `seed` | `exact` | (no 0.7.0 attribute) |
| `offtarget_dg`, `offtarget_load`, `specificity` | `seed_floor` | `12 nt` | (no 0.7.0 attribute) |
| `offtarget_pool` | `max_probes` | `2.0` | (no 0.7.0 step) |
| `take_uniform` | `normalize` | `minmax` | same |
| `take_uniform` | `iterations` | `1000` | same |
| `isoform_coverage` | `min_probes` | `1` | same |
| `summary` | `columns` | every numeric measurement, in declaration order | generated list |
| `summary` | `stats` | `[count, mean, std, min, max]` | same |
| `summary` | `report` | `none` | `rna_report`/`dna_report` by source |
| `summary` | `embed_raw` | `false` | same |

The table above is the signature table of the functions and of `conditions`, `sample` and
`summary` (a test compares the two). Three declarations outside it have defaults of the same
kind, constants of the specification:

| Declaration | Argument | Default | 0.7.0 |
|---|---|---|---|
| the `reference` declaration | `min_intron` | `20 nt` (section 9.2, D95) | (no 0.7.0 setting) |
| a `codebook` | `assign` | `declaration`; with `words:` (a written codebook) the assignment as written (`encoding.md` 4.3, 4.5) | (no 0.7.0 form) |
| a `codebook` | `blanks` | `all` (`encoding.md` 4.4) | (no 0.7.0 form) |
| a `codebook` | `channels` | `1` | (no 0.7.0 form) |
| a `codebook` | `max_shared` | `12 nt` (`encoding.md` 7) | (no 0.7.0 form) |
| a generated table, `orthogonal(...)` | `alphabet`, `rc_free`, `seed` | `"ACGT"`, `true`, `0`; GC unrestricted and the lists empty unless `preset:` gives them (`encoding.md` 4.6) | `generate-barcodes` |

Deliberately without a default, although 0.7.0 has one: `conditions` `temperature`, `sodium`,
`probe` (0.7.0: 37 C, 50 mM, 50 nM, PCR values that are wrong for hybridization);
`mapped_genes` `strand` (0.7.0 `both`, which counts sites the probe cannot bind) and
`mismatches` (applies to one method only); `cross_hybridization` `oligos` (0.7.0: all probes,
which depends on `emit`); `take_uniform` `seed` (0.7.0: unseeded); `take_best` `by` (no ranking is the obvious one);
`spacing` gap; `sample`
`ids` and `value` (0.7.0 reads them off the file).

`on:` of the subject measurements has no default (section 9.1).

`min_probes:` of `codebook` is not a constant either: left out, it is the count of the `take`
step of `select`, and without such a step the check it feeds (`W0853`) is off
(`encoding.md` 4.3).

The `at:`, `target:` and `wash:` of the thermodynamic measurements (those against subjects
included; `target:` also of `subject_mismatches`) and `dimer_limit`, and the
`oligos:` of `dimer_limit`, are not defaults of this table: they come from the protocol's own
`experiment` block or its source (section 18), are shown by `explain` as "from experiment"
and are written out by `fmt --explicit`.

## 13. Static checks

All of these are reported by `uprobe check` with no reference data. Each has a stable code
(`diagnostics.md`). The checker is `crates/upl-check`; `uprobe-upl explain` (`explain.md`)
prints what it resolved.

Syntax and names
1. The file parses; required declarations (`protocol`, `targets`, `site`, `emit`; `reference`
   when something reads it, check 31) are present, single ones are not repeated.
2. Every name resolves in its namespace (protocol names, functions, parameters, enumeration
   words, targets, table rows and columns, site parts); misses get a nearest-name suggestion.
3. No duplicate declaration, parameter, target, table row, column or map key; no transcript
   targeted twice (`E0115`), and the id of a `transcript` target is a string without white
   space (`E0539`).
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
12. Slice bounds are non-zero `int` literals inside the minimum static length of the sliced
    sequence; `a <= b` after resolving negative positions, for every possible length.
13. A list index `list[i]` is a constant in `1 .. n`; an index that depends on `index` must use
    `cycle`.
14. `binding` entries are adjacent site parts in order, each part at most once, at least two.
15. A table read by an expression is bound, with an existing row, by every target.
16. `modify` (section 7.1): one modification per site (`E0408`); `at` is at most and `after`
    below the minimum static length of the oligo, or of the part named by `of:` (`E0409`);
    `of:` and `boundary` name regions of the oligo (`E0554`, `E0555`); a rule names a site
    for every target (`E0556`); two modifications whose sites cannot be told apart statically
    are rejected (`E0557`); each kind stands where it can (`E0310`) and has the position
    argument it needs (`E0559`); a name is usable text (`E0560`); a `text` column is read only as a name
    (`E0558`).
17. `allow` pairs of `cross_hybridization` name oligos, or parts that are concatenation operands
    of an emitted oligo (so that their span in the oligo is known).

Consistency
18. Target kind fits the source (`gene` and `transcript` with `mrna`/`cds`/`utr`, `region`
    with `genome`, `literal()` only with `sequence` targets). `transcripts: canonical`, `mane` or a list is
    written only in a protocol with a `gene` target (`E0537`, section 5.1).
19. The `at:` conditions of a measurement declare every field without a default (`temperature`,
    `sodium`, `probe`) that its method reads.
20. `mismatches` if and only if `method: end_to_end`; `binding` needs `end_to_end` and `site`;
    `max_gap` needs `binding`; `mask` needs `masked: drop`.
21. No index-dependent name is read by `require` or a select step.
22. Select steps: `avoid_clusters` takes a `mapped_sites` measurement and a `genome` source;
    `pool_limit` takes `mapped_genes` measurements; `prefer`, `by` and sort keys are numeric
    measurements; map keys of `per_target` and `on_target` are declared targets;
    `isoform_coverage` is last.
23. Patterns of `matches` follow the pattern grammar; repeat bounds are not reversed.
24. `index` appears only in a `part` or `oligo`; `start`/`end` take `site` or a site part;
    `spread` takes two or more numeric measurements of one type.
25. `spacing` has a gap or an overlap, not both (`E0512`);
    `take_evenly`, `take_uniform` and `take_best` have a count, `per_target` or both; `by` of
    `take_uniform` has a weight above 0, `by` of `take_best` at least one sort key; a sample of level `transcripts` has exactly one id column.
26. A `region` is `"chrom:start-end"` with `1 <= start <= end`.

Plugins and per-target parameters
27. Every `extern` block is well formed: no plugin and no function declared twice; no parameter
    twice, none named `on_error` in a measurement; a measurement has a `seq` parameter and no
    `measure` parameter, a step no `seq` parameter; word sets hold distinct words; a default is a
    constant of the parameter's type; flags are not repeated, `per_target` only on a step,
    `heavy` only on a measurement.
28. A call `plugin.fn(...)` names a declared plugin and one of its functions, a measurement in
    `measure` and a step in `select`; its arguments are checked against the declared signature
    exactly as those of a built-in (checks 6-8), including `on_error: fail | drop`.
29. Conditions passed to an external function declare `temperature`, `sodium` and `probe` (the
    whole record is sent). A function with the flag `reference` needs a `reference` declaration.
30. Number columns of tables appear only where section 10 allows them; slices by a column are
    valid for every row.

Whether a declared plugin is installed and implements the declared signatures is known only at
binding (`uprobe-upl plugin check`, `extern.md`).

Warnings (not errors): an `extern` block none of whose functions is called; a `measure` that nothing reads and `summary` does not list (the default
`columns` lists every numeric measurement, so this needs explicit `columns:` or a `bool`
measurement); a `part`, `table` or `sample` that nothing reads (an unused `conditions` is not
reported: it documents the experiment); a lower-is-better measurement (`fold`, `self_match`,
`kmer_count`, `mapped_genes`) sorted `descending`; `pool_limit` together with `require m <= 1`
on the same measurement (no effect); `mapped_genes` with `method: local` on a sequence whose
maximum length is below 22 nt (never aligns); `mapped_genes` with `strand: both` or `antisense`
on a sense sequence (`site`, a site part or a slice of one); under `experiment { target cdna }`,
`mapped_genes` with `strand: sense` on a sequence whose pieces of the site are all reverse
complements (`W0024`, section 18); each oligo or part that `hybridize` names when every piece
of the site in it has the strand of the target itself, and, when none is named, the emitted
oligos of an RNA protocol that are all single copies of the window (`W0023`, section 18); a `sodium` outside 1 mM - 5 M or a
`probe` outside 0.001 nM - 100 uM (the unit is probably wrong: `sodium: 390 nM`); a sequence
literal with a letter outside `ACGT` in an emitted or design-level oligo, directly or through
a part (`W0022`: an ambiguity code is synthesised as a mix of bases and leaves the thermodynamic
measurements undefined). A literal of `N` only is not reported: it is the placeholder and
spacer convention of the examples (`"NNNNNNNNNNNNNNNNNNNN"` for a primer to be filled in,
`repeat("N", 3)`), to be replaced before ordering. Sequences read from table cells are not
judged. A thermodynamic measurement of an oligo or part that carries a `nucleotide` or a
`spacer` and does not score it is reported (`W0026`, sections 7.1 and 7.2: it is measured as unmodified DNA); a measurement whose LNA positions cannot be placed is reported (`W0040`). An emitted or
design-level oligo without a `modify` that concatenates an oligo with one is reported
(`W0033`, section 7.1: a `modify` is not carried into another oligo).

31. `reference` is declared when a target is a `gene`, `transcript` or `region`, the source is not
    `literal()`, or a measurement, step or external function needs the reference (`E0517`).
32. `relax` (section 16): at least one and at most eight levels, none empty; the threshold is a
    count; every requirement and step of a level replaces exactly one of the protocol and is
    proven to loosen it; the protocol with each level applied passes all the checks above;
    `select` holds only steps that keep earlier units (`E0520`-`E0527`, `W0012`).
33. Table rows and targets (section 5): a row that gives a `seq` column to an emitted oligo
    and is bound by more than one target is a warning (`W0013`) unless the table is declared
    `shared`; a row of a bound table that no target binds is a warning (`W0014`).
34. Requirements against the range of the measurement (section 10): a comparison of a
    measurement with a constant, or `m in a .. b`, that no value of the measurement can satisfy
    is an error (`E0219`); one that every value satisfies, or an `in` with one bound outside
    the range, is a warning (`W0015`). Only conjunctions are judged (not the sides of `or`,
    nor `not`), only the requirements of the protocol (not those of `relax` levels, which
    check 32 compares with them), and only built-in measurements. A `from` clause on the
    requirement changes nothing: a cited bound is judged like an uncited one.
35. Sample files (section 8), when the protocol is a UPL file read from disk: the file exists
    (`E0518`), has the `ids` and `value` columns and a numeric value column (`E0519`). This
    check is made by the front end that reads the file (`upl-front`), which knows its
    directory, not by `upl-check` on the text alone; protocol text without a path, a YAML
    protocol and a sample of an imported library are checked at run time only (`E0754`).

Conditionals and compile-time repetition (section 19)
36. The branches of a conditional are two `seq` or two `int` (`E0870`). Its condition is made
    of comparisons of two ints and of comparisons with a measurement on the left, with the
    types and units of `require` (`E0871`); a measurement it reads is not index-dependent
    (`E0872`). A cycle through a condition is found by check 4.
37. The count of `repeat`, the modulus of `mod` and the bounds of `for` are compile-time
    ints (`E0873`); the count and the modulus are at least 1 (`E0207`), the range of `for`
    is not reversed (`E0208`).
38. `join` and `repeat` make at most 1024 copies of an expression, nesting multiplied
    (`E0874`).
39. A loop variable is not `index`, a protocol name or the variable of an enclosing `join`
    (`E0875`); outside its `join` it is an unknown name (`E0300`).
40. A conditional or `mod` whose value differs between candidates stands inside a sequence
    expression, not in an argument of `windows`, a measurement, a record or a select step,
    nor as a bound of `require` (`E0876`).
41. Checks 12, 13 and 16 use the length interval of a conditional (both branches); the body
    of a `join` passes every check for every value of its variable.

Templates (section 20)
42. A template has a name of the protocol namespace (`E0100`, `E0101`) that is not the name
    of a built-in function (`E0877`; the kinds and rules of `modify` excepted, section 20).
    Its parameters are `seq`, `int`, `float`, `bool` or a
    unit, have no default, have distinct names and are not called `index` (`E0878`).
43. The body is closed: every name it reads is a parameter, a loop variable of a `join` of
    the body or, in call position, a built-in sequence function or a template of the same
    file (`E0879`). It reads every parameter (`E0880`). Its type is `seq` or `int`
    (`E0883`). All other checks of an expression apply to it with each parameter standing
    for any value of its type; a check that needs the value (a slice position against a
    length, a count, the sides of a condition) is made at each call.
44. No template calls itself, directly or through other templates (`E0881`, with the
    cycle); calls nest at most 16 deep (`E0882`).
45. A call gives every parameter exactly once: `seq` parameters by position in the order of
    the declaration or by name, the others by name (`E0200`-`E0202`, `E0205`, `E0302`). An
    unknown template is an unknown function (`E0301`). A template named without a call is
    `E0884`.
46. The body with the arguments of the call passes every check of this section, as the same
    expression written in place of the call would. A problem is reported at the call, with
    the place in the body as a label. One call of the protocol expands at most 1024 bodies,
    and the limit of check 38 counts a parameter that a body reads `k` times as `k` copies
    of its argument (`E0874`).
47. A template that nothing calls is a warning (`W0020`), not in a library.

Transcript targets (section 5.1)
48. `isoform_coverage` can read every emitted oligo: each has an `rc(site)` or
    `rc(site.PART)` operand (directly or through a `part`), and the window is used in no
    other way that binds (a slice, `reverse`, `rc` of a concatenation; in a protocol with
    a `transcript` target `rc` of a concatenation of whole window parts,
    `rc(site.a + site.b)`, is read as `rc(site.b) + rc(site.a)`: D94). Otherwise the step
    reports `insufficient_data` for every target, which U-Probe 0.7.0 does too
    (`python-behaviours.md` 43): a warning (`W0021`) in a protocol of gene targets, where
    that result is kept, and an error (`E0538`) in a protocol with a `transcript` target.
    Like check 35 this check is made by the front end (`upl-front`) for a UPL file read
    from disk: it asks the executor's own reading of the lowered plan, so `check` and `run`
    cannot disagree. A YAML protocol is not looked at.

Measurements against named subjects (section 9.1)
49. The measured sequence is the oligo. When every piece of the site in `s` (through parts,
    slices, concatenations and both branches of a conditional; `rc` turns a piece) is in
    sense orientation and a subject is a single strand of the same sense (`rna(...)`, or
    `target`, `transcript`, `sibling_targets`, `sibling_transcripts` with `target: rna`),
    the call is an error (`E0550`) with the fix `rc(s)`. A sequence without a piece of the
    site, or with pieces of both orientations, is not judged. With `target: cdna` such a
    subject is the first-strand cDNA, the antisense of the transcript, and the error is for
    an `s` whose pieces are all reverse complements (the fix of `rc(X)` is `X`); an `s`
    with a piece under another function (`reverse`) is not judged there.
50. A subject says what it is: `on:` takes subject constructors only (`E0200` for a bare
    sequence), each only there. `target(NAME)` names a declared target (`E0304`); the id of
    `transcript("ID", of: GENE)` is a string without white space (`E0553`); the sequence of
    `rna`, `dna`, `dsdna` is a literal or a `seq` / `seq[n]` table column (`E0551`). A
    subject read from a target or the reference needs `target:` or a protocol that gives it
    (`E0531`).
51. `transcript(...)` and `sibling_transcripts()` need a `reference` declaration (`E0517`).
52. Some target has a subject: a measurement whose subjects are empty for every target
    (`sibling_targets()` without two transcript targets of one gene, `target(X)` in a
    protocol whose only target is `X`, only empty sequences) is an error (`E0552`).

Junction measurements (section 9.2)
53. `junction_distance` and `junction_overhang` take `site` or a site part (`E0545`). Every
    target must be tiled over one spliced transcript: the source is `mrna` or `cds` and no
    target is a `sequence` or a `region` (`E0546`); with a `gene` target, `transcripts:` is
    not `all`, written or by default (`E0547`). `absent_from` takes `sibling_targets()`,
    `sibling_transcripts()`, `transcript("ID", of: GENE)` or a list of them (`E0200`); the
    id is a string without white space (`E0553`); an `absent_from` that names no transcript
    for any target (an empty list, `sibling_targets()` without two transcript targets of
    one gene) is an error (`E0552`).

Design-level oligos (section 21)
54. A design-level oligo reads nothing of a candidate: not `site` or a site part, not a
    measurement (`E0562`), not `index` (`E0563`), directly or through a part. It reads a
    table column only where its level has one: none `per design`, the columns of its own
    table `per row of TABLE`, any column `per target` (every target then binds a row,
    check 15); and another design-level oligo only of a level it can see: a `per design`
    oligo from anywhere, a `per row of T` oligo from the same table or `per target` (the
    row the target binds), a `per target` oligo `per target` (`E0564`). The table of
    `per row of` is a declared table (`E0300`, `E0311`).
55. A design-level oligo is not named by `emit` (`E0565`) and need not be (`E0104` does not
    apply). An oligo `per target` or `per row of T` that reads no table column (no column
    of `T`) has the same sequence everywhere: `W0031`, with the fix `per design`.
56. A measurement that reads a design-level oligo and nothing of a candidate is a
    measurement of that oligo (the first one its arguments read). Its function is one of
    `gc base_fraction length max_homopolymer max_window_count tm fold rna_dna_dg37
    self_match matches hairpin_dg dimer_dg duplex_dg bound_fraction cross_dg cross_bound
    complex_fraction complex_dg complex_occupancy`
    (`E0566` for any
    other and for an external function; section 21.4), and it reads what that oligo's
    level may read (`E0564`).
57. A `require` reads measurements of candidates, or measurements of design-level oligos of
    one level, not both and not two levels (`E0567`).
58. A design-level oligo or a measurement of one is not an argument of a select step, of
    `summary`, of `experiment`, of a level of `relax`, and such a measurement is not read
    by a part, oligo or measurement of a candidate (`E0569`). A candidate's part, oligo or
    measurement may read the design-level *oligo* itself (section 21.2).
59. `accept reference_hits "reason"` (section 21.8) has a reason that is not empty and not
    only white space (`E0570`), and stands on a declaration the reference check reads: a
    design-level oligo, or a table with a sequence column (`seq` or a component type). On
    a `part`, on an oligo built per candidate or on a table without a sequence column it
    is `E0571`.
60. The expression of a `measure` is a call of a measurement function or a measure
    expression (section 22). An operand of a measure expression is the name of a numeric
    measurement, an `INT`, `FLOAT` or `QUANTITY` literal, a parenthesised expression or
    `count(...)`: a `bool` measurement, a call, a table column, a site part, a string, a
    conditional, a slice or `join` is `E0890`. Names resolve as in `require` (`E0300`,
    `E0311`; a cycle is `E0103`); a measurement of a design-level oligo is `E0569`
    (check 58).
61. The operands of `+` and `-` have one dimension; `*` has at most one quantity; `/`
    divides a quantity by a plain number or by a quantity of its dimension, and never two
    temperatures (`E0891`; the table of section 22.1).
62. A divisor that is a constant zero is `E0892`. An expression that reads no measurement
    is `E0893`.
63. `-` between two operands, `*`, `/` and `count(...)` stand only in a measure
    expression, outside the arguments of a call and outside the conditions of `count`
    (`E0894`).
64. The conditions of `count` are checked as those of `require` (`E0203`, `E0204`,
    `E0214`, `E0219`, `W0015`), except that a condition may read an index-dependent
    measurement: the count is then index-dependent itself, as any measure expression that
    reads one (and `E0506` where a `require` or a step reads it).
65. The map of `lookup` has at least one key; every key is a non-empty sequence of `ACGT`;
    all keys have one length, which is the static length of `s`, and that length is exact
    (`E0895`). Two keys that are the same sequence are `E0110`. `otherwise` is required
    (`E0201`).

The element level, `cross_dg` / `cross_bound`, `distinct` (section 21.9)
66. `per element of T.c` names a declared table and one of its columns (`E0300`, `E0311`,
    `E0307`), and the column is `seq` or `seq[n]` (`E0572`). An oligo of that level reads
    what a `per row of T` oligo reads (check 54), and `T.c` in its own expression is one
    sequence, the element. It reads a `per design` oligo and an oligo of its own level
    (the same table and column), no other design-level oligo (`E0564`); nothing but an
    oligo, a measurement or a `require` of that level reads it (`E0564`; from a part,
    oligo or measurement of a candidate `E0573`). `T.c` read through a part, or in a
    measurement or `require` of the level, is not the element (`E0573`).
67. `cross_dg` and `cross_bound` are called only in a measurement of a design-level oligo
    (`E0574`; check 56). Where the level of that oligo has one instance, the value is
    undefined: `W0034`.
68. `distinct(list, index)`: `list` is a `seq[n]` column, or a `seq` / `seq[n]` column of a
    table no target binds, and the second argument is the word `index` (`E0575`). No list
    holds a sequence twice: a row's list, or the whole column (`E0578`). `select` bounds
    the units of every target: a `take_evenly`, `take_uniform` or `take_best` with a
    count, with a `per_target:` entry for the target, or with an `int` column of the row
    the target binds (`E0576`); the smallest such count is the bound. The bound of a
    target does not exceed the list of its row, and the bounds of all targets together
    do not exceed a column no target binds (`E0577`).

Complexes (section 23)
69. `complex NAME(strands:, helices:, junction:)`: the name is new (`E0100`); the three
    arguments are named, each once, and no other is given (`E0200`, `E0201`, `E0102`,
    `E0302`). `strands` lists 2 to 8 names, each once: declared oligos, and `target` for
    the target strand, which then stands first (`E0580`; an unknown name `E0300`). With
    `target` the target type must be known (`E0531`, as for `duplex_dg`).
70. Every helix is `pair(a, b)` with two sequence expressions (`E0200`). Written out into
    the parts, literals and table columns it is built from, each operand is a contiguous
    run of the pieces of exactly one listed strand, found once (`E0581`); the two operands
    are on different strands, and no piece is in two helices (`E0583`); the pieces of one
    are those of the other reversed, each the `rc` of its counterpart (`E0582`). The test
    is on the expressions, not on sequences: it holds for every candidate or for none.
71. The helices connect all the strands (`E0584`; a complex without a helix is `E0584`
    too). `junction:` is a constant free energy and carries `from "..."` (`E0585`, `E0203`);
    it has no default.
72. `complex_fraction` and `complex_dg` name a declared complex (`E0300`); `without:` names
    one of its strands (`E0586`), and what is left is still connected (`E0584`). Each such
    measurement draws `W0035`; a complex no measurement reads draws `W0036`. A complex
    that reads an index-dependent part makes its measurements index-dependent (check 23:
    `E0506` in a `require` or a step).
73. A strand written `NAME * n` (section 23.5) is an oligo with a whole number `n` >= 2,
    not the first strand and not `target` (`E0587`). The complex then has exactly two
    strands, both oligos, and one helix (`E0589`); the operand of its `pair` that is on the
    first strand occurs there exactly `n` times, without overlap, and the other operand
    once on the copied strand (`E0588`, `E0581`). Where two of the `n` sites touch,
    `junction:` is `0 kcal/mol` (`E0589`).
74. `strands:` of `conditions` is a map whose keys are declared oligos, each once, with
    concentrations above 0 (`E0590`, `E0110`, `E0207`, `E0204`).
75. A complex measurement is evaluated as identical sites (section 23.5) when it is
    `complex_occupancy`, when the complex has copies, when `then:` is given, or when the
    conditions of `at:` name one of its strands in `strands:`. The complex is then one
    helix between two oligos (`E0589`); `then:` is a non-empty list of `conditions` names
    that declare `temperature` and `sodium`, and `dilution:` a constant >= 1 given only
    with `then:` (`E0591`, `E0207`, `E0501`); each strand has an entry in `strands:` of
    the conditions of `at:`, or those conditions declare `probe` (`E0501`). `complex_dg`
    of a complex with copies is `E0587`. Each such measurement draws `W0038` besides
    `W0035`.

Table columns in measure expressions, groups, repeats (sections 22.6, 10, 9)
76. A `TABLE.column` operand of a measure expression is an `int`, `float` or quantity
    column (`E0890` for a `seq` column and for a site part); the table is bound by every
    target (check 15, `E0407`). A list column is read only inside `min(E)` or `max(E)` of
    one argument (`E0896`), and such a reduction reads at least one (`E0896`); a
    reduction does not stand inside another (`E0896`).
77. `per:` of `take_best` and `take_evenly` names a measurement that is discrete
    (`E0507`; the rule is in section 10), not index-dependent (`E0506`) and not
    design-level (`E0569`). A step with `per:` gives `distinct` no bound (check 68).
78. `abs` takes one value; `min` and `max` take one value (a reduction) or more, and
    `otherwise:` only with one; `otherwise` is a constant; no other argument is named
    (`E0898`). The values of `min(a, b, ...)`, and a reduction and its `otherwise`, are
    numbers, or quantities of one dimension (`E0891`).
79. The list columns one reduction reads are columns of one table, and every row gives
    them the same number of elements (`E0897`). A reduction without `otherwise:` over a
    column in which a row has no element draws `W0045`.
80. A column `T[]` is a number column (`E0899`) and is read only as an operand of a
    measure expression (`E0899`); a list cell of a column `T[n]` has `n` elements, none
    is not `n` (`E0211`).
81. `unit:` of `max_tandem_repeat` is a length of 2 nt or more, or a range of them
    (`E0207`, `E0208`); a bound on the count is compared with `0 and above` (check 34).

### Known only after binding to a reference

Binding runs after planning and before any window is cut (`uprobe-upl run`, with the registry
of `--genomes FILE` or the lookup of `yaml.md` 4, or the files of an inline reference).
Diagnostics `E0600`-`E0608` carry the span of the `reference` declaration or of the target in
the UPL source; an unknown gene gets the closest names of the annotation. Invalid targets
(unknown gene, region outside its sequence, gene on a sequence the FASTA lacks) stop the run
as in 0.7.0 (status `error`, stopped at `validate_targets`) unless `--continue-invalid`, which
skips them with `W0601` and the warning `invalid_targets` in the summary. A `transcript`
target whose id is not in the annotation, fits several versions or is annotated under two
gene names (`E0607`), whose transcript belongs to another gene than the target states
(`E0608`), or whose id is written with a version the annotation does not have (`E0609`), is
an invalid target in the same way. `E0609` is also what a `transcripts: [ids]` entry and a
`transcript(...)` subject written with such a version report (the latter at
`resolve_subjects`). A `transcript(...)` subject that the
annotation does not have, has in several versions or under two gene names (`E0620`) or has
under another gene than `of:` states (`E0621`), and a subject whose sequence cannot be read
(`E0622`: it names an invalid target, or the reference has no annotation), stop the run at
`resolve_subjects`, also under `--continue-invalid`: the span is the measurement.
`transcripts: [ids]`
needs at least one listed transcript per gene target, each id found once (as written, or without
its `.N` version) and belonging to a target (`E0605`). `mane` falls back to the canonical tag
(`W0602`).

Reported by `uprobe run` (or `uprobe check --bind`) before any search starts, with the same
diagnostic type:

- the reference exists in the registry and has the indexes and back ends the plan needs;
- each `gene` is in the annotation; each has the tag or transcript id that `transcripts` asks
  for; the id of each `transcript` target names one transcript, of the stated gene; each `region` lies inside its chromosome; a `sequence` name matches a gene id or not;
- the lengths of transcripts and regions, hence the number of windows per target and whether a
  target has any window at all;
- whether the reference or `mask` has masked bases on the targets' chromosomes;
- the ids of the sample table match the `level` and the annotation (that the table exists and
  has the named columns is check 35 for a UPL file, and is checked here otherwise);
- gene biotypes (for `exempt`), isoform sets (for `isoform_coverage`);
- the exon-exon junctions of each target's transcript and which of them `absent_from` leaves
  (section 9.2): a `gene` target for which `transcripts:` chose several transcripts
  (`E0613`), an annotation without any intron (`E0614`), a `transcript(...)` of
  `absent_from` that is not in the annotation or belongs to another gene (`E0620`,
  `E0621`), a target without a junction that counts (`W0606`), the gaps between exons that
  are shorter than `min_intron` and so are no junctions (`W0607`);
- every declared plugin is registered on this machine and reports the declared signatures;
- every measurement value, hence every `require` outcome and every selection result.

## 14. Decisions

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
| D9 | One index base, 1: slices `s[1 .. 13]`, list elements `list[1]`, and `index` starts at 1. Cyclic choice is `cycle(list, k)`. | A single rule for agents and readers. 0.7.0's `list[(probe_index + c) % n]` becomes `cycle(list, index + c)` (yaml-mapping.md). |
| D10 | No remainder operator; `%` is the percent unit only. The remainder is the function `mod(a, n)` (D37). | `cycle` covers every use of `%` in the templates, tests and skill references; integer `+` and unary `-` remain. |
| D11 | `index` may be used in any `part`/`oligo`; the rule is that nothing before or during selection may read an index-dependent name. | Same effect as the strawman's "only inside emit-time expressions", stated as a checkable dependency rule. |
| D12 | A measurement has one scalar value plus output-only detail columns. | `require genes <= 1` stays simple; `_off_targets`, `_copies` etc. remain in the table. |
| D13 | Measurement functions are called only in `measure`; `require` reads names. | One way to write a filter; every filtered quantity is a column. |
| D14 | Aligners are not named. `mapped_genes(method: end_to_end \| local)`, `mapped_sites`, `kmer_count` and `cross_hybridization` state the search; the back end is chosen at binding and recorded in the lock file. `threads`, `size`, `locus_only` and `aligner` are not in the language. | DESIGN.md section 6: the same plan runs on external tools or built-in search; results must not depend on the machine. |
| D15 | Conditions default only `magnesium`, `dntp` and `formamide` (to zero) and have no override syntax; a second `conditions` is declared instead. | Zero is the neutral value; the 0.7.0 legacy PCR defaults (50 mM Na+, 0.6 mM dNTP, 50 nM) were a recurring source of wrong Tm. |
| D16 | A sample is named in `expression:` of each `mapped_genes` that uses it. | 0.7.0 applies the table to every `mapped_genes` attribute implicitly. |
| D17 | `rna_dna_dg37` has no `sequence:` option; pass `rc(...)` for a sense sequence. | The language has `rc`; the option existed because attributes could only name columns. |
| D18 | `spread` replaces `difference` and the automatic `tm_diff` column. | One function; nothing is added to the table unasked. |
| D19 | `sequence_pattern` filters are `matches` measurements with `require not m`; patterns are a small base-pattern language (IUPAC codes, repetition, groups, `\|`, end anchors), not regular expressions. | Filters are requirements on measurements; no regex engine and no dialect to pin down. Every pattern found in 0.7.0 templates, tests, web presets and skill references is expressible. |
| D20 | `start(s)`/`end(s)` expose `target_start`/`target_end`. | The MiP-seq template filters on `target_start`; raw column names are not in scope otherwise. |
| D21 | Source `exon` is dropped (it equals `cds` in 0.7.0); `literal()` is added for protocols without gene or region targets. | 0.7.0 warns that `exon` means CDS. |
| D22 | `isoform_coverage` is written as the last select step although it removes nothing. | It is requested where the selection is described and evaluated on its result. |
| D23 | Defaults are constants listed in one table (section 12); `take_uniform` requires `seed`. | A default may not depend on the machine, the reference or another argument; deterministic output is a goal. |
| D24 | `from` attaches to declarations, targets, rows, arguments and steps, not to sub-expressions; several sources repeat `from`. | Keeps expression precedence free of provenance; a comma would be ambiguous in argument lists. |
| D25 | `summary` is optional and has one `stats` list for all columns; `report` defaults to `none`. | Per-column statistics belong to the report, a non-goal of the first version; choosing the report by source kind would make a default depend on another argument. |
| D26 | External functions are declared in the file (`extern NAME { signatures }`) and called as `NAME.fn(...)`; their signatures are converted into the signature table's representation and checked by the same code as built-ins. | `check` and `explain` need no plugin installed; a UPL file names a plugin, never a program. |
| D27 | `step`, `heavy`, `per_target` are contextual words, `extern` is a keyword, and `reference` keeps one spelling for the declaration and the flag. | `step:` is an argument of `windows` and must stay a name; the flag says exactly what the declaration provides. |
| D28 | `seq` parameters of an external function may be given by position, in signature order; all others are named. A closed word set has two or more words; `bool` takes `true`/`false`. | Matches the built-ins (`tm(s, at:)`); a one-word type would hide a misspelt type name. |
| D29 | Every external measurement takes `on_error: fail \| drop` (default `drop`); the name is reserved. | A failing item is a property of the call site, not of the plugin. |
| D30 | `avoid_clusters` takes one `mapped_sites` measurement or a list. | 0.7.0 pools the hits of every `mapped_sites` attribute; units of several oligos have one per oligo. |
| D32 | Relaxation is one declaration, `relax when count < N { level { ... } ... }`; a level restates the requirement or step it relaxes, and what it replaces is found by the measurement and the form of the bound (the step: by its name). Requirements and steps get no names. | A second naming scheme (labels on `require`) would exist only for `relax`; the restated line reads as the requirement in force at that level, and `fmt`, `explain` and `plan` print what it replaces. The price: the relaxed requirement must be a simple bound on one measurement, alone in its `require`. |
| D33 | A level keeps the units of the earlier levels and only fills the target (it does not redo the selection). | The strict probes are the best ones and may already be ordered or validated; a looser level must never displace one. Adding a level, or changing a later one, cannot change a row with a lower `relaxed` value, so tables stay comparable between versions of a protocol. |
| D34 | A level may only loosen, and the checker proves it (literal bounds). | Keeping earlier units is sound only if they still pass; a "relaxation" that tightens something else would be a different protocol per gene. Bounds from table columns cannot be relaxed in this version. |
| D31 | Number columns of tables (`int`, `float`, units) are per-target parameters, allowed as slice positions, select-step arguments and right-hand sides in `require`; not in measurements and not in `windows`. | Panels need a probe count, a Tm floor or a binding length per target. Measurements stay target-independent so that their values can be shared and cached; windows are produced once. |
| D35 | Choice is an expression, `if c then a else b`, with both branches always written; `if`, `then`, `else` and `for` are reserved words. | An expression has a value for every candidate, so the language stays total and a `part` stays one definition; a statement form would need assignment. The words are reserved rather than contextual because an identifier followed by `(` is a call (`if (a) ...`). No example, template, test or standard-library file used any of the four as a name. |
| D36 | A conditional is the lowest-precedence expression: the `else` branch extends to the end of the expression, and a conditional operand needs parentheses. | The alternative, a conditional that binds tighter than `+`, makes `if c then a else b + x` silently mean `(if c then a else b) + x`; with this rule the surprising reading does not parse without parentheses in the other position. |
| D37 | The remainder is a function, `mod(a, n)`, floored, with a constant modulus; there is still no `%` operator. | `%` is the percent unit and belongs to the number before it (`3 % 2` is the quantity `3 %` followed by `2`), so an operator would be ambiguous. Floored like `cycle`, so `mod(index, 2)` and `cycle(list, index)` agree for every int. A constant modulus keeps `mod` total (no remainder by zero at run time). |
| D38 | Repetition has two forms and no general loop: `repeat(s, n)`, an ordinary function, and `join(for k in a .. b: body)`. `for` exists only inside `join(`. | `repeat` needed no grammar. Naming the reducer (`join`) says what happens to the pieces and leaves room for another reducer later without a new statement; a bare `for ... : body` expression would have to mean concatenation implicitly. `join` is not reserved: only the three tokens `join ( for` have a meaning. |
| D39 | Counts and bounds are compile-time ints: no table column, no `index`, no measurement. The limit is 1024 copies, nesting multiplied. | The expansion is done once, by the checker, and is the same for every target, so the plan stays one finite graph with a parameter table (`plan.md` 2) and static lengths stay known. A per-target count would give one graph per target. 1024 is far above any published design (a probe carries a handful of readouts or initiators) and keeps a typing error from producing a megabase oligo. |
| D40 | `join` is expanded by the checker into the concatenation, not kept as a node of the checked protocol or of the plan. | The hand-written concatenation and the comprehension are then the same protocol by construction: same checks, same plan, same lock. Nothing downstream (planner, passes, verifier, executor, audit) learns a new form. The price: `explain` and `plan` print the expansion. |
| D41 | A condition compares ints of the candidate, or a measurement with a constant, column or measurement as `require` does; branches are `seq` or `int`; a measurement read by a condition must be index-free; a per-candidate conditional is allowed only inside a sequence expression. | These are the values the plan already has per row. Conditions on index-dependent measurements would need builds and measurements to alternate inside `finalize`, and conditional arguments of measurements or select steps would make their arguments differ per row, which D31 excludes; both are left out until a design needs them. |
| D42 | Index-dependence of a conditional is syntactic (either branch counts, also one a constant condition never takes); its static length is exact for a constant condition and the range of both branches otherwise. | "Mentions `index`" is a rule a reader can check by eye and it never changes when a constant is edited; the over-approximation only moves a build after selection, which is sound. Lengths are worth the precision: they decide slices and `modify` positions. |
| D43 | No general loops and no recursion. (Until D44 also: no user-defined functions.) | A protocol must compile to a finite plan known before any reference is read: that is what makes the static checks complete, lets filters be reordered, and makes a lock file reproduce a run. Unbounded loops and recursion break it. User functions that are non-recursive and expanded at compile time (as `join` is) would keep it and are the candidate for a second stage; they are not needed for the designs at hand, which repeat one expression over a short range. |
| D44 | A template is a named expression with typed parameters, expanded by the checker at each call; no template and no call reaches the checked protocol or the plan. | As D40 for `join`: the call and the body written out by hand are the same protocol by construction, so nothing downstream learns a new form and D43's finite plan is kept. Expansion rather than a call node also keeps every static fact exact per use: lengths, index-dependence, the dependencies of a build. The price is the same: `explain` and `plan` print the expansion. |
| D45 | `template` is a contextual word, recognised as `template NAME (` at the start of a declaration. | A reserved word would break every protocol that has a part, column or argument called `template`. No declaration starts with an identifier, so the three tokens cannot be anything else and no existing file changes meaning. |
| D46 | Calls follow D28: `seq` parameters by position or by name, every other parameter by name. No defaults: every call gives every parameter. | One calling convention for built-ins, plugins and templates. `tailed(rc(site), arm, copies: 2)` reads as a built-in call does, and a number is never positional, so `f(x, 2, 3)` cannot be misread. Defaults would make the expansion depend on text that is not at the call; they can be added later without breaking a call. |
| D47 | The body is closed: parameters, its own loop variables, built-in sequence functions and templates of its file. `site`, `index`, table columns, parts and measurements are passed as arguments. | Hygiene without renaming: a body cannot capture a name of the caller because it can read none, so a template means the same in every file and a library with templates is checked alone. `index` as an argument keeps D42 a rule read by eye: a declaration is index-dependent when `index` is written in it. Constants and tables in a body would need the namespace of the declaring file at the call; left out until a design needs it (open questions). |
| D48 | The body is checked twice: once at the declaration with unknown values of the parameter types, and at each call with the arguments. Parameter types are those of `extern` signatures without `conditions`, `measure` and word sets; a numeric or `bool` parameter also takes a measurement, so a condition can be written over a parameter. | The first check makes a library checkable alone and reports a type error once, at its cause. The second exists because lengths are values: a slice of a parameter is in range for one argument and not for another. Checking the body per call is what makes "same as written out" exact. A condition needs the measurement, not its type: which side it stands on and whether it is index-free is known only at the call. |
| D49 | Parameters are substituted, not bound: an argument is checked once and stands wherever the body reads the parameter; a parameter read `k` times counts as `k` copies under the 1024 limit; an unused parameter is an error. | Substitution is what the hand-written body is. Counting the copies closes the one way a template could grow a sequence that `join` and `repeat` cannot (`twice(twice(twice(...)))`). An unused parameter would be an argument that is checked and ordered but absent from the result, the one case where the call and the written-out body differ; it is always a mistake, so it is an error rather than a rule. |
| D50 | No recursion (`E0881`), at most 16 nested calls (`E0882`), at most 1024 bodies per call (`E0874`). | D43: the expansion must be finite and known statically. Recursion with a constant bound is expressible as `join`. The depth limit is that of imports; the count limit bounds the work of the checker for bodies that only call (a fan of four calls per level reaches 4^15 bodies within depth 16). |
| D51 | A template is importable; a library may hold templates; a body calls the templates of its own file, imported or not, and those are not passed on. | Sharing a probe layout between protocols is the purpose. A body resolved in its own file means that importing `tailed` does not require importing what `tailed` calls, and a helper of a library is private without a visibility keyword. `import.md` 8 excluded importing declarations that read the protocol; a template reads only its arguments, so an import is still a copy. |
| D52 | A transcript is a target kind of its own, `transcript NAME = "ID" of GENE`, in the form of `sequence NAME = "..."`; not an option on `gene` (`gene RAC1 transcript "..."`) and not a per-target `transcripts:` map. | The target is the unit everything else is keyed by: table row, windows, `per_target`, output rows, summary, lock. Two isoforms of one gene must therefore be two targets with two names; a `gene` line cannot carry two names, and a map on the source would keep one target per gene. D3: the kind is explicit and checked against the source without the reference. |
| D53 | The target has a required name; the id is a string, version optional; the output names the target by the name. | An `ENST` id says nothing in a table or a `per_target` map, and with its version it changes when the annotation is updated. Version optional follows `transcripts: [ids]`; the lock records the version that was resolved. One target per transcript (`E0115`), as one target per gene (`E0107`). |
| D54 | `of GENE` is required, is the target's own gene for every gene-level measurement, and is verified at binding (`E0608`). | (a) An id is opaque: a wrong digit names a transcript of another gene and nothing else would notice. (b) What counts as off-target must not be implicit in the reference (D5, D23): with the gene in the protocol, the plan says which targets share a gene, the checker and later features (a measurement against the other isoform) know it without the reference, and the same plan cannot mean two things under two annotations. The price is one word and a name per target. |
| D55 | `transcript` and `of` are contextual words. | D45: reserving them would break protocols with a part, column or row called `transcript`. In `targets { }` no entry started with an identifier, so nothing that parsed is read differently. |
| D56 | `transcripts:` does not apply to a transcript target; a choice other than the default `all` is an error in a protocol without a `gene` target (`E0537`) and applies to the gene targets of a mixed one. | "Ignored" would let `mrna(transcripts: mane)` stand above a target that is not the MANE transcript; "must agree" would make the user write each id twice. An argument that can choose nothing is a mistake, so it is an error rather than a silent no-op; in a mixed protocol it has a meaning and keeps it. |
| D57 | Gene-level measurements and steps keep their definition and take `GENE` as the own gene; nothing is rejected for transcript targets except what cannot be evaluated (`isoform_coverage` on oligos it cannot read, `E0538`). No cross-isoform measurement is added here. | The other isoform is the same gene, so with the own gene defined as `GENE` no probe fails `genes <= 1` because of it and none is counted as its own off-target. What these measurements cannot say (does the probe bind the other transcript) is stated in section 5.1 instead of being approximated: that is a measurement against a named target, a feature of its own. `isoform_coverage` is kept because its per-transcript counts are the one existing number that does look inside the gene. |
| D58 | `isoform_coverage` on oligos it cannot read: `W0021` for gene targets, `E0538` with a transcript target; decided on the lowered plan by the front end. | The run-time result (`insufficient_data`) is the documented behaviour of U-Probe 0.7.0 (`python-behaviours.md` 43) and is pinned by the parity tests, so it cannot become an error for the protocols 0.7.0 runs; there the checker now says at `check` what the run will report. Transcript targets have no 0.7.0 behaviour to keep, so a step that would report nothing is rejected. Asking the executor's own function on the plan, rather than restating its rule over the syntax tree, is what makes "accepted by `check`" imply "evaluated by `run`". |
| D59 | Junctions are read through two measurements of `site` or a site part, `junction_distance` (end of `s` to the nearest junction) and `junction_overhang` (shorter side of the best junction inside `s`); not a signed offset to "the" junction and not a per-target position column filled by the compiler. | The three uses are bounds: on a junction (`== 0 nt`), near one (`<= k`), across one with `k` on each side (`>= k`), clear of all (`== 0 nt`). Each measurement is a minimum or a maximum over the junctions, so each bound is an exact "some junction" or "no junction" statement also when a window holds two junctions (a micro-exon); a signed offset to the nearest junction is not (the nearest need not be the one in range). They take what `start` and `end` take, return a `length`, and need nothing new in `require`, `take_best` or `relax`. |
| D60 | No source that yields only junction windows; the measurements are `cheap` and a requirement on them is the first filter of the plan. | A source would be a second way to say what a `require` says, could not express "within 6 nt" or "clear of junctions" without options of its own, and would change the candidate numbering of `extract`. The cost it would save is one integer comparison per window: the pass `filters` already puts the junction filter before every fold and alignment (section 9.2, the plan). |
| D61 | The same junction is the same intron: contig, strand, donor and acceptor coordinate. A junction that differs on one side is a different junction. | It is what an annotation states and what a splice-aware aligner reports, and it needs no sequence. One-sided differences (alternative 5' or 3' splice sites, the two junctions around a cassette exon against the one that skips it) are exactly the isoform-specific junctions a design asks for, so they must count. That two different junctions may read alike near the boundary is a property of the sequence and is left to the measurements of section 9.1. |
| D62 | Which junctions count is one optional argument, `absent_from:`, with the transcript-shaped subjects of section 9.1 (`sibling_targets()`, `sibling_transcripts()`, `transcript("ID", of: GENE)`, a list); a setting that names nothing for every target is an error (`E0552`). | "The other isoform target", "every other annotated transcript" and "that transcript" already have one spelling and one definition in the language (the target's own transcript is never included; the gene of a named transcript is stated and verified), so a second vocabulary would have to be kept equal to it. Measurement arguments are constants of the protocol (D31), and these three are: they resolve per target without a per-target argument. `target(NAME)` is left out: a target tiled over a merged model has no junctions to subtract, and a transcript target is reached by `sibling_targets()` or its id. |
| D63 | Targets without an exon structure are rejected, at check where the protocol shows it (`E0546`: `utr`, `genome`, `literal`, `sequence`, `region`; `E0547`: `gene` targets with `transcripts: all`) and at binding where only the annotation does (`E0613`: several chosen transcripts; `E0614`: an annotation without introns, as registered from a transcriptome FASTA). | On the merged exon model and on a transcriptome-derived reference the measurements would be constants (overhang 0 nt everywhere), which reads as "no window crosses a junction" and is false in the genome: a silent wrong answer for the "keep off junctions" use. A measurement is taken for every target, so one target without junctions makes the protocol ill-formed rather than that target quietly empty. |
| D64 | A target whose transcript has no junction that counts is not an error: `junction_distance` is undefined, `junction_overhang` is 0 nt, and binding reports the target (`W0606`). The junctions that count enter the lock under `reference.junctions`. | A single-exon gene in a panel that keeps probes off junctions is correct as it is, and a target with no isoform-specific junction is a finding about the annotation, not a malformed protocol; the warning is what distinguishes it from a target that lost its candidates to another filter. The lock entry is needed because the reference checksum of a large GTF covers its first and last MiB only (`lock.md` 1) and because `sibling_transcripts()` depends on transcripts that are no target: neither `reference.gtf` nor `reference.transcripts` would show such a change. |
| D65 | A probe is measured against named molecules by a family of three measurements, `subject_mismatches`, `subject_dg`, `subject_bound`, with the subjects in a required `on:`; not by a new option of the off-target measurements. | The off-target measurements answer "what else in the reference", by gene, through an index and a threshold; "this molecule" needs none of the three and must also be askable of a sequence that is in no reference and of a transcript of the own gene, which `exclude: own_gene` removes by definition. Three functions rather than one with a `measure:` word because the result types differ (`int`, `energy`, `float`), as `offtarget_dg` and `offtarget_load` do. `on:` has no default: there is no subject that is the obvious one. |
| D66 | A subject is written with a constructor that says what molecule it is (`rna`, `dna`, `dsdna`, `target`, `transcript`, `sibling_targets`, `sibling_transcripts`); a bare sequence is rejected. | A bare string has two plausible readings (the RNA as written, or a DNA of which either strand may be met) and they give opposite answers for the same oligo. The constructor is the argument without a default that removes the choice; it also fixes the parameter set (RNA/DNA or DNA/DNA), which a `target:` word alone could not do for a list that mixes a transcript with a vector. |
| D67 | `s` is always the oligo, as for `duplex_dg` and `bound_fraction`; there is no `strand:` argument; the sense sequence against a same-sense subject is a static error (`E0550`). | `mapped_genes` takes the site and a `strand:` because an aligner reports both; here the question is binding, which has one geometry. A `strand:` argument would add a second way to be wrong. The remaining mistake (passing `site`) gives a small, plausible number that passes `require ... <= 5 %` for every candidate, so it must not be a warning: where the checker can see the orientation (pieces of the site), it is an error with a fix. It cannot see it for a sequence without a piece of the site, or for `dna(...)`, where either strand may be meant. |
| D68 | A subject is a sequence fixed per target when the plan is bound: a literal, a table column, the sequence of a target, a transcript of the annotation. It never depends on the candidate and is never another target's candidates or probes. | The subjects of every target exist before any window is cut, so there is no order of targets and no cycle when two targets name each other, measurement stays a function of one row (it can be cached, batched and reordered like any other, `plan.md` 1), and the lock file can hold a checksum per subject. Measuring against the probes of another target is the question of `cross_hybridization` and `dimer_limit`, which are selection steps for that reason. |
| D69 | A target is never its own subject: `target(X)` and the transcript of `X` are left out on the candidates of `X`. | One `measure` line covers every target of the protocol; without the rule `on: [target(A), target(B)]` would be 1 for every candidate, and the user would need one measurement per target, which the language cannot write (a measurement has one definition for all targets). The positive form is not lost: the own target is what `bound_fraction` measures. |
| D70 | A list of subjects, and the strands of one subject, aggregate to the strongest binding: fewest mismatches, lowest free energy, highest bound fraction. | "Must not bind any of these" is then one bound on one number, which is the common case; "must bind each of these" is one measurement per subject, which says more in the output table anyway. A sum of bound fractions would need abundances that a list of sequences does not have. |
| D71 | `transcript("ID", of: GENE)` requires the gene and binding verifies it (`E0621`), as a `transcript` target does (D54). | The same argument: an id is opaque, and a wrong digit names a transcript of another gene, against which every probe would pass "must not bind". |
| D72 | `sibling_targets()` (the other transcript targets of the same stated gene) and `sibling_transcripts()` (every other annotated transcript of the gene) are subjects of their own. | Both fall out of D54: the plan knows which targets share a gene without the reference, and the binder already reads every spliced transcript of a gene for `isoform_coverage`. They are two functions because they are two questions: the first is the designed set (isoform A against isoform B), the second depends on the annotation release and usually leaves an isoform-specific target with few candidates. For a `gene` target the siblings are the transcripts the target is not tiled over, so "specific to the MANE transcript" is writable too. |
| D73 | The subject is the whole molecule: the full spliced transcript also under `cds()` or `utr()`, and each chosen transcript of a `gene` target whole rather than its merged segments. | A probe meets the molecule, not the part of it the windows were taken from; a junction that only one transcript has must be in the subject for the probe across it to be found. |
| D74 | `subject_dg` and `subject_bound` use the model of the off-target recall and nothing else: its parameter sets, salt correction, loop limit, hairpin competitor and wash rule, applied to the most stable duplex found by a search of the whole subject, without seed and without `min_bound`. | One thermodynamic model in the compiler, so the number for "the other isoform" and the off-target number for the same site are the same number (tested), and an improvement of the model reaches both. No seed because a subject is short enough to search whole, and a requirement that a probe does not bind must not depend on whether a 12-nt exact match exists. |
| D75 | The subjects enter the lock file as their own key, `subjects`: per measurement and target, what each subject is and the checksum of its sequence. | A subject read from a table or from the annotation changes without the protocol text changing in the second case; `targets` records only what is tiled. A locked run against a different subject must stop as it does for a different target (`lock.md` 3). The key is present only for a plan with a subject measurement, so every existing lock file is unchanged. |
| D76 | The kinds of modification are a closed list by chemical role (`fluorophore`, `quencher`, `label`, `anchor`, `blocker`, `nucleotide`, `spacer` next to `phosphate`, `hydroxyl`, `phosphorothioate`, `disulfide`); the particular dye or group is a free-text name inside the kind. No vendor code is a kind or is interpreted. | The checker can only validate what it can type: where a kind may stand (an end, a base, a bond), which position argument it takes, whether two fall on one site, whether a measurement is still meaningful. None of that depends on which dye it is, and a list of dyes would be out of date on the day it is written and would be one vendor's. The table says what the oligo is, by kind and position; how a synthesis house writes it is not the language's business. |
| D77 | A position is `at:` (a base) or `after:` (a bond), a literal, a list or a rule (`every(n, start = 1)`, `each("T")`, `boundary(A, B)`), optionally inside a part named by `of:`; the part is found in the oligo's concatenation, not searched for in the sequence. | A dye track or an LNA pattern is a rule in every paper that has one, and enumerating it by hand breaks when a part changes length. Rules stay static where the old literal was: a region is an operand of the concatenation, so its place and length are static lengths (D42), and a rule is inside its region by construction. `each` depends on the sequence, which the checker knows for a literal or a table column and not for a window; there the number of sites is a property of the candidate, as `gc` is. `start` has the constant default 1 (not `n`) because a default never depends on another argument. |
| D78 | Two modifications that the checker cannot show to fall on different sites are an error (`E0557`), not a run-time finding. | A collision found per candidate would either drop candidates for a reason no `require` states or write a table with two groups on one base. The undecidable case is narrow (an `each` rule on a window-derived sequence next to another rule on the same region with a common letter) and has an obvious rewriting (different letters, or different parts). |
| D79 | A `text` column of a table is the only new type: one string per row, read only as the name of a modification. | The dye per target is a per-target parameter like a count or a Tm floor (D31), and the plan already has the parameter table. A general string type in expressions would need string operations nobody asked for; a name that is only passed through needs none. Kinds and positions stay constants of the protocol, so every target has the same structure and the static checks are made once. |
| D80 | Measurements treat a modified oligo as unmodified DNA, with one exception since D146: `nucleotide("LNA")` in a duplex of two DNA strands. A thermodynamic measurement that reads an oligo or part with a `nucleotide` or a `spacer` and does not score it gets a warning (`W0026`); the other kinds do not. The table gets one column per modified oligo, `OLIGO.modifications`, with the records U-Probe writes for the `modifications` of a probe and `at_base` next to `after_base`; it is written at `emit`, and the plan of a protocol that uses none of the new forms is unchanged. | Published corrections exist for some LNA contexts and for few dyes, each for one parameter set; applying one silently would give numbers that look exact and are not comparable between kinds. A warning where the error is known to be large, and silence where the unmodified value is the customary approximation, is what can be stated honestly. The Python tool already has this column, under this name, as JSON records per site; a second notation for the same fact would have to be kept equal to it, and a reader of one table could not read the other. One record per site (not per rule) keeps `after_base` and `at_base` plain numbers. The sequence column, every other column and every existing plan and lock file stay as they were. |
| D81 | A design-level oligo is an `oligo` with a multiplicity clause between its name and `=`: `per design`, `per target`, `per row of TABLE`. No new declaration keyword, no reserved word. | It is an oligo in every other respect: a sequence expression that is synthesised, with `modify` and `from`. The clause sits where nothing but `=` could stand, so no existing file changes meaning; a keyword of its own would repeat the whole of `oligo`. |
| D82 | `per row of TABLE` builds one oligo for **every** row of the table, bound by a target or not; the `targets` column of the result says who binds it. | The reagents of a design are a function of the protocol text. A readout or channel table is often bound by no target at all (a codebook assigns it), and a list that changes with which targets survive selection cannot be ordered in advance. An unbound row of a table the targets do bind still shows as an empty `targets` cell. |
| D83 | Design-level oligos are not emitted and not columns of the probe table: they go to a second table, `<protocol>_design_oligos.tsv`, one row per oligo and instance. A part that only they read leaves the probe table too. | The probe table stays one row per unit, byte-identical for every existing protocol. Repeating a reagent on every probe row is the workaround this replaces. |
| D84 | In an expression a design-level oligo is read like a part, by name, wherever its level is visible: a candidate's oligo may contain `rc(readout_probe)`, a measurement may take it as `with:`. | Its value does not depend on where it is evaluated, so nothing new is needed to say "the arm on the probe is the complement of this reagent": the probe is built from it. No multi-strand model. |
| D85 | A measurement that reads only design-level oligos has one value per instance and is reported in the second table; a `require` on such measurements is a design-level check, and an instance that fails it stops the run (`E0568`) before any window is cut. | Nothing can be filtered: there is one candidate. Dropping it silently would leave an order without a reagent, and writing the probes with a failed reagent beside them is an order that the protocol itself says is wrong. The check is cheap and runs first, so nothing is lost by stopping. |
| D86 | Only sequence-and-conditions functions measure a design-level oligo; the reference check is the existing `W0610`, applied to every design-level sequence; `audit` and `conditions` say that they do not cover design-level oligos (`W0032`). | A design-level oligo has no target, no window and no own gene, which is what the reference searches are defined on. `W0610` already answers "does an auxiliary sequence occur in the transcriptome". `audit` and `conditions` take a probe table as input, and the second table is not one. |
| D87 | In a design group an unnamed build (a sequence argument that is no column of the group, such as the part named by `of:`) is one column however many arguments name it. | The optimisation passes, `cse` among them, work on the candidates' schedule; a design group is lowered directly, and a part that is no column of the group is written out wherever an argument names it, so two `of: arm` of one `modify` built `arm` twice. Lowering now returns the column of the equal build. The candidates' schedule is unchanged (there the part is a named column, and `cse` merges the rest). |
| D88 | Reference hits are accepted on the declaration of the sequence: `accept reference_hits "reason"` closes an `oligo` or a `table`, before `from`. `accept` and `reference_hits` are contextual words. | The sequence and the statement that it may bind broadly are one fact and are read together; a list of exceptions elsewhere (a flag of `run`, an argument of `summary`) goes stale when the sequence is renamed and does not travel with an imported table. The clause stands at the end, like `from`, so an oligo and a table take it in the same place. No word is reserved: an identifier after a complete declaration was an error before, so nothing that parsed is read differently. |
| D89 | On a table the clause is per table: it covers every sequence the check reads from the table. No per-column or per-row form. | The simplest form that is coherent: a table of auxiliary sequences is one set with one provenance (it has one `from`), and the check names a sequence by its row. A table whose columns need different answers can be split in two. |
| D90 | The reason is required and not empty (`E0570`); the clause is an error on a `part`, on an oligo built per candidate and on a table without a sequence column (`E0571`). | An acceptance without a reason is a silenced warning. The reference check does not read candidates' probes (their specificity is measured and filtered per candidate), so a clause there would promise something the compiler does not do. |
| D91 | An accepted sequence is still searched: one `note:` line with the reason and the hit count instead of `W0610`, an entry of `accepted_reference_hits` in `summary.json`. An acceptance on a declaration none of whose checked sequences has a hit is `W0611`, at run time, once per declaration; nothing is said when no reference check ran. | The count is what the reader checks the reason against (a poly(T) anchor with 3 hits is not doing what the reason says). A stale acceptance would silently cover a later change of the sequence, so it is visible; it needs the reference, hence run time. Per declaration, because a set of readouts is accepted as a set and need not hit with every member. |
| D92 | The acceptance is not in the plan and is recorded in the lock as `source.accepted_reference_hits` (declaration, name, reason), absent without the clause. The hit counts are not in the lock. | It changes no node and no output table, so plans and `plan.sha256` stay as they were, with and without the clause. It is part of what the protocol declares, and the lock is where a reader looks for what a run was held to: an imported library that gains an acceptance changes this key next to the import's hash. Counts are a result of the reference, which the lock identifies already; they are in `summary.json`. |
| D93 | A transcript id written with a version must be the version the annotation has: another version, or an annotation that gives none, is `E0609`, for a `transcript` target, `transcripts: [ids]` and a `transcript(...)` subject alike. The annotation's version is the `.N` of its `transcript_id`, else its `transcript_version`. An id without version is accepted and the resolved version is recorded in the lock (`reference.transcripts[NAME].version` when the id does not carry it). | A written version is a statement about which exon structure was meant; taking whichever version is at hand makes a protocol pinned to version 3 run on the exons of version 4 without a word, and the rule "as written, else without its version" did exactly that, for an Ensembl GTF (whose ids carry no version, so the written one was dropped) and for a GENCODE GTF (where `.3` matched `.4`). The error names the version found, so the fix is one edit after a look at the transcript. One code for the three places, because it is one mistake. Without a version nothing is claimed, so nothing is checked; the lock then holds the run to what was resolved. The version is a key of its own beside `ids`, not appended to the id, because `ids` is the `transcript_id` as the annotation writes it and is what the table and the transcriptome records carry. |
| D94 | With a `transcript` target, `isoform_coverage` reads `rc` of a concatenation of whole window parts (`rc(site.a + site.b)`) as the parts in reverse order (`rc(site.b) + rc(site.a)`). Without one the oligo is not read (`W0021`, `insufficient_data`), as before. | The two expressions are the same oligo, and a split probe is most naturally written as the reverse complement of its whole footprint; rejecting it (`E0538`) asked for a rewrite that changes nothing. U-Probe 0.7.0 does not read the form, and its result is kept for every protocol it can run (D58), so the reading is limited to protocols it cannot run: those with a transcript target. A slice, `reverse`, or a concatenation that holds anything but whole parts of the window is still not read. |
| D95 | A gap between two exons of a transcript is a junction only when it is at least `min_intron` long; the default is 20 nt. The value is an argument of the `reference` declaration (`reference hg38(min_intron: 30 nt)`), a contextual word; the gaps left out are reported once per run (`W0607`); the lock records the value only when it is stated or when a gap was left out. Window generation is not changed. | Ensembl 113 has 79 gaps of 1 to 19 nt, none of which is a spliced intron (frameshift and sequence-correction devices in 46 protein-coding transcripts, alignment gaps of pseudogenes), and a "junction probe" placed there is designed against a sequence the RNA does not have, with nothing in the run saying so. 20 nt removes all of them; it is below the shortest spliceosomal introns (about 30 nt) and below the 26-nt intron of XBP1 that IRE1 removes, which is a real junction and the reason not to take 30. The 18 other gaps of 20 to 29 nt are in pseudogene and non-coding models with mostly non-canonical ends; they stay, because a threshold cannot tell them from XBP1 and the user can raise it. It is a property of how the annotation is read, one per protocol, so it stands on `reference` and not on each measurement (two measurements of one protocol must not disagree on what a junction is, and the lock records one value). A stated value joins the plan, so `plan.sha256` changes only for protocols that state it; recording the default in every lock would have changed the lock of every existing junction run for no change of result. Merging the two segments in the window source was not done: the annotated sequence without the gap bases is what the annotation says the transcript is, sequence corrections are right about it, and changing it would change every table of such a transcript. |
| D96 | The threshold of the reference check (`W0610`, the hits of `accept reference_hits`, `W0611`) for a sequence of `L` nt against a reference with `N` transcript bases is the smallest `k >= 14` with `(L - k + 1) * 2N / 4^k <= 0.05`, at most `L` (`encoding.md` 7). The level 0.05 is a constant of the compiler, not a protocol setting. The line of `W0610` states the threshold and why. | At a fixed 14 nt the warning was the expected state on a whole transcriptome: 83 % of random 20-mers, 98 % of random 30-mers and 57 % of the standard-library sequences share that much with the human one (`notes/w0610-hg38`), so it said nothing about the sequence and no redesign removed it. A higher fixed number is wrong at both ends (it hides a 14-nt run on a 100-kb reference, where it is far above chance, and is chance again on a genome). With the size and the length the warning means the same everywhere: more than a random sequence of this length would share. On the human transcriptome 0.05 warns 1 % of random 20-mers and 3 of the 116 shipped sequences (three 15-nt readouts that occur whole in a transcript: the cap at `L`), where 14 nt warned 66; a setting would let a protocol silence the check without a reason, which `accept reference_hits` asks for. Every reference under 113 kb of transcripts keeps 14 nt for every length up to 72 nt. |
| D97 | Every reference check records, for each checked sequence, its longest shared run, where it is, the threshold applied and the transcript bases of the reference (`reference_check` of `summary.json`), and prints one line with the number of sequences, how many reach their threshold and the largest run, whether or not anything warns. A run under 14 nt is not resolved. | A threshold that grows with the reference leaves a 16- or 17-nt run with an abundant transcript unwarned on a large reference; whether it binds is a thermodynamic question the run length does not answer. Recording the run keeps the fact available without the 16 warning lines of a 16-bit design, and a silent check is otherwise indistinguishable from one that did not run. |
| D98 | A third target type, `cdna`: the first-strand cDNA of the source transcript. `target cdna` in `experiment` and `target: cdna` wherever a measurement takes `target:`. It is legal only with a spliced-RNA source (`mrna`, `cds`, `utr`), an error otherwise (`E0540`), and never inferred. | Padlock ISS and HybISS hybridise to reverse-transcribed cDNA, and until now only a comment said so: the arms were sense with nothing to check them against, and a thermodynamic measurement added to such a protocol silently scored an RNA/DNA hybrid of the wrong strand. A word of its own, not `dna` with a flag: `dna` on a spliced source means "double-stranded, both strands" for subjects and "the genome" for the off-target scope, and neither is true of a first strand. There is no cDNA of a genome window (introns, both strands) and none of a literal that does not say what it is, so those are errors rather than guesses. |
| D99 | A cDNA target is scored with the DNA/DNA parameter set and the salt rule of `dna`, to the last digit; the lock names it `cdna`. | The duplex is DNA/DNA. Nothing in the model depends on how the DNA strand was made, so a second code path could only drift; the lock keeps the stated word because it is what the protocol claims about the experiment. |
| D100 | Under `cdna` every strand rule is the same rule with the orientations exchanged: `W0018` is for the antisense sequence, `E0550` for the antisense sequence against a subject read from a target or the reference, and such a subject is read as that transcript's first-strand cDNA (reverse complement, one strand, DNA/DNA). `rna(SEQ)`, `dna(SEQ)` and `dsdna(SEQ)` are unchanged. | The bound molecule is the reverse complement of the window, so the probe side is the sense sequence. A subject constructor that names a transcript means "that molecule as the probe meets it", which under cDNA is its cDNA; a constructor that gives a sequence and says what it is must keep meaning what it says, or a miRNA written `rna(...)` would change strand with a line of the `experiment` block. |
| D101 | `W0023`: the oligo or part that `hybridize` names has the strand of its target (all its pieces of the site in sense on RNA, all reverse complements on cDNA). Only when the block names the oligo, the source is spliced RNA, the target type is `rna` or `cdna` (stated or inferred), and the orientation is the same for every piece; never for `hybridize probes`, a `dna` target, a `genome()` or `literal()` source, or an oligo with a piece under a function other than `rc`. | The missing `rc` is the commonest strand mistake and no measurement need touch the oligo to expose it. A false positive costs more than a miss: `probes` may hold a primer and a padlock of opposite strands (SNAIL with RT, an RT primer next to a cDNA padlock), double-stranded DNA binds either strand, a genome window is the + strand whatever strand the gene is on (an intron probe of a minus-strand gene is rightly `site`), and a design that is right must not be told to add `rc`. Over the protocols of the repository (examples, skill templates, fixtures, and the translations of every YAML) it fires on none. |
| D102 | Sequence-level searches do not depend on the target type. `mapped_genes(rc(site), strand: sense)` is warned (`W0024`) only under a stated `target cdna`; `W0008` is unchanged. | A sense probe binds the cDNA of the transcripts that hold a copy of the window; an antisense probe binds those same transcripts as RNA. So the right search is the same for both designs, and a search can be right or wrong without reference to the target type. The one new warning is the search a cDNA protocol is most likely to carry over from an RNA one written around `rc(site)`; reporting it for RNA protocols too would change the diagnostics of protocols that exist. |
| D103 | The thermodynamic off-target measurements under `cdna` search the reverse strands of the transcripts with the DNA/DNA model (`scope: transcriptome`, the default for `cdna`); `scope: genome` is as for `dna`. `uprobe-upl conditions` refuses a cDNA protocol. | The recall already searched forward strands (RNA) or both (genome); the reverse strands alone are the third choice of the same loop, and the DNA/DNA model on a reverse strand is what the genome search already runs. Values are tested against a direct computation and against the subject measurements on the cDNA of the same transcript. The sweep ties the transcriptome to the RNA model and the DNA model to the genome in its own code; computing RNA numbers for a cDNA protocol would be a wrong answer with no sign of it, so it stops with a message until it is taught. |
| D104 | `migrate` never writes `cdna`; `target_type: cdna` is `M0002`. The block it writes hybridises `probes`, so a translated padlock with sense arms gets no `W0023`. `explain` prints an `experiment` entry only for a cDNA protocol. | U-Probe 0.7.0 YAML has no cDNA target, and a translation must not state more than its source: sense arms may be a cDNA design or a mistake, and the YAML does not say which. Because the translated block names no oligo, the warning has nothing to judge, which is the same rule as D101 and needs no exception for translated files. The hand-written `padlock_iss` states `target cdna`; its windows, oligos, measurements and plan are those of the translation. Every other protocol's `explain` output stays byte for byte what it was. |
| D105 | `hybridize` takes a comma-separated list of names before `at` (`hybridize probe_odd, probe_even at hyb`), the form of `emit` and `import`; one line, one `conditions`. A name twice, or `probes` next to a name, is `E0541`. `oligos:` of `dimer_limit` becomes every name; `W0023` and the design-level rule read each name; nothing else reads the names. `explain --json` keeps `"subject"` for one name and writes `"subjects"` for several. | A split pair, a SNAIL pair and a padlock with its primer are two oligos in one hybridisation, and with one name only one of them was judged. A bare list is how the language already writes names that are not arguments; brackets are for values of calls. One `conditions` because the oligos are in the same mix: two lines with two conditions would be two steps, which the block does not model. `probes` with a name is either redundant or a slip for an oligo called something else. Every reader either takes all names or none, so no command has to refuse a list. A protocol with one name keeps its `explain` output byte for byte. |
| D106 | Without a named oligo (no block, no `hybridize`, or `hybridize probes`) `W0023` judges the emitted oligos as a set and fires only for a set of copies of the RNA: spliced source, target `rna` (inferred or stated), every emitted oligo that holds a piece of the site holds exactly one and in sense, and no measurement writes `target: cdna` or `dna`. The message says that the target type was inferred and how to state `target cdna`. Nothing is inferred for `cdna`. | Most protocols name no oligo, and `site` for `rc(site)` is the commonest strand mistake, so the rule of D101 saw few of them: over the bundled examples and skill templates it caught 1 of 41 single removals of an `rc`; this rule alone catches 12, and with the examples stating their oligos (D107) 26. The 15 left are 5 on `literal()` sources, which are not known to be the sense of an RNA, and 10 single arms of an oligo with two pieces of the site, which then holds both orientations and is not judged (a hairpin probe whose stem repeats part of the target looks the same). It keeps D101's order of costs. The legitimate sense designs that cannot say so are the cDNA padlocks of the YAML corpus, and a padlock has two pieces of the site; a mixed set (a primer for the RNA with a padlock for its cDNA) has a reverse complement; both stay unjudged. Over every `.upl` file of the repository and the translation of every YAML that `migrate` accepts (466 files, and the completed fragments of `migrate-corpus.md`) it fires once, on `align_corpus/iso_sense_copy.yaml`, a fixture written as "an oligo that copies the window binds nothing". A per-oligo rule (warn the sense half of a mixed pair) was not adopted: a set with both orientations is what SNAIL with reverse transcription looks like. |
| D107 | The bundled examples and skill templates of published methods state their experiment: `hybridize` names the oligos that bind the target (both halves of an HCR pair, the padlock and the primer of STARmap and MiP-seq, both oligos of the double-hybridisation RCA design), at the `conditions` the file already declared. No file gained a `conditions` declaration; Oligopaint is left without the line. | An example is what a new protocol is copied from, and the line costs nothing: no thermodynamic call of these files leaves out an argument the line supplies, so plans, plan hashes and probe tables are unchanged, and only the source hash of a lock moves. Oligopaint's emitted oligo is the library template, the probe strand is made from it enzymatically, and on double-stranded DNA `W0023` has nothing to say. |
| D108 | A derived measurement is written as an expression, `measure score = weight / (1 + flags)`, with `+ - * /`, unary `-`, parentheses and literals; the operands are names of measurements, not calls (section 22). | A published score is a formula over quantities the protocol already names. Operands that are names keep the rule "a measurement function is called only in a `measure`" and give every input a column the table and `audit` show. Inline calls, table columns and conditionals as operands are left out until a protocol needs them: each can be added without changing what parses today. |
| D109 | Units are checked in every operation: one dimension under `+`/`-`, a quantity only scaled by a plain number under `*`, a quantity divided by its own dimension is a plain ratio. No conversion, and no product or quotient of two different units. | "Nothing else converts" (section 3) holds inside arithmetic too: a formula that adds a temperature to a fraction is a mistake, not a number. Derived units (kcal/mol per nt) would need a unit algebra no protocol has asked for. |
| D110 | A ratio of two temperatures is an error (`E0891`), although the dimensions agree. | Celsius has no zero to divide by: `tm_a / tm_b` changes meaning with the scale. The conservative choice; a difference is what protocols mean. |
| D111 | The number of conditions that hold is written `count(c1, c2, ...)`; a comparison or a `bool` measurement is not a number (`1 + (gc > 60 %)` and `ok + 1` are errors). | Converting `bool` to 0/1 silently would be the one implicit conversion of the language and makes `a > b + c` ambiguous to read. `count` states the intent, takes the conditions of `require` unchanged and has a known range. |
| D112 | Division by zero, an undefined operand and any result that is not finite give an undefined value for that candidate (it fails every comparison and ranks last, as any undefined measurement); a divisor that is a constant zero is a static error (`E0892`). No error at run time. | One candidate with a zero denominator must not stop a run of a million, and must not win or lose a ranking through an infinity. The rule is the one `spread` already has for non-finite values. |
| D113 | An expression that reads no measurement is an error (`E0893`). | A constant column is a mistake or a parameter; a parameter belongs in a table. |
| D114 | A small table from sequence to number is `lookup(s, {"AT": 1.0, ...}, otherwise: x)`: a measurement function with the existing map literal, keys of one length equal to the length of `s`, `otherwise` required. | The map is the one inline key-value construct (`take_uniform(by:)`), so no syntax is added. A `table` declaration is keyed by target, not by sequence, and reading it by a computed key would be a second kind of table. `otherwise` has no default because a missing key is where a weight table silently goes wrong; the fixed key length catches a table for the wrong part. |
| D115 | Selection by a derived measurement needs no construct: `take_best(by:)`, `order`, `spacing(prefer:)`, `take_uniform(by:)`, `pool_limit(rank:)`, `require`, `relax` and `summary` read it as any measurement. Flags are soft by not being requirements. | A derived measurement is a column like the others; a "soft" requirement would be a second filter semantics. |
| D116 | Sequences that exist once per element of a list are a fourth level, `oligo NAME per element of TABLE.COLUMN`, and in the oligo's own expression the column is the element. | The requirement is about the set a unit draws from, and that set is a table column. A level makes every element an instance, so the measurements, the design-level `require`, `E0568`, the second table and the lock apply unchanged; a new kind of declaration would have repeated all of them. The column keeps its list type everywhere else, so no existing expression changes meaning. |
| D117 | "Against the others" is a pair of measurement functions, `cross_dg` and `cross_bound(x, with: y, at:)`: for each instance the most stable two-strand duplex of its `x` with the `y` of another instance, the instance's own pair left out, with the partner in a detail column. The kernel is that of `dimer_dg`. | A quantifier over instances (`for all j != i`) would be a new construct in `require`; a function that returns the worst case is a column like any other and reads `>=` as every limit does. Leaving out the own pair is what makes `with: rc(stem)` usable: the stem duplex itself is the intended one. One kernel means the value can be reproduced pair by pair with `dimer_dg`. |
| D118 | On a level with a single instance the cross value is undefined, and the checker warns (`W0034`). | Zero would read as "no cross pairing was found" where nothing was compared. Undefined fails a `require`, as every undefined measurement does; the warning says why before the run. |
| D119 | `distinct(list, index)` is `cycle` that never wraps. The list must be long enough by a static bound on the units of each target, taken from the counts of `select` (`E0576`, `E0577`); the executor checks the units it kept (`E0579`); a list with a repeated sequence is `E0578`. | `cycle` wraps silently, so 48 pairs on 24 stems give 24 stems used twice and no message. A count is known before the run only from `take_evenly` / `take_uniform` / `take_best`; a run-time error alone would be found after the search. The second argument is fixed to `index` because any other count can make two units meet. |
| D120 | The scope of `distinct` follows the table: a list in the row a target binds is distinct within the target; a column of a table no target binds is distinct through the design, the units counted through the targets in order. | A row a target binds belongs to that target; a table no target binds belongs to the design. No argument is needed and none can be set wrongly. `index` itself still starts at 1 in every target. |
| D121 | `orthogonal(...) as seq` generates a plain table with one `seq` column named `seq`. | A stem or barcode is no readout: `as readout` would put it under the pairing and codebook rules of a component type. The generator and its lock entry are unchanged. |
| D122 | Where units are numbered provisionally (the raw table, `audit`, `conditions`), `distinct` wraps like `cycle`. | Those tables number rows that are not the units of a design; an error there would make `--raw` and `audit` unusable for a protocol that is valid. |
| D123 | No check is made over the pool after `finalize`: the stem a unit drew is not measured against the arms of the other probes. | The value would exist only after selection and could filter nothing; the pool steps (`dimer_limit`, `cross_hybridization`) work on emitted oligos before numbering. Stated as a limit (21.7, 21.9), not solved. |
| D124 | A complex of more than two strands is declared: `complex NAME(strands:, helices:, junction:)` lists the strands and the helices between them, and nothing is predicted. | The compiler has no multi-strand structure prediction and no parameters for one; the designer of a split probe or a junction knows which parts are meant to pair. A declaration can be checked; a prediction from a model the tables do not support could not be trusted. |
| D125 | The two operands of `pair` are reverse complements by construction: the test compares the expressions piece by piece, never sequences. | A helix that exists for some candidates and not for others is not a declared helix. The test is static and its failure names the pieces. A literal piece is known by its content, so two parts written with the same literal are the same piece. |
| D126 | `junction:` is required, has no default and carries `from "..."`. One value serves every junction of the complex, a nick between two stacked helices included. | No measured junction or coaxial-stacking energy is in the parameter tables (`upl-thermo/params/MISSING.md`), and the repository enters no thermodynamic value from memory. The number is the user's, with its source, and it is in `explain`, the plan and the lock. A value per junction is not in this version. |
| D127 | The states are the sets of strands that hold the anchor and hang together through declared helices; a declared helix between two present strands is fully formed. The anchor is the first strand; `target` stands first. | The smallest model that answers "does the whole thing form, and what forms without the target". Partly formed helices and helices that were not declared would need the structure prediction of D124. |
| D128 | A helix is scored exactly as `duplex_dg` scores its sequence: blunt ends, no dangling end of the strand it sits in, no coaxial stacking. A state of `k` strands carries `k - 1` duplex initiations. | Two strands and one helix must be `bound_fraction` and `duplex_dg` to the last digit, whatever else the strands carry; with dangles they would not be. What the neighbours of a helix add is what `junction:` stands for. |
| D129 | Every strand but the anchor is at the one concentration `probe` of the conditions, and is set against its own hairpin as the probe of `bound_fraction` is. | `conditions` has one strand concentration. Per-strand concentrations and stoichiometry are a different surface and are left out (D134-D136 add them for one helix between two oligos). |
| D130 | `without: STRAND` removes the strand and renormalises over what is left; a `without:` that leaves the rest unconnected is an error (`E0584`), not the value 0. | The question is "how much of the pair holds together without the target": a fraction of the same kind as the whole. Where no helix holds the rest together the answer is 0 by declaration, and a column of zeros would look like a result. |
| D131 | Complex measurements take no `target:` argument: the target type is the protocol's (`experiment`, or the source). | A complex with `target` as a strand has one target; an argument could contradict the declaration. |
| D132 | Every complex measurement draws `W0035`, and `uprobe-upl conditions` leaves complexes out of its sweep and says so (`W0037`). | The model is not calibrated against any measured complex. The value ranks candidates and compares `without:` with the whole; it is not a yield. A recommendation of conditions from it would claim more. |
| D133 | A complex has at most 8 strands. | The states are enumerated: 2^7 subsets per row at most. Assemblies of more strands (an HCR polymer) are not complexes of this kind. |
| D134 | `NAME * n` in `strands:` says that `n` copies of the strand bind `n` identical sites of the first strand. The checker counts the sites: the paired part stands exactly `n` times on the first strand, without overlap (`E0588`). | Stoichiometry is declared like the rest of a complex and checked like it: statically, on the expressions, for every candidate at once. A ratio that the layout cannot hold is an error, not a number. |
| D135 | Copies are modelled as identical independent sites, and only where that has a meaning: one helix between two oligos, the strand that carries the sites first and without copies. `* n` next to other helices, a junction or the target is `E0589`. Sites that touch need `junction: 0 kcal/mol`. | What `secondary * 4` means inside a three-way junction (which copy closes the junction, what the states are, how neighbours couple) is not defined by "independent sites", and a partition function over such states would need cooperativity terms nobody has supplied. The restriction is stated; a model is not invented. A non-zero junction energy between touching sites would be exactly such a coupling. |
| D136 | `strands: {OLIGO: c, ...}` on `conditions` gives a strand a concentration of its own; `probe` is what a strand without an entry is at. Only the complex measurements read it. | The existing field keeps its meaning for every existing measurement and file. A map by oligo name needs no new kind of declaration, and a mixing ratio (1 uM : 4 uM) is written as what is pipetted. |
| D137 | A complex measurement is evaluated as identical sites with both strands finite when it is `complex_occupancy`, when the complex has copies, when `then:` is given, or when the conditions of `at:` name one of its strands in `strands:`; otherwise it is the evaluation of 23.2, to the last digit. Any of the four on a complex that is not one helix between two oligos is `E0589`. | No existing protocol contains any of the four, so no existing value moves. A concentration per strand in the states model of 23.2 would need a mass balance over every state; it is not done, and it is refused rather than silently read as `probe`. |
| D138 | The constant of one site is the constant of `bound_fraction`: the helix as `duplex_dg` scores it (DNA/DNA), the strand that binds set against its own hairpin, the strand that carries the sites not. The occupancy is the physical root of the mass balance over `n` x [first strand] sites and the total of the other strand; `complex_fraction` is the occupancy to the power `n`. `complex_dg` of a complex with copies is `E0587`. | No new parameter. With the binding strand in excess the expression is `K c / (1 + K c)`, the value of 23.2 (tested). `n` independent sites have no single free energy of formation; one site is `duplex_dg` of the part. |
| D139 | `then: [CONDITIONS, ...]` with `dilution: d` evaluates the same complex at each later step (its temperature, salt and formamide) with the totals of `at:` divided by `d`, and returns the lowest of all steps, the assembly included. `d` is one factor, applied once, default 1; the `probe` and `strands:` of a later step are not read. | The rule of `wash:` ("bound at hybridisation and not at the wash is not bound"), reused. It is an equilibrium at every step, the long-time limit: with the free strand washed away the true equilibrium is full dissociation, and survival through a wash is kinetic. No rate constant and no lifetime is in the compiler's parameters, so none is modelled, and the spec, the warning and the lock say so. |
| D140 | `then` before `:` is an argument name, as `with` is; elsewhere it is the keyword of `if`. | The word says what the argument is, and `if c then x` never has a colon after `then`. |
| D141 | Every measurement evaluated as identical sites draws `W0038` besides `W0035`, and the lock carries the flags `complex_independent_sites`, `complex_bridging_not_modelled` and, with `then:`, `complex_equilibrium_steps`, and the model under `parameters.complex_sites`. `uprobe-upl conditions` ignores `strands:` (`W0039`). | The value is an equilibrium of independent sites; kinetic stability, modified nucleotides and a strand that bridges two sites or two carriers are outside it, and whoever reads the number has to be told at the point of use. |
| D142 | A run that stops with status `error` leaves `summary.json` (status `error`, `stopped_at`, `error`) and nothing else: no probe table, no table of design-level oligos, no lock file, and those of an earlier run in the output directory are removed. The line that names the written summary says that the run failed. `output_files.lock` is `null`. | The summary is the record of a failed run and says so; a lock pins a result, and a failed run has none. A lock with `output.table: null` next to a `wrote ...` line read as a run that had worked (found with `E0568`, the same for every error that stops a started run). |
| D143 | `pM` is a concentration unit, next to `M`, `mM`, `uM`, `nM`. Values are printed back in the units they were printed in before (down to `nM`). | A scarce strand at a readout step is picomolar; `0.001 nM` was the only way to write it. Printing is unchanged so that no plan text or output of an existing protocol moves. |
| D144 | `W0026` of a complex measurement is reported at the measurement, names it and lists every strand of the complex that carries a modification; `W0035` of a measurement evaluated as identical sites says so, without the junction energy and `without:` that do not apply to it; both forms of `W0035` say that the value is not comparable with `bound_fraction` of one helix. | A complex is declared once and read by several measurements: a warning at the declaration repeated per measurement read as a duplicate and named only the first carrier. The two evaluations (D137) are different models and a warning that describes the other one misleads. |
| D146 | `nucleotide("LNA")` is scored with the parameters of `thermo.md` 18 in the measurements that pair two DNA strands (`duplex_dg` and `bound_fraction` with `target: dna` or `cdna`, `dimer_dg`, `cross_dg`, `cross_bound`, `dimer_limit`), and such a measurement draws no `W0026`. Only the literal name `"LNA"` counts. | The parameters exist for exactly this case; a warning on a value that is scored would teach the reader to ignore it. A name from a table is not known when the protocol is checked, and another spelling may be another chemistry. |
| D147 | A measured expression carries the LNA of the oligos it is a piece of, by name: an oligo its own `modify`, a part the positions of every oligo that concatenates it, moved to the part's first base; slices, concatenations and conditionals take the positions that fall in them. A part whose occurrences do not all give the same positions, counting every declared oligo with or without a `modify`, and positions that count from before the part over an operand of variable length, are not placed: the measurement is scored as DNA and reported (`W0040`). | `modify` is on the oligo and measurements read parts; the part is the same DNA in every oligo but not the same molecule. Where two oligos disagree, any choice would be a guess about which molecule the user meant, and the unmodified value with a warning is the behaviour there was. A warning, not an error: such a protocol compiled before and its values do not move. |
| D148 | `rc(a)` of a piece with LNA is the complementary strand and carries none; the LNAs are opposite it, and `duplex_dg` / `bound_fraction`, which pair a sequence with its perfect complement, score them on that complement. In a measurement of two given strands (`dimer_dg`, `cross_dg`, `dimer_limit`) each strand has only its own. | `rc(a)` is not the modified oligo (D80, section 7.1), but the duplex of `rc(a)` with its complement is physically the duplex of `a`: with the LNA mirrored onto `rc(a)` the doublets would be those of the wrong strand, with none the same duplex would have two values. |
| D149 | With an RNA target, in hairpins and folds, in `tm` and `rna_dna_dg37`, in complexes, and in the off-target and subject searches a sequence with LNA is scored as unmodified DNA and `W0026` says why. The off-target recall is not given LNA terms. The RNA case is evaluated with the mask, so that the lock carries `lna_hybrid_standin`; the value is the unmasked one, bit for bit. | No LNA/RNA or LNA hairpin parameters are in the compiler. The recall bound of `thermo.md` 12 is derived for DNA-scored energies and is not a bound of LNA-scored ones (`thermo.md` 18.6): keeping envelope and scoring both DNA keeps the stated guarantee, and an LNA-scored energy is never compared with a DNA-derived bound. Complexes locate their helices by pieces, not by names, and are left for a later step. |
| D150 | What the LNA parameters do not cover in a scored measurement is reported at run time, as `lna_*` flags of the measurement in the lock (`flags_used`), not as a warning; the lock states the LNA parameter sets under `parameters.lna` when the plan has a mask, and the measurements that read LNA as DNA under `parameters.lna_scored_as_dna`. The plan holds the masks only for measurements that read LNA: every other plan, lock and table is unchanged. | Whether an LNA ends up in a terminal pair or next to a loop depends on the candidate and, in a dimer, on the alignment found; the salt and base-set stand-ins hold for nearly every protocol and would be a warning on every line. The lock is where every other approximation of a value is recorded. |
| D160 | A number column of a table is an operand of a measure expression, and a list column of numbers is read through the reductions `min(E)` / `max(E)`, which evaluate `E` per element; `abs` and `min` / `max` of several values are added; a number column may be a list of any length, `T[]`, with `otherwise:` for the empty one. | "At least 75 nt from any probe of the base panel" is one `require` over `min(abs(lig_pos - base_panel.at))`, for any number of panel probes per target. A dedicated `distance_to_nearest` measurement would have answered this sentence and no other (the gap to an interval, the nearest upstream site, the largest of several limits); D108 left table columns out until a protocol needed them, and a per-target number was already allowed on the right of a comparison in `require` (section 10): the formula is still one for every target, its constants are the target's. One name for both forms of `min` follows what a reader knows from Python and spreadsheets; an element-wise `count` over a list was not added, because the requirement is a distance and `count` cannot return one. |
| D161 | `nearest_junction(s, absent_from:)` gives the position of the junction `junction_distance` measures to; of two at one distance the 5' one. | Selection "per junction" needs the junction of a candidate as a value. An annotation has no junction names and an ordinal would change with `absent_from` and `min_intron`; the position on the target is unique per junction, is what the lock records, and gives the signed offset by subtraction. |
| D162 | `per: KEY` on `take_best` and `take_evenly` selects within the units of a target that share a value of the discrete measurement `KEY`. The count is the target's, per group; undefined keys are one group; a step with `per:` asks no number of the target (no `partial`, no shortfall) and gives `distinct` no bound; kept rows stay in table order. Not on `take_uniform`, `spacing` or the whole-set steps. | "One probe per junction" was "one per target" unless a target had one junction. A key that is a measurement keeps one mechanism (a junction, a class from `count` or `lookup`, an exon number from a plugin) and needs no new kind of name. The key must be discrete because groups are equal values; the number of groups is a fact of the run, so every static statement that needs a number per target (status, `E0576`) is withheld rather than guessed. `take_uniform` keeps the 0.7.0 report, which is per target. |
| D163 | `max_tandem_repeat(s, unit:)` is a new measurement: whole copies only, any phase, ambiguous bases in no unit, and a unit that is one base repeated is not counted; `unit` is 2 nt or more. | `max_homopolymer` counts bases and takes `bases:` / `positions:`, which mean nothing for a unit; widening it would give one function two units of count. `matches` cannot state it without a back-reference, and a back-reference returns a bool for one motif length where the count orders candidates and serves every threshold. Homopolymers are left out because the methods that state this rule state a homopolymer limit next to it and write the motifs without them (60 of 64 for 3 nt, 252 of 256 for 4 nt); a run of nine A would otherwise be flagged twice. |

## 15. External measurements and selection steps

A measurement or a selection step may be implemented outside the compiler, by a **plugin**: a
program that speaks the wire protocol of `extern.md`. The protocol file declares the interface
it expects; the compiler checks every call against the declaration and, when the protocol is
bound for a run, the declaration against the installed plugin.

```upl
extern nupack {
  measure complex_dg(a: seq, b: seq, at: conditions, material: dna | rna = dna) -> kcal/mol
  measure pair_fraction(a: seq, b: seq, at: conditions) -> float
}

extern labtools {
  measure secondary_hits(s: seq, panel: int) -> int heavy reference
  step    thin_by_family(by: measure, max_per_family: int, seed: int)
}

measure dimer = nupack.complex_dg(probe_odd, probe_even, at: hyb)
require dimer >= -9 kcal/mol

select {
  spacing(2 nt)
  labtools.thin_by_family(by: genes, max_per_family: 2, seed: 1)
  take_evenly(20)
}
```

### 15.1 Declarations

`extern NAME { ... }` declares the functions of plugin `NAME` that the protocol may call. One
block per plugin; the block may list functions the protocol does not call, and need not list
every function the plugin has. `uprobe-upl plugin describe NAME` prints the block of an
installed plugin.

| Parameter type | Argument | On the wire |
|---|---|---|
| `seq` | any sequence expression; may be given by position, in signature order | upper-case DNA letters, one per candidate |
| `int`, `float` | a number | number |
| `bool` | `true` or `false` | boolean |
| a unit (`nt`, `C`, `M`, `mM`, `uM`, `nM`, `pM`, `kcal/mol`) | a quantity of that dimension, in any of its units | number in the declared unit (`w: nt`, `2 nt` -> `2`; `c: mM`, `1 M` -> `1000`) |
| `conditions` | the name of a `conditions` declaration that declares `temperature`, `sodium` and `probe` | record of numbers |
| `measure` (steps only) | the name of a measurement | its value for each candidate |
| `a \| b \| ...` | one of the words | string |

A measurement returns `int`, `float`, `bool` or a unit; a result in a unit is a quantity of that
dimension (`-> C` is compared with `37 C`). `%` is not a type: a fraction is a `float`.

A parameter with `= value` has that default, a constant of the declaration, shown by `explain`
and written by `fmt --explicit` like the defaults of section 12; every other parameter is
required. `seq`, `conditions` and `measure` parameters have no default.

Flags follow the signature, in any order (canonical order `heavy reference per_target`):

| Flag | On | Meaning |
|---|---|---|
| `heavy` | `measure` | Expensive: computed after every filter that does not depend on it. Without the flag an external measurement has the cost of a folding call (medium). |
| `reference` | `measure`, `step` | The plugin also receives the bound reference; the function cannot be evaluated before binding. |
| `per_target` | `step` | The step is called once per target instead of once for the whole pool. |

### 15.2 Calls

`measure NAME = plugin.fn(args)` and, inside `select`, `plugin.fn(args)`. The arguments follow
the declared signature. Every external measurement also takes the call argument
`on_error: fail | drop` (default `drop`): what happens to a candidate for which the plugin
reports an error. `drop` removes the candidate and reports it under one warning with the
plugin's message; `fail` stops the run. An external measurement is a measurement like any
other: it has a scalar type, may be read by `require`, steps, `spread` and `summary`, and is
index-dependent when one of its sequences is. Step arguments may be per-target parameters
(section 10).

### 15.3 Semantic contract (normative)

A plugin must behave like a built-in of the same kind. The compiler relies on this and does not
verify it, except where stated.

**Measurements**

1. **Pure.** The result depends only on the arguments and, with `reference`, on the content of
   the reference. Same input, same output, on any machine; no dependence on call order, batch
   composition or earlier calls.
2. The compiler may therefore evaluate each distinct argument tuple once, reorder calls, split
   them into batches of any size, run batches in parallel, skip candidates that are already
   removed, and cache results on disk keyed by plugin hash, function and arguments.
3. One scalar result of the declared type per item: a finite number (a whole number for `int`)
   or a boolean. The compiler verifies this on every response. A plugin may return extra named
   **detail** values per item; they are written to the output table and cannot be used in
   `require` or `select`.
4. An item may fail with a message; `on_error` decides what follows (15.2).

**Selection steps**

1. The step receives the current candidates and returns a **subset of their identifiers**,
   without duplicates, in any order. It cannot add or change candidates. The compiler verifies
   this on every call.
2. Deterministic for fixed arguments and candidates; a step that uses randomness must take a
   `seed` parameter.
3. Later steps see only the returned candidates, in the returned order.

A program that cannot meet these rules (a web service whose answers change) is not a valid
plugin. Impurity is detected only through the lock file: `run --locked` recomputes a sample of
cached external results and fails on a mismatch.

### 15.4 Binding and trust

A UPL file never names a program. `extern NAME` resolves only against the plugins the user has
registered on this machine (`uprobe-upl plugin add NAME -- COMMAND`); there is no lookup on
`PATH`. At binding the installed plugin must report, for every declared function, the same
signature (compared in canonical form). A missing registration, a missing function or a
different signature is a binding error (`E0720`-`E0723`, `diagnostics.md`). Extra functions of
the plugin are ignored. Registration, the wire protocol and the plugin-author guide are in
`extern.md`.

Not in this version: external sources for `windows(...)`, external oligo-building functions,
plugins that return new candidates or modify sequences, sandboxing, remote plugins.

## 16. Relaxation: `relax`

Some targets cannot reach the number of probes a panel asks for under the constraints that suit
the others (an AT-rich transcript, a member of a gene family). Without `relax` such a target ends
with what passes (status `partial`). `relax` states, in the protocol, which constraints give way
for those targets, in which order, and how far:

```upl
require target_gc in 0.40 .. 0.60
require genes <= 1
select {
  spacing(2 nt)
  take_evenly(24)
}

relax when count < 24 {
  level {
    require target_gc in 0.35 .. 0.65
  }
  level {
    require genes <= 2
    spacing(1 nt)
  }
}
```

### 16.1 Meaning

`count` is the number of units a target has when `select` is done. The threshold `N` is an
`int` literal >= 1 or an `int` table column (`relax when count < panel.count`, the value of the
row the target binds). It is written out: nothing is taken from `take_evenly`.

1. The protocol is evaluated as written. Its units have **level 0**.
2. Level 1 is evaluated **only for the targets whose count is below their threshold** (and that
   have a window at all); then level 2 for the targets still below it, and so on. A target that
   reaches its threshold, and every target that never fell below it, is not touched again.
3. The levels are **cumulative**: level `k` is the protocol with the replacements of levels 1 to
   `k` (a later level replaces an earlier replacement of the same requirement).
4. A level **keeps** every unit the target already has and **fills**: the candidates of the
   target are filtered by the requirements of the level and go through `select` again with the
   kept units fixed.
   - `spacing(gap)`: a candidate is dropped when it lies within `gap` of a kept unit (before or
     after it) or is the same oligo; the rest is spaced by the usual rule (first fit from the 5'
     end, `prefer`).
   - `take_evenly(n)`: when the target has more than `n` rows, the kept units stay and the
     missing ones are taken at evenly spaced ranks among the new candidates along the target.
   - `take_best(n, by:)`: when the target has more than `n` rows, the kept units stay and the
     missing ones are the best of the new candidates by the same ranking (a kept unit is never
     displaced by a better new one).
   - With `per:` (section 10) both steps do this within each group: "more than `n` rows"
     is said of the group, and the kept units of a group count towards its `n`.
   - `order` and `isoform_coverage` run once more, on the whole table, after the last level.
   The units of a relaxed target are written in order along the target, targets in the order
   the protocol without `relax` leaves them.
5. Every unit records the level that admitted it: column `relaxed` (after `index`; `0` for the
   protocol as written), present exactly when the protocol has a `relax` declaration.
   `summary.json` gets `relax` (per target: `threshold`, `level_reached` (the last level
   evaluated for it), `level_used` (the highest level a unit of its final table comes from: a
   level can be evaluated and admit nothing), `final`, `by_level`, `reached_threshold`; per
   level: its replacements and the targets it ran for) and `targets.<t>.relax_level_reached`,
   `targets.<t>.relax_level_used`. A target still below its threshold after the last level has status
   `partial`, as before.
6. `index` and index-dependent parts are assigned after the last level, over all units.

Because a level only loosens (16.3), a kept unit passes every later level, and the units with
`relaxed <= k` are exactly the result of the protocol cut after level `k`: adding a level never
changes an existing row. A run is deterministic; no measurement is computed twice for one
candidate (`plan.md` 10).

### 16.2 What a level may hold

| Entry | Replaces | Loosens when |
|---|---|---|
| `require m < v`, `require m <= v` | the one `require` that is an upper bound on `m` alone | `v` is not smaller (at the same `v`: `<` may become `<=`, not the reverse) |
| `require m > v`, `require m >= v` | the one `require` that is a lower bound on `m` alone | `v` is not larger |
| `require m in a .. b` | the one `require m in ...` | the interval contains the old one |
| `spacing(gap)`, `spacing(overlap: o)` | the one `spacing` step of `select` | the gap (`-o` for an overlap) is not larger; `prefer` as in `select` |

`m` is a measurement; the bounds are literals. A `from` clause may follow an entry. A
requirement that is part of a larger condition (`require a >= 1 C and b >= 2 C`), an equality, a
`not`, a bound read from a table column and every other select step cannot be relaxed in this
version; split a conjunction into two `require` declarations to relax one side. A level cannot
add or remove a requirement, a measurement or a step.

### 16.3 Static rules

- At most one `relax`; 1 to 8 levels; no empty level (`E0520`). Levels are a list: there is no
  jump and no cycle.
- The threshold is a count (`E0521`).
- Each entry has one of the forms of 16.2 (`E0522`, `E0526`) and exactly one thing to replace
  (`E0523`); it must not be stricter than what is in force (`E0524`) and the proof needs literal
  bounds (`E0525`). An entry equal to what is in force is allowed (restating for clarity); a
  level in which nothing gets looser is `W0012`.
- The protocol with each level applied is checked like any protocol (types, units, bounds of
  parameters); its diagnostics point at the level.
- With `relax`, `select` may hold only `spacing`, `take_evenly`, `take_best`, `order` and
  `isoform_coverage` (`E0527`): the other steps (`pool_limit`, `take_uniform`,
  `cross_hybridization`, `avoid_clusters`, plugin steps) have no rule yet for keeping earlier
  units.

`fmt` writes one entry per line; `explain` lists the threshold of every target and, per level,
each replacement with what it replaces; `plan` prints the nodes that differ per level. YAML
protocols have no counterpart and are unaffected.

## 17. Imports

`import NAME, ... from "file.upl"` shares tables, conditions, `extern` blocks and sequence
constants between protocol files; importable files start with `library NAME`. Specified in
`import.md`.

## 18. The experiment: `experiment`

```upl
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
conditions hyb_wash(temperature: 37 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %)
experiment {
  target rna
  hybridize probe at hyb
  wash at hyb_wash
}
measure on = bound_fraction(rc(site))          // at: hyb, target: rna, wash: hyb_wash
measure hp = hairpin_dg(probe)                 // at: hyb
```

The block states how the probes are used: which oligos (or parts, or `probes`: every emitted
oligo) hybridise, under which `conditions`, what the target is, and the wash. Each line is
optional and given at most once (`E0530`); `wash` needs `hybridize` (`E0530`); `target` is `rna`,
`dna` or `cdna` (`E0303`; `cdna`: section 18.1).

`hybridize` takes one name or several, separated by commas as in `emit`:
`hybridize probe_odd, probe_even at hyb` names both halves of a split pair, `hybridize
padlock, primer at hyb` the two oligos of a SNAIL pair. The names share the line and its one
`conditions` (a second `hybridize` line is `E0530`): the oligos named are those that are in
the hybridisation mix together and bind the target. A name is written once, and `probes`
stands alone (`E0541`). One name means what it meant before the list existed. What each
reader of the line does with several names is in "Several hybridised oligos" below. `experiment`, `hybridize` and `wash` are not reserved words. `salt_model auto`
(default) selects Owczarzy for direct DNA duplexes and probe dimers with positive
magnesium, even with explicit conditions. Other cases use SantaLucia, including
hairpins and the indexed off-target measurements (`thermo.md` 12.3).
`salt_model santalucia` restores SantaLucia throughout (other values give `E0536`).

The other lines supply arguments the thermodynamic calls leave out (`duplex_dg`, `hairpin_dg`,
`bound_fraction`, `dimer_dg`, `dimer_limit`); an argument written in a call always wins.

| Left out | Taken from |
|---|---|
| `at:` | `hybridize ... at C` |
| `wash:` (`bound_fraction`, `dimer_limit`) | `wash at W`, only when the call does not write its own `at:` |
| `oligos:` (`dimer_limit`) | the `hybridize` subjects, in the order written; `probes`: every emitted oligo |
| `target:` (`duplex_dg`, `bound_fraction`) | `target` of the block, else the source |

Target inference from the source: `mrna()`, `cds()`, `utr()` -> `rna`; `genome()` -> `dna`;
`literal()` -> none, so `target:` must be written (`E0531`). `cdna` is never inferred. A
`target` that disagrees with the source is allowed and warned (`W0017`; for `target dna` on a
spliced source the message names `target cdna`); `target cdna` on a spliced source is not a
disagreement (18.1). `hairpin_dg` and `dimer_dg` score DNA strands only and
take no `target:` (`E0532`). A thermodynamic call with no `at:` and no block is `E0201`; the
conditions must declare `temperature` and `sodium` (all four functions) and `probe`
(`bound_fraction`, `dimer_limit`), else `E0501`. `duplex_dg` or `bound_fraction` of a sense
sequence (`site`) on an RNA target is warned (`W0018`): the probe is the reverse complement.

**The hybridised oligo pairs with its target (`W0023`).** When `hybridize` names oligos or
parts, the source is spliced RNA (`mrna`, `cds`, `utr`: the window is then known to be the
sense of the transcript) and the target type is `rna` (stated, or inferred from that source),
every piece of the site in each of them should be a reverse complement. If all the pieces of
one are in sense orientation (`part binding = site`, no `rc`), that oligo is a copy of the RNA
and cannot pair with it: a warning at its name in `hybridize`, which says to build the binding
part from `rc(site)` or, when the probes bind reverse-transcribed cDNA, to state `target cdna`.
Each name is judged on its own, so one half of a split pair without its `rc` is reported
whatever the other half is. A named oligo is not judged when the answer is not certain: for a
`dna` target (both strands are there); for a `genome()` or `literal()` source, whatever
`target` says (a genome window is the + strand, a literal is what was given: neither is known
to be the sense of the RNA); for an oligo without a piece of the site, with pieces of both
orientations (through parts, slices, concatenations and both branches of a conditional), or
with a piece under a function other than `rc`.

**Without a name.** When no oligo is named (no `experiment` block, no `hybridize` line, or
`hybridize probes`), the emitted oligos are judged together, and only for the one case that
leaves nothing to guess: a set of copies of the RNA. `W0023` is reported, at the declaration
of each oligo concerned, when all of these hold:

- the source is spliced RNA and the target type is `rna`, inferred from the source or stated
  (the message says which, and how to state `target cdna`);
- at least one emitted oligo holds a piece of the site, and **every** emitted oligo that
  holds one holds **exactly one**, in sense orientation (`oligo probe = site + readout`);
- no measurement writes `target: cdna` or `target: dna` in its call.

So the whole set is unjudged as soon as one emitted oligo holds a reverse complement (a
primer for the RNA next to an oligo for its cDNA, or a pair with one `rc` missing: name the
oligos to have each judged), two or more pieces of the site (the two arms of a padlock for
cDNA are the sense sequence, `site[16 .. 30] + ... + site[1 .. 15]`: a design the YAML
templates hold without being able to say `cdna`), pieces of both orientations, or a piece
under a function other than `rc`. A protocol with `target cdna` or `target dna`, or with a
`genome()` or `literal()` source, is never judged this way. An oligo emitted on purpose as a
copy of the RNA (a sense control) carries the warning; nothing else does over the protocols
of the repository (D106).

**Several hybridised oligos.** What reads the `hybridize` line, and what it does with
several names:

| Reader | With `hybridize A, B at C` |
|---|---|
| `at:` of every thermodynamic call | `C`: one line, one `conditions`, whatever the number of names |
| `wash:`, `target:` | unchanged: they do not read the names |
| `oligos:` of `dimer_limit` | `[A, B]`, in the order written (with `probes`: every emitted oligo) |
| `W0023` | each name is judged on its own; one warning per name that has the strand of the target |
| the rule of design-level oligos (`E0569`, section 21) | each name is checked: none may be a design-level oligo |
| `explain` (a cDNA protocol, 18.1) | `hybridize: A, B at C`; JSON `"subjects": ["A", "B"]` (one name: `"subject": "A"`, as before) |
| `W0018`, `W0024`, `E0550` | they judge the sequence a measurement is given, not the names of the block: unchanged |
| the plan, the lock, `run`, `audit`, `conditions` | they do not read the names. They see the calls with the arguments above filled in; `audit` and `conditions` take the conditions from the `at:` of those calls and the binding region from the construction of the oligos (`audit.md` 2, `conditions.md` 1, 2). Naming one oligo, several or `probes` changes nothing there except the `oligos:` of a `dimer_limit` that leaves them out |

No reader takes one name only, so there is none that refuses several.

### 18.1 First-strand cDNA: `target cdna`

```upl
experiment {
  target cdna                // first-strand cDNA of the source transcript
  hybridize padlock at hyb
}
site = windows(mrna(transcripts: mane), length: 30 nt)
part padlock_arm_5 = site[16 .. 30]      // sense: the arms are the mRNA sequence itself
part padlock_arm_3 = site[1 .. 15]
measure arm_dg = duplex_dg(padlock_arm_3)             // DNA/DNA, target: cdna
```

Methods that reverse transcribe the RNA in situ and hybridise to the product (padlock ISS,
HybISS) bind **first-strand cDNA**: one DNA strand, the reverse complement of the
transcript. `target cdna` states it, and `target: cdna` is accepted wherever a measurement
takes `target: rna | dna`. The window is still cut from the transcript and `site` is still
the sense sequence; what changes is the molecule the probes meet.

| Rule | With `target cdna` |
|---|---|
| Source | spliced RNA only: `mrna()`, `cds()`, `utr()`. With `genome()` or `literal()` it is an error (`E0540`), in the block and in a call: genomic DNA is `target dna`, and a given sequence states the strand it is with `rna` or `dna`. No `W0017` on a spliced source |
| Parameters | DNA/DNA, exactly as `target dna`: `duplex_dg`, `bound_fraction` and the `subject_*` and `offtarget_*` measurements give the values `target: dna` gives for the same duplex, with the same salt rule (`thermo.md` 11) |
| Probe side | the sense sequence. `duplex_dg`, `bound_fraction` or an `offtarget_*` measurement of a sequence whose pieces of the site are all reverse complements is warned (`W0018`); an oligo of the protocol that binds the RNA itself (a reverse-transcription primer) writes `target: rna` in its call |
| Hybridised oligo | `W0023` inverted: warned, for each oligo that `hybridize` names, when every piece of the site in it is a reverse complement (`rc(site)` arms on cDNA), under the same conditions of certainty as above. The rule without a name (section 18) is for RNA only: with `target cdna` and no name, nothing is judged (a reverse-transcription primer is a reverse complement and belongs to such a protocol) |
| Subjects (section 9.1) | a subject read from a target or the reference is that transcript's first-strand cDNA; `E0550` is for the antisense sequence; `rna(...)`, `dna(...)`, `dsdna(...)` are unchanged |
| Sequence searches | unchanged: a probe in sense binds the cDNA of exactly the transcripts that hold a copy of the window, the transcripts an antisense probe binds as RNA. `mapped_genes(site, strand: sense)` is the search for both; `strand: antisense` or `both` on a sense sequence is `W0008` as before, and as before `W0008` reads one piece only: `site`, a site part, a slice of one, or a part that is one (section 13). A concatenation is not read, so the two arms of a padlock searched as one sequence (`site[16 .. 30] + site[1 .. 15]`, or `arm_5 + arm_3`) draw no `W0008` with `strand: antisense`, on cDNA or on RNA; search an arm, or the window. `mapped_genes(rc(site), strand: sense)` counts the transcripts that hold the reverse complement, whose cDNA the probe does not bind: warned (`W0024`, fix `antisense`), only when the block states `target cdna` and every piece of the site in the sequence is a reverse complement. `kmer_count` and `mapped_sites` are not judged |
| Thermodynamic off-targets | `offtarget_dg`, `offtarget_load`, `specificity`, `offtarget_pool`: default `scope: transcriptome`; the sites are the reverse strands of the transcripts (their cDNA), scored DNA/DNA (`thermo.md` 13). With `scope: genome` the genome is searched on both strands, as for `dna` |
| `explain`, plan, lock | `explain` prints an `experiment` entry (`target: cdna`, the `hybridize` line with every name) after `site`, for a cDNA protocol only (`explain.md`); every call that reads the target carries `target: cdna` in the plan; the lock records `cdna` on the `thermo` entry, the orientation on `thermo/recall` and the cDNA subjects under `subjects` (`lock.md` 1) |
| `isoform_coverage` | unchanged, and so not for sense oligos: it reads the `rc(site)` operands of an emitted oligo (check 48), which a cDNA padlock does not have (`E0538` with a `transcript` target, `W0021` otherwise). Use the subject measurements against `sibling_targets()` or `sibling_transcripts()` |
| `uprobe-upl conditions` | refuses a protocol that states `target cdna` (not yet supported: the sweep models RNA transcripts and genomic DNA, `conditions.md`) |
| YAML | U-Probe YAML cannot say it. `migrate` never writes `cdna`; `target_type: cdna` is `M0002` (`yaml-mapping.md`) |

Examples: `examples/padlock_iss.upl` (HybISS), `examples/isoform_padlock_cdna.upl` (one
padlock per isoform-specific junction, each arm measured against the cDNA of the other
isoform).

Not modelled: the efficiency and extent of reverse transcription (a site 3' of a
gene-specific primer is not in the cDNA), RNase H digestion of the RNA strand, and second
strands. A cDNA target is the full first strand of every transcript.

Wash rule: a site counts as bound only when it is bound at the hybridisation and still bound at
the wash. `bound_fraction` with `wash` is the smaller of the two fractions; `dimer_limit` with
`wash` counts a pair as a conflict only when its bound fraction reaches `max_bound` under both
conditions. `duplex_dg`, `hairpin_dg` and `dimer_dg` are values at `at` alone. The model, the
parameter sets and the approximations are in `thermo.md`; each run records them in the lock
file (`lock.md`). An `image` line (`encoding.md` 5.1) is a later phase and is not parsed.

## 19. Conditionals and compile-time repetition

Three forms choose or repeat pieces of a sequence. All are expressions: they have a value, no
effect and no state. `join` and `repeat` are expanded while the protocol is checked, a
conditional is an ordinary operation of a `build` node, so a protocol still compiles to the
same finite plan of `plan.md` and every guarantee of the language holds unchanged: the static
checks of section 13, the reordering of filters, the lock file, the completeness of the
off-target searches.

```upl
// HCR: odd units carry one half of the initiator, even units the other.
oligo probe = if mod(index, 2) == 1 then amplifier.init_odd + "AA" + binding
              else binding + "AA" + amplifier.init_even

// MERFISH: the readouts of on-bits k+1, k+2, k+3.
part readouts = join(for k in 1 .. 3: rc(code.readout(index + k)))

part spacer = repeat("TTA", 4)                          // "TTATTATTATTA"
part arm = if arm_tm > 60 C then rc(site)[1 .. 20] else rc(site)
```

### 19.1 `if COND then A else B`

- Both branches are written; there is no `if` without `else`. The `else` branch reaches as
  far as an expression can (`if c then a else b + x` is `if c then a else (b + x)`), so a
  conditional that is an operand stands in parentheses: `x + (if c then a else b)`
  (`E0015` otherwise). `else if` chains need no parentheses.
- **Type.** The branches are two `seq` or two `int`; the conditional has their type
  (`E0870`). No other type has a conditional in this version.
- **Condition.** `COND` has the grammar of `require` (`and`, `or`, `not`, parentheses,
  comparisons, `in`). A comparison is one of two kinds (`E0871`):
  - *integers*: both sides are `int` expressions of the candidate: `index`, `int` table
    columns of the target's row, loop variables, literals, `+`, unary `-`, `mod`, and
    `int` conditionals;
  - *measurements*: a measurement on the left and a constant, a table column or another
    measurement on the right, with the types and units of `require` (section 10, checks 7
    and 30). A `bool` measurement stands alone. As in `require`, a comparison on an
    undefined measurement is false, so `if m > x then A else B` is `B` for such a
    candidate (and `if not m > x ...` is `A`).
- **Dependencies.** A sequence whose condition reads a measurement depends on it: the plan
  computes the measurement first, and a measurement of that sequence after it. A cycle
  (`measure g = gc(p)`, `part p = if g > 0.5 ...`) is `E0103`, as every cycle is. The
  measurement must exist before selection: one that is measured on an index-dependent
  sequence cannot be read by a condition (`E0872`).
- **`index`.** A conditional is index-dependent when its condition or either branch is,
  *as written*: `if 1 == 1 then "A" else cycle(l, index)` is index-dependent although the
  second branch is never taken.
- **Static length.** The length interval of a `seq` conditional is the smallest interval
  that holds both branches (`[min(a.min, b.min), max(a.max, b.max)]`). When the condition
  is a compile-time constant it is the length of the branch taken; the plan refines the
  interval per target where the condition reads only table columns. Every check that
  reads a static length (slices, check 12; `modify`, check 16; `W0101`/`W0102`) uses this
  interval: a slice of a conditional has to be valid for the shorter branch.
- **Where.** A conditional whose value differs between candidates, and `mod` likewise,
  is a sequence operation: it is written in a `part`, an `oligo` or the sequence argument
  of a measurement, and an `int` one inside a sequence function there
  (`cycle(list, if ... then 1 else 2)`). The arguments of `windows`, measurements,
  records and select steps and the bounds of `require` stay constants, table columns and
  measurements (`E0876`). A conditional over compile-time ints is itself a constant and
  may stand wherever an `int` constant may.
- A condition that is a compile-time constant costs nothing: the pass `fold` replaces the
  conditional by the branch taken (`plan.md` 4).

### 19.2 `mod(a, n)`

`mod(a, n)` is the remainder of the `int` `a` by `n`, in `0 .. n - 1` for every `a` (floored:
`mod(-1, 4)` is `3`, in line with `cycle`). `n` is a compile-time `int` of at least 1
(`E0873`, `E0207`). `mod(index, 2) == 1` holds for the first, third, ... unit of a target.

### 19.3 `repeat(s, n)`

`repeat(s, n)` is `s` concatenated `n` times: `s + s + ... + s`. `n` is a compile-time
`int` of at least 1 (`E0873`, `E0207`). The static length is `n` times that of `s`. Every
copy is the same expression: with a conditional or `cycle` inside, every copy takes the
same value for a candidate.

### 19.4 `join(for K in A .. B: BODY)`

`BODY` once for every `K` from `A` to `B`, both included, concatenated in that order:

```
join(for k in 1 .. 3: f(k))   =   f(1) + f(2) + f(3)
```

- `A` and `B` are compile-time ints with `A <= B` (`E0873`, `E0208`); negative bounds are
  allowed.
- `K` is an immutable `int`, in scope in `BODY` only. It must not be `index`, a name of the
  protocol or the variable of an enclosing `join` (`E0875`).
- `BODY` is a `seq` expression (`E0200`). Inside it a slice position may also be a
  compile-time `int` computed from loop variables (`site[k .. k + 9]`).
- The meaning is the expansion: the checker checks `BODY` once per value with `K`
  replaced by that value, so a list index, a slice or a `cycle` in it is checked for
  every value, and the checked protocol and the plan hold the concatenation and no loop.
  A protocol written with `join` and the protocol with the concatenation written by hand
  have the same plan and the same lock file. A problem of `BODY` is reported once, not
  once per value.

### 19.5 Compile-time ints and the limit

A *compile-time int* is an `int` expression made of literals, loop variables, `+`, unary
`-`, `mod` and conditionals over them. `index`, table columns and measurements are not
(`E0873`): the number of copies is the same for every target and candidate, which is what
lets the plan stay one graph (`plan.md` 2).

`join` and `repeat` together make at most **1024 copies** of any expression; nested
repetitions multiply (`join(for i in 1 .. 64: repeat(s, 32))` is 2048 copies: `E0874`).

## 20. Templates

A template names an expression and gives it parameters. A call is replaced, while the
protocol is checked, by the body with the arguments in the place of the parameters; nothing
after the checker knows about templates. A protocol that calls a template and the protocol
with the body written out by hand have the same resolved protocol (`explain`), the same
plan, the same plan hash and the same output, and their lock files differ only in `source`
(the checksums of the files read).

```upl
// A binding part followed by `copies` arms, each after a spacer.
template tailed(binding: seq, spacer: seq, arm: seq, copies: int) =
  binding + join(for k in 1 .. copies: spacer + arm)

// Odd and even units carry the arms at opposite ends.
template alternating(binding: seq, arm: seq, unit: int) =
  if mod(unit, 2) == 1 then binding + "TT" + arm else arm + "TT" + binding

// An `int` template.
template slot(unit: int, colours: int) = mod(unit, colours) + 1

oligo probe = alternating(rc(site), readout.arm, unit: index)
part tail = tailed(rc(site), "TT", cycle(code.readouts, slot(unit: index, colours: 4)), copies: 2)
```

The first call is `if mod(index, 2) == 1 then rc(site) + "TT" + readout.arm else readout.arm +
"TT" + rc(site)`, and is checked, planned and printed as that.

### 20.1 Declaration

`template NAME(PARAMS) = BODY`, in a protocol or a library, anywhere among the declarations
(canonical place: after `site`). `NAME` is a name of the protocol namespace (section 4): it
clashes with a table, part, measurement or imported name of the same file (`E0100`), and it
is not the name of a built-in function (`E0877`), so that a call always means one thing.
The kinds and position rules that exist only inside `modify` (`anchor`, `blocker`, `label`,
`quencher`, `nucleotide`, `spacer`, `every`, `each`, `boundary`; section 7.1) are the
exception: a template may have one of these names, because a protocol written before they
existed may have such a template; in a sequence expression the name then means the
template, and inside `modify` it means the kind or the rule. A template has no `from` and is not a column of the output.

### 20.2 Parameters

| Type | An argument is | In the body it is |
|---|---|---|
| `seq` | a sequence expression | a sequence: operand of `+`, of a slice, argument of `rc`, `reverse`, `repeat`, of a template |
| `int` | an `int` expression (`index`, an `int` column, a compile-time int), or an `int` measurement | an `int`: slice position, count, bound, modulus, operand of `+`, side of a condition |
| `float`, `bool`, a unit (`nt`, `C`, `M`, `mM`, `uM`, `nM`, `pM`, `kcal/mol`) | a constant of that type, or a measurement of that type; for `bool` a measurement | a side of the condition of an `if`; a `bool` is a condition |

`conditions`, `measure` and word sets, which an `extern` signature may have, are not
parameter types; a parameter has no default and is not called `index`; two parameters have
different names (`E0878`). A template may have no parameters (`template linker() = "TTTT"`).

### 20.3 The body

An expression of section 7 and section 19: literals, `+`, unary `-`, slices, `rc`,
`reverse`, `mod`, `repeat`, `join`, `if`, and calls of templates. It is **closed**: a name in it is a parameter, a loop variable of
one of its own `join`s, or (in call position) a built-in function or a template of the same
file. `site`, `site.part`, `index`, `table.column`, a part, a measurement and a loop
variable of the caller are not visible (`E0879`): the caller passes them. Measurement
functions (`gc`, `tm`, ...) are called only in `measure` (`E0309`), in a body as anywhere:
the caller declares the measurement and passes it.

The body reads every parameter (`E0880`) and is a `seq` or an `int` (`E0883`); the type is
inferred, not written. It is checked once at the declaration, whether or not anything calls
the template, with each parameter standing for an unknown value of its type: names, types,
units, argument lists, the form of conditions. What depends on a value is left to the calls:
slice positions against lengths, whether a count is a compile-time int and at least 1,
whether the measurement of a condition stands on the left.

### 20.4 Calls

`NAME(ARGS)` wherever a sequence or `int` expression may stand: in a `part`, an `oligo`, the
sequence argument of a measurement, another template. `seq` parameters are given by position,
in the order of the declaration, or by name; every other parameter by name; each exactly
once (`E0200`, `E0201`, `E0202`, `E0205`, `E0302`, as for a built-in). An argument has the
type of its parameter (`E0200`, `E0203` for a number without its unit); an `int` constant is
accepted for a `float`.

The value of the call is the body in which every read of a parameter is the argument. So:

- An argument is checked once, where the call stands, with the names of the caller. A read
  of the parameter is that checked expression; if the body reads it twice, the result holds
  it twice. Nothing is evaluated, there is no order of evaluation and no effect to order.
- Everything known of the argument is known in the body: its length (a slice of a parameter
  is checked against the length of this argument, `E0402`), whether it is a compile-time
  int (`repeat(s, n)` needs `n: 3`, not `n: code.n`: `E0873`), whether it depends on
  `index` (the declaration that holds the call is then index-dependent, section 7), which
  declarations it reads.
- The rules of section 19 hold for the result: a condition over an index-dependent
  measurement is `E0872` at the call, a list element chosen by an argument that depends on
  `index` needs `cycle` (`E0405`).
- A problem that the body has with these arguments is reported **at the call**, with a
  label "in the body of template `NAME`" at the place in the body; through nested calls
  there is one label per body, innermost first. A body in a library is labelled in the
  library file.

### 20.5 Limits

- **No recursion.** A template that calls itself, directly or through others, is `E0881` at
  the declaration; the message gives the cycle (`a -> b -> a`).
- **Depth.** Calls nest at most 16 deep: a body that calls a template whose body calls a
  template, and so on (`E0882`, at the declaration).
- **Size.** One call in the protocol expands at most 1024 bodies, counting the calls its
  bodies make. The limit of 1024 copies of section 19.5 covers templates: a parameter that
  the body reads `k` times is `k` copies of its argument, multiplied with the repetitions
  around the call and with the copies inside the argument (`twice(twice(s))` with
  `template twice(s: seq) = s + s` is four copies of `s`). Both are `E0874`.

### 20.6 Libraries

A library may hold templates, and `import NAME from "lib.upl"` imports one (`import.md`).
The body of an imported template is resolved in the library: it calls the templates that
the library declares or imports, whether or not the importing file imports them, and never
a template of the importing file. Those templates are not visible in the importing file
(`E0301` when called there). Two files may each have a template `linker`; each body calls
its own.

### 20.7 Tools

`fmt` prints `template NAME(PARAMS) = BODY` on one line when it fits, otherwise the body on
the next line, one level deeper (`format.md`). `explain` and `plan` print the expansion:
templates are not declarations of the resolved protocol, an imported one is listed under
`imports` with `kind` `template`. `fmt --explicit` keeps templates and calls as written.

### 20.8 Not in this version

| Not supported | Why, and what would change it |
|---|---|
| Declaration templates (a bundle of `part`, `measure`, `require` instantiated with a prefix) | Open question. It would generate names, which the flat namespace and "every name used in a file is written in that file" exclude, and columns of the output would appear that no line of the protocol names. An expression template covers the layouts at hand; the measurements of a design stay written in the protocol. |
| Reading `site`, `index` or a table in a body | D47. A library template that carries its own constant (a spacer, a table of arms) is the first thing to add if lab libraries ask for it; today the caller imports the constant and passes it. |
| Parameters of list type (`seq[4]`), `conditions` or measurement functions | The argument `cycle(code.readouts, index + k)` is passed instead of the list. A list parameter needs a list type in expressions, which the language does not have outside table columns. |
| Defaults; a declared result type | D46; the type of the body is evident from it. |
| Templates as select steps, measurements or conditions (`bool` result) | A condition is not an expression of the language (section 19.1); measurements belong to the protocol (`import.md` 8). |
| Recursion, a `while`, a count that is not a compile-time int | D43. |

## 21. Design-level oligos

Every `oligo` of sections 7 and 11 is built per candidate window and is a column of the
probe table. A design also has oligos that exist once: an amplifier strand, a bridge, a
common primer or anchor (once for the design); a labelled readout oligo per readout, a
detection oligo per colour (once per row of a table); a gene-specific primer that reads the
row its gene binds (once per target). Written as a constant `part` they are repeated on every
probe row and nothing says that each is one reagent.

```upl
table readout(arm: seq, min_tm: C) { R1 = ["ATCCTCCTTCAATACATCCC", 50]  R2 = [...] }

oligo amplifier per design = layer("GTTGAAGA", arm, copies: 4)      // one for the design
oligo readout_probe per row of readout = readout.arm                 // one per table row
oligo gene_primer per target = "TAATACGACTCACTATAGGG" + panel.tag    // one per target
modify readout_probe(three_prime: fluorophore("Cy5"))

oligo probe = rc(site) + "TT" + rc(readout_probe)     // a candidate reads it like a part
emit probe                                              // design-level oligos are not emitted

measure readout_tm = tm(readout_probe, at: hyb)
require readout_tm >= readout.min_tm                    // a design-level check
```

### 21.1 Declaration and multiplicity

`oligo NAME per LEVEL = Expr [From]`, with `LEVEL` one of:

| Clause | Instances | A table column `T.c` is |
|---|---|---|
| `per design` | one | not available (`E0564`) |
| `per row of TABLE` | one per row of `TABLE`, in row order, **bound by a target or not** (D82) | the cell of that row, for `TABLE` only |
| `per target` | one per target, in target order | the cell of the row the target binds (every target binds one, check 15) |
| `per element of TABLE.COLUMN` | one per sequence of a `seq` or `seq[n]` column, rows in order and the elements of a row in order, bound by a target or not (section 21.9) | as for `per row of TABLE`, with `TABLE.COLUMN` itself one sequence: the element |

The expression is an ordinary sequence expression (section 7): literals, `+`, `rc`,
`reverse`, slices, `list[i]`, `cycle` with a constant count, `repeat`, `join`, `if` on
constant ints, template calls, and parts that themselves read nothing of a candidate. `site`,
a site part and a measurement are static errors (`E0562`), `index` is `E0563`; there is no
window and no unit number. The static length is checked as for any oligo, and `modify`
applies unchanged (positions against that length).

A row no target binds draws no `W0014` in a table a `per row of` oligo is built from: the row
is used. An oligo `per row of T` that reads no column of `T`, or `per target` that reads no
column, is the same sequence in every instance: `W0031`, fix `per design`.

**Modifications.** `modify` (section 7.1) applies to a design-level oligo with every kind
and position rule: `of:` and `boundary` name the parts the oligo concatenates, and a rule is
evaluated on each instance. A name read from a `text` column follows the level of the oligo
like any table read: per row of that table, the dye of each row, bound or not (one labelled
oligo per colour); per target, the row the target binds; for the design, an error
(`E0564`), as is a column of another table for an oligo built per row.

```upl
table readout(arm: seq, dye: text) {
  R1 = ["ACACTACCACCATTTCCTAT", "Cy5"]
  R2 = ["AAACACACACTAAACCACCC", "Alexa750"]
}
oligo readout_probe per row of readout = rc(readout.arm)
modify readout_probe(three_prime: fluorophore(readout.dye))
```

### 21.2 Reading a design-level oligo

A design-level oligo is in the protocol namespace and is read by name like a part:

- by another design-level oligo whose level sees it: `per design` from anywhere; `per row of
  T` from `per row of T` and from `per target` (the row the target binds); `per target` from
  `per target` (`E0564` otherwise);
- by a part, an oligo or a measurement of a candidate: the value for the candidate's target
  (the oligo itself for `per design` and `per target`, the one of the bound row for `per row
  of T`, which every target then has to bind). `oligo probe = rc(site) + rc(readout_probe)`
  makes the probe's arm the complement of the reagent by construction, and
  `measure x = dimer_dg(probe, with: readout_probe, at: hyb)` measures one against the
  other. These are measurements of the candidate and columns of the probe table.

A part read only by design-level oligos and their measurements belongs to them: it is not a
column of the probe table, and its table reads follow the level of its readers. A part that a
candidate also reads stays a column, with the rules of section 7.

### 21.3 Output: `<protocol>_design_oligos.tsv`

Written by `run` next to the probe table whenever the protocol declares a design-level
oligo, also when no probe was designed; not written (and a file of that name from an earlier
run removed) when the run fails. One row per oligo and instance: the levels in the order
design, target, then the tables in declaration order; within a level the oligos in
declaration order, each with its instances in order. Tab-separated, one header line:

| Column | Content |
|---|---|
| `oligo` | the name |
| `level` | `design`, `target`, `row` or `element` |
| `table`, `row` | the table and the row of a `row` oligo; of an `element` oligo the table and `ROW` (a `seq` column) or `ROW[k]` (element `k` of a `seq[n]` column); empty otherwise |
| `targets` | the target of a `target` oligo; the targets that bind the row (of a `row` or `element` oligo), joined by `;` (empty for a row no target binds); empty for `design` |
| `sequence`, `length` | 5'->3', and its length in nt |
| `modifications` | only when some design-level oligo has a `modify`: the cell of `OLIGO.modifications` (section 11) for that instance, a JSON array with one record per modified site (`[{"probe": "readout_probe", "type": "fluorophore", "position": "3prime", "name": "Cy5"}]`); a name from a `text` column is that of the instance's row; empty for the oligos without a `modify` |
| one per design-level measurement | in the order of the oligos, then of declaration; the value on the rows of its oligo, empty elsewhere; numbers as in the probe table |
| `NAME.partner` after a `cross_dg` / `cross_bound` measurement `NAME` | the instance the value is against, as written in `row` (the target for a `target` oligo); empty where the value is undefined (section 21.9) |

`summary.json` gains `design_oligos`: `file`, `rows`, `oligos` (per oligo: `name`, `level`,
`table` for a `row` oligo, `table` and `column` for an `element` oligo, `instances`, `length.min` / `length.max`, `measures`,
`modifications` when modified: its entries as in the key `modifications` of section 11, with
`units` counting instances) and `requirements` (per design-level `require`: `require`,
`level`, `table`, `instances`, `failed`); and `output_files.design_oligos`. The table is not
part of the workbook, of the HTML report or of the raw table of `--raw`.

### 21.4 Measurements and requirements

A `measure` whose arguments read a design-level oligo and nothing of a candidate (no `site`,
no `index`, no other measurement) is a **measurement of that oligo**, the first one its
arguments read: one value per instance, a column of the second table and not of the probe
table, left out of the default `summary(columns:)`. The functions are those that need only
sequences and conditions:

`gc base_fraction length max_homopolymer max_window_count tm fold rna_dna_dg37 self_match
matches hairpin_dg dimer_dg duplex_dg bound_fraction cross_dg cross_bound complex_fraction
complex_dg complex_occupancy`

(`dimer_dg(a, with: b)` between two design-level oligos included; `cross_dg` and
`cross_bound` exist only here and compare the instances of one level with each other,
section 21.9; `complex_fraction`, `complex_dg` and `complex_occupancy` of a complex whose
strands are all design-level oligos, section 23). Of the thermodynamic
measurements these are exactly the ones that read a sequence and conditions and nothing
else: `tm`, `fold`, `rna_dna_dg37`, `hairpin_dg`, `dimer_dg`, `duplex_dg`, `bound_fraction`
(the last two with `target:` and `at:` as for a part). Not available: `subject_mismatches`,
`subject_dg`, `subject_bound` (their subjects are defined per target, section 9.1), the
reference searches `offtarget_dg`, `offtarget_load`, `specificity`, `mapped_genes`,
`mapped_sites`, `kmer_count`, and the measurements of a window `start`, `end`,
`junction_distance`, `junction_overhang`. A function outside the list, and any external
function, is `E0566`; the message lists the allowed set. The executor computes them with the kernels and back ends
of the candidates' measurements. Such a measurement is not `W0001` when no `require` reads
it: it is reported.

A `require` over design-level measurements is a **design-level check**: evaluated once per
instance of its level, with table columns on the right-hand side as in section 10
(`require readout_tm >= readout.min_tm`). It filters nothing. `run` evaluates all of them
before any window is cut; when an instance fails, the run stops with one `E0568` per
requirement, at the `require`, naming the instances and their values (D85). An undefined
value fails. One `require` reads either measurements of candidates or design-level
measurements of one level (`E0567`). Design-level measurements cannot be read by select
steps, `summary`, `relax`, or by anything built per candidate (`E0569`).

### 21.5 Cross-checks with the probes and the reference

What exists once the oligo has a name (a structure of more than two strands, or an
assembly with copies of a strand at stated concentrations, is a `complex`: section 23):

| Question | Construct |
|---|---|
| the probe's arm pairs with the reagent | build the arm from it: `rc(readout_probe)` (21.2) |
| the reagent's own hairpin, self-dimer, Tm | `hairpin_dg`, `dimer_dg`, `fold`, `tm` on it, with a design-level `require` (21.4) |
| the reagent stays bound to its complement at a step | `bound_fraction(readout, at: wash, target: dna)`, `duplex_dg` likewise (21.4) |
| two reagents against each other | `dimer_dg(a, with: b, at:)`, design-level when both are |
| every sequence of a set against the others of the set (stems, readouts, arms of a table) | `cross_dg(x, with: y, at:)` on an oligo `per element of T.c` or `per row of T`: the worst pair over the other instances (21.9) |
| a probe against a reagent | `dimer_dg(probe, with: amplifier, at:)`: a measurement of the candidate, usable in `require` and `select` |
| several strands that form one structure (a split pair with its amplifier, a three-way junction) | `complex NAME(strands:, helices:, junction:)` with `complex_fraction` / `complex_dg` (23.1, 23.2): declared helices and a user-supplied junction energy, uncalibrated (`W0035`); design-level when every strand is |
| an assembly of one strand with `n` copies of another, each at its own concentration, followed through later steps | `NAME * n` in `strands:`, `strands: {...}` on `conditions`, `complex_occupancy`, `then:` / `dilution:` (23.5): one helix between two oligos, at equilibrium (`W0038`) |
| the reagent does not occur in the transcriptome | `W0610` (`encoding.md` 7): with a `reference`, `run` checks every distinct design-level sequence for an exact run with a transcript, either orientation, that reaches the threshold of the check (14 nt on a small reference, more on a large one: `encoding.md` 7), and reports it under `oligo (instance)`; the longest run of every checked sequence is in `summary.json` (`reference_check`) |
| the reagent is meant to occur there (a poly(T) anchor, a published amplifier) | `accept reference_hits "reason"` on its declaration (21.8): the search runs, the hits are counted and recorded instead of `W0610` |
| orthogonality among auxiliary sequences | unchanged: `E0854` over component tables and constant parts (`encoding.md` 7) |

`subject_*` (section 9.1) still takes a literal or a table column as `rna(...)` / `dna(...)`;
a design-level oligo that is a table cell is measured through the cell.

### 21.6 Plan, lock, `audit`, `conditions`

- **Plan.** `Plan::design` holds one group per level (`design`, `target`, `row` of one
  table, `element` of one column) with its instances, per-instance parameters, builds, measurements, requirements and
  oligos (`plan.md` 11). `uprobe-upl plan` prints them after the candidates' schedule. The
  key is absent from the plan of a protocol without design-level oligos, so no existing plan
  or `plan.sha256` changes.
- **Order.** After binding, before any window is cut.
- **Lock.** `design_oligos: {table, sha256, rows}` (`lock.md` 1), compared by `--locked`,
  `lock verify` and `lock diff`; the back ends of design-level measurements are entries of
  `backends`. Absent without design-level oligos.
- **`audit`, `conditions`.** Both take a probe table and work on candidates. They do not
  build, measure or check design-level oligos and say so (`W0032`); a design-level oligo
  read by a probe is part of that probe's sequence there as it is in `run`.
- **`relax`.** Levels re-design candidates; a design-level `require` cannot be restated
  (`E0569`).

### 21.7 Not in this version

| Not supported | Why |
|---|---|
| A design-level oligo as `rna(...)` / `dna(...)` subject, or in `cross_hybridization` / `dimer_limit` lists | the first reads cells and literals only (`E0551`, which says so); the steps work on emitted oligos |
| `subject_*` as a measurement of a design-level oligo | subjects are defined per target (`E0566`); between two reagents use `dimer_dg(a, with: b)` |
| A `modify` carried into an oligo that concatenates the modified oligo | a `modify` belongs to the oligo it names (7.1); `W0033` reports the unmodified copy |
| Reference searches on a design-level oligo (`mapped_genes`, `offtarget_*`) | they are defined per target and own gene; `W0610` is the reference check |
| A predicted multi-strand structure; stoichiometry beyond one helix between two oligos | a complex is declared, not predicted (section 23): its helices are the ones written, its junction energy is supplied, and the model is uncalibrated (`W0035`). Copies of a strand, a concentration per strand and later steps exist for one helix between two oligos only (23.5, `E0589` elsewhere). `cross_dg` (21.9) is the two-strand duplex of every pair, one pair at a time |
| A check of the pool after the units are numbered: the stem a unit drew against the binding arms of the other probes | parts assigned by `index` exist only after selection (`E0506`); the set they are drawn from is checked instead, before any window is cut (21.9) |
| The second table in the workbook and the HTML report | the reports are of the probe table |

### 21.8 Accepted reference hits: `accept reference_hits`

The reference check `W0610` (21.5, `encoding.md` 7) reports every design-level sequence and
every auxiliary sequence of a table (a readout of a used slot, a component cell of a bound
row) that shares a run with a transcript that reaches the threshold of the check: 14 nt on a
small reference, more on a large one, from the length of the sequence and the transcript
bases of the reference (`encoding.md` 7; 18 nt for a 20-mer on the human transcriptome,
19 nt for a 30-mer). Some of these sequences are meant
to bind broadly: a poly(T) anchor binds every poly(A) tail, a published amplifier is used as
published. The declaration of the sequence says so:

```upl
oligo anchor per design = repeat("T", 30) accept reference_hits "binds poly(A) by design"

table amp(initiator: seq) {
  B1 = ["GAGGAGGGCAGCAAACGGGAAGAGTCTTCCTTTACG"]
} accept reference_hits "published HCR initiators, used as published"
  from "Choi 2014"
```

- **Where.** The clause closes the declaration, after the expression of a design-level
  `oligo` or after the `}` of a `table` (after `as readout` of a generated table), before
  its `from` clauses. A `part`, an oligo built per candidate and a table without a
  sequence column are not read by the check: `E0571` (check 59).
- **Scope: the declaration.** On an oligo it covers every instance of that oligo. On a
  table it covers every sequence the check reads from that table, all sequence columns and
  all rows: one clause per table, none per column or per row (D89). It does not cover
  another declaration that happens to hold the same sequence: an oligo `per row of T` is
  accepted on the oligo, the cells of `T` on the table. A design-level sequence that
  equals an auxiliary sequence is checked once, under the table (21.5), unless its oligo
  carries the clause: then it is also checked, and accepted, under the oligo.
- **The reason** is required: a string that is not empty and not only white space
  (`E0570`). It is uninterpreted text, printed and recorded as written.
- The line of `W0610` names the clause next to its fix ("use another sequence, or, if it
  is meant to bind there, say so with `accept reference_hits "reason"` on its table", or
  "on the oligo").
- **The search still runs.** For each accepted sequence with hits, `run` prints one line
  instead of `W0610`,

  ```
  note: reference hits accepted: design-level oligo `anchor` shares 19 nt or more with 7865 transcript(s) of reference `hg38` (longest run 30 nt: transcript ENST00000637208, gene DOCK7, reverse complement; the threshold is 19 nt for a sequence of 30 nt against the 564,119,462 transcript bases of this reference); accepted by `accept reference_hits` on oligo `anchor`: "binds poly(A) by design"
  ```

  (the number before "nt or more" is the threshold of the sequence, and the count is of the
  transcripts that reach it; when the threshold is above 14 nt the parenthesis ends with
  the threshold, the length and the transcript bases of the reference),

  and `summary.json` gains an entry of `accepted_reference_hits` (`summary.md` 3): `name`
  (the sequence as `W0610` names it), `declaration` (`oligo` or `table`) and `declared`
  (its name), `reason`, `hits` (the number of transcripts with a shared run that reaches
  the threshold), `shared` (the longest run, nt) and `max_shared` (the threshold applied to
  this sequence). No entry of `warnings` is written for
  it. The key is absent when no hit was accepted.
- **An acceptance that accepts nothing is reported.** When the check ran and no sequence
  of the declaration has a hit (a run that reaches its threshold: the same threshold as
  `W0610`, so a clause that was needed for a 15-nt run on a small reference is unnecessary
  on the human one, and the line gives that run and the threshold), `run` prints `W0611`
  (the clause is unnecessary: remove it), also for a table none of whose sequences the check reads in this protocol (a table
  that only a `per row of` oligo reads: the clause belongs on the oligo); the entry of
  `warnings` has `code`, `declaration`, `declared` and `reason`. One per
  declaration: a table or a `per row of` oligo with one hit among its sequences is not
  stale. Without a `reference`, or when the check could not run (its `note:` line),
  nothing is accepted and nothing is reported: `W0610` cannot fire there either.
- **Plan, lock.** The clause is not part of the plan: the same nodes run, and no plan,
  `plan.sha256`, probe table or table of design-level oligos changes when it is added or
  removed. It is part of what the protocol declares, so the lock records it:
  `source.accepted_reference_hits`, one `{declaration, name, reason}` per clause in
  declaration order, the clauses of imported declarations included (`lock.md` 1). The key is
  absent from the lock of a protocol without the clause, so no existing lock changes.
  `--locked` compares it with the other inputs.
- `uprobe-upl explain` shows the clause on its table or oligo (`accept_reference_hits`,
  `explain.md` 3); `fmt` keeps it on the last line of the declaration when it fits, else
  on a continuation line, before `from` (`format.md`).

### 21.9 The element level, `cross_dg` / `cross_bound`, `distinct`

A design often has a set of short sequences of which every unit gets one: the stem of a
split pair, a barcode per probe, a bridge per pair. The unit draws its sequence by `index`
(`cycle(stems.jfs, index)`), so the part exists only after selection, and no `require` can
read it (`E0506`). What such a set must satisfy is a property of the set, not of a unit: a
stem pairs with its partner strand and with no other; no two pairs share a stem. This
section states both (D116-D123).

```upl
table stems = orthogonal(count: 24, length: 10 nt, k: 5, seed: 1) as seq

oligo stem per element of stems.seq = stems.seq                      // one per stem
measure stem_cross = cross_dg(stem, with: rc(stem), at: probe_hyb)   // against the others
measure stem_same  = cross_dg(stem, with: stem, at: probe_hyb)
require stem_cross >= -4 kcal/mol and stem_same >= -4 kcal/mol       // a design-level check

part jfs = distinct(stems.seq, index)                                // never the same twice
oligo probe_5 = "CTCAACCTT" + rc(jfs) + rc(site.up)
oligo probe_3 = rc(site.down) + jfs + "CAACCTACA"
```

**`per element of TABLE.COLUMN`.** A fourth level (21.1). `COLUMN` is a `seq` or `seq[n]`
column (`E0572`); the level has one instance per sequence of the column: every row in
order, bound by a target or not (as `per row of`, D82), and within a row of a `seq[n]`
column the elements in order. An instance is named `ROW` (a `seq` column) or `ROW[k]`
(`seq[n]`); that name is the cell `row` of the second table and what messages print. In the
oligo's own expression `TABLE.COLUMN` is one sequence, the element of the instance; the
other columns of `TABLE` are the cells of the element's row, in the oligo and in a `require`
of the level (`require stem_cross >= stems.limit`). The level has no row of another table.

- An element-level oligo reads `per design` oligos, other oligos of the same level (the
  same table and column) and parts; nothing of another level reads it, and no candidate
  does: a target or a row has several elements and none of its own (`E0564`, `E0573`). A
  unit gets an element with `distinct` or `cycle`, from the same column.
- The column is the element only in the oligo's expression. Through a part
  (`part first = stems.jfs[1]`), or in a measurement or `require` of the level, the column
  is still a list, and reading it there is `E0573`: measure the oligo, not the column.
- Everything else is as for any design-level oligo: not emitted, `modify`, `W0610`,
  `accept reference_hits`, measurements and requirements (21.4), `E0568` naming the
  instances that fail. A row no target binds draws no `W0014` in a table an element-level
  oligo is built from; an element-level oligo that does not read its column is `W0031`.

**`cross_dg(x, with: y, at:)` and `cross_bound(x, with: y, at:)`.** Measurements of a
design-level oligo, of any level, and of nothing else (`E0574`). `x` and `y` are sequence
expressions over the oligo (`stem`, `rc(stem)`, `"TT" + stem`). Write `x_i`, `y_i` for
their values in instance `i`. The value for instance `i` is that of the most stable duplex
of `x_i` with `y_j` over the **other** instances `j != i` of the level:

| Function | Value | Unit |
|---|---|---|
| `cross_dg` | the minimum over `j != i` of `dimer_dg(x_i, with: y_j)` | kcal/mol, `<= 0` |
| `cross_bound` | the bound fraction of that same duplex at the `probe` concentration of `at:` | 0 .. 1 |

The pair is the two-strand duplex of `dimer_dg` (`thermo.md`: DNA/DNA, the best local
duplex of the two strands, both at the `probe` concentration of `at:`); it is computed by
the same kernel, so `cross_dg` of an instance equals the smallest of the pairwise `dimer_dg`
values, and the tests compare the two. `at:` comes from `experiment` when left out, as for
`dimer_dg`; there is no `target:`. A column `NAME.partner` follows the measurement in the
second table: the instance `j` the value is against (the first in order where several are
equal). The instance's own pair is not part of the value: `cross_dg(stem, with: rc(stem))`
does not report the stem duplex itself, which `dimer_dg` and `bound_fraction` measure.

- `with: rc(stem)`: a stem against the partner strand of another pair.
- `with: stem`: a stem against the same strand of another pair.
- Both functions range over all instances of the level, drawn by a unit or not.
- A level with one instance has no other instance: the value and the partner are undefined,
  a `require` on it fails (`E0568`), and the checker says so beforehand (`W0034`).
- The cost is one duplex per ordered pair of instances, once per run.

**`distinct(list, index)`.** A sequence expression, index-dependent like `cycle(list,
index)`, and equal to it wherever `cycle` does not wrap. It never wraps:

| `list` | No two units share an element | The unit that draws element `k` |
|---|---|---|
| a `seq[n]` column of a table the targets bind | within a target | unit `k` of the target: `index` |
| a `seq` or `seq[n]` column of a table no target binds | in the whole design | unit `k` of the design: the units counted through the targets in the order of `targets`; the column is read row by row, the elements of a row in order |

The second argument is the word `index` and nothing else: with an offset two units could
meet (`E0575`; an offset is what `cycle` is for). A `seq` column of a bound table is one
sequence per target and nothing to draw from (`E0575`). A list that holds a sequence twice
cannot give different sequences (`E0578`).

That the list is long enough is checked before the run. `select` must bound the units of
every target: `take_evenly`, `take_uniform` or `take_best` with a count, a `per_target:`
entry or an `int` column (the smallest of several steps). A step with `per:` bounds a
group and not a target, so it is no such step (section 10). Without a bound for some target:
`E0576`. A bound above the length of the row's list, or bounds that together exceed a
column no target binds: `E0577`. Other steps only remove units and `relax` re-designs under
the same `select`, so neither changes the bound. The executor holds the same rule on the
units a run kept (`E0579`); a plan the checker accepted does not reach it.

Where units are numbered provisionally, `distinct` wraps like `cycle` and nothing is
promised: the raw table of `--raw` (every candidate is numbered), and `audit` /
`conditions`, which number the rows of the table they are given per target and do not know
the units of the other targets. For a list distinct through the design, `audit` therefore
rebuilds the probes of every target from the first element on and reports those of the
second and later targets as differing from the protocol (`W0821`); a list distinct within
a target is rebuilt as `run` built it.

**`table NAME = orthogonal(...) as seq`** (`encoding.md` 4.6) generates the set: a plain
table with one column `seq: seq` and rows `R1`, `R2`, ..., no component type and none of
its rules. No target binds it unless the protocol says so.

Limits. `cross_dg` and `cross_bound` are two-strand duplexes, one pair at a time, at one
concentration: they say nothing about three strands together, and so nothing about a
junction that forms only on the target (that is a declared `complex`, section 23). The
checks are over the set a unit draws from, not over the pool that results: a stem against
the binding arms of the other probes is not measured (21.7); `dimer_limit` and
`cross_hybridization` over the emitted oligos remain the pool checks. Example:
`examples/stem_pairs.upl`.

## 22. Measure expressions

A published score is often a formula over quantities the protocol already measures: "the
weight of the ligation junction, divided by one more than the number of flags". A measure
expression states it (D108-D115):

```upl
measure junction_weight = lookup(junction, {"AT": 1.0, "TA": 1.0, "GC": 0.1}, otherwise: 0.5)
measure flags = count(target_gc < 40 % or target_gc > 60 %, longest_run >= 4, arm_tm_gap > 5 C)
measure score = junction_weight / (1 + flags)

require longest_run < 5                          // hard: removes
select { take_best(4, by: score descending) }    // soft: the flags only lower the score
```

`measure NAME = EXPR`, where `EXPR` is not a call of a measurement function, adds the
column `NAME`: one value per candidate, computed from the columns `EXPR` names and, where
it names a table column, from the row the candidate's target binds (22.6). It is a
measurement like any other: `require`, the select steps, `relax`, `summary(columns:)`,
`spread`, conditions of `if` and other measure expressions read it by name, it is written
to the probe table, and `W0001` applies when nothing reads it. It is index-dependent when
a measurement it reads is (section 7). Example: `examples/soft_score.upl`.

### 22.1 Arithmetic

Operands (check 60): the name of a numeric measurement (`int`, `float` or a quantity), an
`INT`, `FLOAT` or `QUANTITY` literal, `count(...)` (22.2), a number column of a table and
`abs(...)`, `min(...)`, `max(...)` (22.6), and any of these in parentheses.
Nothing else: a measurement function is called in a `measure` of its own and named here,
and a `bool`, a sequence and a site part are not numbers (`E0890`).

Operators: `+`, `-`, `*`, `/`, and unary `-`, with the usual precedence (parsing note 14).
The type of the result (check 61, `E0891` otherwise):

| Operation | Operands | Result |
|---|---|---|
| `a + b`, `a - b`, `a * b` | `int`, `int` | `int` |
| `a + b`, `a - b`, `a * b` | plain numbers, at least one `float` | `float` |
| `a / b` | plain numbers | `float`, also for two ints (`7 / 2` is `3.5`) |
| `a + b`, `a - b` | two quantities of one dimension | that quantity |
| `a * n`, `n * a`, `a / n` | a quantity and a plain number | that quantity |
| `a / b` | two quantities of one dimension other than temperature | `float` |
| `-a` | any | the type of `a` |

Everything else is an error: a quantity plus a plain number (write the number with its
unit, `tm_gap + 2 C`), two dimensions under `+` or `-`, a product of two quantities, a
plain number or another dimension divided by a quantity, and a ratio of two temperatures
(D110). A percentage is a plain number (`50 %` is `0.5`). Quantities are computed in their
base units, so the literal `1 mM` is `0.001 M` as everywhere.

Values (D112). The arithmetic is IEEE double precision, whatever the type; an `int`
result is exact up to 2^53 in magnitude. The value is **undefined** for a candidate when
an operand is undefined, when a divisor is zero, or when the result is not finite. An
undefined value behaves as that of any measurement: it fails every comparison (`not score > 0`
therefore holds), ranks last under either direction of a sort key, and is an empty cell
of the table.
A result of negative zero is written `0`. A divisor that is a constant zero is a static
error (`E0892`: `x / 0`, `x / (2 - 2)`), and so is an expression that names no measurement
(`E0893`).

`-` between operands, `*` and `/` belong to measure expressions only (check 63, `E0894`):
not in a `part` or `oligo`, an argument of a call, a `require` (name the expression in a
`measure` and compare the name) or a condition of `count`. The `+` of sequences and of
ints in a sequence expression and unary `-` on a literal are unchanged.

### 22.2 `count(c1, c2, ...)`

The number of the conditions that hold for the candidate, an `int` from 0 to the number
of conditions (D111). Each condition has the grammar and the rules of the condition of a
`require` (section 10, check 64): comparisons of measurements with constants, with table
columns (a threshold per target) or with one another, `in`, `bool` measurements, `not`,
`and`, `or`, parentheses. A comparison on an undefined value does not hold, so it does
not count; `count` itself is always defined. The bounds of each condition are compared
with the range of its measurement as in a `require` (`E0219`, `W0015`), and a requirement
on the count is compared with `0 .. n`.

`count` is the only way from a condition to a number, and it is an operand like any
other: `weight / (1 + count(a > 1, b))`.

### 22.3 `lookup(s, values, otherwise:)`

A measurement function (section 9): the number that the map `values` gives for the
sequence `s`, and `otherwise` when `s` is not a key (D114).

```upl
part junction = binding[15 .. 16]
measure junction_weight = lookup(junction, {"AT": 1.0, "TA": 1.0, "GC": 0.1}, otherwise: 0.5)
```

- `s` is any sequence expression with an exact static length (a slice, a site part of
  fixed length, a part); `values` is a map from sequence to number (`int` or `float`
  literals, a percentage); `otherwise` is a number and is required. The result is `float`.
- Every key is a non-empty sequence over `ACGT`, written as a string or, when it is an
  identifier, bare (`{AT: 1.0}`); all keys have one length, the length of `s` (check 65,
  `E0895`). The same key twice is `E0110`.
- `s` is compared in upper case, so a soft-masked base matches its key. A sequence with
  any other letter (`N`) is no key: it gets `otherwise`.
- `lookup` is a call, so like every measurement function it stands alone in its
  `measure`; the expression names the column (`junction_weight / (1 + flags)`).

### 22.4 Plan, optimiser, tools

- **Plan** (`plan.md` 2). A measure expression is a `measure` node with function `arith`,
  backend `derived`, cost `cheap`, an empty `dedup_key` and one argument, the expression
  tree; it reads the columns the tree names. `lookup` is an ordinary `cheap`, `native`
  measurement of its sequence. The plan of a protocol without either is unchanged, byte
  for byte, and so is its `plan.sha256`.
- **Passes.** Every pass treats the node as it treats `spread`: `dead` removes it when
  nothing reads it and keeps its inputs alive when something does; `cse` merges two nodes
  with the same tree; `filters` gives it the cost class of its most expensive input, so a
  requirement on a score of cheap measurements still runs before an alignment, and one on
  a score that reads an alignment runs after it; `batch` leaves it alone. The probe table
  of a run is the same with and without the passes (`--no-opt`), for every subset of them,
  apart from the columns `dead` removes (`plan.md` 8.1).
- **Lock** (`lock.md`). The expression is part of the plan and so of `plan.sha256`:
  changing an operator, an operand, a threshold of `count` or a weight of `lookup` is a
  different plan and `--locked` refuses it; layout and redundant parentheses are not.
- **`explain`** (`explain.md` 3) gives the canonical text of the expression (`expr`), its
  type and what it reads; `plan` prints `score: float = junction_weight / (1 + flags)`.
- **`audit`** (`audit.md`) computes derived measurements for the given probes and checks
  the requirements on them like any other.
- **`fmt`** (`format.md`) writes one space around every binary operator, keeps the
  parentheses as written, and breaks a long expression before `+` and `-`.

### 22.5 Not in this version

Calls of measurement functions and conditionals as operands; rounding, powers and
logarithms; arithmetic outside `measure`; lookups keyed by anything but a sequence of
fixed length; units other than those of section 1; a list column in a condition of
`count`, a sum over a list, a reduction inside a reduction, and a list that is not a
column of a table. Each is an error today (`E0890`, `E0894`, `E0895`, `E0896`, `E0301`,
`E0206`), so adding one changes no protocol that checks.

### 22.6 Table columns, `abs`, `min`, `max`

A requirement that names a place on the target ("at least 75 nt from any probe of the
panel that is already in use") compares a position of the candidate with numbers
that belong to the target. The numbers stand in a table the targets bind; the expression
reads them (D160):

```upl
targets {
  gene RAC1 with base_panel RAC1
  gene UAP1 with base_panel UAP1
}
table base_panel(at: nt[]) {
  RAC1 = [[310, 742, 1180]]     // ligation sites of the probes this gene already has
  UAP1 = [[]]                   // none yet
} from "positions of the base panel"

measure lig_pos = end(site.up)
measure panel_gap = min(abs(lig_pos - base_panel.at), otherwise: 1_000_000 nt)
require panel_gap >= 75 nt
```

**A number column as an operand** (check 76). `TABLE.column` of an `int`, `float` or
unit column is the cell of the row the candidate's target binds, with the type of the
column (`panel.max_tm` is a temperature); it combines by the rules of 22.1. The table is
bound by every target (`E0407`). The formula stays one formula; what differs per target
is a number in it, as it does on the right of a comparison in `require` (section 10).
An expression still reads at least one measurement (`E0893`): a number that is the same
for every candidate of a target is no column.

**`abs(x)`**: the absolute value, with the type of `x`.

**`min(a, b, ...)`, `max(a, b, ...)`** of two or more values: the smallest or largest.
The values are numbers (the result is `int` when all are, else `float`) or quantities of
one dimension (`E0891` otherwise).

**`min(E)`, `max(E)`** of one value are reductions over a list. `E` is an expression
that names one or more list columns of numbers (`nt[3]`, `nt[]`, `float[]`, ...); it is
evaluated once for each element, with the columns read at that element, and the
reduction is the smallest or largest of the results. The convention is the one of
`min` in Python, R or a spreadsheet: several arguments are compared with each other,
one argument is a collection and its elements are compared.

- A list column is read only there (`E0896`): outside a reduction a target would have
  several values where a candidate needs one. A reduction whose expression names no list
  column is `E0896` too, and so is a reduction inside a reduction. Inside a reduction
  `min(a, b)` and `max(a, b)` of several values are the element-wise ones:
  `min(max(base_panel.starts - last, first - base_panel.ends))` is the gap to the nearest
  of the intervals `starts .. ends` (negative when the candidate overlaps one).
- Several list columns in one reduction are read side by side, element 1 of each, then
  element 2: they are columns of one table and every row gives them one length
  (check 79, `E0897`).
- **An empty list.** A row of a `T[]` column may hold no element. The reduction is then
  `otherwise:`, a constant of the type of `E` (`min(E, otherwise: 1_000_000 nt)`), and
  **undefined** without it, which fails every comparison: `require panel_gap >= 75 nt`
  would remove every candidate of a target without a panel probe. The checker says so
  when a row is empty and the reduction has no `otherwise:` (`W0045`). `otherwise:` is
  not a default for an undefined element.
- **Undefined values.** `abs`, `min` and `max` are undefined when a value they read is,
  as arithmetic is (22.1); the result of a reduction is undefined when `E` is undefined
  for an element.
- Lists are written in the table. A column `T[n]` has `n` elements in every row; a column
  `T[]` any number, so targets with different numbers of panel probes bind one table
  (section 5).

`count(...)` inside these functions is the count of 22.2 (parsing note 15); its conditions
do not read a list column (`E0206`). The three functions exist only in a measure
expression (`E0301` elsewhere); a measurement may still be called `min`.

Plan and tools. A column operand is a parameter of the plan (`plan.md` 2), as a table
column in `require` is: the plan lists it with its value per target, a list column as
`length[3]` or `length[]`. The node is the `arith` node of 22.4 and the passes treat it
as they treat any other: its cost class is that of its most expensive measurement
(`cheap` when it reads positions and a table only), so a requirement on it runs before
every fold and alignment. The values of the table are part of the plan and of
`plan.sha256`: another panel is another plan, and `--locked` refuses it. `explain` gives
the canonical text, `fmt` writes the calls like any call. `audit` computes the
measurement for the given probes from the same table.

## 23. Complexes

A split probe pair that closes a three-way junction, a bridge that holds two oligos
together, an amplifier that docks on two half sites: more than two strands form one
structure, and no two-strand measurement says whether it forms. A `complex` declares such
a structure; `complex_fraction` and `complex_dg` measure it.

```upl
part arm_5 = rc(site.up)
part arm_3 = rc(site.down)
part stem = "TTCCCGCTTG"
oligo probe_5 = rc(stem) + arm_5
oligo probe_3 = arm_3 + stem

complex twj(
  strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)],
  junction: 0 kcal/mol from "assumed, not measured"
)

measure closed = complex_fraction(twj)                    // at: from `experiment`
measure alone  = complex_fraction(twj, without: target)
measure twj_dg = complex_dg(twj, at: amp_step)
require closed >= 90 %
```

Nothing is predicted. The declaration says which parts pair, the checker verifies that
they can, and the value is computed over the states the declaration allows. The model and
its limits are in `thermo.md` 16; read them before using a value.

### 23.1 Declaration

```
complex NAME(strands: [STRAND, ...], helices: [pair(SEQ, SEQ), ...], junction: ENERGY from "SOURCE")
```

`complex` is a word, not a reserved one: it starts a declaration only where a name and
`(` follow, and is an ordinary name everywhere else. The canonical place is after the
oligos and before the measurements (`format.md`).

- **`strands`**: 2 to 8 names, each once (`NAME * n` for copies: section 23.5). A strand is a declared `oligo` (of any level,
  section 21), or `target`: the target strand under the window, read 5' to 3'. On an RNA
  or DNA target that is `site`; on first-strand cDNA (`experiment target cdna`) it is
  `rc(site)`. `target`, when listed, stands first. A protocol that declares something
  named `target` gets its own declaration.
- **`helices`**: each `pair(a, b)` names two parts that pair. An operand is a sequence
  expression; written out into the parts, literals and table columns it is built from, it
  must be a contiguous run of the pieces of exactly one strand, and occur once. The
  parts of `target` are those of the site (`site.up`, or `rc(site.up)` on cDNA). The two
  operands are on different strands, and no piece is in two helices.
- **`junction`**: the free energy of one junction, added once for every junction whose
  helices are all formed. It is required and carries its source. No junction or
  coaxial-stacking energy is among the compiler's parameters, so there is no default:
  `0 kcal/mol from "assumed, not measured"` is a legitimate thing to write, and it is
  then visible that it was assumed.

**Complements by construction.** The two operands of a `pair` are reverse complements
because of how they are written: the pieces of one are the pieces of the other in
reverse order, each the `rc` of its counterpart. `pair(arm_5, site.up)` holds because
`arm_5` is `rc(site.up)`; `pair(rc(stem), stem)` holds by itself. Two sequences that
merely happen to be complementary are not a helix (`E0582`), and the check therefore
holds for every candidate at once. A literal is known by its content: `"ACGT"` written
twice is the same piece, and its complement is `rc("ACGT")` or `"ACGT"` again.

**Junctions are derived.** Two helix ends that meet on a strand with no base between
them are joined; helices joined this way form a junction. The checker reports them, the
user does not write them:

| Derived | When | Reported as |
|---|---|---|
| n-way junction | `n` helices whose ends meet in a closed ring (`n` >= 3) | `3-way junction` |
| stacked nick | two helices that abut on one strand and do not close a ring | `two helices stacked across a nick` |
| open chain | three or more helices joined but not closed | `open chain of n helices` |

Every one of them carries the declared `junction:` energy when all its helices are
formed. Helices separated by at least one unpaired base are not joined, and the unpaired
base contributes nothing.

`explain` shows the strands with the anchor, every helix with its two strands and its
parameter set, the derived junctions, and the junction energy with its source
(`explain.md`).

### 23.2 Measurements

| Function | Value | Reads of `at:` |
|---|---|---|
| `complex_fraction(c, without?: STRAND, at:)` | 0 .. 1: of the anchor strand, the fraction that is in the complete complex | `temperature`, the salt, `formamide`, `probe` |
| `complex_dg(c, without?: STRAND, at:)` | kcal/mol: the free energy of the complete complex from its free strands | `temperature`, the salt, `formamide` |

`at:` is taken from `experiment` when left out, as for `bound_fraction` (section 18).
There is no `target:` argument: the target type is the protocol's.

The **anchor** is the first strand: the target when it is listed. `without: X` removes
strand `X` and asks the same question of the rest, renormalised; the anchor of
`without: target` is the second strand. `complex_fraction(c, without: target)` is the
part of the first probe that is held in the complex with no target present: compare it
with the whole. A `without:` that leaves strands with no helix between them is an error
(`E0584`).

Every complex measurement draws `W0035`: the model is uncalibrated; use the value to rank
candidates and to compare `without:` with the whole, not as a yield.

**Not comparable with `bound_fraction` of one helix.** A complex value and
`bound_fraction` of one of its helices, measured as a part of its own, are different
quantities and can differ by orders of magnitude for the same docking event in one run:
the complex weighs each strand it recruits with the hairpin of the **whole** strand (a
100-nt amplifier folds where its 18-nt docking domain does not), counts one initiation
per strand, adds the junction term, and asks for every strand at once (`thermo.md` 16.3,
16.4). Neither is wrong by the other; a `require` on one says nothing about the other.

**Levels.** A complex that reads the site or a candidate's part is measured per
candidate and may be read by `require`, `select` and `summary` like any measurement. One
that reads an index-dependent part (`cycle(..., index)`, `distinct`) is index-dependent:
it is computed after selection and is a reported column; a `require` on it is `E0506`.
One whose strands are all design-level oligos is a measurement of the first of them
(section 21.4), in the second table.

**Two strands.** A complex of two strands and one helix is the two-strand measurement:
`complex_fraction` equals `bound_fraction` of the paired part and `complex_dg` equals
`duplex_dg`, digit for digit, when the strand is the paired part. Where the strand
carries more, the free energy is still that of the paired part, and the fraction is
lower by the hairpin of the whole strand.

### 23.3 Plan, lock, tools

- The plan holds the complexes its measurements read (`plan.md` 12); a protocol without
  a complex measurement has the plan it had, byte for byte.
- A complex measurement is pure and row-wise, cost class `fold`, back end
  `thermo/complex`: the optimiser places it like `bound_fraction`, and evaluates each
  helix and each hairpin once per distinct sequence.
- The lock records the approximations as flags of each measurement and the model under
  `parameters.complex` (`lock.md`).
- `uprobe-upl audit` computes the complex measurements of candidates as a run does.
  `uprobe-upl conditions` does not sweep them (`W0037`): its recommendation is from the
  two-strand quantities alone. It ignores `strands:` of a `conditions` declaration and
  says so (`W0039`).

### 23.4 Not in this version

For a complex of more than one helix: a concentration per strand and stoichiometry,
dilution and washes (section 23.5 has them for one helix between two oligos, and `E0589`
says so elsewhere). For every complex: kinetics (rates, lifetimes, what survives a wash);
partly formed helices, helices that were not declared, and any pairing the declaration
does not name; dangling ends and coaxial stacking as separate terms; a junction energy
per junction; modified nucleotides (a strand is scored as DNA; `W0026` where a carrier
is measured); more than 8 strands; the structure of the target; a strand that bridges two
sites or two carriers. `conditions` does not vary a complex.

### 23.5 Copies of a strand, a concentration per strand, later steps

An amplifier is assembled before use: a primary strand with four arms, four secondary
strands, mixed at 1 : 4, then diluted into the amplification step and washed.

```upl
conditions assembly(temperature: 22 C, sodium: 975 mM,
                    strands: {primary: 1 uM, secondary: 4 uM})

oligo primary per design = landing + "TT" + arm + "TT" + arm + "TT" + arm + "TT" + arm
oligo secondary per design = rc(arm) + "TT" + readout

complex amplifier(
  strands: [primary, secondary * 4],
  helices: [pair(arm, rc(arm))],
  junction: 0 kcal/mol from "no junction: the four sites are taken as independent"
)

measure amp_occupancy = complex_occupancy(amplifier, at: assembly,
                                          then: [amp_step, probe_wash], dilution: 20)
measure amp_intact = complex_fraction(amplifier, at: assembly,
                                      then: [amp_step, probe_wash], dilution: 20)
```

**`NAME * n` in `strands:`.** `n` copies of the strand bind `n` identical sites of the
first strand. `n` is a whole number, at least 2; the first strand and `target` take no
copies (`E0587`). The helix is declared once, and the checker counts the sites: of the
two operands of the `pair`, one is the part of the copied strand that binds, found once
on it, and the other stands exactly `n` times on the first strand, without overlap
(`E0588`). `explain` shows where the sites are.

A complex with copies is **one helix between two oligos** (`E0589` otherwise: three
strands, a second helix, the target as a strand). What copies would mean next to other
helices or a junction is not defined in this version; that part of an assembly is
declared as a complex of its own. Where two sites touch on the first strand (no base
between them), two bound copies would stack across a nick: `junction:` is then
`0 kcal/mol` (`E0589` for another value), and the sites are taken as independent, which
is an assumption the declaration states. Where the sites are apart the junction energy is
not used.

**`strands:` on `conditions`.** A map from oligo names to concentrations (`E0590` for a
key that is no declared oligo). A strand without an entry is at `probe`; conditions that
list every strand of the complex need no `probe`, and a strand with neither is `E0501`.

**`then:` and `dilution:`.** `then:` lists the later steps, each the name of a
`conditions` declaration that declares `temperature` and `sodium`. `dilution: d` (a
constant >= 1, default 1, only with `then:`: `E0591`) is the factor by which the mixture
is diluted after the assembly, once. Each later step is evaluated at its own temperature,
salt and formamide with **the totals of `at:` divided by `d`**; the `probe` and
`strands:` of a later step are not read. The value is the lowest over all steps, the
assembly included: the rule of `wash:` (section 9), reused.

**Measurements.**

| Function | Value |
|---|---|
| `complex_occupancy(c, at:, then?:, dilution?:)` | 0 .. 1: the fraction of the sites that are occupied |
| `complex_fraction(c, at:, then?:, dilution?:)` | 0 .. 1: the fraction of the first strand with all `n` sites occupied: the occupancy to the power `n` |

`complex_dg` is not defined for a complex with copies (`E0587`): `n` independent sites
have no single free energy; one site is `duplex_dg` of the paired part. `without:` has
nothing to remove in a complex of two strands (`E0584`).

**Which evaluation.** A complex measurement is evaluated as identical sites, both strands
finite (`thermo.md` 17), when any of these holds:

- the function is `complex_occupancy`;
- the complex has copies;
- `then:` is given;
- the conditions of `at:` name one of its strands in `strands:`.

The complex must then be one helix between two oligos (`E0589`); without copies it is one
site. Otherwise the measurement is the one of section 23.2, to the last digit: a protocol
that uses none of the four has the plan and the values it had. A `conditions` declaration
whose `strands:` names no strand of a complex changes nothing for that complex.

**What the value is.** Each site binds with the two-state constant of its helix, the one
`bound_fraction` uses; the sites do not see each other; both strands are finite, so the
secondary is used up as the sites fill. With the binding strand in excess the occupancy
is `K c / (1 + K c)`, the value of section 23.2.

**What it is not.** It is an equilibrium at every step, that is, the state after
unlimited time. Dilute far enough, or wash the free strand away, and that equilibrium is
the complex fallen apart: `then:` with a large `dilution:` returns a value near 0, and
that is the model working as stated, not a prediction of what a wash does. Whether a
pre-assembled complex survives a wash is a question of how slowly it dissociates. **No
rate constant and no lifetime is modelled**, so "stable through washes" is not something
this measurement can assert or deny: it says how much holds at equilibrium when
everything, bound and free, is diluted together and stays in the volume. Also
not modelled: modified nucleotides (a strand with LNA is scored as DNA), a secondary that
bridges two primaries or two sites, cooperativity between neighbouring sites, and
everything section 23.4 lists.

Every such measurement draws `W0038` besides `W0035`. The lock records
`complex_independent_sites`, `complex_bridging_not_modelled` and, with `then:`,
`complex_equilibrium_steps`, and states the model under `parameters.complex_sites`
(`lock.md`). The plan marks the measurement `model: sites` and holds the copies with the
complex (`plan.md` 12). Example: `examples/amplifier_complex.upl`.
