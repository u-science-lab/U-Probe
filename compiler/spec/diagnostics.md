# UPL diagnostics

Every message of the compiler is one `Diagnostic` (`crates/upl-syntax/src/diagnostic.rs`; the
codes of the checker are in `crates/upl-check/src/codes.rs`):

| Field | Content |
|---|---|
| `code` | stable code, `E` (error) or `W` (warning) and four digits; never reused or renumbered |
| `severity` | `error` or `warning` |
| `message` | one sentence; names the token found and what was expected |
| `span` | primary span, byte offsets `start..end` into the UTF-8 source (end excluded) |
| `labels` | secondary spans, each with a message (e.g. the bracket that was never closed) |
| `fix` | optional: `span` and `replacement` text; an empty span inserts, an empty replacement deletes |

Text rendering: `severity[code]: message`, then `--> file:line:col` (1-based, columns in
characters), the source line and a caret underline; labels as `note:` with a `-` underline; the
fix as `fix:`. JSON rendering (`--json`): an array of objects with the same fields plus `file`;
every span carries `start`, `end` and the line and column of both ends (`from`, `to`).

## Code ranges

| Range | Area | Owner |
|---|---|---|
| `E0001`-`E0009` | lexical | `upl-syntax` |
| `E0010`-`E0029` | syntax | `upl-syntax` |
| `E0030`-`E0039` | file structure (`upl.md` section 2, rule 6) | `upl-syntax` |
| `E0040`-`E0099` | reserved for the syntax layer | |
| `E0100`-`E0199` | duplicates, cycles, emit/modify rules (`upl.md` 13, checks 3-5) | `upl-check` |
| `E0200`-`E0299` | types and units (checks 6-10) | `upl-check` |
| `E0300`-`E0399` | name resolution (check 2) | `upl-check` |
| `E0400`-`E0499` | sequences and lengths (checks 11-17) | `upl-check` |
| `E0500`-`E0599` | consistency (checks 18-26) | `upl-check` |
| `E0600`-`E0699` | reserved: binding to a reference | later |
| `W0001`-`W0999` | warnings | `upl-check` |

## Lexical

| Code | Meaning | Span | Fix |
|---|---|---|---|
| `E0001` | Unexpected character (`;`, `!`, `*`, a lone `/` or `%`, ...). The character is skipped. | the character | |
| `E0002` | Unterminated string: no closing `"` on the line where the string opens. | from the opening quote to the end of the line | |
| `E0003` | Invalid escape in a string; only `\"` and `\\` exist. The backslash is kept as text. | the backslash and the next character | `\\` |
| `E0004` | Non-ASCII text outside a string literal (comments included). | the run of characters (in a comment: the first one) | |
| `E0005` | Unknown unit. An identifier that follows a number on the same line and is neither a unit nor a keyword: no rule of the grammar allows it, so it is read as a mistyped unit, skipped, and the number kept. | the word | the unit differing only in case; `nt` for `bp` |

## Syntax

| Code | Meaning | Span | Fix |
|---|---|---|---|
| `E0010` | Expected a different token (`=`, `(`, `{`, `:`, a string after `from`, an identifier, ...). | the token found | insert `= `; `==` for `=` in a condition |
| `E0011` | The file does not start with `protocol NAME`. | the first token | |
| `E0012` | Expected a declaration: text that no declaration claims. | the token found | |
| `E0013` | Keyword used as a name (declaration, table, column, argument or emitted name, name after `.`). | the keyword | |
| `E0014` | Unclosed or mismatched `(`, `[` or `{`: the list or block is followed by a declaration, the end of the file or another closing bracket. Label: the opening bracket. | the token found | |
| `E0015` | Expected an expression or value (also: a keyword used as an enumeration word). | the token found | |
| `E0016` | Trailing comma. | the comma | delete it |
| `E0017` | Positional argument after a named one. Label: the first named argument. Parsing goes on. | the argument | |
| `E0018` | Empty `targets` block, empty table, or table without columns. Parsing goes on. | the brackets | |
| `E0019` | Malformed range: no start, no end, a second `..`, `in` without `low .. high`, or a part length range that does not end with a quantity. | the token found | |
| `E0020` | Expected a name (identifier or string). | the token found | |
| `E0021` | Nesting deeper than 64 levels, or more than 256 operands or suffixes in one chain. | where the limit is passed | |
| `E0022` | Unknown table column type; the types are `seq`, `int`, `float`. | the type | |
| `E0023` | Invalid table cell: not a string, a number or a `[...]` list of cells; or an empty row or list cell. | the cell | |
| `E0024` | `protocol` repeated or not first. | the keyword | |

## File structure

Reported by `check_structure` on a file without syntax errors (`uprobe-upl parse` runs it;
`fmt` does not, so an unfinished file can be formatted).

| Code | Meaning | Span |
|---|---|---|
| `E0030` | Required declaration missing: `reference`, `targets`, `site` or `emit`. | the protocol name |
| `E0031` | `reference`, `targets`, `site`, `select`, `emit` or `summary` appears twice. Label: the first one. | the keyword of the repeat |

## Recovery

After a syntax error the parser drops the current declaration and resumes at the next token
that starts one (`site` only when `=` follows; a keyword followed by `:` never does), so one run
reports one error per broken declaration. Inside `targets { }` and `table { }` it resumes at the
next target or row, inside `select { }` at the closing brace. `E0016`, `E0017` and `E0018` do
not drop anything. The tree returned with errors holds every declaration that parsed.

## Checker (`upl-check`)

Reported by `uprobe-upl check` on a file without syntax errors, together with the file-structure
codes. The checker goes on after an error and reports every independent problem once; a value
that was already reported has the type `error` and causes no further message. Every code below
has at least one test in `crates/upl-check/tests/negative.rs`; the example messages are produced
by those tests (`cargo test -p upl-check --test negative -- --ignored --nocapture` prints the
rows). The primary span is the offending name, value or argument; a label points at the
declaration involved (the first of two duplicates, the declaration of a misused name, the
conditions that lack a field, the target that binds no row).

Fixes are given only when one repair is certain: an unknown name, function, argument, word,
target, table, row, column or site part with exactly one candidate within edit distance
(a third of its length, at most 3; ties give no fix); a bare number where the dimension has one
unit (`nt`, `C`, `kcal/mol`; a concentration has four, so no fix); a unit on a plain number;
`U` and lower case in a sequence literal; `list[index]` rewritten with `cycle`; `strand` on a
sense sequence; a concentration that is plausible in exactly one other unit.

### Duplicates, cycles, emit and modify (`E0100`-`E0199`)

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0100` | name declared twice | `gc_left` is declared twice |  |
| `E0101` | `index` declared as a name | `index` is predefined (the number of the unit within its target) and cannot be declared |  |
| `E0102` | argument given twice | `gap` is given twice |  |
| `E0103` | dependency cycle | `left_binding` depends on itself: left_binding -> right_binding -> left_binding |  |
| `E0104` | oligo not named by `emit` | oligo `probe_b` is not named by `emit`; emit it, or declare it with `part` |  |
| `E0105` | emitted name is not an oligo | `emit` names oligos, but `left_binding` is a part; declare it with `oligo` to synthesise it |  |
| `E0106` | `modify` does not name an oligo | `modify` needs an oligo, but `left_binding` is a part |  |
| `E0107` | target listed twice | target `GAPDH` is listed twice |  |
| `E0108` | table row declared twice | row `B1` of table `amp` is declared twice |  |
| `E0109` | table column declared twice | column `init` is declared twice |  |
| `E0110` | map key given twice | key `GAPDH` is given twice |  |
| `E0111` | target binds two rows of one table | target `GAPDH` already binds a row of `amp`; one row per table |  |
| `E0112` | second `modify` of one oligo | `probe_a` already has a `modify`; write one per oligo |  |
| `E0113` | oligo emitted twice | `probe_a` is emitted twice |  |
| `E0114` | site part declared twice | site part `left` is declared twice |  |

### Types and units (`E0200`-`E0299`)

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0200` | value of the wrong type or form | `mismatches` takes an int, found a string |  |
| `E0201` | required argument missing | `mapped_genes` needs the argument `strand:` (one of `sense`, `antisense`, `both`); it has no default |  |
| `E0202` | too many positional arguments | `spacing` takes 1 positional argument; its other arguments are named: `prefer:` |  |
| `E0203` | bare number where a quantity is expected | `tm_left` is a temperature: `37` needs a unit (`C`) | `C` |
| `E0204` | quantity of the wrong dimension | `sodium` is a concentration, but `390 nt` is a length |  |
| `E0205` | quantity where a bare number is expected | `mismatches` is a plain int, not a quantity: remove the unit of `2 nt` | `2` |
| `E0206` | comparison of two different types | cannot compare an int with a temperature: `genes` and `tm_left` |  |
| `E0207` | literal outside the stated bounds | `mismatches` must be between 0 and 3, found `5` |  |
| `E0208` | range with start above end | the range is reversed: `0.6` is above `0.4` |  |
| `E0209` | table row with the wrong number of cells | row `B1` has 2 cells, but table `amp` has 3 columns |  |
| `E0210` | table cell of the wrong type | column `n` holds int values, found a float |  |
| `E0211` | list cell with the wrong number of elements | column `readouts` holds lists of 2 elements, this list has 1 |  |
| `E0212` | letter outside the sequence alphabet | `U` is not allowed in a sequence; sequences are written as DNA: use `T` | `"GAGGAGGT"` |
| `E0213` | `part` or `oligo` is not a sequence | `left_binding` must be a sequence, but this expression is an int |  |
| `E0214` | condition that is not a bool | a requirement is a bool, but `gc_left` is a float: compare it, e.g. `gc_left <= ...` |  |
| `E0215` | operand of the wrong type for `+` or `-` | `+` joins two sequences or adds two ints, found a seq + an int |  |
| `E0216` | number that cannot be used | a list column holds at least one element |  |
| `E0217` | invalid `bases` string | `bases` is a string of distinct bases from `ACGT`, found "AX" |  |
| `E0218` | malformed region | region `chr1:500-100`: start 500 and end 100 must satisfy 1 <= start <= end |  |

`E0200` also covers a value of the wrong form (a list, range, map, sort key or part
specification where another form is expected), `[i]` on a sequence and a slice of a list.
`E0216`: an int too large for 64 bits, a float where a whole number is needed, a list column
of zero elements.

### Name resolution (`E0300`-`E0399`)

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0300` | unknown name | unknown name `gens`; did you mean `genes`? | `genes` |
| `E0301` | unknown function | unknown measurement function `gcc`; did you mean `gc`? | `gc` |
| `E0302` | unknown argument name | unknown argument `mismatch` of `mapped_genes`; did you mean `mismatches`? | `mismatches` |
| `E0303` | unknown enumeration word | unknown value `sens` of `strand`; did you mean `sense`? | `sense` |
| `E0304` | unknown target | unknown target `GAPDHH`; did you mean `GAPDH`? | `GAPDH` |
| `E0305` | unknown table | unknown table `amps`; did you mean `amp`? | `amp` |
| `E0306` | unknown table row | unknown row `B3` of table `amp`; expected one of `B1`, `B2` |  |
| `E0307` | unknown table column | unknown column `initt` of table `amp`; did you mean `init`? | `init` |
| `E0308` | unknown site part | unknown site part `lefty`; did you mean `left`? | `left` |
| `E0309` | measurement function called outside `measure` | `gc` is a measurement function and is called only in `measure`: declare `measure NAME = gc(...)` and use `NAME` here |  |
| `E0310` | function not allowed in this position | `rc` is a sequence function; `measure` needs a measurement function |  |
| `E0311` | name of the wrong kind | `left_binding` is a part; a measurement (`measure NAME = ...`) is expected here |  |
| `E0312` | `.name` on a value without fields | a measurement of int has no `.off_targets`; only `site.<part>` and `<table>.<column>` exist (detail columns of a measurement are output only) |  |

### Sequences and lengths (`E0400`-`E0499`)

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0400` | part lengths cannot sum to the window length | the parts sum to 52 nt, which cannot equal the window length 50 nt |  |
| `E0401` | window length neither given nor fixed by the parts | `windows` needs `length`: part `gap` has a variable length |  |
| `E0402` | slice outside the sequence | position 30 is outside `site.left`, whose length is 25 nt |  |
| `E0403` | invalid slice positions | the slice is empty or reversed: position 5 is after position 2 in a sequence of 25 nt |  |
| `E0404` | list index outside the list or not constant | element 3 is outside the list: `amp.readouts` has elements 1 .. 2 |  |
| `E0405` | list element chosen by `index` without `cycle` | a list element chosen by `index` must use `cycle`, which wraps round the list: `cycle(amp.readouts, index + 1)` | `cycle(amp.readouts, index + 1)` |
| `E0406` | invalid `binding` entries | `binding` needs two or more entries |  |
| `E0407` | table read but not bound by every target | table `amp` is read here, but target `ACTB` binds no row of it |  |
| `E0408` | two modifications at one site | there is already a modification after base 3; one per site |  |
| `E0409` | modification position outside the oligo | `after: 35` must be below the minimum length of `probe_a`, 35 nt |  |
| `E0410` | `allow` pair names a sequence without a known span | part `extra` is not a `+` operand of an emitted oligo, so its place in an oligo is unknown; name an oligo or such a part |  |

### Consistency (`E0500`-`E0599`)

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0500` | target kind does not fit the source | a `region` target needs the source `genome`, but the site uses `mrna` |  |
| `E0501` | conditions lack a field the method reads | `tm` with method `primer3` reads `probe`, which conditions `hyb` do not declare |  |
| `E0502` | `mismatches` without `end_to_end` or the reverse | `method: end_to_end` needs `mismatches` (0 to 3) |  |
| `E0503` | `binding` without `end_to_end` or `site` | with `binding` the measured sequence must be `site` |  |
| `E0504` | `max_gap` without `binding` | `max_gap` limits the distance between `binding` entries; there is no `binding` |  |
| `E0505` | `mask` without `masked: drop` | `mask` names bases to skip and needs `masked: drop` |  |
| `E0506` | index-dependent name read before selection | `gc_b` depends on `index`, which exists only after selection; `require` and select steps cannot read it |  |
| `E0507` | measurement of the wrong kind for this parameter | a `mapped_genes` measurement is needed, but `sites` is declared with `mapped_sites` |  |
| `E0508` | select step needs another source | `avoid_clusters` works on genome positions and needs the `genome` source; the site uses `mrna` |  |
| `E0509` | `isoform_coverage` is not the last step | `isoform_coverage` evaluates the final selection and must be the last step |  |
| `E0510` | invalid base pattern | invalid base pattern: `[` is not a base code (base patterns are not regular expressions) |  |
| `E0511` | pattern repeat bounds reversed | invalid base pattern: the repeat bounds are reversed |  |
| `E0512` | select step without the arguments it needs | `take_evenly` needs a count, `per_target`, or both |  |
| `E0513` | sample ids do not fit the level | `level: transcripts` needs exactly one id column, found 2 |  |
| `E0514` | `spread` of fewer than two measurements or of different types | `spread` needs two or more measurements |  |
| `E0515` | `start`/`end` of something that is not the site or a site part | `start` gives a position on the target: its argument must be `site` or a site part |  |
| `E0516` | `index` used outside `part` and `oligo` | `index` is the number of the unit after selection; it may be used only in a `part` or `oligo` |  |

### Warnings (`W0001`-`W0999`)

Warnings do not fail `check` (exit code 0) and do not prevent `explain`.

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `W0001` | measurement that nothing reads | measurement `extra` is read by no `require`, select step or measurement and is not in `summary(columns:)` |  |
| `W0002` | part that nothing reads | part `extra` is read by no oligo, part or measurement |  |
| `W0003` | table that nothing reads | no expression reads table `t2` |  |
| `W0004` | sample that no measurement names | sample `hela` has no effect: no `mapped_genes` names it in `expression:` |  |
| `W0005` | lower-is-better measurement sorted descending | `genes` is a `mapped_genes` measurement, where lower is better; `descending` puts the worst first |  |
| `W0006` | `pool_limit` on a measurement already required to be at most 1 | a `require` already keeps `genes` at 1 or below, so no unit has an off-target gene and `pool_limit` has no effect |  |
| `W0007` | `method: local` on a sequence shorter than 22 nt | `method: local` never aligns a sequence of at most 20 nt (below 22 nt); use `end_to_end` |  |
| `W0008` | `strand: both` or `antisense` on a sense sequence | `strand: both` on a sense sequence counts sites that a probe for it cannot bind | `sense` |
| `W0009` | concentration with an implausible unit | `sodium: 390 nM` is outside the plausible range (1 mM to 5 M); did you mean `390 mM`? | `390 mM` |

`W0001` is not reported for a numeric measurement when `summary` or its `columns:` is left
out: the default `columns` lists it. A `conditions` declaration that no measurement names is
not reported: it documents the experiment and is carried into the plan.
