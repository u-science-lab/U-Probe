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
| `E0041`-`E0045` | YAML habits in a UPL file (below) | `upl-syntax` |
| `E0040`-`E0099` | reserved for the syntax layer | |
| `E0100`-`E0199` | duplicates, cycles, emit/modify rules (`upl.md` 13, checks 3-5) | `upl-check` |
| `E0200`-`E0299` | types and units (checks 6-10) | `upl-check` |
| `E0300`-`E0399` | name resolution (check 2) | `upl-check` |
| `E0400`-`E0499` | sequences and lengths (checks 11-17) | `upl-check` |
| `E0500`-`E0599` | consistency (checks 18-26) | `upl-check` |
| `E0600`-`E0699`, `W0600`-`W0699` | binding to a reference (`upl.md` 13, "Known only after binding") | `upl-exec` (`bind`), `uprobe-upl run` |
| `E0700`-`E0719` | plugins: `extern` blocks and external calls (`upl.md` 15, checks 27-29) | `upl-check` |
| `E0720`-`E0739` | binding of plugins to the registry | `uprobe-upl plugin check` |
| `E0740`-`E0799` | execution (`summary.md`) | `upl-exec`, `uprobe-upl run` |
| `W0740`-`W0799` | run-time notes | `upl-exec` |
| `W0001`-`W0099` | warnings | `upl-check` |
| `W0100`-`W0199` | notes of the plan passes (`plan.md`) | `upl-plan` |
| `E0520`-`E0527`, `W0012`, `W0104` | `relax` (`upl.md` 16) | `upl-check`, `upl-plan` |
| `E0530`-`E0536`, `W0017`, `W0018` | `experiment` block and thermodynamic measurements (`upl.md` 18, `thermo.md` 11, 12) | `upl-check` |
| `E0540`, `E0541`, `W0023`, `W0024` | first-strand cDNA targets, the names of `hybridize` and the strand of the hybridised oligo (`upl.md` 18, 18.1); `W0018` and `E0550` have a cDNA form | `upl-check` |
| `E0115`, `E0537`-`E0539`, `W0021`, `E0607`-`E0609` | `transcript` targets (`upl.md` 5.1, checks 3, 18, 48); `E0609` (a written transcript version) also for `transcripts: [ids]` and `transcript(...)` subjects | `upl-check`, `upl-front` (`E0538`, `W0021`), `upl-exec` (`bind`: `E0607`-`E0609`) |
| `E0545`-`E0547`, `E0613`, `E0614`, `W0606`, `W0607` | positions relative to exon-exon junctions (`upl.md` 9.2, check 53); `absent_from` also reports `E0552`, `E0553`, `E0620`, `E0621` | `upl-check` (`E0545`-`E0547`), `upl-exec` (`bind`: `E0613`, `E0614`, `W0606`, `W0607`) |
| `E0408`, `E0409`, `E0554`-`E0560`, `W0026`, `W0040` | modifications (`upl.md` 7.1, 7.2, check 16) | `upl-check` (`modify`, `lna`) |
| `E0550`-`E0553`, `E0620`-`E0622` | measurements against named subjects (`upl.md` 9.1, checks 49-52) | `upl-check` (`E0550`-`E0553`), `upl-exec` (`bind`: `E0620`-`E0622`) |
| `E0570`, `E0571`, `W0611` | accepted reference hits (`upl.md` 21.8, check 59) | `upl-check` (`E0570`, `E0571`), `uprobe-upl run` (`W0611`) |
| `E0562`-`E0569`, `W0031`, `W0032` | design-level oligos (`upl.md` 21, checks 54-58) | `upl-check` (`design`: `E0562`-`E0567`, `E0569`, `W0031`), `upl-exec` (`design`: `E0568`, reported by `run`), `uprobe-upl audit` and `conditions` (`W0032`) |
| `E0518`, `E0519` | sample files (`upl.md` 13, check 35): need the directory of the protocol file | `upl-front` (constants in `upl-check`) |
| `E0760`-`E0769`, `W0760`-`W0769` | lock verification (`lock.md`) | `uprobe-upl run --locked`, `lock` |
| `E0770`-`E0779`, `W0770`-`W0779` | plugin result cache (`extern.md` 7) | `upl-exec`, `uprobe-upl cache` |
| `E0800`-`E0819`, `W0800`-`W0809` | `import` and libraries; the table of codes is in `import.md` 6 | `upl-check`, `upl-front` |
| `E0820`-`E0839`, `W0820`-`W0839` | probe audit: findings about given probes (`audit.md` 7; section "Probe audit" below) | `upl-exec::audit`, `uprobe-upl audit` |
| `E0840`-`E0849`, `W0840`-`W0849` | condition sweep: invalid grids and criteria, notes of the sweep (`conditions.md` 7; section "Condition sweep" below) | `upl-exec::conditions`, `uprobe-upl conditions` |
| `E0850`-`E0869`, `W0850`-`W0869`, `W0610`, `W0611` | encoding, amplification, imaging (`encoding.md` 7, 9; section "Encoding" below) | `upl-check` (`encoding`), `upl-front` (`W0851`, `W0852`), `uprobe-upl run` (`W0853`, `W0610`, `W0611`) |
| `E0870`-`E0889`, `W0020` | conditionals and compile-time repetition (`upl.md` 19, checks 36-41), templates (`upl.md` 20, checks 42-47; section "Conditionals, repetition and templates" below) | `upl-check` |
| `E0890`-`E0899`, `W0045` | measure expressions and `lookup` (`upl.md` 22, checks 60-65), table columns, `abs`, `min`, `max` in them (`upl.md` 22.6, checks 76, 78-80; section "Measure expressions" below) | `upl-check` |
| `M0001`-`M0099` | migration of 0.7.0 protocol YAML | `upl-migrate` |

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
| `E0010` | Expected a different token (`=`, `(`, `{`, `:`, a string after `from`, an identifier, ...). Where an expression stands in the place of a sort key (`by: a / (1 + b) descending`) the message adds that a sort key is the name of one measurement and gives the fix: `measure score = a / (1 + b)`, then `score descending` (`upl.md` 22.1). | the token found | insert `= `; `==` for `=` in a condition |
| `E0011` | The file does not start with `protocol NAME`. | the first token | |
| `E0012` | Expected a declaration: text that no declaration claims. (A `key:` or a `-` there is a YAML habit: `E0041`, `E0042`, `E0044`.) | the token found | |
| `E0013` | Keyword used as a name (declaration, table, column, argument or emitted name, name after `.`). | the keyword | |
| `E0014` | Unclosed or mismatched `(`, `[` or `{`: the list or block is followed by a declaration, the end of the file or another closing bracket. Label: the opening bracket. | the token found | |
| `E0015` | Expected an expression or value (also: a keyword used as an enumeration word). | the token found | |
| `E0016` | Trailing comma. | the comma | delete it |
| `E0017` | Positional argument after a named one. Label: the first named argument. Parsing goes on. | the argument | |
| `E0018` | Empty `targets` block, empty table, or table without columns. Parsing goes on. | the brackets | |
| `E0019` | Malformed range: no start, no end, a second `..`, `in` without `low .. high`, or a part length range that does not end with a quantity. | the token found | |
| `E0020` | Expected a name (identifier or string). | the token found | |
| `E0021` | Nesting deeper than 64 levels, or more than 256 operands or suffixes in one chain. | where the limit is passed | |
| `E0022` | Unknown table column type; the types are `seq`, `int`, `float`, `text` and the units. | the type | |
| `E0023` | Invalid table cell: not a string, a number or a `[...]` list of cells; or an empty row or list cell. | the cell | |
| `E0024` | `protocol` repeated or not first. | the keyword | |
| `E0025` | Unknown type in an `extern` signature; the types are `seq`, `int`, `float`, `bool`, a unit, `conditions`, `measure` and a word set `a \| b` of two or more words. | the type | |

## YAML habits

What someone who knows the YAML protocol format writes in a `.upl` file. Each habit has a
code of its own instead of `E0012` / `E0010` / `E0001`, because the message is not "expected
X" but the UPL spelling of what was meant; every message shows that spelling. Tests:
`crates/upl-syntax/tests/yamlisms.rs`; code: `crates/upl-syntax/src/yamlism.rs` (and the lexer
for `#`).

| Code | Meaning | Span | Fix | Recovery |
|---|---|---|---|---|
| `E0041` | `key: value` where a declaration is expected. (a) A declaration keyword with a colon (`reference: hg38`, `emit: o`, `select: { ... }`, `site: windows(...)`): the message shows the declaration's form, with the name that was written when there is one (`reference hg38`). (b) `targets:` followed by `- NAME` lines: the message shows `targets { gene A gene B }`. (c) A top-level key of a YAML protocol, with its UPL counterpart from `yaml-mapping.md`: `name` -> `protocol NAME`, `description`, `genome` -> `reference NAME`, `extracts` / `target_region` -> `site = windows(...)`, `encoding` -> `table`, `probes` -> `part` / `oligo` / `emit`, `attributes` -> `measure`, `post_process` / `filters` -> `require` / `select`, `hybridization` -> `conditions`, `gene_expression` -> `sample`, `meta` -> comments and `from`. (d) Any other `word:`: the forms of the declarations. | (a), (b): the colon; (c), (d): the key | (a): delete the colon (`site`: replace it with ` =`) | (a): the declaration is parsed as if the colon were not there. (b): the names are kept as `gene` targets, so no `E0030` follows. (c), (d): the value is skipped, up to the next declaration or the next token in the first column (the next key; `-` lines belong to the value). A YAML protocol saved as `.upl` gives one `E0041` per section. |
| `E0042` | `- item`, a YAML list line. Where a declaration is expected: the message shows the list `[a, b]` and the forms of a target. Inside `targets { }`, before a name: the message shows `gene NAME`. | the `-` | in `targets { }`: replace `-` with `gene` | Top level: the list is skipped (all its lines, one diagnostic). In `targets { }`: the entry is read as `gene NAME`. |
| `E0043` | `#` comment. Comments start with `//`. (Lexical; outside a string.) | the `#` | replace with `//` | The rest of the line is skipped, like the comment it was meant to be. |
| `E0044` | Quoted key. Where a declaration is expected (`"genome": "hg38"`): as `E0041` (c), (d). As an argument name (`conditions hyb("temperature": 37 C)`): the message shows `temperature: ...`. (In a map, `{"HLA-A": 3}`, a string is a legal key.) | the string | argument: the bare name | Top level: as `E0041` (c). Argument: read as the named argument. A string that is no identifier ends the declaration. |
| `E0045` | YAML boolean. (a) `True`, `False`, `TRUE`, `FALSE`, `yes`, `no`, `Yes`, `No`, `YES`, `NO` as the whole value of a named argument: UPL writes `true` / `false`. (b) `step: true` / `step: false` in `select { }`, where a step is expected: a step runs when it is written, as a call (`remove_overlap(...)`), and is left out to switch it off. | the boolean | (a): `true` / `false` | (a): parsing goes on. (b): the three tokens are skipped; the other steps are kept. |

Without a diagnostic of their own: the first token of a file that starts with a YAML key
gets `E0041` (or `E0044`) and no `E0011`, since the message for `name:` already names the
header. A string followed by `:` after `protocol NAME` is a quoted key, not the description.

## File structure

Reported by `check_structure` on a file without syntax errors (`uprobe-upl parse` runs it;
`fmt` does not, so an unfinished file can be formatted).

| Code | Meaning | Span |
|---|---|---|
| `E0030` | Required declaration missing: `targets`, `site` or `emit` (`reference` is required only when the protocol reads the reference: `E0517`). | the protocol name |
| `E0031` | `reference`, `targets`, `site`, `select`, `emit` or `summary` appears twice. Label: the first one. | the keyword of the repeat |

## Recovery

After a syntax error the parser drops the current declaration and resumes at the next token
that starts one (`site` only when `=` follows; a keyword followed by `:` never does), so one run
reports one error per broken declaration. (Where a declaration is expected, a keyword followed
by `:` is the YAML habit `E0041`, which has its own recovery: "YAML habits".) Inside `targets { }` and `table { }` it resumes at the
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
| `E0115` | transcript targeted twice: two `transcript` targets with one id, also when one is written without its version. Label: the first | transcript `ENST00000356142` is already a target (`ENST00000356142.4`); one target per transcript |  |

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
| `E0219` | requirement that no value of the measurement can satisfy (check 34; ranges in `upl.md` 10). Span: the comparison | no candidate can pass `gc_left in 40 .. 60`: `gc_left` is a fraction between 0 and 1; a percentage is written with its unit or as a fraction: `40 %` or `0.4`, `60 %` or `0.6` instead of `40`, `60` | `40 % .. 60 %` or `0.40 .. 0.60` |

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
| `E0303` | unknown enumeration word. Where the argument also takes calls, the list names them (`five_prime`: `phosphate`, `hydroxyl`, `fluorophore(...)`) | unknown value `sens` of `strand`; did you mean `sense`? | `sense` |
| `E0304` | unknown target | unknown target `GAPDHH`; did you mean `GAPDH`? | `GAPDH` |
| `E0305` | unknown table | unknown table `amps`; did you mean `amp`? | `amp` |
| `E0306` | unknown table row | unknown row `B3` of table `amp`; expected one of `B1`, `B2` |  |
| `E0307` | unknown table column | unknown column `initt` of table `amp`; did you mean `init`? | `init` |
| `E0308` | unknown site part | unknown site part `lefty`; did you mean `left`? | `left` |
| `E0309` | measurement function called outside `measure` | `gc` is a measurement function and is called only in `measure`: declare `measure NAME = gc(...)` and use `NAME` here |  |
| `E0310` | function not allowed in this position. An argument constructor written where another argument takes it is answered with what this argument takes and where the constructor belongs | `rc` is a sequence function; `measure` needs a measurement function. `absent_from` takes `sibling_targets(...)`, `sibling_transcripts(...)`, `transcript(...)`; `target(...)` is not one of them: it is a value of `on` |  |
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
| `E0408` | two modifications at one site: two items of `internal:` on one base or on one bond, or a position listed twice (`upl.md` 7.1; positions given by `every`, `each`, `of:` and `boundary` are compared where they are static, `E0557` otherwise) | there is already a modification after base 3; one per site |  |
| `E0409` | modification position outside the oligo, or outside the part named by `of:`: a base above the minimum static length, a bond at or above it, the `start` of `every` likewise, a `boundary` at an end of the oligo | `after: 35` must be below the minimum length of `probe_a`, 35 nt |  |
| `E0410` | `allow` pair names a sequence without a known span | part `extra` is not a `+` operand of an emitted oligo, so its place in an oligo is unknown; name an oligo or such a part |  |
| `E0411` | table column used as an argument of `windows`, a part length included (`parts: [flank layout.n, core 20 nt]`; there the parser reports it, the grammar having no place for the column) | `step` of `windows` cannot be read from a table column in this version: windows are the same for every target; `amp.n` is a per-target value |  |
| `E0412` | number column used where a constant or a measurement is needed | `mismatches` is one constant for the whole protocol; a table column (`amp.n`) is allowed as a slice position, as an argument of a select step and on the right of a comparison in `require` |  |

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
| `E0507` | measurement of the wrong kind for this parameter; also the key of `per:` of `take_best` / `take_evenly` when it is not discrete (`upl.md` 10, check 77): a `float`, a temperature, an energy, a concentration, or a length that arithmetic may leave fractional | a `mapped_genes` measurement is needed, but `sites` is declared with `mapped_sites`; `per:` groups the units of a target by the value of a measurement, so the value must be discrete: ... `score` is a float that need not be whole; a class is written with `count(...)` or `lookup` |  |
| `E0508` | select step needs another source | `avoid_clusters` works on genome positions and needs the `genome` source; the site uses `mrna` |  |
| `E0509` | `isoform_coverage` is not the last step | `isoform_coverage` evaluates the final selection and must be the last step |  |
| `E0510` | invalid base pattern | invalid base pattern: `[` is not a base code (base patterns are not regular expressions) |  |
| `E0511` | pattern repeat bounds reversed | invalid base pattern: the repeat bounds are reversed |  |
| `E0512` | select step without the arguments it needs (also `spacing` with neither or both of `gap` and `overlap`) | `take_evenly` needs a count, `per_target`, or both; `by` of `take_best` needs at least one sort key |  |
| `E0513` | sample ids do not fit the level | `level: transcripts` needs exactly one id column, found 2 |  |
| `E0514` | `spread` of fewer than two measurements or of different types | `spread` needs two or more measurements |  |
| `E0515` | `start`/`end` of something that is not the site or a site part | `start` gives a position on the target: its argument must be `site` or a site part |  |
| `E0516` | `index` used outside `part` and `oligo` | `index` is the number of the unit after selection; it may be used only in a `part` or `oligo` |  |
| `E0517` | no `reference` although the protocol reads the reference (check 31). Primary span: the protocol name; one label per thing that reads the reference (a `gene` or `region` target, a source other than `literal()`, `mapped_genes`, `mapped_sites`, `kmer_count`, `avoid_clusters`, `isoform_coverage`) | the protocol has no `reference` declaration, but the `gene` target `GAPDH` is looked up in the annotation of the reference; add `reference NAME` (a key of the reference registry) | add `reference NAME` |
| `E0518` | sample file not found (check 35; reported by `upl-front` when a UPL file is read from disk, by every command). Span: the `file:` argument | sample `hela`: there is no file data/quant.tsv (a relative path is relative to the directory of the protocol file) | correct the path, or put the table there |
| `E0519` | sample file without the named columns or with a non-numeric value column (check 35, as `E0518`; the reader is the one of `run`). Span: the `file:` argument | sample `hela`: sample file quant.tsv: ids `gene` is not a column; columns: gene_id, TPM | name columns of the header in `ids:` and `value:`; a comma-separated table needs `.csv` in its name |
| `E0520` | `relax` without levels, with an empty level or with too many | `relax` has more than 8 levels | give 1 to 8 non-empty levels |
| `E0521` | threshold of `relax` is not a count | the count of `relax when count < N` must be at least 1 | a whole number >= 1, or an `int` table column bound by every target |
| `E0522` | requirement of a level is not a simple bound on a measurement | a requirement in a level is `MEASUREMENT <op> VALUE` with `<`, `<=`, `>` or `>=`, or `MEASUREMENT in LOW .. HIGH` | no `and`/`or`/`not`/`==` in a level; also reported when the protocol with the level applied does not check |
| `E0523` | level names nothing, or more than one thing, to relax | nothing to relax: the protocol has no `require` that is an upper bound (`<` or `<=`) on `tm_left` alone | labels show the candidates and requirements of another form; split `a >= x and b >= y` into two `require`, or use the same form (`in`) |
| `E0524` | level tightens instead of loosening | a level may only loosen: this is stricter than `require gc_left in 0.4 .. 0.6` | compare with the bound in force (the protocol's or an earlier level's) |
| `E0525` | loosening cannot be proven | cannot prove that this is looser than `require genes <= 1`: both bounds must be literals | bounds read from a table column cannot be relaxed in this version |
| `E0526` | select step that a level cannot relax | only the select step `spacing` can be relaxed | only the gap of `spacing` changes; `prefer` stays as in `select` |
| `E0527` | `relax` with a select step that cannot keep earlier units | `relax` cannot be combined with the select step `take_uniform` in this version (supported: `spacing`, `take_evenly`, `take_best`, `order`, `isoform_coverage`) | label: the step |
| `E0528` | `search: budgeted` on an end-to-end search: `mapped_genes(method: end_to_end, search: budgeted)` (`native-local.md` 6). Span: the argument | `search: budgeted` applies to `method: local`; the end-to-end search always finds every site within the mismatches | remove `search`, or `method: local` |
| `E0530` | `experiment` line repeated, or `wash` without `hybridize` (`upl.md` 18). Span: the line | `wash` needs `hybridize NAME at CONDITIONS` in the same `experiment`: a site counts as bound when it is bound at the hybridisation and still at the wash | one `target`, `salt_model`, `hybridize`, `wash` each; label: the first |
| `E0531` | thermodynamic measurement without a target type: `duplex_dg` or `bound_fraction` with no `target:`, no `target` in `experiment` and a `literal()` source (span: the function name); or a `subject_*` measurement with a subject read from a target or the reference in the same situation (span: the subject; `upl.md` 13, check 50) | `duplex_dg` needs `target: rna` or `target: dna`: the site source `literal` does not say which strand the probes bind | `target: rna` in the call or `target rna` in `experiment` |
| `E0532` | `target:` on `hairpin_dg` or `dimer_dg`, which score DNA strands only. Span: the argument | `hairpin_dg` takes no `target:`: a hairpin is one DNA strand folded on itself, always scored with the DNA/DNA parameters | remove the argument |
| `E0533` | `expression:` on an off-target measurement with `scope: genome`. Span: the argument | `offtarget_load` with `scope: genome` takes no `expression:`: genome sites are not transcripts that a sample weighs; use `scope: transcriptome` | remove `expression:` or use `scope: transcriptome` |
| `E0534` | `offtarget_pool(min_value:)` on a measurement without `expression:`. Span: the value | `min_value:` compares the expression of off-target transcripts, but `load` has no `expression:` sample; add one to `load` or leave `min_value:` out | add `expression:` to the measurement |
| `E0535` | `seed: one_mismatch` with a `seed_floor` below 12 nt on `offtarget_dg`, `offtarget_load` or `specificity` (`thermo.md` 12.4). Span: the `seed_floor` value | `seed: one_mismatch` needs a `seed_floor` of at least 12 nt, not 10 nt: copies of shorter stretches with a substitution occur thousands of times per seed in a transcriptome, and the recall would search most of it for every probe | `seed_floor: 12 nt` or more, or `seed: exact` |
| `E0536` | unknown `salt_model` in `experiment`. Span: the word | unknown value of `salt_model` | `auto` or `santalucia` |
| `E0537` | `transcripts: canonical`, `mane` or a list in a protocol without a `gene` target (`upl.md` 5.1; the default `all` written out is accepted). Span: the argument. Label: the first `transcript` target | `transcripts:` chooses the transcripts of `gene` targets, and the protocol has none | remove the argument |
| `E0538` | `isoform_coverage` cannot read an emitted oligo, in a protocol with a `transcript` target (`upl.md` 13, check 48; reported by `upl-front` for a UPL file). Span: the step | `isoform_coverage` cannot evaluate the emitted oligos: unsupported target-dependent probe expression | an `rc(site...)` operand in every emitted oligo, of the whole window or of whole parts (`rc(site.a + site.b)` is read: `upl.md` D94); no slice or `reverse` of the window |
| `E0539` | the id of a `transcript` target is empty or contains white space. Span: the string | `` is not a transcript id | the `transcript_id` of the annotation |
| `E0540` | `target cdna` in `experiment`, or `target: cdna` written in a call, in a protocol whose source is not spliced RNA (`mrna`, `cds`, `utr`): there is no first-strand cDNA of a `genome()` window or of a `literal()` sequence (`upl.md` 18.1). Span: the word `cdna` | `target cdna` is the first-strand cDNA of the source transcript and needs a spliced-RNA source (`mrna()`, `cds()` or `utr()`): `genome()` windows are genomic DNA (`target dna`) | `target dna` for genomic DNA; `target rna` or `target dna` for a literal; or the source `mrna()` |
| `E0541` | `hybridize` of `experiment` names an oligo or part twice, or writes `probes` next to a name (`upl.md` 18, D105). Span: the second occurrence of the name, or the word `probes`; label: the first occurrence | `probe_odd` is named twice in `hybridize`; write it once. / `probes` stands for every emitted oligo and is written alone: `hybridize probes at CONDITIONS`, or name the oligos that bind the target and leave `probes` out | remove the repeated name, or `probes` |
| `E0545` | the argument of `junction_distance` or `junction_overhang` is not `site` or a site part (`upl.md` 9.2, check 53). Span: the argument | `junction_distance` compares a position on the target with its exon-exon junctions: its argument must be `site` or a site part | `site` or `site.PART` |
| `E0546` | a junction measurement where no target can have junctions: the source is `utr`, `genome` or `literal`, or a target is a `sequence` or a `region`. Span: the function name; labels: the source, or each such target | `junction_distance` needs the exon structure of a transcript, and the site uses `utr` | source `mrna` or `cds`; `gene` and `transcript` targets only |
| `E0547` | a junction measurement with a `gene` target and `transcripts: all`, written or by default: the merged exon model has no window across a junction. Span: the function name; labels: the source or the argument, the first gene target | `junction_overhang` needs one transcript per target, and the default `transcripts: all` tiles the gene target `GAPDH` over the merged exons of all its transcripts | `transcripts: mane`, `canonical` or a list; or `transcript` targets |
| `E0550` | a `subject_*` measurement is given the sense sequence of the site and a subject of the same sense (`upl.md` 13, check 49). Span: the sequence; label: the subject. Fix: `rc(...)`. With `target: cdna` a subject read from a target or the reference is the first-strand cDNA, and the error is for the antisense sequence (every piece of the site a reverse complement); the fix of `rc(X)` is `X` (`upl.md` 9.1) | `subject_bound` measures `site` as the oligo, but it is the sense sequence of the target; on cDNA: `subject_bound` measures `rc(site.left)` as the oligo, but it is the antisense sequence of the target: with `target: cdna` the subject `target(ACTB)` is the first-strand cDNA | `rc(site)`; on cDNA the sense sequence |
| `E0551` | the sequence of `rna(...)`, `dna(...)`, `dsdna(...)` is not a literal or a `seq` / `seq[n]` table column. The message gives the reason: the sequence depends on the candidate, or it is one element of a list column (`TABLE.column[2]`), a constant that cannot be named in this version, or it is a design-level oligo, which cannot be a subject in this version (`upl.md` 21.7). Span: the argument | the sequence of a subject is one constant per target | a literal or `TABLE.column` |
| `E0552` | a `subject_*` measurement has no subject for any target (check 52), or `absent_from:` of a junction measurement names no transcript for any target (check 53: an empty list, `sibling_targets()` without two transcript targets of one gene). Span: `on:` / `absent_from:` | `subject_bound` has no subject for any target of the protocol | name a subject that exists for some target |
| `E0553` | the id of a `transcript(...)` subject, or of a `transcript(...)` in `absent_from:`, is empty or contains white space. Span: the string | the id of a transcript subject is the `transcript_id` of the annotation | the `transcript_id` of the annotation |
| `E0554` | `of:` of an item of `internal:` names a part or oligo that is no region of the modified oligo (`upl.md` 7.1): it is not concatenated into it with `+`, directly or inside another such part. Span: the name; label: its declaration | `arm` is not a region of `probe`: its place is known only for a part that `probe` concatenates with `+` | name a part that is an operand of the oligo |
| `E0555` | `boundary(A, B)`: `A` or `B` is no region of the oligo, or `B` follows `A` nowhere directly. Span: the call | `arm` does not follow `binding` directly in `probe`: there is no bond between the two | the two parts in the order the oligo concatenates them |
| `E0556` | a position rule names no site: `each("T")` on a sequence the checker knows (a literal, a table column, for some target) that has none of the letters, or an empty list. Span: the position | `each("T")` names no base: `dye_track` is `CCAGG`, which has none of them |  |
| `E0557` | two modifications on bases (or two on bonds) whose regions can overlap, where the sites of one depend on a sequence or length known only per candidate, so that the checker cannot show them apart. Span: the second item; label: the first | `nucleotide` and `fluorophore` can fall on the same base of `probe`, and the checker cannot show that they do not | different parts (`of:`), or `each` rules on different letters |
| `E0558` | a `text` column read anywhere but as the name of a modification, or declared as a list (`text[2]`). Span: the expression, or the column type | `colour.dye` is a `text` column: it is read only as the name of a modification |  |
| `E0559` | a kind of modification with the wrong position argument for its place: `at:`, `after:` or `of:` at an end; `fluorophore`, `quencher`, `label` in `internal:` without `at:`; `boundary` in `at:` or with `of:`; `each` in `after:`. Span: the call or the argument. (A kind in a place that does not take it, `blocker` at the 5' end or `anchor` in `internal:`, is `E0310`, which names its place) | `fluorophore` at an end has no `at:`; a position belongs to an item of `internal:` |  |
| `E0560` | the name of a modification, as a string or in a row of a `text` column, is empty, begins or ends with a space, or holds a tab or another control character. Span: the name | the name of a modification is empty (row `green` of `colour.dye`) |  |
| `E0562` | a design-level oligo (`oligo NAME per ...`), a measurement of one or a design-level `require` reads `site`, a site part, or (an oligo) a measurement, directly or through a part (`upl.md` 21.1, check 54). Span: the read, or the name of the part it goes through; label: where `site` is read | oligo `uni` is built once for the design, not per candidate: it cannot read `site` or a part built from it |  |
| `E0563` | a design-level oligo reads `index`. Span and label as `E0562` | oligo `uni` is built once per target: `index` numbers the units of a target and has no value here |  |
| `E0564` | a design-level oligo, a measurement of one or a design-level `require` reads a table column its level does not have (`per design`: any; `per row of T`: a column of another table), or a design-level oligo of a level it cannot see. Span: the read | oligo `uni` is built once for the design: a column of `amp` has a value per row; declare the oligo `per row of amp` or `per target` |  |
| `E0565` | `emit` names a design-level oligo. Span: the name in `emit`; label: the declaration | `emit` names the oligos of a unit, one set per candidate; `uni` is built `per design` and is written to the design-level table without being emitted |  |
| `E0566` | a measurement that reads only design-level oligos calls a function other than `gc base_fraction length max_homopolymer max_window_count tm fold rna_dna_dg37 self_match matches hairpin_dg dimer_dg duplex_dg bound_fraction`, or an external function (check 56, `upl.md` 21.4). Span: the function name | `uni_sites` measures the design-level oligo `uni` and nothing of a candidate, but `mapped_sites` is not available for one in this version; a design-level oligo is measured with the functions that read only sequences and conditions: gc, ..., bound_fraction |  |
| `E0567` | a `require` reads a measurement of a design-level oligo together with a measurement of a candidate, or design-level measurements of two levels (check 57). Span: the `require` | a `require` is a filter of candidates or a check of design-level oligos, not both: `uni_gc` measures a design-level oligo, `gc_left` a candidate; write two `require`s |  |
| `E0568` | at run: an instance of a design-level oligo fails a design-level `require` (`upl.md` 21.4). Reported by `uprobe-upl run` before any window is cut, one per requirement; the run stops with status `error`: `summary.json` is its record, and no table and no lock file is written or left (D142). Span: the `require` | design-level requirement `readout_gc >= readout.min_gc` is not met by 1 of 3 instance(s) built `per row of readout` (R3: readout_gc = 0.45) |  |
| `E0569` | a design-level oligo or a measurement of one where candidates are processed: an argument of a select step, of `summary`, `hybridize` of `experiment`, a restated `require` of `relax`; such a measurement read by a part, oligo or measurement of a candidate (check 58). Span: the name | `order` reads measurements of candidates; `uni_gc` is a measurement of a design-level oligo (it may be read by a `require` of its own) |  |
| `E0570` | `accept reference_hits` with a reason that is empty or only white space (check 59, `upl.md` 21.8). Span: the string | `accept reference_hits` on oligo `anchor` needs a reason: say in the string why this sequence may share runs with the reference ("binds poly(A) by design") | a reason in the string |
| `E0571` | `accept reference_hits` on a declaration the reference check does not read: a `part`, an oligo built per candidate, a table without a sequence column (check 59). Span: the clause | oligo `probe` is built per candidate: the reference check `W0610` reads design-level oligos (`oligo NAME per ...`) and the sequences of tables, not the probes, so there is nothing to accept here; the specificity of a probe is measured (`mapped_genes`, `offtarget_dg`); remove the clause | remove the clause |
| `E0572` | `per element of T.c` where `c` is not a `seq` or `seq[n]` column, or `T` is not a table (`upl.md` 21.9, check 66). Span: the column (the name when it is no table) | `per element of` names a `seq` or `seq[n]` column: one oligo per sequence of the column; `stems.limit` is a `kcal/mol` column | name the sequence column; for one oligo per row use `per row of T` |
| `E0573` | an element is read where none is chosen: a part, oligo or measurement of a candidate reads an oligo built `per element of T.c`; or the column `T.c` is read at that level outside the oligo's own expression (through a part, in a measurement or a `require`), where it is still a list (check 66). Span: the name read | a part or oligo of a candidate reads `stem`, which is built once per element of `stems.jfs`: a candidate has no element of its own; draw one per unit with `distinct(stems.jfs, index)` or `cycle(stems.jfs, index)` | draw the element with `distinct` / `cycle`; measure the oligo instead of the column |
| `E0574` | `cross_dg` or `cross_bound` in a measurement of a candidate: it reads no design-level oligo, or reads `site`, `index` or another measurement (check 67). Span: the function name | `cross_dg` compares each instance of a design-level oligo with the other instances of its level, but `x` is a measurement of a candidate: ...; declare the sequences `oligo NAME per element of TABLE.COLUMN` (or `per row of`, `per target`), or use `dimer_dg(a, with: b)` for one pair | declare the set as a design-level oligo; one pair is `dimer_dg` |
| `E0575` | wrong argument of `distinct`: the list is not a `seq[n]` column or a sequence column of a table no target binds (a `seq` column of a bound table is one sequence per target), or the second argument is not the word `index` (check 68). Span: the argument | the second argument of `distinct` is `index`: every unit draws the element of its own number, so no two units share one; an offset or another count is written with `cycle` | pass the list column and `index`; use `cycle` for an offset |
| `E0576` | `distinct` where nothing in `select` bounds the units of a target: no `take_evenly`, `take_uniform` or `take_best` with a count, a `per_target:` entry for that target or an `int` column (check 68); a step with `per:` bounds a group, not a target, and is none (`upl.md` 10). Span: the list | `distinct` never wraps, so the number of units must be known not to exceed the list, but nothing in `select` bounds the units of target `a`; add `take_evenly(N)` or `take_best(N, by: ...)` to `select` | add a step with a count |
| `E0577` | the bound on the units exceeds the list of `distinct`: of one target against the list of its row, or of all targets together against a column no target binds (check 68). Span: the list | `stems.jfs` in row `A` holds 3 sequence(s), but target `a` may keep 4 units and no two of its units share one; lengthen the list or lower the count in `select` | lengthen the list or lower the count |
| `E0578` | a list of `distinct` holds a sequence twice: in the list of one row, or anywhere in a column no target binds (check 68). Span: the list | `distinct` gives every unit a different sequence, but `stems.jfs` in row `A` holds `TTCCCGCTTG` twice (elements 1 and 3) | remove the repeat; `cycle` promises nothing of the kind |
| `E0579` | at run: `distinct(list, index)` reached the end of its list. The checker bounds the units (`E0576`, `E0577`), so a checked protocol does not get here; the executor holds the rule on the units a run kept. The run stops with status `error` | `distinct(stems.s, index)` is past the end of its list: unit 2 of target `b` is unit 4 of the design, and `stems.s` holds 3 sequence(s); `distinct` never wraps: lengthen the list or keep fewer units |  |
| `E0580` | the `strands:` of a `complex` (`upl.md` 23, check 69): fewer than 2 or more than 8, a strand listed twice, `target` not first, or something that is no oligo and not `target`. Span: the list or the entry | complex `c` lists 1 strand; a complex has at least two | list the oligos (and `target` first); a part becomes a strand by being declared with `oligo` |
| `E0581` | an operand of `pair` is not a part of exactly one strand (check 70): written out into its pieces it is found in no listed strand as a contiguous run, or more than once. Span: the operand | `rc(dock_5)` is not a part of a strand of `c`: written out it is "AAGGTTGAG", and no listed strand holds that as a contiguous piece. The strands: ... | name the part the strand is built from; give a repeated piece a part of its own |
| `E0582` | the two operands of a `pair` are not reverse complements by construction (check 70). Span: the `pair` | `arm_5` and `site.down` are not reverse complements by construction: the first is rc(site.up), the reverse complement of the second is rc(site.down). A helix is declared between a part and the `rc(...)` of the same part, so that it pairs in every candidate; build one side from the other | pair a part with its `rc(...)` |
| `E0583` | a helix within one strand, or a part in two helices (check 70). Span: the `pair` | both parts of this `pair` are on strand `hairpin`: a helix within one strand is a hairpin ... | a complex holds helices between strands; the hairpin of a strand is counted by `complex_fraction` itself |
| `E0584` | the helices do not hold the strands together (checks 71, 72): the declaration has no helix, leaves a group of strands unconnected, or the strand of `without:` was the only link of the rest. Span: the name of the complex, or the `without:` strand | the helices of `c` do not connect its strands: [target, probe_5, probe_3] and [amplifier] have no helix between them | declare the missing helix, or remove the strand |
| `E0585` | `junction:` is missing, or has no `from "..."` (check 71). Span: the name of the complex, or the argument | complex `c` has no `junction:`. The free energy of a junction ... is not among the compiler's parameters, so it has no default ... | `junction: 0 kcal/mol from "assumed, not measured"` |
| `E0586` | `without:` names something that is no strand of the complex (check 72). Span: the name | `without:` names a strand of the complex, but `stem` is not one of `twj`; its strands are `target`, `probe_5`, `probe_3`, `amplifier` | name a listed strand |
| `E0587` | `NAME * n` in the `strands:` of a `complex` that cannot be used (`upl.md` 23.5, check 73): `n` is not a whole number of at least 2, the left side is not the name of an oligo, the copies are on the first strand or on `target`; or `complex_dg` of a complex with copies (check 75). Span: the entry, or the name of the complex in the call | the first strand is the one the fractions are fractions of and takes no copies: list the strand that carries the 4 sites first and `secondary * 4` after it | write `[CARRIER, NAME * n]`; one site is `duplex_dg` of the paired part |
| `E0588` | the paired part does not stand once per copy on the first strand (check 73): fewer or more occurrences than `n`, or overlapping ones. Span: the operand of the `pair`, or the name of the complex | `arm` occurs 3 times on `primary`, and `secondary * 4` says 4 copies: every copy binds a site of its own, so the paired part stands exactly 4 times on the other strand. The strands: ... | make the number of copies the number of sites, or build the carrier with one site per copy |
| `E0589` | copies, `complex_occupancy`, `then:` / `dilution:`, or a concentration of its own for a strand (`strands:` of the conditions of `at:`), on a complex that is not one helix between two oligos; or sites that touch with a `junction:` other than 0 (checks 73, 75). A declaration with several copied strands names each with its own count (`` `secondary * 4` and `readout * 16` ``). Span: the name of the complex (in the declaration or in the call), or the junction energy | `complex_occupancy` is the occupancy of one site, and that is defined for one helix between two oligos (identical independent sites); `twj` has 4 strands and 5 helices, and the target, which has no concentration in this model, is one of them. ... | declare the copies as a complex of their own; measure a complex of more strands at conditions whose `strands:` names none of its strands, without `then:` |
| `E0590` | a key of `strands:` of `conditions` is no declared oligo (`upl.md` 8, check 74): a part, another declaration, `target`, or an unknown name. Span: the key | a key of `strands` is the name of an oligo (a strand that has a concentration), but `arm` is a part | name an `oligo` |
| `E0591` | `then:` or `dilution:` that cannot be used (check 75): `dilution:` without `then:`, an empty `then:`, or a `dilution:` that is no constant. Span: the argument | `dilution:` is the dilution before the steps of `then:`, and there is no `then:`. A complex diluted at the conditions it was assembled at is `then: [THE_SAME_CONDITIONS], dilution: d` | list the later steps in `then:` |

### Conditionals, repetition and templates (`E0870`-`E0889`)

`upl.md` section 19. A missing `else` and a conditional used as an operand without
parentheses are syntax errors (`E0010`, `E0015`); a reversed range of `for` is `E0208`, a
count or modulus below 1 `E0207`, a loop variable used outside its `join` `E0300`, a cycle
through a condition `E0103`.

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0870` | branches of a conditional are not two sequences or two ints. Span: the second branch; label: the first | the branches of a conditional are two sequences or two ints, found a seq and an int |  |
| `E0871` | condition of `if` is not a comparison of ints or of a measurement: a sequence or a float compared, a measurement on the right, a measurement compared with `index`, a bare value that is not a `bool` measurement. Span: the offending side | the condition of `if` compares two ints, or a measurement with a constant; `site.left` is a seq |  |
| `E0872` | condition of `if` reads an index-dependent measurement. Label: its declaration | the condition of `if` cannot read `tag_gc`: it is measured on a sequence that depends on `index`, so it exists only after the sequences are built |  |
| `E0873` | repetition count, modulus or loop bound is not a constant int: the count of `repeat`, the modulus of `mod` or a bound of `for` reads a table column, `index` or a measurement, or is not an int | the count of `repeat` is a constant int (a literal, a loop variable, or `+` of them), but `amp.n` is known only per target or per candidate |  |
| `E0874` | repetition or template call expands to too many copies: `join`, `repeat` and the parameters a template body reads several times make more than 1024 copies of an expression, nesting multiplied (span: the range, the count or the argument); or one call expands more than 1024 template bodies (span: the name called) | `repeat(..., 32)` makes 2048 copies (64 x 32 with the enclosing repetitions); the limit is 1024 |  |
| `E0875` | loop variable hides another name: `index`, a name of the protocol or the variable of an enclosing `join`. Label: the declaration | the loop variable `genes` hides a measurement of the protocol; choose another name |  |
| `E0876` | per-candidate conditional outside a sequence expression: a conditional or `mod` that is not a constant as an argument of `windows`, a measurement, a record or a select step, or as a bound of `require` | `count` cannot be chosen per candidate: `if amp.n == 1 then 20 else 10` is not a constant; a conditional or `mod` over `index`, a table column or a measurement is written inside a `part` or `oligo` |  |

Templates (`upl.md` section 20). A call with a wrong argument list reports the codes of any
call (`E0200`-`E0202`, `E0205`, `E0302`; an unknown template is `E0301`); a template name
declared twice is `E0100`, `template index` `E0101`, a library with a name that is a
template and a plugin `E0811`. An error of a body with the arguments of one call keeps its
own code, has the call as its span and one label per body, "in the body of template
`NAME`", innermost first; it carries no fix.

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0877` | template has the name of a built-in function (not raised for the kinds and rules that exist only inside `modify`, `upl.md` 20). Span: the name | `rc` is a built-in function; a template needs a name of its own |  |
| `E0878` | invalid template parameter: a type that is not `seq`, `int`, `float`, `bool` or a unit (span: the type); a default (span: the default); a name declared twice (label: the first); the name `index` | a template parameter has no default: every call gives `copies` |  |
| `E0879` | template body reads a name that is not a parameter: `site`, `index`, a table column, a declaration of the protocol or of the library, a loop variable of the caller. Span: the name | `spacer` is not a parameter: a template body reads only its parameters (the parameters are `binding`, `arm`); add a parameter and pass `spacer` in the call |  |
| `E0880` | template parameter that the body does not read. Span: the parameter | the body of `tailed` does not read the parameter `copies`; remove it |  |
| `E0881` | template calls itself, directly or through others. Span: the name of the first template of the cycle; label: its declaration | template `a` calls itself: a -> b -> a; a template is expanded where it is called, so it cannot call itself, directly or through other templates |  |
| `E0882` | template calls nested deeper than 16. Span: the name called in the body that exceeds the depth | template calls are nested deeper than 16: the body of `t16` already nests 16 calls |  |
| `E0883` | template body is not a sequence or an int | a template gives a sequence or an int, but the body of `t` is a float |  |
| `E0884` | template named without a call (as an operand, an argument, in `emit`). Span: the name | `tailed` is a template; it has a value only when it is called: `tailed(...)` |  |

`E0885`-`E0889` are reserved.

### Measure expressions (`E0890`-`E0899`)

`upl.md` section 22. Names in an expression resolve as in a `require`: an unknown name is
`E0300`, a name that is not a measurement `E0311`, a cycle `E0103`, a measurement of a
design-level oligo `E0569`. The conditions of `count(...)` report the codes of a `require`
(`E0203`, `E0204`, `E0214`, `E0219`, `W0015`). A wrong argument list of `lookup` reports
the codes of any call (`E0200`-`E0202`, `E0205`); the same key twice is `E0110`. `%`, `^`
and `**` are not tokens (`E0001`).

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0890` | operand of a measure expression that is not the name of a numeric measurement, a number, a quantity, a number column of a table, `count(...)`, `abs(...)`, `min(...)` or `max(...)`: a `bool` measurement, a call of a measurement function, a `seq` column, a site part, a string, a conditional, a slice, `join`. Span: the operand | an operand of a `measure` expression is the name of a numeric measurement, a number, a quantity or a number column of a table, found the call `gc(...)`; a function is called in a `measure` of its own: `measure NAME = gc(...)`, then `NAME` here |  |
| `E0891` | units that do not combine: two dimensions or a quantity and a plain number under `+`/`-`, a product of two quantities, a number or another dimension divided by a quantity, a ratio of two temperatures. Span: the operation; labels: the type of each side | `arm_tm` - `5`: a temperature and a plain number have different units; write the number with its unit (`C`) |  |
| `E0892` | division by a constant zero. Span: the divisor | `2 - 2` is zero: the quotient is undefined for every candidate |  |
| `E0893` | measure expression that reads no measurement. Span: the expression | `2 * 3` reads no measurement: it is the same number for every candidate. A `measure` expression combines measurements, e.g. `a / (1 + b)` |  |
| `E0894` | `-` between two operands, `*`, `/` or `count(...)` outside a measure expression: in a `part`, `oligo`, `require`, an argument of a call, a condition of `count`. Span: the operation | `*` is arithmetic on measurements and is written only in a `measure` expression: `measure NAME = a * b` |  |
| `E0895` | invalid table of `lookup`: no key; a key that is empty or not a sequence of `ACGT`; keys of different lengths; a key length that is not the length of `s`; `s` without one exact static length. Span: the key, or the map | the keys of `lookup` have one length, the length of the looked-up sequence: `AT` has 2 nt, `ATG` 3 |  |

| `E0896` | a list column of a table and a reduction that do not meet (`upl.md` 22.6, check 76): a list column named outside `min(E)` / `max(E)` of one argument; a `min` or `max` of one argument whose expression names no list column; a reduction inside a reduction. Span: the column, or the call | `base_panel.at` is a list: a target has several values, a candidate needs one. Reduce the expression over the list with `min(...)` or `max(...)` of one argument, e.g. `min(abs(position - base_panel.at))` |  |
| `E0897` | the list columns one reduction reads do not stand side by side (check 79): they are columns of two tables, or a row gives them different numbers of elements. Span: the second column; label: the first | row `RAC1` has 3 element(s) in `base_panel.starts` and 2 in `base_panel.to`: a reduction reads element 1 of both, then element 2, ..., so the two lists of a row have one length |  |
| `E0898` | `abs`, `min` or `max` with arguments it does not take (check 78): `abs` of no or several values, `min` / `max` of none, a named argument other than `otherwise:`, `otherwise:` twice or next to several values, an `otherwise:` that is no constant, an argument that is no value (a range, a list). Span: the argument, or the call | `otherwise:` is the value of `min(E)` for an empty list; `min` of 2 values is always defined by them |  |
| `E0899` | a list column of any length, `T[]`, where its elements cannot be read (check 80): declared for sequences or text (`seq[]`, `text[]`), or named anywhere but in a measure expression (a `part`, a slice position, `cycle`, `distinct`, a step argument, a `require`). Span: the column type, or the read | `base_panel.at` is a list of any length (`nt[]`): its elements are read by `min(...)` or `max(...)` in a `measure` expression, e.g. `measure nearest = min(abs(position - base_panel.at))`, and nowhere else. A list that is indexed or cycled states its length, `nt[4]` |  |

`E0891` is also reported for `min` / `max` of values of different dimensions and for an
`otherwise:` of another type than the reduction. A table an expression reads must be bound
by every target (`E0407`). `W0045` (below) is the warning of an empty list.

### Plugins (`E0700`-`E0719`)

`extern` blocks and calls of their functions (`upl.md` section 15, checks 27-29). Arguments of an
external call are checked by the same code as those of a built-in and report the same codes
(`E0200`-`E0299`, `E0501` for conditions that lack `temperature`, `sodium` or `probe`).

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0700` | plugin declared twice | plugin `lab` is declared twice; write all its functions in one `extern` block |  |
| `E0701` | function declared twice in one plugin | `f` is declared twice in plugin `lab` (measurements and steps share one namespace) |  |
| `E0702` | parameter declared twice, or reserved (`on_error` in a measurement) | parameter `s` is declared twice |  |
| `E0703` | parameter type not allowed in this signature: `measure` in a measurement, `seq` in a step, a measurement without `seq`, a word repeated in a word set | a measurement cannot take a `measure` parameter (`m`); only a `step` receives measurement values |  |
| `E0704` | invalid default in an extern signature | invalid default of `s`: a `seq` parameter cannot have a default; it names something of the protocol |  |
| `E0705` | flag repeated or not allowed for this kind of function | `per_target` applies to a `step`; a measurement is always computed per candidate |  |
| `E0710` | unknown plugin namespace | unknown plugin `lab`; did you mean `labs`?; a plugin is declared with `extern lab { ... }` (`uprobe-upl plugin describe lab` prints the block) | `labs` |
| `E0711` | unknown function of a plugin | unknown function `scor` of plugin `lab`; did you mean `score`? | `score` |
| `E0712` | external step used as a measurement, or the reverse; an external call in an expression or as the site | `lab.g` is declared as a step; `measure` needs a measurement |  |
| `E0713` | external function with the flag `reference` in a protocol without a reference | `lab.f` has the flag `reference` and reads the bound reference, but the protocol declares no `reference` |  |

### Binding of plugins (`E0720`-`E0739`)

Reported by `uprobe-upl plugin check FILE` (and later by `run`), never by `check`: they depend
on the plugins registered on this machine. They are not in the checker's code table.

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0720` | plugin not registered | plugin `demo` is not registered on this machine; register it with `uprobe-upl plugin add demo -- COMMAND [ARGS...]` |  |
| `E0721` | the installed plugin has no such function | plugin `demo` has no function `missing`; `uprobe-upl plugin describe demo` prints what it has |  |
| `E0722` | declared and installed signatures differ; both are quoted | signature mismatch for `demo.thin`: declared: `step thin(by: measure, keep_every: float, seed: int)`; installed: `step thin(by: measure, keep_every: int, seed: int)` | the installed signature |
| `E0723` | the plugin could not be started or did not complete the handshake (changed since registration, exited, timed out, wrong plugin name) | plugin `demo`: `plugin.py` changed since it was registered; run `uprobe-upl plugin add` again |  |

### Warnings (`W0001`-`W0099`)

Warnings do not fail `check` (exit code 0) and do not prevent `explain`.

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `W0001` | measurement that nothing reads | measurement `extra` is read by no `require`, select step or measurement and is not in `summary(columns:)` |  |
| `W0002` | part that nothing reads | part `extra` is read by no oligo, part or measurement |  |
| `W0003` | table that nothing reads. A column that an expression names and the checker refuses (`E0890`: a `seq` column as an operand of a `measure` expression) is a read: no `W0003` follows that error | no expression reads table `t2` |  |
| `W0004` | sample that no measurement names | sample `hela` has no effect: no `mapped_genes` names it in `expression:` |  |
| `W0005` | lower-is-better measurement sorted descending (a key of `order`, a `by` key of `take_best`) | `genes` is a `mapped_genes` measurement, where lower is better; `descending` puts the worst first |  |
| `W0006` | `pool_limit` on a measurement already required to be at most 1 | a `require` already keeps `genes` at 1 or below, so no unit has an off-target gene and `pool_limit` has no effect |  |
| `W0007` | `method: local` on a sequence shorter than 22 nt | `method: local` never aligns a sequence of at most 20 nt (below 22 nt); use `end_to_end` |  |
| `W0008` | `strand: both` or `antisense` on a sense sequence | `strand: both` on a sense sequence counts sites that a probe for it cannot bind | `sense` |
| `W0009` | concentration with an implausible unit | `sodium: 390 nM` is outside the plausible range (1 mM to 5 M); did you mean `390 mM`? | `390 mM` |
| `W0010` | plugin declared but never called | plugin `lab` is declared but none of its functions is called; the declaration still has to match the installed plugin |  |
| `W0011` | difference of attributes of different kinds (YAML protocols) | `tm_left` is a temperature and `gc_left` a float: their difference subtracts quantities of different kinds and units | YAML input with the `uprobe` profile only (U-Probe computes it and warns); in UPL the same `spread` is `E0514` |
| `W0012` | level of `relax` that changes nothing | level 2 changes nothing | every requirement and step of the level equals the one in force | remove the level or loosen a bound |
| `W0013` | table row with an emitted sequence bound by several targets (check 33). Span: the second binding; label: the first | targets `MIR21` and `LET7A` bind the same row `MIR21` of table `readout`: their emitted oligos carry the same sequence from column `site30`; give each target its own row, or declare the table `shared` (`table readout(...) shared { ... }`) if this is intended | one row per target, or `shared` after the column list |
| `W0014` | table row that no target binds (check 33); not for a table that no target binds or nothing reads, nor for imported rows. Span: the row name | no target binds row `B2` of table `amp` (`with amp B2` on a target); remove the row or bind it |  |
| `W0015` | requirement that every value of the measurement satisfies, or an `in` with one bound outside the range (check 34) | `genes >= 0` holds for every candidate: `genes` is a count, 0 or more | remove the requirement, or write the percentage with `%` |
| `W0016` | inline reference: the protocol names its reference files (`reference NAME(fasta: "...", gtf: "...")`, `upl.md` 5). Span: the `reference` declaration. The arguments of an inline reference are checked with the codes of arguments: a positional one `E0202`, an unknown name `E0302` (with the nearest of `fasta`, `gtf`, `index_dir`, `min_intron` as fix), a repeated one `E0102`, a value that is not a non-empty string `E0200`, no `fasta` `E0201`. `min_intron: N nt` (`upl.md` 9.2) is a setting and no file: alone it does not make the reference inline and gives no `W0016`; a value that is not a whole number of nt, 1 or more, is `E0200` | reference `mm39` names its files in the protocol, which then runs only where those files are; for a protocol meant to be shared, register them (`uprobe-upl genome add mm39 --fasta ...`) and write `reference mm39` | `reference mm39` with a registry entry |
| `W0017` | `target` of `experiment` disagrees with the source (`upl.md` 18). Span: the word. `target cdna` on a spliced source is not a disagreement and is not reported; for `target dna` on a spliced source the message ends with the way to state a cDNA target | `target dna`, but the site source `mrna` gives rna: the thermodynamic measurements use the dna parameters; if the probes bind the reverse-transcribed first strand, write `target cdna` | the inferred type, `target cdna` for probes on cDNA, or keep it if meant |
| `W0018` | `duplex_dg`, `bound_fraction` or an `offtarget_*` measurement of a sequence that has the strand of the target itself: a sense sequence on an RNA target, or on a cDNA target (`target: cdna`) a sequence whose pieces of the site are all reverse complements (`upl.md` 18.1). Span: the sequence | `duplex_dg` scores `site` as the probe, but it is the sense sequence of the RNA target, which no probe binds; measure the probe-side sequence, e.g. `rc(site)`. On cDNA: `duplex_dg` scores `left_binding` as the probe, but it is the antisense sequence, a copy of the first-strand cDNA, which no probe for the cDNA binds | `rc(site)` or the probe part; on cDNA the sense sequence, or `target: rna` in the call for an oligo that binds the RNA (an RT primer) |
| `W0019` | `search: budgeted` on `mapped_genes(method: local)` or `mapped_sites` (`native-local.md` 6): the search bounds its work per sequence and may report fewer sites than the exhaustive search. Span: the argument | `search: budgeted` bounds the work per sequence: sites in repeats and alignments without a long exact run may be missed, so `mapped_sites` can count fewer sites than there are | `search: exhaustive` (the default) when every site must count |
| `W0020` | template that nothing calls (not in a library). Span: the name, or the name in the `import` | template `spare` is never called |  |
| `W0021` | `isoform_coverage` cannot read an emitted oligo, in a protocol without a `transcript` target (check 48; reported by `upl-front` for a UPL file; with a transcript target: `E0538`). The run reports `insufficient_data`, as U-Probe 0.7.0 does. Span: the step | `isoform_coverage` cannot evaluate the emitted oligos: missing binding expressions for one or more oligos |  |
| `W0022` | a sequence literal with a letter outside `ACGT` (an IUPAC ambiguity code) in an emitted oligo or a design-level oligo (`the design-level oligo ...`; one that an emitted oligo reads is reported once, at the emitted oligo), directly or through a part. Not for a literal of `N` only, the placeholder and spacer convention (`"NNNN"`, `repeat("N", 3)`); table cells are not judged. Span: the literal | the emitted oligo `probe` carries `R` from this literal: an ambiguity code is synthesised as a mix of bases, and the thermodynamic measurements are undefined for a sequence with one | the base |
| `W0023` | an oligo or part that `hybridize` names in `experiment` has the strand of its target (`upl.md` 18): with a spliced source (`mrna`, `cds`, `utr`), on an RNA target (stated or inferred) every piece of the site in it is in sense orientation, so it is a copy of the RNA; on a cDNA target every piece is a reverse complement, so it is a copy of the cDNA. Each name of the line is judged on its own. Not reported for a `dna` target, for a `genome()` or `literal()` source, or for an oligo with no piece of the site, pieces of both orientations or a piece under a function other than `rc`. Span: the name in `hybridize`; label: the declaration. **Without a name** (no block, no `hybridize` line, or `hybridize probes`; D106): reported for an RNA target on a spliced source when every emitted oligo that holds a piece of the site holds exactly one, in sense, at least one does, and no measurement writes `target: cdna` or `dna`; silent as soon as one emitted oligo holds a reverse complement, two pieces (padlock arms), or a piece whose orientation is not followed. Span: the name of each such oligo in its declaration | `padlock` is hybridised to an RNA target, but every piece of the site in it is the sense sequence, a copy of the RNA, which it cannot pair with. Build the binding part from `rc(site)`; if the probes bind the reverse-transcribed first strand, state `target cdna` in `experiment`. / Without a name: `probe` holds the site as the sense sequence (no `rc`), a copy of the RNA, which it cannot pair with, and no emitted oligo holds a reverse complement of the site; the target type `rna` is inferred from the site source `mrna()`. Build the binding part from `rc(site)`; if the probes bind the reverse-transcribed first strand, state `target cdna` in `experiment` | `rc(site)` in the binding part, or `target cdna` (on cDNA: remove the `rc`, or `target rna`) |
| `W0024` | `mapped_genes` with `strand: sense` on a sequence whose pieces of the site are all reverse complements, in a protocol whose `experiment` states `target cdna` (`upl.md` 18.1): it counts the transcripts that hold the reverse complement of the window, whose cDNA the sense probes do not bind. Span: the argument. Fix: `antisense` | `strand: sense` on `left_binding`, the reverse complement of the window, counts the transcripts that hold that reverse complement; with `target cdna` the probes are the sense sequence and bind the cDNA of the transcripts that hold the window itself | `strand: antisense`, or search the sense sequence with `strand: sense` |
| `W0026` | a thermodynamic measurement (`tm`, `fold`, `rna_dna_dg37`, `duplex_dg`, `hairpin_dg`, `dimer_dg`, `bound_fraction`, `offtarget_dg`, `offtarget_load`, `specificity`, `subject_dg`, `subject_bound`) or `dimer_limit` reads an oligo with a `nucleotide` or a `spacer`, or a part that carries one, and scores it as unmodified DNA (`upl.md` 7.1, 7.2). Not given where `nucleotide("LNA")` is scored: `duplex_dg` and `bound_fraction` with `target: dna` or `cdna`, `dimer_dg`, `cross_dg`, `cross_bound`, `dimer_limit` (D146). For LNA the text after the colon names the reason: an RNA target (`no nearest-neighbour parameters exist for LNA opposite RNA ... flag lna_hybrid_standin`), a hairpin or fold, a function without an LNA term (`tm`, `rna_dna_dg37`), or the off-target and subject searches (`the search and its recall bound are scored as DNA ...`, `thermo.md` 18.6). For another `nucleotide` name and a `spacer` no correction exists: `the value is not that of the modified oligo, and no correction is applied` (with `for it (the LNA of the sequence is scored)` when the same sequence also carries LNA that is scored). A complex measurement (`complex_fraction`, `complex_dg`, `complex_occupancy`) draws one at the measurement, which it names, with every strand of the complex that carries one (a strand removed by `without:` left out), LNA included: `` `complex_fraction` of `amplifier` (measure `amp_made`) scores every strand as unmodified DNA, but `primary` carries `nucleotide("LNA")` and `secondary` carries `nucleotide("LNA")` `` (D144). `uprobe-upl conditions` prints one, without a span, for a protocol that reads an oligo with LNA: its sweep has no LNA terms. Span: the sequence; for a complex the measurement | `duplex_dg` measures `arm` as unmodified DNA, but `probe` carries `nucleotide("LNA")` in `arm`, which changes the stability of a duplex: no nearest-neighbour parameters exist for LNA opposite RNA ... | measure a part the modification does not touch, read the value as that of the unmodified oligo, or for LNA measure against a `dna` or `cdna` target |
| `W0031` | an oligo declared `per target` that reads no table column, or `per row of T` that reads no column of `T`: every instance is the same sequence (check 55). Span: the `per` clause | oligo `uni` is declared `per row of amp` but reads no column of `amp`: every instance is the same sequence; declare it `per design` | `per design` |
| `W0032` | `uprobe-upl audit` or `conditions` with a protocol that declares design-level oligos: they are not built, measured or checked there (`upl.md` 21.6). No span (a line of the command) | `audit` does not build or check the design-level oligos of the protocol (anchor, readout_probe): it works on the probes of the candidates |  |
| `W0033` | an emitted or design-level oligo without a `modify` concatenates (`+`, directly or through a part; not `rc`, a slice or a conditional) an oligo that has one: a `modify` belongs to the oligo it names (`upl.md` 7.1) and the copy is written unmodified. Not reported when the oligo has a `modify` of its own. Span: the operand | `probe` concatenates the oligo `target_primer`, which has a `modify`, and has none itself: a `modify` belongs to the oligo it names, so `probe` is written without the modifications of `target_primer` | a `modify` of its own that states what it carries |
| `W0034` | a `cross_dg` / `cross_bound` measurement on a level that has a single instance: one target, one row, one element, or `per design` (`upl.md` 21.9, check 67). There is no other instance, the value is undefined and a `require` on it fails (`E0568`). Span: the function name | `lone_cross` is measured on oligos built once per element of `one.s`, and that level has a single instance: there is no other instance, the value is undefined and a `require` on it fails | measure a set of at least two; one pair is `dimer_dg(a, with: b)` |
| `W0035` | every `complex_fraction` / `complex_dg` / `complex_occupancy` measurement (`upl.md` 23, D132): the model is uncalibrated. The text is that of the evaluation the measurement gets (D137, D144): declared assembly states with the supplied junction energy, or identical independent sites, which have no junction term and no `without:`. A complex value and `bound_fraction` of one of its helices are different quantities and can differ by orders of magnitude in one run (`thermo.md` 16.4). Span: the function name | `complex_fraction` of `twj` is computed from the declared helices alone, with the junction energy you supplied (0 kcal/mol): every helix is taken as fully formed or absent, nothing else may pair, and the model is not calibrated against any measured complex. Use the value to rank candidates and to compare `without:` against the whole, not as a yield. It is not comparable with `bound_fraction` of a single helix: the hairpin of each whole strand it recruits, an initiation per strand and the junction term enter here. Evaluated as identical sites (`upl.md` 23.5): `complex_fraction` of `amplifier` is computed from the one declared helix alone, as 4 independent sites: the helix is taken as fully formed or absent on each site, no junction energy enters, ... It is not comparable with `bound_fraction` of the paired part alone: the hairpin of the whole binding strand enters here, and both strands are finite | none: it is a statement about the value (`thermo.md` 16) |
| `W0036` | a `complex` that no measurement reads (check 72). Span: its name | complex `twj` is read by no measurement ... | measure it, or remove it |
| `W0037` | printed by `uprobe-upl conditions` for a protocol with complex measurements: they are not swept (`upl.md` 23.3) | `conditions` does not sweep the complex measurements of the protocol (closed, leak): it varies the conditions of the two-strand quantities ... and recommends from those alone; a complex is evaluated by `uprobe-upl run` and `audit` at the conditions its measurement names | none |
| `W0038` | every complex measurement evaluated as identical sites (`upl.md` 23.5, D141), besides `W0035`. Span: the function name | `complex_fraction` of `amplifier` is the equilibrium of 4 identical independent sites with both strands at their stated totals. Each `then:` step is the equilibrium at the totals divided by `dilution:`, and the value is the lowest of the steps: with the free strand washed away the equilibrium is the complex fallen apart, and whether it survives a wash is a matter of how slowly it does, which is not modelled. Kinetic stability (rates, lifetimes), modified nucleotides (a strand is scored as DNA) and a strand that bridges two sites or two carriers are not modelled | none: it is a statement about the value (`thermo.md` 17) |
| `W0039` | printed by `uprobe-upl conditions` for a protocol whose `conditions` carry `strands:`: it is ignored (`upl.md` 23.3) | `conditions` ignores `strands:` of the conditions assembly: a concentration per strand is read only by the complex measurements, which are not swept; the sweep and its recommendation use `probe` | none |
| `W0040` | a measurement that would score LNA (`duplex_dg`, `bound_fraction` on a DNA or cDNA target, `dimer_dg`, `cross_dg`, `cross_bound`) reads a sequence whose LNA positions cannot be determined (`upl.md` 7.2, D147): a part that several oligos concatenate, or one oligo several times, with different LNA (an oligo without a `modify` counts, with none); positions that count from before the part over an operand of variable length; `reverse(...)` or another function of a sequence with LNA. The measurement is scored as unmodified DNA; the plan marks it `lna_as_dna: "not_placed"`. Span: the sequence | `duplex_dg` measures `arm` as unmodified DNA: `arm` is a piece of `probe` and `helper` and does not carry the same LNA in each, so its LNA positions are not determined ... | measure the oligo that is meant or a slice of it (`probe[1 .. 20]`); state positions with `of:` the part |
| `W0045` | a reduction `min(E)` / `max(E)` without `otherwise:` over a `T[]` column in which a row has no element (`upl.md` 22.6, check 79): the value is undefined for the targets that bind the row and fails every comparison. Span: the column in the expression | row `UAP1` of `base_panel` has no element in `at`: `min(abs(lig_pos - base_panel.at))` is undefined for the targets that bind it, and an undefined value fails every comparison, so a `require` on it removes all their candidates. Say what the value is without an element: `min(abs(lig_pos - base_panel.at), otherwise: ...)` | add `otherwise:` |

`W0001` is not reported for a numeric measurement when `summary` or its `columns:` is left
out: the default `columns` lists it. A `conditions` declaration that no measurement names is
not reported: it documents the experiment and is carried into the plan.

### Plan (`upl-plan`, `uprobe-upl plan`, `W0100`-`W0199`)

Reported by the optimisation passes of the design plan (`plan.md`), not by `check`: they need
the per-target static lengths that only the plan has. They are warnings: the plan is valid and
`uprobe-upl plan` exits with 0. In `plan --json` they are the array `diagnostics`.

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `W0101` | requirement that always holds | `n <= 30 nt` holds for every candidate (static lengths); the requirement is not evaluated |  |
| `W0102` | requirement that no candidate can pass | no candidate can pass `n >= 30 nt` (static lengths); the design will be empty |  |
| `W0103` | `on_error: drop` on an index-dependent measurement | `dimer` is measured after numbering with `on_error: drop`: a dropped unit leaves a gap in `index` |  |
| `W0104` | a level of `relax` changes the shape of the optimised plan | a level of `relax` changes the shape of the optimised plan (a relaxed requirement is always true): the plan is not optimised |  |

`W0101` and `W0102` are decided per target from the exact static length of the measured
sequence (pass `fold`): a requirement is reported only when the verdict is the same for every
target. `W0103` has no span (it concerns the plan as a whole).

### Binding to a reference (`upl-exec::bind`, `uprobe-upl run`, `E0600`-`E0699`, `W0600`-`W0699`)

Reported after planning and before any window is enumerated. `E0600`-`E0602` mean the
reference itself is not available: nothing runs and nothing is written (exit 1).
`E0603`-`E0609` stop a run that has started: `summary.json` is written with status `error`
(and nothing else: no table and no lock file, and those of an earlier run in the directory
are removed; the line `wrote .../summary.json` says that the run failed, `upl.md` D142)
and `stopped_at` `validate_targets` (`E0603`-`E0605`, `E0607`-`E0609`: targets and the `transcripts` option
are checked before anything is extracted, as U-Probe does since #58) or
`extract_target_regions` (`E0606`, a read error), the U-Probe step names, exit 1. `E0605` is a
protocol error: `--continue-invalid` does not skip it, nor `E0613` and `E0614` (junction
measurements, `upl.md` 9.2), which stop at `validate_targets` too, as `E0620` and `E0621`
do when the transcript is one of `absent_from:`. `E0620`-`E0622` (the subjects of a
`subject_*` measurement, `upl.md` 9.1) stop at `resolve_subjects` and are not skipped
either; `E0609` stops there too when it is about a subject, and at `validate_targets`, not
skipped, when it is about an id of `transcripts: [ids]`. With `--continue-invalid`, `E0603`, `E0604`, `E0607`, `E0608` and `E0609` on targets become the warning `W0601`, the
targets are skipped and listed in `inputs.invalid_targets` and the warning `invalid_targets`.

| Code | Meaning | Example message | Primary span |
|---|---|---|---|
| `E0600` | no reference registry was found, or it cannot be read. The registry is `--genomes FILE`, else `$UPL_GENOMES`, else `./genomes.yaml`, else the user's `$XDG_CONFIG_HOME/uprobe/genomes.yaml` (`~/.config/uprobe/genomes.yaml`) (`yaml.md` 4); the message lists the places searched. Not reported for an inline reference | `reference hg38` needs the reference registry, and none was found (searched: --genomes FILE (not given), $UPL_GENOMES (not set), ./genomes.yaml (not found), /home/me/.config/uprobe/genomes.yaml (not found)). Pass `--genomes FILE` (...), set UPL_GENOMES, or register the genome with `uprobe-upl genome fetch` or `genome add`; or name its files in the protocol: `reference hg38(fasta: "genome.fa", gtf: "genes.gtf")` (YAML: without the last clause) | the `reference` declaration (YAML: the `genome` key); without one, the first target that needs the reference |
| `E0601` | the reference is not in the registry, or its entry (or the inline reference) lacks `fasta` / `gtf` | reference `hg19` is not in the registry genomes.yaml (it has: hg38, mm39) | the `reference` declaration (YAML: `genome`) |
| `E0602` | a reference file is missing, unreadable or malformed; a gzip FASTA, or a bgzip FASTA without fresh `.fai` and `.gzi` indexes (those of `samtools faidx`), is rejected | genome.fa.gz: a bgzip-compressed FASTA needs its indexes `.fai` and `.gzi`, and genome.fa.gz.gzi does not exist; run `samtools faidx genome.fa.gz` | the `reference` declaration (YAML: `genome`); the target when a target's sequence cannot be read |
| `E0603` | a `gene` target is not a gene name of the annotation; close names are suggested (a case-only difference first, then edit distance up to a third of the length) | gene `Gapdh` is not in the annotation of reference `hg38` (targets are matched against the GTF `gene_name`, case-sensitively); did you mean `GAPDH`? | the target |
| `E0604` | a `region` names a sequence the FASTA does not have, or starts or ends past it (never clipped); a gene lies on a sequence the FASTA does not have, or its features end past it | region `chr1:90001-120000` ends at 120000, after the end of `chr1` (100000 bases) | the target |
| `E0605` | `transcripts:` does not fit: no transcript with the tag, a listed id that is unknown, ambiguous without its version or of a gene that is not a target, a target without a listed transcript | no transcript of `LNC1` is tagged `Ensembl_canonical` in the annotation; list its transcript ids or use `transcripts: all` | the target, when one is concerned; else the site declaration (`transcripts:` is written there) |
| `E0606` | the `mask` file is missing or malformed | the mask cannot be read: mask.bed: line 3: expected a BED line `chrom start end` | the site declaration (`mask:` is written there) |
| `E0607` | the id of a `transcript` target is not a `transcript_id` of the annotation (as written, or without its `.N` version), fits several versions, or is annotated under several gene names; the transcripts of the stated gene are listed | transcript `ENST00000356143` (target `RAC1_incl`) is not in the annotation of reference `hg38` (matched against the GTF `transcript_id`, as written or without its `.N` version); gene `RAC1` has: ENST00000348035.9, ENST00000356142.4 | the target |
| `E0608` | the transcript of a `transcript` target belongs to another gene than `of GENE` states | transcript `ENST00000229239.10` (target `RAC1_incl`) belongs to gene `GAPDH` in the annotation of reference `hg38`, not to `RAC1` as the target states: correct the id or write `of GAPDH` | the target |
| `E0609` | a transcript id is written with a version (`.N`) that the annotation does not have for it: it has the transcript in another version, or gives no version for it (the version of the annotation is the `.N` of its `transcript_id`, else its `transcript_version`; `upl.md` 5.1, D93). For a `transcript` target, an id of `transcripts: [ids]`, and a `transcript("ID", of: GENE)` subject. Never matched silently: another version may have other exons | transcript `ENST00000356142.3` (target `RAC1_incl`) is written with version 3, which the annotation does not have: it has `ENST00000356142` in version 4 (`transcript_version`); write "ENST00000356142.4" once the transcript of that version is known to be the one meant (its exons may differ), or "ENST00000356142" to take the version the annotation has | the target; the site declaration for `transcripts:`; the measurement for a subject |
| `E0613` | a junction measurement (`upl.md` 9.2) and a `gene` target that is not tiled over exactly one transcript: `canonical` or `mane` found several tagged transcripts, or the gene has no transcript ids. Stops at `validate_targets`; not skipped by `--continue-invalid` | `d` needs one transcript per target, and for gene `ISO1` `transcripts: canonical` chose 2 of its transcripts (ISO1-201, ISO1-202) | the target |
| `E0614` | a junction measurement and an annotation in which no transcript has an intron: a reference registered from a transcriptome FASTA (`genome add --transcriptome`), where every record is a single-exon transcript on a sequence of its own. Stops at `validate_targets` | `across` needs exon-exon junctions, and the annotation of reference `tx` has none: every one of its 3 transcripts is a single exon | the measurement |
| `E0620` | a `transcript("ID", of: GENE)` subject is not a `transcript_id` of the annotation (as written, or without its `.N` version), fits several versions, or is annotated under several gene names. Stops at `resolve_subjects` | `leak`: transcript `ISO1-209` is not in the annotation | the measurement |
| `E0621` | the transcript of a `transcript(...)` subject belongs to another gene than `of:` states | `leak`: transcript `PARA1-201` belongs to gene `PARA1` in the annotation, not to `ISO1` as the subject states | the measurement |
| `E0622` | a subject has no readable sequence: it names an invalid target, its transcripts cannot be read, or the reference has no annotation | `leak`: the subject `target(B)` is an invalid target: its sequence cannot be read | the measurement |
| `W0600` | unknown keys of the registry entry (`colour`, ...). `fasta`, `gtf`, `index_dir` and `indexes` are read; `align_index` and `jellyfish` are accepted without a note and have no effect (a run uses the indexes that exist, `reference build` builds them), and so are `description`, `species`, `out` and `source`, which `genome fetch` records | reference `hg38`: the registry key(s) `colour` are not read (read: `fasta`, `gtf`, `index_dir`, `indexes`; ...) | the `reference` declaration (YAML: `genome`) |
| `W0601` | an invalid target was skipped (`--continue-invalid`) | | the target |
| `W0602` | `transcripts: mane` used the `Ensembl_canonical` transcript of a gene without `MANE_Select` | | the target |
| `W0606` | a junction measurement and a target without a junction that counts: its transcript has one exon, or every junction of it is also a junction of a transcript `absent_from` names. `junction_distance` and `nearest_junction` are undefined for the target (a `require` on one removes all its candidates), `junction_overhang` is 0 nt. One warning per target and `absent_from` setting. With `sibling_transcripts()` this is the usual result for a canonical transcript, whose junctions other annotated transcripts of the gene share; the message says how many transcripts were compared | target `long`: each of the 2 junction(s) of transcript `ISO1-201` is also a junction of one of the 2 transcript(s) `absent_from` names (every other transcript annotated for `ISO1`), so none is specific to it; this is usual for a canonical transcript: to tell particular isoforms apart, name them (`sibling_targets()` or `transcript("ID", of: ISO1)`); `junction_distance` is undefined for it (a `require` on it removes every candidate of the target) and `junction_overhang` is 0 nt (`absent_from: sibling_transcripts()`) | the target |
| `W0607` | a junction measurement, and a target whose transcript has a gap between two exons shorter than the minimum intron length (`min_intron` of the `reference` declaration, default 20 nt; `upl.md` 9.2): the gap is not a junction, the windows across it are cut as before. One warning per run, listing every such target with its gaps (position on the target, genome coordinates, length); none when no target has such a gap. The gaps are also in the lock (`reference.excluded_gaps`) | gaps between exons shorter than `min_intron` (20 nt, the default) are not counted as junctions: target `OAZ3`: after base 260 (1:151767223\|151767225(+), 1 nt); ... | the first such target |
| `W0603` | the annotation gives the name of a gene target to several genes or loci, which are extracted together as one target; also `duplicate_gene_names` in `summary.json`, with the loci | | the target |

### Execution (`upl-exec`, `uprobe-upl run`, `E0740`-`E0799`, `W0740`-`W0799`)

`E0740`-`E0743` are reported before any work, one per plan node that cannot be executed; the
message starts with the node (`node 6, measurement ...`) and says what is missing. Plugin
binding errors (`E0720`-`E0723`) are reported at the same point. `E0744`-`E0747` stop a run
that has started: `summary.json` is written with status `error` and the exit code is 1. The
`W` codes are warnings: printed as `warning[CODE]` on standard error and listed under `notes`
in `summary.json`. There is no separate note level for a coded diagnostic of a run; a line
that starts with `note:` carries no code.

Every diagnostic of this section points at the declaration it concerns, never at the start
of the file: `E0741`, `E0743`, `E0750`-`E0755`, `W0750`-`W0752`, `W0756` at the measurement
(`measure NAME = ...`) or the select step that needs the program, the index or the
reference (`E0751` without a registry: the first alignment measurement); `E0742` at the
select step; `E0744`-`E0746`, `E0753`, `W0740` and `W0741` at the declaration of the
schedule step that was running (the site for `extract`, the `oligo`/`part` for a build, the
`measure`, the first `require` of a filter, the select step). A diagnostic that concerns no
declaration has no span: `E0747` (an output file cannot be written), numbering and `emit`
failures, the plugin registry or cache (`E0723`, `W0770`, `W0771`). It is rendered with the
file only (`--> FILE`, no line, no source excerpt), and in JSON with `"span": null`. For a
YAML protocol the spans map to the YAML key the declaration was translated from (next
section): `E0751` is at `attributes.<name>`.

| Code | Meaning | Example message | Fix |
|---|---|---|---|
| `E0740` | reserved (until the reference readers existed: a source other than `literal()`); no longer reported | | |
| `E0741` | measurement not executable: an alignment measurement in a protocol without a reference (`fold` runs through RNAfold; a missing program is `E0750`) | node 2, measurement `f` (`fold`): not executable yet (missing: an RNA folding back end (ViennaRNA)); a registered plugin can provide it as an external measurement | declare it in a registered plugin |
| `E0742` | select step not executable: a built-in step without an implementation (none in this version: `cross_hybridization` runs through blastn, `isoform_coverage` on the bound annotation) | node 9, select step `isoform_coverage`: not executable yet on gene targets (missing: the evaluation of which isoforms each final unit binds) | |
| `E0743` | external function needs the bound reference | | |
| `E0744` | a build, measurement or filter failed while running | | |
| `E0750` | a program of an alignment back end is not installed (looked up in `UPL_TOOLS_DIR`, then `PATH`) | measurement `genes`: `bowtie` is needed by `mapped_genes(method: end_to_end)` and was not found ... | install it (`conda install -c bioconda bowtie`) or set `UPL_TOOLS_DIR` |
| `E0751` | an index of the reference is not built (UPL mode without `--build-missing`; the `uprobe` profile builds it), or an alignment measurement has no reference / no `--genomes` | measurement `genes`: no bowtie index at .../bowtie_transcript/offt ... | `uprobe-upl reference build NAME --genomes FILE --index bowtie` |
| `E0752` | an index carries a record (`<index>.upl.json`) of other FASTA / GTF files than the bound ones | | delete the index and build it again |
| `E0753` | a back-end program failed while running (exit status and the end of its standard error are given) | | |
| `E0754` | the expression table of a `sample` cannot be used (missing or unreadable file or column, value column not numeric, no gene of the annotation listed); a table whose name ends in `.gz` is read through gzip | | |
| `E0755` | a transcriptome index without a record of what it was built from (`<index>.upl.json`: under `indexes:` by hand, built by 0.7.0 or by hand; Bowtie, Bowtie 2 or native) has records that do not name a gene of the annotation: not `<gene_id>_<transcript_id>` as in `transcript.fa` (an index of a plain transcriptome FASTA). `mapped_genes` reads the gene of each hit from the record name, so every transcript would count as a gene. Checked with `bowtie-inspect -n` / `bowtie2-inspect -n` (the native index from its header), as `genome add --existing-index` does; the result is kept in `<index>.upl.names.json`, keyed by the sizes and times of the index files and the annotation's identity, so the check runs once per index. An index with a record (built by `reference build`) is not checked | measurement `genes`: 27 of 27 records of the bowtie index /data/tx/plain are not named <gene_id>_<transcript_id> after the annotation /data/hg/genes.gtf (e.g. ENST00000456328.2, ...). mapped_genes reads the gene of each hit from its record name, so every transcript would count as a gene of its own ...; Remove `bowtie_transcript` from `indexes:` of the registry entry and build it from the transcript.fa of the reference: `uprobe-upl reference build hg --genomes genomes.yaml --index bowtie`; for a transcriptome without a genome, register it with `uprobe-upl genome add NAME --transcriptome FASTA --records TABLE`, which writes that file | remove the index from `indexes:` and `reference build`, or `genome add --transcriptome ... --records ...` |
| `W0750` | an index without a record of what it was built from (built by 0.7.0 or by hand) is older than the reference files; it is used as it is | | |
| `W0752` | the record names of a transcriptome index without a record could not be checked (`E0755`): `bowtie-inspect` / `bowtie2-inspect` is not installed or failed; the index is used as it is | | install the inspect program next to the aligner |
| `W0756` | `exempt: copies(...)` of a `mapped_genes` exempts no gene for a target whose candidates hit other genes: one line per measurement on standard error (like `W0750`, not in `summary.json`, whose `off_targets.attributes` hold the shares) naming up to five such targets, each with the number of other genes hit, the largest share below `shared:` with its gene, and the number of genes that hold the share but stay counted (protein-coding, or without a biotype in the annotation). The share is taken over the distinct k-mers of all windows of the target, so a processed pseudogene that copies only the coding sequence of an mRNA with long UTRs stays below 0.5 | `site_genes`: `exempt: copies(kmer: 30 nt, shared: 0.5)` exempts no gene for RAC1 (10 other gene(s) hit: the largest share below it is 0.197 (RAC1P2)) | lower `shared:`, tile the copied part (`cds()`), or accept the count; an annotation without `gene_type` / `gene_biotype` exempts nothing |
| `W0751` | `--backend native` or `auto` and a `cross_hybridization` step with `search: seeded` (the default): it runs on blastn, whose seeded search the identity and length minima are calibrated to (`cross-hybridization.md` 5). (Until native-local it was given for Bowtie 2 local alignment under `--backend native`; that search now has an in-process back end, `native-local.md`.) | `cross_hybridization` runs on blastn although `--backend native` was asked: its identity and length minima are calibrated to the alignments blastn's seeded search reports, and the in-process `search: exhaustive` finds more conflicts | none needed; `search: exhaustive` runs in process with different results; `--backend external` does not warn |
| `E0745` | a plugin failed while running (transport, a wrong result, or an item error under `on_error: fail`) | measure `skew`: no G or C in sequence | |
| `E0746` | a select step failed while running (also: an external step returned unknown or repeated ids) | | |
| `E0747` | the output could not be written | | |
| `W0740` | `isoform_coverage` has nothing to evaluate on literal targets; every candidate passes | | |
| `W0741` | candidates dropped by `on_error: drop`, with the count and the first error | | |
| `E0760` | `run --locked`: the lock file is missing, unreadable, not a lock file, or of an unknown `lock_version` (exit 1; exit 2 from `lock diff` / `lock verify`) | --locked: there is no lock file out/p.lock.json (a run without --locked writes it; --lock FILE names another one) | run once without `--locked`, or `--lock FILE` |
| `E0761` | `run --locked`, `lock diff`: an input differs from the lock (protocol file hash, imports, compiler, plan, reference, plugins, back ends, output profile); one line per difference, nothing is run | lock: reference.fasta.sha256: locked "5f0c...", current "91ab..." | restore the input, or run without `--locked` to write a new lock |
| `E0762` | the probe table differs from the `output` record of the lock (`run --locked` after the run: no file is written; `lock verify`; `lock diff`) | lock: output.sha256: locked "0c1d...", current "77aa..." | look for an impure plugin or another platform (`lock.md` 3) |
| `E0763` | `lock verify`: the lock has no `output` record (lock version 1), or the recorded table cannot be read | out/p.lock.json has no `output` record (lock version 1; ...): nothing to verify | |
| `W0760` | a recorded value that does not decide the result differs: platform, lock version, registry and file paths, file names | lock: platform.arch: locked "x86_64", current "aarch64" | |
| `W0762` | `lock diff` only: a search was answered by the equivalent back end (Bowtie 1 / Jellyfish against the in-process index, `native-index.md`; RNAfold against the in-process folder, `native-fold.md`) and both locks record the same table: same result expected; a note, not counted for the exit code. With differing output checksums the same lines are `E0761` | note[W0762]: lock: backends[kmer/15: k].program: locked "jellyfish", current "upl-index" (equivalent back end, equal output checksums: same result expected) | |
| `W0761` | `source`, `output` or `platform` is not recorded on one side (lock version 1) and cannot be compared | lock: source: locked not recorded, current {...} | |
| `E0770` | `cache stats` / `cache clear`: the cache directory cannot be determined or emptied | cannot find the user cache directory; set UPL_CACHE_DIR or give --cache-dir | set `UPL_CACHE_DIR` or give `--cache-dir` |
| `W0770` | the plugin result cache cannot be created or written; the run continues without it (standard error only, not in `summary.json`) | the plugin result cache `/x/plugins` cannot be created or written (Not a directory (os error 20)); this run does not use the cache | give a writable `--cache-dir`, or `--no-cache` |
| `W0771` | plugin results could not be written to the cache; nothing more is written in this run | results of `demo.toy_tm` could not be written to the plugin result cache ... | free space, or `uprobe-upl cache clear` |

### Probe audit (`upl-exec::audit`, `uprobe-upl audit`, `E0820`-`E0839`, `W0820`-`W0839`)

Findings about given probes, not about the protocol (`audit.md`): each names the probes it
concerns, and a finding of a requirement or select step points at that declaration. The level
of a finding is the level of its check (`audit.md` 3 and 4): with the default checks some
requirement and select-step findings are warnings (`W0822`, `W0823`) or notes. They are in the
audit report, not on standard error; the exit code of `audit` counts the errors (`audit.md` 6).

| Code | Meaning | Example |
|---|---|---|
| `E0820` | the probe pairs with none of the targets searched, in either orientation | binds none of the targets searched (PARA1): no stretch of 15 nt or more pairs with them, in either orientation |
| `E0821` | the probe pairs in the orientation opposite to the protocol's | the probe is the sense sequence of PARA1 at 26-45, not its reverse complement: it cannot hybridise to the RNA |
| `E0822` | a requirement fails | `target_gc` = 0.4: 0.02 below the bound (`require target_gc in 0.42 .. 0.60`) |
| `E0823` | a select step finds a conflict | `good` (1-20) and `overlap` (11-30) on PARA1 overlap by 10 nt; the protocol keeps windows at least 3 nt apart |
| `E0824` | the probe pairs with another target of the protocol than the one stated | does not bind REP1; it binds PARA1 (protocol target) |
| `E0825` | the stated target is not in the reference or not a target of the protocol | `NOPE` is not in the reference |
| `E0826` | empty sequence, or a letter that is not a nucleotide code | letter `X` at position 7 is not a nucleotide |
| `W0820` | mismatches between binding region and target | 1 mismatch(es) to PARA1 at position(s) 13 of the probe (site 49-68) |
| `W0821` | the oligo differs from the protocol's construction outside the binding region | differs from `probe` as the protocol builds it at 2 position(s) outside the binding region: 3, 4 |
| `W0822`, `W0823` | `E0822`, `E0823` of a check of level warning | |
| `W0824` | a target has more or fewer probes than a `take_*` step selects (note) | PARA1 has 9 probes; the protocol asks for 12 (`take_evenly`) |
| `W0825` | two probes have the same sequence | 2 probes have the same sequence: a, b |
| `W0826` | a measurement could not be computed for a probe | not measured: no layout of the protocol's site parts has 65 nt |
| `W0827` | `relax` levels are not evaluated | |
| `W0828` | the binding site occurs several times on the target (note) | its binding site occurs 14 more time(s) on STR1 ...; measured at 106 |

## Diagnostics on a YAML protocol

`check`, `explain`, `plan` and `run` read YAML through the front end (`yaml.md` 2). Every
diagnostic of this file then appears at the YAML file: `severity[CODE]: <YAML key path>:
message`, then `--> FILE:LINE:COLUMN` of that key with the source line. The codes are the same.
The translation's errors and warnings (`M....`, next section) are errors and warnings of the
YAML file; its notes are shown with `--notes`. A checker error on the translation, which
`migrate` reports as `M0099`, is shown under the checker's own code. In the `uprobe` profile
`W0001` is not reported (0.7.0 writes every attribute) and `M0026` is not reported for a
literal target whose letter case the profile keeps. In JSON each diagnostic has `path` and a
`span` of line and column in the YAML. Run-time diagnostics follow the same rule: one about a
measurement is at its attribute key (`E0751`: `attributes.<name>`), one about the reference
at `genome`; one without a declaration (see "Execution") has an empty `path`, no line and
`"span": null`.

## Migration (`upl-migrate`, `uprobe-upl migrate`)

`uprobe-upl migrate PROTOCOL.yaml` translates a U-Probe 0.7.0 protocol into UPL
(`yaml-mapping.md`). Its diagnostics are not located in a UPL file: each carries the YAML path
(`post_process.filters.tm1`) and the 1-based YAML line (0 when the construct is absent from the
file, as for a generated block). They have three severities:

- **note**: the UPL means what 0.7.0 does with the YAML; something was written out, renamed or
  dropped without effect on the design. A migration with notes only is `exact`.
- **warning**: the construct was not translated exactly; the UPL is valid but needs review
  (often next to a `// TODO(migrate): ...` comment). The migration is not `exact`.
- **error**: the protocol was not translated; no UPL is written and the exit code is 1.

`--json` prints `{"output": "...", "diagnostics": [{"code", "severity", "path", "line",
"message"}], "exact": true|false}`. "Row" is the row of `yaml-mapping.md`, section 2 ("0.7.0
behaviours that UPL does not reproduce") that the code covers.

| Code | Severity | Meaning | Row |
|---|---|---|---|
| `M0001` | error | the YAML cannot be read (syntax error, with its line) | |
| `M0002` | error | the protocol is invalid in 0.7.0 as well: a required section is missing, a value has the wrong type, an expression is rejected, a name is unknown. Also a note for a duplicate target and a warning for a target entry 0.7.0 ignores | |
| `M0003` | warning | unknown top-level key, step, attribute option, part key or summary key: 0.7.0 ignores it, the translation drops it | 2 |
| `M0004` | note | `attributes`, `post_process` or `summary` is missing or empty: the block 0.7.0 generates from the probe structure, the source kind and the hybridization block is written out (measurements, requirements, `order`, `summary(columns:, report:)`) | 3, 32 |
| `M0005` | warning | a 0.7.0 default depends on the environment and could not be resolved: the aligner of the generated `target_mapped_genes` (genome entry and installed tools; resolved by `--genomes` when the entry has no `bowtie` index), the id and value columns of a `gene_expression` table (read off the file). A marked choice or placeholder is written with a `TODO(migrate)` comment | 3, 20 |
| `M0006` | note | a measurement reads a hybridization field the protocol does not set: the 0.7.0 legacy value is written into the `conditions` (`sodium: 50 mM`, `dntp: 0.6 mM`, `probe: 50 nM`, `temperature: 37 C`) | 4, 18 |
| `M0007` | note | an attribute `hybridization:` override, merged over the protocol block, is written as a second `conditions` holding the fields its measurements read | 5 |
| `M0008` | note | a step that 0.7.0 does not run is dropped: an empty stub, blank options, `enabled: false`, `avoid_otp` without a `mapped_sites` attribute, an entry for a name that is not a target | 6 |
| `M0009` | note | `avoid_otp` in an RNA protocol is dropped, as 0.7.0 drops it | 7 |
| `M0010` | note | the YAML lists the steps in another order than the fixed 0.7.0 order, or `off_target_pool` (or the extension `offtarget_pool`) is ranked by `sorts`: `select` lists the steps in the order 0.7.0 runs them, with the sort keys as `rank:` of `pool_limit` (`offtarget_pool`) | 8, 9 |
| `M0011` | warning | a sort key or summary attribute names a column that does not exist: U-Probe skips it silently, the other sort keys keep their own direction; it is left out. Also a filter comparison on `target_start` / `target_end` when every target is a literal sequence, which U-Probe leaves out with a warning. A filter on any other column that does not exist stops U-Probe: `M0002` | 1, 10 |
| `M0012` | error | an expression fails at run time in 0.7.0, which then builds an empty probe: a missing `encoding` key or row, a list index out of range, a remainder by zero | 11 |
| `M0013` | note / error | an `encoding` value that a typed table cannot hold (a label, a mapping, values of different types or list lengths, a key that some target lacks): dropped with a note when no expression reads it, an error when one does | 12 |
| `M0014` | warning | a filter, sort key or `cross_hybridization` sequence depends on `probe_index`: 0.7.0 reads it under extraction-order numbering, UPL cannot read it before selection; it is left out. YAML input with the `uprobe` profile: a filter, sequence filter or sort key is kept and applied to provisional values as in 0.7.0, and the warning says so (`yaml.md` 5); only a `cross_hybridization` sequence is still left out | 13 |
| `M0015` | note | `source: exon` is written `cds` (the same windows in 0.7.0) | 14 |
| `M0016` | note | an option that 0.7.0 ignores for this source is dropped (`transcripts` with `source: genome`, `masked` with gene targets, the source of a protocol whose targets are all literal sequences) | 15 |
| `M0017` | note | `gene_expression` applies to every `mapped_genes` implicitly; `expression: SAMPLE` is written on each (and on each `offtarget_load` and `specificity` of the transcriptome). Also: an `offtarget_load` with `scope: genome` gets no `expression:` | 16 |
| `M0018` | note | the automatic `tm_diff` column: declared as `spread(...)` when the protocol reads it, otherwise not written (UPL adds no column unasked) | 17 |
| `M0019` | note | `rna_dna_dg37` on the sense target with `sequence: probe` is kept as 0.7.0 computes it (the other strand's value) | 19 |
| `M0020` | note | back-end and run settings are dropped: `threads`, `size` (and `locus_only` on an attribute other than `kmer_count`, where 0.7.0 ignores it; on `kmer_count` it becomes `scope: locus`); `aligner` survives only as the search method | 20 |
| `M0021` | warning | `homogeneity` without `random_seed` (a different set on each 0.7.0 run): `seed: 0` is written with a `TODO(migrate)` comment | 21 |
| `M0022` | note | `exclude_patterns` rewritten as a base pattern; the pattern `N` becomes `require m` on `matches(s, "^N{1,}$")`, which also rejects other ambiguity codes | 31 |
| `M0023` | warning | a regular expression without a base pattern (back-reference, lookaround, lazy quantifier, anchor inside a group, a literal ambiguity code): left out of the requirement | 31 |
| `M0024` | error | a Python index or slice without a UPL form: a step other than `[::-1]`, a bound that is not a constant, a slice of a list, an always-empty slice. A bound that exceeds the static length (clipped by Python) is caught as `M0099` | 22 |
| `M0025` | error | an expression without a UPL form: `%` with a modulus other than the list length or outside a list index, a list index that grows with `probe_index`, `target` used as a string, arithmetic on table numbers | 23 |
| `M0026` | warning / error | sequence text: lower case, `U` or surrounding spaces are converted to upper-case DNA (warning, 0.7.0 keeps them in the output); synthesis notation or other characters in a template or literal are an error | 24 |
| `M0027` | warning | the legacy `blocks` attribute is dropped | 25 |
| `M0028` | note | declared `parts.<p>.length` values are dropped: lengths are derived | 26 |
| `M0029` | warning | a filter comparison that can never hold (`==` a non-integer on a count); it is left out. Thresholds with exponents translate as numbers; text around `column operator number` (`or`, units) stops U-Probe and is `M0002` | 27 |
| `M0030` | note / warning | a `summary` option without a UPL form: per-attribute `stats` that differ (warning, the union is written), `group_by_target`, `visualizations`, an unknown `report_name` (warning), `post_process.summary` | 28 |
| `M0031` | note | output columns are renamed (`probe.part` -> `probe_part`, `<attr>_num` -> `attr`, `<attr>` -> `attr.sites`) | 29 |
| `M0032` | warning / note | invalid `barcode_generation` is dropped (warning); the HTTP task API keys `species`, `probe_type`, `probe_name`, `probetype` are dropped (note) | 30 |
| `M0033` | note | a name was changed to a UPL identifier (not a keyword, unique in the flat protocol namespace) | |
| `M0034` | warning / error | **not expressible**: a 0.7.0 feature that UPL cannot state and `yaml-mapping.md` does not list (see `migrate-corpus.md`) | |
| `M0035` | note | a `meta` entry is kept only as a header comment: a parameter source that matches no single value, or free-form entries (`hybridization`, `tm_window`, `limitations`, `replace`, any other key), which are written in the `meta` comment block and read by no design step | |
| `M0036` | note | legacy `overlap` written as `step: (length - overlap) nt` | |
| `M0037` | note | `genome` is not carried: every target is a literal sequence and no measurement or step reads the reference, so the UPL needs no `reference` (0.7.0 requires the key even then) | |
| `M0038` | note | targets reordered: gene and region targets are written before the literal sequences, the order 0.7.0 extracts them in whatever the order of `targets` | |
| `M0039` | warning | `mask` without `masked: drop` is not read by 0.7.0 and is dropped (UPL: `E0505`) | |
| `M0040` | note | `migrate --codebook`: the per-target `readouts` lists were written as a written codebook (`encoding.md` 4.5, 11), or why not (lists of different lengths, a repeated readout, two targets with the same readouts) | |
| `M0099` | error | the generated UPL does not pass `check`; the checker's message is quoted. This is how limits that need static lengths are caught (a slice beyond the window, a modification position beyond the oligo, a target kind that does not fit the source) | 11, 22 |

Rows 1-32 of `yaml-mapping.md` section 2 are all covered: 1 `M0011`; 2 `M0003`; 3 `M0004`,
`M0005`; 4 `M0006`; 5 `M0007`; 6 `M0008`; 7 `M0009`; 8, 9 `M0010`; 10 `M0011`; 11 `M0012`,
`M0099`; 12 `M0013`; 13 `M0014`; 14 `M0015`; 15 `M0016`; 16 `M0017`; 17 `M0018`; 18 `M0006`;
19 `M0019`; 20 `M0020`, `M0005`; 21 `M0021`; 22 `M0024`, `M0099`; 23 `M0025`; 24 `M0026`;
25 `M0027`; 26 `M0028`; 27 `M0029`; 28 `M0030`; 29 `M0031`; 30 `M0032`; 31 `M0022`, `M0023`;
32 `M0004`.

### Condition sweep (`upl-exec::conditions`, `uprobe-upl conditions`, `E0840`-`E0849`, `W0840`-`W0849`)

About the command line of `uprobe-upl conditions`, not about a protocol: no span. Errors stop
the command (exit 2) and are printed as `error[CODE]: message`; the notes are in the report
(`notes` of the JSON).

| Code | Meaning | Example |
|---|---|---|
| `E0840` | a grid axis does not parse | --temperature: the step of 30:60:0 must be above 0 |
| `E0841` | a grid value outside what the model accepts | `--formamide: formamide 150 % is outside 0 .. 100 %` |
| `E0842` | more than 20,000 grid points | `the grid has 1010101 points (at most 20000)` |
| `E0843` | a criterion outside its range | `--on-fraction: 1.2 is outside (0, 100 %]` |
| `E0844` | `--wash` or `--declared` does not parse | --wash: temperature and sodium are required |
| `E0845` | the expression sample cannot be used | `--sample absent.tsv: neither a sample of the protocol nor a file` |
| `E0846` | the wash sweep lacks its fixed hybridisation, or varies the probe concentration | `the wash sweep takes one probe concentration (the hybridisation's)` |
| `W0840` | no grid point meets the criteria | no recommendation |
| `W0841` | the declared conditions lie outside the grid | `(temperature 25 C)` |
| `W0842` | no off-target reference, or probes without a target | the off-target criterion is not applied |
| `W0843` | the recall is truncated by the seed floor | off-target loads are lower bounds |
| `W0844` | the binding region is the whole given sequence | no binding column and not placed |
| `W0845` | a sequence with letters outside `ACGT` | its values are undefined |
| `W0846` | the feasible range reaches the edge of the grid | widen `--temperature` |
| `W0847` | off-target genes absent from the sample count as not expressed | `3 off-target gene(s) of GAPDH are absent from the sample` |
| `W0848` | a target not expressed in the sample: its off-targets count at equal abundance | ``target `X` is not listed in the sample`` |
| `W0849` | no point is feasible with the copies of a target counted, some would without | `the copies of GAPDH decide: 40 grid point(s) would meet the criteria without them` |

### Encoding (`upl-check::encoding`, `E0850`-`E0869`, `W0850`-`W0869`, `W0610`, `W0611`)

The codebook, imaging and component checks of `encoding.md` 7. The constants are in
`upl_check::encoding::codes`. `W0851` and `W0852` need the expression of the sample of
`assign: balanced(...)` and are reported when the file is read (`upl-front`); `W0853` and
`W0610` and `W0611` after the design, by `uprobe-upl run`.

| Code | Meaning | Example |
|---|---|---|
| `E0850` | words of a written codebook closer than its `distance:`, or of unequal weight. Span: the second word's row | words `a` (110000) and `b` (101000) are at distance 2; the codebook declares distance 4 |
| `E0851` | two slots of the code, or two amplifiers, imaged in one round and channel. Span: the `image` line | bits 3 and 11 are both imaged in round 2, channel `Cy5`: their spots cannot be told apart; map one of them to another round or channel |
| `E0852` | a slot some word uses, or an amplifier a target binds, that the imaging plan does not image | `B2` (bound by `b`) is not in the map of `three`; add `B2: [round, channel]` |
| `E0853` | a slot mapped to a round or channel the plan does not have; `channels:` of a dealt codebook and of the plan differ | bit 5 is mapped to round 3, channel 1, but `plan` has 2 rounds and 2 channels; raise `rounds:` or change the map |
| `E0854` | two readouts of used slots share, or can pair over, `max_shared:` nt (default 12, inferred from the 11-nt rule of Moffitt 2016). Span: the codebook name | readouts `r2` and `r3` share a run of 20 nt (at most 11 allowed, `max_shared:`): a readout probe could bind the wrong site; use another readout set or state a limit with its source |
| `E0855` | an HCR initiator half emitted without the other half; an initiator (SABER primer) whose table declares hairpins (imagers) that no `amplify` adds | `amp.odd` is emitted but `amp.even`, the other half of the split initiator, is not |
| `E0856` | a standard-library (or `TODO`) placeholder that an oligo, `amplify` or the codebook's readouts use | `SABER.primers` is a placeholder in std:encoding v1 (Kishi 2019, Supplementary Table 1): its sequence has not been transcribed; give the saber primer in a table with its source |
| `E0857` | a code that cannot be built, or fewer words than encoded targets (per channel) | 3 encoded targets but `binary(bits: 4, weight: 2, distance: 4)` has 2 words; use more bits or rounds, a smaller distance, more channels, or mark controls `not encoded` |
| `E0858` | `NAME.readout(k)` without a codebook `NAME` with readouts; a readouts table with fewer rows than slots | `other.readout(...)` needs a codebook named `other` (`codebook other(...)`); the protocol declares `code` |
| `E0859` | a table with a component column (`readout`, `hcr_initiator`, ...) and no `from`. Span: the table name | table `ro` holds components (readout) but has no `from`: the provenance of an auxiliary sequence is what the lab checks before ordering it |
| `E0860` | missing, unknown, positional or repeated generation argument | `orthogonal(count: 6, count: 8, length: 20 nt)` repeats `count` |
| `E0861` | invalid generation value, type or unit | `length: 20` needs `20 nt`. Write `gc: 0.4 .. 0.6` for 40 to 60 percent |
| `E0862` | search found too few sequences | `orthogonal(count: 6, length: 1 nt, k: 1)` found 2 of 6. Increase the length or allow a larger k |
| `E0863` | alphabet empty, repeated bases or bases outside ACGT | `alphabet: "AN"` includes N |
| `E0864` | cyclic table dependencies | `table ro = orthogonal(count: 2, length: 8 nt, avoid: [ro]) as readout` avoids itself |
| `W0850` | patent notice, once per family (HCR, SABER), where a component of the family is emitted or amplified; copied into `summary.json` (`notices`) | notice: HCR (hybridization chain reaction) is subject to patents of the California Institute of Technology; ... |
| `W0851` | slots whose expression load exceeds 1.5 x the mean slot load (balanced assignment) | bit 1 (100.0), bit 2 (100.0) carry an expression load above 1.5 x the mean slot load 42.5 |
| `W0852` | expected spots per cell in a round above the plan's `max_spots:` | expected spots per cell above `max_spots` 50 in round 1 (200): `PARA1` carry most |
| `W0853` | an encoded target with fewer probes than `min_probes:` (default: the `take` of `select`) after the design | `INS` has 12 probes (fewer than 24): it keeps word 0001001000100100 but will be detected less often |
| `W0610` | an auxiliary sequence (readout of a used slot, component cell of a bound row) sharing a run with a transcript of the reference that reaches the threshold of the sequence: the smallest `k >= 14` with `(L - k + 1) * 2N / 4^k <= 0.05` for its length `L` and the `N` transcript bases of the reference, at most `L` (14 nt on a small reference; 18 nt for a 20-mer on the human transcriptome; `encoding.md` 7). The line states the threshold and why; the longest run of every checked sequence is in `reference_check` of `summary.json`. A sequence whose table or oligo carries `accept reference_hits` gets a `note:` line with the reason and the hit count instead (`upl.md` 21.8) | readout `RS0015` shares 16 nt with transcript `X` (gene `Y`, reverse complement): ... a run of 14 nt or more is reported for a sequence of 20 nt (the shortest run reported, ...; reference `ref` has 98,000 transcript bases, too few to raise it; expression not weighed) |
| `W0611` | at run: `accept reference_hits` on a table or a design-level oligo none of whose checked sequences has a hit in the reference, that is a run that reaches the threshold of `W0610` (or, for a table, none of whose sequences the check reads in this protocol): the acceptance is unnecessary. One per declaration; not reported when no reference check ran. No span (a line of `run`) | `accept reference_hits` on oligo `amplifier` is unnecessary: none of its checked sequences shares 20 nt or more with a transcript of reference `hg38` (the longest shared run is 15 nt, of `amplifier`: under the threshold of 20 nt for a sequence of 36 nt against the 564,119,462 transcript bases of this reference, where a run that short is at chance level); remove the clause (reason given: "used as published") |
