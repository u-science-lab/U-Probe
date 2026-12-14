# UPL diagnostics

Every message of the compiler is one `Diagnostic` (`crates/upl-syntax/src/diagnostic.rs`):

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
| `E0100`-`E0199` | reserved: duplicates, cycles, emit/modify rules (`upl.md` 13, checks 3-5) | `upl-check` |
| `E0200`-`E0299` | reserved: types and units (checks 6-10) | `upl-check` |
| `E0300`-`E0399` | reserved: name resolution (check 2) | `upl-check` |
| `E0400`-`E0499` | reserved: sequences and lengths (checks 11-17) | `upl-check` |
| `E0500`-`E0599` | reserved: consistency (checks 18-23) | `upl-check` |
| `E0600`-`E0699` | reserved: binding to a reference | later |
| `W0001`-`W0999` | reserved: warnings | `upl-check` |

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
