# UPL canonical form

What `uprobe fmt` prints (implemented by `crates/upl-syntax/src/format.rs`). `upl.md` section 2
fixes the token-level rules; this document fixes the layout choices it leaves open. Formatting
is idempotent, never changes the syntax tree (declaration order aside), and keeps every comment
and every `from` clause. A file with a syntax error is not formatted.

## Tokens

- Text is kept as written: numbers (digits, `_`, exponent), names (`GAPDH` stays bare, `"GAPDH"`
  stays quoted), comment text, parentheses in expressions and conditions.
- Strings are printed with `\"` and `\\` as the only escapes.
- A quantity is the number, one space, the unit: `37 C`, `10 %`, `-33 kcal/mol`.
- One space around `+`, `-`, `*`, `/` (measure expressions, `upl.md` 22), `..`, `=`, comparison operators, `and`, `or`, `in`, and after `not`,
  `,` and `:`. No space after unary `-`, around `.`, or inside `( )`, `[ ]`, `{ }` of calls,
  lists, maps, slices and column types (`seq[4]`, `nt[]`, `site[1 .. 13]`, `{GAPDH: 3}`);
  an empty list cell is `[]`.

## File layout

- Two-space indentation, no tabs, no trailing white space, one line feed at the end.
- Leading comments, then `protocol NAME "description"` on one line.
- Declarations are sorted by kind in the order of the `Decl` production (`import`, `extern`, `reference`,
  `targets`, `table`, `conditions`, `sample`, `site`, `template`, `part`, `oligo`, `modify`, `complex`, `measure`,
  `require`, `select`, `relax`, `emit`, `summary`). Within one kind the source order is kept. A
  declaration moves together with its comments.
- One empty line between declarations of different kinds. Between two declarations of one
  kind an empty line is kept if the source has one (several collapse into one).
- `extern NAME {` ... `}` prints one signature per line, in source order, without empty lines.
  A signature is `measure name(p: type, q: type = default) -> type flags`: one space after `:`
  and around `=`, `->` and `|`, flags in the order `heavy reference per_target` separated by
  one space. In a block that holds both kinds, `step` is followed by four spaces so that the
  function names line up with those of `measure`. A signature longer than the limit breaks
  after `(` with one parameter per line. The one-line form with single spaces is the form a
  plugin reports and `plugin describe` prints.
- A call of a plugin function is `plugin.name(...)`, without spaces around `.`.
- `targets`, `table` and `select` print one entry per line inside `{` ... `}`, without empty
  lines between entries, except in front of a comment (Comments, rule 5); an empty `select`
  is `select {}`. The word `shared` of a table stays between the column list and the brace:
  `table amp(init: seq) shared {`.

## Line breaking

The limit is 100 characters. It is soft: a string, a comment or a protocol header is never
split, so a line holding one may be longer.

- A call, list, map, column list or row that fits on the line is printed on one line.
  Otherwise it is broken at every comma of that bracket pair: the opening bracket ends the
  line, each item gets its own line one level deeper, the closing bracket is on its own line.
  There is no trailing comma (the grammar has none). Brackets are decided from the outside in,
  so an inner list stays on one line when it fits on its own line.
- A `+` chain, and an `or` / `and` chain, that does not fit is broken before every operator,
  with the continuation lines one level deeper. In a measure expression the chain is that
  of `+` and `-`; a product or quotient is not broken. `count(...)` is laid out as a call:
  one line, or one condition per line.
- `from` clauses follow their item on its last line if they fit. If not, they move to a
  continuation line one level deeper, before the item itself is broken; if they do not fit on
  one continuation line either, each clause gets its own. After a `part`, `oligo` or `require`
  whose operator chain had to be broken, `from` always starts its own line.
- `accept reference_hits "reason"` (`upl.md` 21.8) is laid out with the `from` clauses of its
  declaration, as the first of them: on the last line of the oligo, or after the `}` of the
  table, if it fits there with them; else on a continuation line one level deeper.

```upl
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 30 nM, formamide: 10 %)
  from "MiP-Seq preprint, Methods"

measure target_mapped_genes = mapped_genes(
  site,
  method: end_to_end,
  mismatches: 2,
  strand: sense,
  exempt: copies(kmer: 30 nt, shared: 0.5) from "U-Probe"
)
```

## Comments

The parser attaches every comment to an *item*: the protocol header, a declaration, a target,
a table row, an argument or a select step.

1. A comment that starts on the line where the previous token ends is the **trailing** comment
   of the innermost item complete at that point (the comma after an argument still belongs to
   the argument). It is printed after the item, and after its comma, separated by one space.
2. Any other comment in front of an item is a **leading** comment of the innermost item that
   starts there. It is printed on its own line above the item, at the item's indentation.
   Empty lines between leading comments, and between the last one and the item, are kept
   (collapsed into one).
3. Comments in front of the `}` of `targets`, `table` or `select`, and after the last
   declaration, are **dangling**: printed where they are, one per line.
4. A comment anywhere else (inside an expression, between a declaration and its `from`, in
   front of `)` or `]`, inside a list or map) is **hoisted**: it becomes the last leading
   comment of the innermost item around it.

5. An empty line in front of a comment that has a line of its own is kept (several collapse
   into one), also inside `targets`, `table`, `select`, `extern`, `relax` and a call printed
   one argument per line: it is what separates the comment from the entry above, to which it
   does not belong. Two exceptions: none is printed directly after an opening bracket, and a
   hoisted comment (rule 4) loses the empty lines around it. An empty line between two
   entries that have no comment is still removed.

A call that holds a comment is always printed one argument per line.

`crates/upl-syntax/tests/fmt_idempotent.rs` formats every `.upl` file under `compiler/` and
checks idempotence, that every comment survives in order (as a set when declarations are
re-sorted), and rule 5.

`complex NAME(strands: [...], helices: [...], junction: E from "...")` is printed like a
`conditions` record: on one line when it fits, otherwise one argument per line, a list of
helices one `pair(a, b)` per line when the list alone is too long. The `from` of
`junction:` stays with its argument. A strand with copies is printed `NAME * n`, the map
of `strands:` on `conditions` as `{a: 1 uM, b: 4 uM}`, and `then: [a, b]` like any list
argument.

`template NAME(p: type, ...) = BODY` is one line when it fits. Otherwise the line ends after
`=` and the body starts on the next line, one level deeper, broken as any expression; the
parameters are put one per line only when `template NAME(...) =` alone is too long.

`relax when count < N {` is one line; every `level {` and every entry of a level has a line of
its own, indented like the steps of `select`; comments attach to levels and entries.
