# `uprobe-upl explain`: the resolved protocol

`uprobe-upl explain FILE` prints what the checker (`crates/upl-check`) made of a protocol:
every declaration after everything it reads, every argument with its value and whether it was
written or filled in from the defaults table (`upl.md` section 12), static lengths, and the
facts that only binding to a reference can establish (`upl.md` section 13). The file must check
without errors (warnings are allowed); otherwise the diagnostics go to standard error and the
exit code is 1. Without `--json` the same content is printed as text for people; the text form
is not an interface.

`uprobe-upl explain FILE --json` is the stable interface for agents and tools. It prints one
JSON object. Nothing in it depends on the layout of the source: no spans, no comments. A file
and its `fmt --explicit` form give the same object except for the `defaulted` flags (all
`false` in the explicit form) and `written` of `summary` (tested for every bundled example).
Object keys are printed in alphabetical order.

## Top level

| Key | Content |
|---|---|
| `explain_version` | integer, `1`. Raised on any incompatible change of this schema; new keys may appear without a change. |
| `protocol` | `{"name", "description"}`; `description` is `null` when absent |
| `reference` | `{"name", "from"}`; an inline reference (`reference NAME(fasta: ...)`) also has `files`: `{"fasta", "gtf", "index_dir"}` as written (`null` when not given). With a junction measurement (`upl.md` 9.2), or when the protocol states it, also `min_intron`: `{"nt", "defaulted"}`, the minimum intron length and whether it is the default (20) or was written as `reference NAME(min_intron: N nt)`; the text form prints a written value in the `reference` line and a default as a line `min_intron: 20 nt    [default; nt]` under it, and the fact `exon_junctions` names the value |
| `targets` | array of TARGET, in source order |
| `plugins` | array of PLUGIN, one per `extern` block in source order; always present, empty without plugins |
| `declarations` | array of DECLARATION in dependency order (below) |
| `after_binding` | array of FACT: what is known only after binding to a reference |
| `experiment` | only for a protocol whose `experiment` block states `target cdna` (`upl.md` 18.1); absent otherwise. `{"target": "cdna", "molecule": "dna", "strand": "reverse complement of the window", "hybridize": {"subject", "at"} or null}`; when the line names several oligos (`upl.md` 18, D105) the object is `{"subjects": [...], "at"}`, the names in the order written, and has no `subject`. The text form prints the same after `site`: `experiment`, `target: cdna    [written; ...]` and, with a `hybridize` line, `hybridize: SUBJECT at CONDITIONS    [written]` (several: `hybridize: A, B at CONDITIONS`) |

| `complexes` | only for a protocol that declares a `complex` (`upl.md` 23); absent otherwise. Array of `{"name", "strands", "anchor", "target", "helices", "junctions", "junction", "index_dependent", "from"}`: `helices` are `{"pair", "strands", "parameters"}` (the helix as written, its two strands, `RNA/DNA` or `DNA/DNA`); `junctions` are the derived ones, `{"helices", "kind"}` with helix indices and `3-way junction`, `two helices stacked across a nick` or `open chain of n helices`; `junction` is `{"value", "text", "from"}`, the user-supplied energy in kcal/mol |

`from` is everywhere the array of source strings of the `from` clauses (empty when none).

In the text form a complex is a block before the first measurement that reads it: the
strands with the anchor and the target type, one line per helix (`written`, its strands,
its parameter set, `reverse complements by construction`), one per junction (`derived`),
and the junction energy with `user-supplied ... not a parameter of the compiler` and its
`from`. The measurement shows the complex by name; the sequence lists the checker adds
for the executor (`plan.md` 12) are not shown.

A complex with copies (`NAME * n`, `upl.md` 23.5) has two more keys, absent otherwise:
`copies`, an array of `{"strand", "copies"}` in the order of the strands, and `sites`,
`{"count", "on", "pieces", "adjacent", "model"}`: the number of sites, the strand that
carries them, where they are (piece ranges of that strand, half-open), whether two of
them touch, and `identical independent sites`. In the text form the strands are printed
as written (`primary, secondary * 4`), followed by a line `sites: n on STRAND    [derived:
...]`. `strands:` of a `conditions` record, and `then:` and `dilution:` of a measurement,
are shown like any other argument.

PLUGIN: `{"name", "functions"}`; `functions` is an array of `{"kind": "measure" | "step", "name",
"signature", "used"}` with the signature in the one-line canonical form (the text compared with
the installed plugin at binding) and `used` telling whether the protocol calls the function.

TARGET: `{"kind": "gene" | "transcript" | "region" | "sequence", "name", "sequence", "bindings", "from"}`.
`name` is the gene name, the region text or the name of a literal sequence or of a transcript
target; `sequence` is the literal (else `null`); `bindings` is an array of `{"table", "row"}`
for the `with` clauses. A `transcript` target (and no other) has two more keys, `transcript`
(the id as written) and `gene` (the stated gene), and the fact `transcript_in_annotation`
among `after_binding`. A protocol with a junction measurement (`upl.md` 9.2) has the fact
`exon_junctions`.

## Declarations

Order: tables, conditions and samples in source order; the site; then every `part`, `oligo` and
`measure`, each after all declarations it reads (among independent ones, source order); then
`modify`, `require` (source order), `select`, `emit`, `summary`. Every object has `kind`:

| `kind` | Keys |
|---|---|
| `table` | `name`; `columns`: array of `{"name", "type", "length"?}` with `type` as written (`seq`, `int`, `float`, `text`, `seq[4]`, `nt[]`) and, for `seq` columns, `length` over all rows; `rows`: array of `{"name", "cells", "from"}`, a cell being a string, a number or an array of them; `from` |
| `conditions`, `sample` | `name`, `args` (array of ARG), `from` |
| `site` | `function` (`windows`), `source` (`genome`, `mrna`, `cds`, `utr`, `literal`), `args`, `length` (LENGTH of the window), `parts`: array of `{"name", "declared", "length"}`, `from` |
| `part`, `oligo` | `name`, `expr` (canonical text), `type` (`seq`), `length` (LENGTH), `index_dependent`, `reads` (names of the declarations the expression reads), `from`; an `oligo` also has `emitted` (always `true` in a valid protocol) |
| `measure` | `name`, `function` (`plugin.name` for an external one), `type` (scalar type of the column), `args`, `index_dependent`, `reads`, `from`; an external measurement also has `external` (below). A measure expression (`upl.md` 22) has `function`: `arith`, `expr` (the canonical text of the expression, `junction_weight / (1 + flags)`) and one ARG `value` with the same text; the text form prints `measure score = junction_weight / (1 + flags)    [float; derived]` |
| `modify` | `name` (the oligo), `args`, `from` |
| `require` | `condition` (canonical text), `reads`, `from` |
| `select` | `steps`: array of `{"step", "args", "from"}`, in execution order; an external step also has `external`. Absent when the protocol has no `select`. |
| `emit` | `oligos`: names in `emit` order (the unit) |
| `summary` | `args`, `written`: `false` when the source has no `summary` declaration (then every argument is defaulted) |

`external` is present only on calls of plugin functions: `{"plugin", "function", "signature",
"cost": "medium" | "heavy", "needs_reference"}` plus `on_error` (`"drop"` or `"fail"`) on a
measurement and `per_target` on a step. The text form marks the same calls with
`[external: plugin NAME, COST]`. Table column types are printed as written, units included
(`C`, `nt`); a slice by a table column appears in `expr` as written and its `length` is the
range over all rows.

LENGTH is `{"min", "max"}` in nt, both included; `min == max` for an exact length. For a site
part, `declared` is the range written in `parts:` and `length` the range that is possible given
the window length and the other parts. The length of a table column covers all rows of the
table. `index_dependent` is `true` for a name that depends on `index` (built after selection).
A design-level oligo (`upl.md` 21) has `per` (`per design`, `per target`, `per row of TABLE`, `per element of TABLE.COLUMN`)
and `emitted: false`; a part that only design-level oligos read has `design_only: true`. The
text form notes both in the brackets after the declaration. A table or a design-level oligo
declared with `accept reference_hits "reason"` (`upl.md` 21.8) has `accept_reference_hits`:
the reason as written; the key is absent without the clause. (A readouts table that a
codebook consumes is no item of `explain`; its clause is still applied by `run`.) The text form notes
`reference hits accepted: "reason"`.

## Arguments

`args` lists the arguments of a call in the order of the signature table
(`crates/upl-check/src/builtins.rs`), not in source order. An optional argument that is neither
written nor defaulted is absent: the feature is off. ARG:

| Key | Content |
|---|---|
| `name` | parameter name; a variadic parameter (`spread`, `pool_limit`, `order`) appears once per value |
| `positional` | `true` when the argument is written without its name |
| `value` | the value as canonical UPL text, defaults of nested calls written out (`"copies(kmer: 30 nt, shared: 0.5)"`); numbers and quantities as written in the source |
| `type` | see below |
| `defaulted` | `true`: filled in from `upl.md` section 12; `false`: written in the source |
| `from` | sources attached to the argument |
| `length` | LENGTH, when the value is a sequence or a part specification |
| `call` | when the value is a call: `{"function", "args"}` with its own ARG array (and its own `defaulted` flags) |
| `items` | when the value is a list: one object per element with `value`, `type` and, as applicable, `length`, `call`, `items`, `entries` |
| `entries` | when the value is a map: array of `{"key", "value"}`, `value` being an object like an element of `items` |

Types: `seq`, `int`, `float`, `bool`, `string`, the quantities `length`, `temperature`,
`concentration`, `energy`, `enumeration` (a word of a fixed list, `true`/`false` included),
`conditions`, `sample`, `measurement of T`, `sequence name` (an oligo or part named, not read),
`sort key`, `part specification`, `NAME(...)` (a helper or source call), and the compounds
`list of T`, `list of T[n]` (table list column), `range of T`, `map of T`.

## Facts known only after binding

FACT: `{"fact", "subject", "text"}`. `fact` is a stable identifier, `subject` what it is about,
`text` one English sentence. The list is derived from the protocol alone.

| `fact` | `subject` | When |
|---|---|---|
| `reference_available` | reference | always: the reference is in the registry and has what the measurements need |
| `gene_in_annotation` | gene | every `gene` target |
| `gene_transcript` | gene | `transcripts` is not `all`: the tag or transcript id exists |
| `region_in_chromosome` | region | every `region` target |
| `sequence_gene_id` | sequence name | every `sequence` target: whether the name is a gene id |
| `window_count` | target | every target: its length, hence the number of windows |
| `masked_bases` | reference | `genome(masked: drop)` |
| `sample_table` | sample | every `sample`: file, columns, ids fit the level |
| `gene_biotypes` | reference | a `mapped_genes` with `exempt` |
| `isoform_sets` | reference | `isoform_coverage` |
| `on_target_regions` | `avoid_clusters` | `avoid_clusters` |
| `plugin_installed` | plugin | every `extern` block: the plugin is registered and reports the declared signatures |
| `measurement_values` | `measure` | always: every measurement value, `require` outcome and selection result |

## Related commands

- `uprobe-upl check FILE... [--json]`: exit code 0 (clean, or warnings only), 1 (errors), 2
  (usage or unreadable file). `--json` prints `{"files": [{"path", "valid", "diagnostics"}]}`;
  `valid` is `false` when the file has an error; a diagnostic is the object described in
  `diagnostics.md`. Without `--json`, diagnostics go to standard error and one line per file
  (`path: ok`) to standard output.
- `uprobe-upl fmt --explicit FILE...`: the canonical form with every defaulted argument written
  after the written ones, in signature order, and a `summary(...)` declaration added when there
  is none. The file must check without errors; plain `fmt` needs only a file that parses.

## `relax`

With a `relax` declaration the JSON has `relax`: `{"threshold": text as written,
"threshold_per_target": {TARGET: n}, "levels": [{"level": k, "changes": [{"now", "was"}]}]}`
(canonical text of the requirement or step in force at that level and of the one it replaces).
The text form prints the same after `summary`. Absent without `relax`.
