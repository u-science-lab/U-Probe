# The design plan: IR, passes and `uprobe-upl plan`

The design plan is the intermediate representation between the checked protocol (`upl-check`,
`explain.md`) and execution (`DESIGN.md` section 4). It is implemented by the crate
`crates/upl-plan`: lowering from the checked protocol, six optimisation passes, a verifier, the
execution schedule and the printers. Nothing here reads a reference, a FASTA file or a plugin:
a plan is a pure function of the source text.

`uprobe-upl plan FILE [--json] [--no-opt] [--passes a,b,...]`

- The file must check without errors (exit code 1 and the diagnostics on standard error
  otherwise; 2 for a usage error, an unreadable file or an unknown pass).
- Without options the plan is optimised by every pass. `--no-opt` prints the plan as lowered,
  which follows the source literally. `--passes` applies only the named passes; they always
  run in the order of section 4, whatever the order on the command line.
- Text (the default) is for people: one node per line, indented by stage, with the cost class
  and back end of every measurement, static lengths in brackets (per target where the targets
  differ), merged names, batches, and for every filter the measurements it waits for. The text
  form is not an interface.
- `--json` prints one object (section 7): the stable interface for the executor and for agents.
- Notes of the passes (`W0101`-`W0103`, `diagnostics.md`) go to standard error as text and
  into `diagnostics` of the JSON object. They never change the exit code.

`explain` is unchanged: it shows what was *written and resolved*; `plan` shows what will be
*computed, and in which order*.

## 1. The model

A plan is a typed dataflow over one table of **candidates**. A row is one candidate: a window
on a target with one layout of its parts. A **column** is one value per row. A **node** adds
columns, removes or reorders rows, or writes the result. `nodes` is the execution order.
Everything is resolved: executing a plan never needs the checked protocol.

| Node | Rows | What it does |
|---|---|---|
| `extract` | creates | every window of every target, every layout of the parts; defines `site`, the site parts, `start`, `end` |
| `build` | keeps | one sequence column from a sequence expression; pure |
| `measure` | keeps, or removes with `on_error: drop` | one measurement column and its detail columns; pure |
| `filter` | removes | keeps the rows where a boolean expression over columns holds; the order of the kept rows is unchanged |
| `select` | removes or reorders | one step of `select`, per target or for the whole pool |
| `finalize` | keeps | numbers the rows of each target from 1 in their current order (`index`), then evaluates its own builds and measurements |
| `emit` | writes | the oligos, the output columns and the summary specification |

Stages, in order: `candidates` (`extract`, `build`, `measure`, `filter`), `select`, `finalize`,
`emit`. A row belongs to one target for its whole life; `extract` emits rows by target
(declaration order), then start, then window length, then part layout. Where the language
speaks of "the current order", that is the row order of the table.

**Columns** (`columns`, ids are positions):

| Field | Content |
|---|---|
| `id`, `name` | `name` is the declared name; `site`, `site.<part>`, `start`, `end`, `index`; `<measure>.<detail>`; the expression text for an unnamed sequence argument (`rc(site)`) |
| `type`, `unit` | `seq`, `int`, `float`, `bool`, `length`, `temperature`, `concentration`, `energy`, `text` (detail columns). Quantities are held in base units: `nt`, `C`, `M`, `kcal/mol`; `%` is a fraction (`float`) |
| `origin.kind` | `site`, `site_part` (+ `part`), `position` (+ `end`), `part`, `oligo`, `temp` (unnamed argument), `measure`, `detail` (+ `of`), `step` (+ `step`), `index` |
| `index_dependent` | defined only after `finalize` assigned `index` |
| `len`, `len_by_target` | static length of a `seq` column in nt (`{min, max}`): over all targets, and for each target in the order of `targets` |
| `aliases` | names merged into this column by the pass `cse` |

**Sequence expressions** (`build.expr`): `lit`, `column`, `param`, `element {list, index}`
(1-based element of a list parameter), `cycle {list, k}`, `distinct {list, design_wide}`
(element `index` of a list parameter, an error past its end; with `design_wide` the units
are counted through the targets in plan order; `upl.md` 21.9), `concat [...]`, `rc`, `reverse`,
`slice {base, from, to}` (1-based, both ends included, negative from the 3' end),
`if {cond, then, otherwise}`. Integer expressions inside them: `const`, `param`, `index`,
`add`, `neg`, `element`, `cycle`, `mod {value, modulus}` (floored, `modulus >= 1`),
`if {cond, then, otherwise}`.

**Conditions of conditional expressions** (`upl.md` section 19): `const`, `and`, `or`, `not`,
`int {lhs, op, rhs}` (two integer expressions) and `columns` (a filter condition, below, over
measurement columns; false on an undefined value). A build whose condition reads a
measurement column *reads* that column: it stands after the measurement, and everything said
about the inputs of a node (liveness, order, the verifier's "defined before read") applies to
it. Conditionals are expressions inside `build`, not a node kind: `repeat` and `join` do not
appear at all, the checker having expanded them into `concat`, and neither do templates
(`upl.md` section 20): a call is lowered as its body with the arguments in place.

**Arguments** of measurements, steps, sources and records are values: `column`, `param`,
`int`, `float`, `quantity {value, dim}` (base units), `bool`, `word`, `str`, `range [a, b]`,
`list`, `map [[key, value]]` (key `target`, `column` or, in `lookup`, `seq`: a sequence),
`sort_key {column, descending}`, `record {function, name, fields}`, and `arith`, the tree
of a measure expression (below). A `conditions` or `sample` argument is a record with every
field, defaults included, in base units (`sodium: 390 mM` is `0.39`, `formamide: 10 %` is
`0.1`); a helper call such as `copies(...)` is a record without a name. A sequence argument
that is not a name (`gc(rc(site))`) is lowered to an unnamed `build`, so that measurements and
steps read only columns and constants.

**Measurements** carry `function` (`plugin.function` for a plugin), `args`, `cost`
(`cheap` | `fold` | `align` | `heavy-external`), `needs_reference`, `external` (plugin,
function, declared `signature`, and per parameter the declared type and unit with the factor
from the base unit; the result unit and its factor to the base unit), `on_error` (`drop` |
`fail`, external only), `details` (the detail columns known statically; `dynamic_details` for a
plugin, whose details are named at run time), `dedup_key` (the sequence arguments: rows that
agree on them have the same result, so one evaluation per distinct tuple suffices; empty for a
measurement derived from other measurements, i.e. `spread` and `arith`), `backend` and
`batch`.

A measurement that reads a sequence with `nucleotide("LNA")` (`upl.md` 7.2) has one or two
more keys, absent from every other measurement, so that a plan without LNA is byte for
byte the plan it was:

- `lna`: per sequence argument (`s`, `with`) that has LNA on it or opposite it, the
  recipe of its mask: `plain` (a sequence expression without LNA), `piece` (`oligo`: where
  the positions come from; `seq`: the piece; `items`: its rules, each `at` a position rule
  as `modify` holds it, counted from the first base of the piece, with `region`: the
  inclusive range of `operands` it counts in, when it is not the whole piece), `concat`,
  `rc`, `slice`, `if`. The columns a mask reads are in the `dedup_key`, and common
  subexpression merging keeps two measurements apart that differ only in their mask.
- `lna_as_dna`: the measurement reads LNA and scores it as DNA: `rna_target` (with `lna`:
  evaluated with the mask for the flag), `hairpin`, `formula`, `search`, `complex`,
  `not_placed` (`W0040`).

A `dimer_limit` step has `lna`: per emitted oligo with LNA, its column and the recipe.
The text form marks such a measurement `LNA of OLIGO placed` or `LNA scored as DNA
(reason)`. An unnamed build that equals a named part takes its name (pass `cse`): a
measurement of `rc(site)` next to `part binding = rc(site)` prints as a measurement of
`binding`, and only the one that named the part carries its LNA.

A **measure expression** (`upl.md` section 22) is a measurement with function `arith`,
backend `derived`, cost `cheap` and one argument `value`, an `arith` tree: `{"operand": X}`
(`X` an operand as in a condition: a column, a parameter or a constant in base units),
`{"neg": T}`, `{"binary": {"op": "add" | "sub" | "mul" | "div", "lhs": T, "rhs": T}}` or
`{"count": [COND, ...]}` with the conditions of a `filter`; and, for the functions of
`upl.md` 22.6, `{"abs": T}`, `{"extreme": {"op": "min" | "max", "args": [T, T, ...]}}` and
`{"reduce": {"op": "min" | "max", "body": T, "otherwise": X}}`: the extreme of `body` over
the elements of the list parameters it names, element `i` of each together (`otherwise`,
a constant operand, is absent when the protocol gives none; the value for an empty list
is then undefined). A parameter operand is the target's value of a number column; a list
parameter stands only inside a `reduce` (verifier rule `param`). It reads the columns of its
operands and conditions; the text form prints it as `score: float = weight / (1 + flags)`.
Row by row it is IEEE double arithmetic; an undefined operand, a zero divisor or a result
that is not finite gives an undefined value. The passes treat it as `spread`: `dead` and
`cse` by its inputs and its tree, `filters` by the cost class of its most expensive input
(section 5), and `fold` leaves the tree as written (a constant divisor of zero and a
constant expression are errors of the checker). Measurements that are calls serialise as
before: the plan and `sha256` of a protocol without a measure expression are unchanged.

Cost classes come from the checked protocol: arithmetic on the sequence is `cheap`; `fold` and
a plugin measurement without `heavy` are `fold`; `mapped_genes`, `mapped_sites` and
`kmer_count` are `align`; a plugin measurement with `heavy` is `heavy-external`.
`subject_mismatches` is `fold`, `subject_dg` and `subject_bound` are `align` (`upl.md` 9.1);
their `needs_reference` is true only when a subject is `transcript(...)` or
`sibling_transcripts()`. A subject is an argument: `on:` holds records (`function`, fields),
the sequence of `rna`, `dna`, `dsdna` a string or a parameter of the per-target table
(section 2), never a column. `start`, `end`, `junction_distance` and `junction_overhang`
(`upl.md` 9.2) are `cheap` and `native`: they read the positions `extract` defines, not the
bases of their argument, and the executor evaluates them per row (the `dedup_key` is the
argument column all the same). The junctions come from the bound reference, as the windows
do; `needs_reference` stays false, which only says that no index is searched. `absent_from:`
holds records, as `on:` does. Back ends:
`native`, `thermo` (`tm`, `rna_dna_dg37`), `fold`, `transcriptome/end_to_end`,
`transcriptome/local`, `genome/local`, `kmer/<k>`, `subject/match` (`subject_mismatches`),
`subject/nn` (`subject_dg`, `subject_bound`), `plugin/<plugin>/<function>`, `derived`.

**Filters** carry `cond` (`const`, `and`, `or`, `not`, `compare {lhs, op, rhs}`,
`in {value, low, high}`, `test` of a `bool` column; operands are `column`, `param` or
`number {value, type}`), `waits_for` (the columns it reads) and `requires` (the `require`
declarations it comes from, with their text and `from`). A comparison on an undefined value is
false (`upl.md` section 10), also under `not`.

**Select steps** carry `function`, `args`, `scope` (`per_target`: one call per target with that
target's rows; `pool`: one call with all rows), `effect` (`remove`, `reorder` for `order`,
`report` for `isoform_coverage`), `cost`, `needs_reference`, `external` and `adds` (the columns
`avoid_clusters` adds). Lowering gives `cross_hybridization` and `isoform_coverage` one more
argument, `unit`: the emitted oligos that exist during selection, by which both identify a
unit (0.7.0 `collapse_units`), so that they are built before the step in every plan. `order` and `cross_hybridization` are `pool`; a plugin step is `pool`
unless it has the flag `per_target`; every other step is `per_target`.

**Emit** carries `oligos` (name, column, the `modify` record and, only when an item of the
record names a part with `of:` or `boundary`, `layout`: the `operands` the oligo concatenates,
as sequence expressions, and per internal item the `regions` it applies to as inclusive
ranges of operands; `upl.md` 7.1), `columns` (name and column of
every column of `probes.tsv`, in order: `start`, `end`, `index`, the emitted oligos, the parts,
the measurements with their details, columns added by steps) and `summary` (`columns`,
`stats`, `report`, `embed_raw`). Two names may share one column after merging.

## 2. Per-target constants

Targets differ only in constants: the table rows bound with `with`. A plan could be
specialised per target (one copy of the graph each, constants inlined) or carry a per-target
parameter table. The plan is **one graph with a parameter table**:

- `params`: one entry per table column the protocol reads (`name` = `table.column`, `type`,
  `count` for a list column; `count: 0` is a list of any length, `T[]`, whose value may
  have any number of elements, none included).
- `targets[t].values[p]`: the value of parameter `p` for target `t` (`seq`, `int`, `number` in
  base units, `list`, and `text` for a `text` column, which only a `modify` record reads), next to the target's name, kind and bound rows; a `transcript` target
  (`upl.md` 5.1), and no other, also has `transcript` (the id as written) and `gene` (the
  stated gene, its own gene for the gene-level measurements).
- A reference `param` in a sequence expression, a filter operand or a step argument means "the
  value of the row's target".

Reasons: the language makes the graph identical for every target (windows take no per-target
argument, `E0411`; measurement arguments are constants, `E0412`; every target binds every
table that is read, `E0407`), so specialisation would copy the same graph once per target, and
panels have hundreds of targets; `order`, `cross_hybridization` and pool-wide plugin steps see
all targets at once, and one aligner or plugin call serves the sequences of all targets, which
a specialised plan could only express by joining the copies again; deduplication is per
distinct sequence across the table.

What specialisation would give for free is kept explicitly: **static lengths are exact per
target**. The checked protocol has, for `rc(site)[1 .. panel.binding]`, the range over all rows
(30..36 nt in `examples/extern_demo.upl`); the plan computes `len_by_target` from each target's
own row (30 nt for `GAPDH`, 36 nt for `TFRC`). A length stays a range only where the candidates
of one target differ: a window or part with a length range, or `cycle` over elements of
different lengths with a counter that depends on `index`.

## 3. Lowering

The unoptimised plan follows `upl.md` sections 9-11 literally:

1. `extract`;
2. every index-free `build`, in dependency order;
3. every index-free `measure`, in dependency order; a build whose condition reads a
   measurement (`upl.md` section 19) stands after that measurement and before the
   measurements that read the build: builds come first as far as their inputs allow, so
   a protocol without such a condition has all builds, then all measurements;
4. one `filter`: the conjunction of all `require` declarations, one item each;
5. the select steps, top to bottom;
6. `finalize`: `index`, then **every** build and **every** measurement again (the full second
   build of U-Probe 0.7.0); the index-dependent ones are computed here for the first time;
7. `emit`.

### Provisional index (U-Probe YAML only)

U-Probe lets a filter, a sequence filter or a sort key read an attribute of a part that
reads `probe_index`; the value it sees is computed with a provisional number, the
candidate's rank within its target in extraction order. UPL forbids the read (`E0506`). A
protocol checked with the rules of U-Probe YAML (`upl_check::check_dialect`, used by the
front end for YAML input with the `uprobe` profile) may contain it, and lowering gives it
this meaning without a new node kind:

- While a `require` or a select step is lowered, a read of an index-dependent sequence or
  measurement is lowered a second time as a **shadow**: a column named `NAME (provisional)`,
  not index-dependent, whose expression has `IntExpr::Candidate` wherever the original has
  `IntExpr::Index`. Shadows of the sequences and measurements it reads are made the same way.
- `IntExpr::Candidate` is the 1-based number of the candidate within its target in extraction
  order. It is known from `Extract` on and is not changed by filters, so a shadow is an
  ordinary index-free `Build` / `Measure` of the candidate stage: every pass and the verifier
  treat it as such (`index` rule: only `IntExpr::Index` makes a column index-dependent).
- `Finalize` is unchanged: it numbers the kept units and builds and measures the
  index-dependent columns, which are the ones `Emit` writes. Shadows are never emitted.

A plan lowered from UPL input has no shadow and no `IntExpr::Candidate`.

The executor has one more mode for the `uprobe` profile, outside the plan: `Options::raw`
(the raw table of `uprobe run --raw`) skips every `Filter` and `Select` and lets `Finalize`
number each candidate with its candidate number.

## 4. Passes

Each pass is a function `fn(Plan) -> Plan` in `upl_plan::passes`, switchable on its own. They
run in this order. Every pass preserves the emitted rows, their order and the values of the
columns that remain; `tests/equivalence.rs` checks this by running optimised and unoptimised
plans in an abstract interpreter (all examples, 200 seeded random inputs with random subsets
of the passes, and each pass alone).

The arguments rest on three facts of the language: (P1) builds and measurements are pure and
row-wise: the value of a row depends only on the arguments of that row (`upl.md` 15.3 states
this for plugins); (P2) the requirements are one conjunction of pure row-wise predicates;
(P3) removing rows never reorders the remaining rows.

| Pass | What it does | Why the result is the same |
|---|---|---|
| `fold` | Folds constant integer arithmetic (`mod` included) and operations on literals (`"AC" + "GT"`, `rc("ACG")`, slices of literals). A conditional whose condition folds to a constant is replaced by the branch taken; the column keeps its index mark (section 5). A `length(s)` measurement has the static length of `s` as its value, per target; a requirement that is decided by it for every target is removed (`W0101`: always true) or replaced by the constant `false` (`W0102`: no candidate can pass). | An expression is replaced by its value. Static lengths are exact bounds of the built sequences, so a removed requirement holds for every row. |
| `dead` | Removes a measurement that no filter, select step, `summary(columns:)`, live measurement or condition of a build (of a named sequence, or of an unnamed one something live reads) reads, with its output columns and the unnamed builds only it read. An external measurement with `on_error: drop` is always live. | P1: a column nothing reads cannot change which rows survive. A `drop` measurement removes rows, so it is kept. |
| `cse` | Two builds with the same expression, or two measurements with the same function, arguments, plugin and `on_error`, are computed once. The later name becomes an alias (`aliases`; the output keeps both names). An unnamed build equal to a named one takes its name. | P1: equal arguments give equal columns. |
| `finalize` | Leaves in `finalize` only the index-dependent builds and the measurements that read them. | P1: the removed operations read nothing that `finalize` changes; evaluating them again gives the same values. |
| `filters` | Splits the conjunction into its conjuncts (one filter each, at top-level `and`). Measurements that a filter depends on come first, ordered by cost class (a derived measurement has the class of its most expensive input), then by declaration; each filter stands immediately after the last measurement it reads; a constant filter stands first. Measurements no filter depends on follow the last filter. A build stands in front of the first group of measurements that needs it; other builds follow the last filter. A measurement that reads a build whose condition reads another measurement counts that measurement among its inputs (cost class, order), and the two are never in one group: the first is computed, then the build, then the second. | P2: the survivors are the rows that satisfy every conjunct, in any order of evaluation. P3: their order is that of `extract`. P1: a measurement computed after rows were removed has the same values on the rows that remain. |
| `batch` | Groups measurements of one back end (for a plugin: one function with the same constant arguments) that have no row-removing node between them into `batches`. Only annotations change. | Nothing moves. |

Special cases of `filters`:

- **`on_error: drop`** makes a measurement an implicit filter (the plugin's failure on a
  candidate is a pure function of the candidate). The node stays one node, in the position its
  cost class gives it; filters move around it, and a batch never extends past it.
- **`on_error: fail`**: an optimised run asks a plugin about fewer candidates (those not yet
  removed), as `upl.md` 15.3 permits. A run that completes gives the same result; a literal run
  could stop on a candidate that an optimised run never evaluates.
- **`summary(embed_raw: true)`**: the raw candidate table needs every measurement of every
  candidate, so the conjunction is split but nothing is moved.

## 5. Verifier

`Plan::verify` returns every violation of these rules; it runs after lowering and after every
pass in debug builds and in all tests.

| Rule | Meaning |
|---|---|
| `shape` | `extract` first, `emit` last, one `finalize`; stages never go backwards; ids are positions |
| `defined` | every column is defined by exactly one node, before every node that reads it; inside `finalize` an index-free column may be defined again, by an identical operation |
| `type` | operations get and produce columns of the right type; comparisons have comparable sides (`int` with `float`, or the same dimension); the dedup key is the sequence arguments |
| `filter` | a filter reads only columns computed before it, lists them in `waits_for`, and reads nothing index-dependent |
| `selection` | select steps see only surviving candidates: no filter and no measurement stands after the first step; steps read nothing index-dependent |
| `index` | a column is index-dependent exactly when it reads `index` or an index-dependent column, and is then defined only inside `finalize`. One exception: a *build* may be marked index-dependent without reading `index`. The mark is that of the expression as written (`upl.md` section 19: either branch of a conditional counts), and `fold` may remove the branch that read `index`; evaluating the column in `finalize` is sound, the reverse (reading `index` unmarked) is an error |
| `param` | every parameter reference exists with the right type; every target has a value of that type; a list parameter of a measure expression stands inside one `reduce`, and the lists of one `reduce` have one length per target |
| `distinct` | `distinct` stands only inside `finalize`, over a `seq` list parameter; the list of a design-wide `distinct` is the same value for every target |
| `length` | a sequence column has one static length per target, equal to that of its expression |
| `batch` | batch members share a back end, have no row-removing node between them, and need nothing computed after the first member |
| `complex` | a complex measurement names a complex of the plan and carries one sequence column per strand and per helix of it; `without` is one of its strands; a complex has 2 to 8 strands, helices between two different strands, junctions over its helices and a finite junction energy; copies, `then`, `dilution` and `complex_occupancy` go with `model: sites` on one helix between two oligos, the first strand without copies |

## 6. Schedule

`Plan::schedule()` (JSON: `schedule`) is the linear order of work. A step is a node, except
that `finalize` unfolds into `assign_index`, its builds and its measurements.

| Field | Content |
|---|---|
| `seq`, `node`, `stage` | position in the schedule; the node; its stage |
| `slot` | `node`, `assign_index`, `{final_build: i}`, `{final_measure: i}` (indexes into the `finalize` node) |
| `action` | `extract`, `build`, `measure`, `filter`, `select`, `assign_index`, `emit` |
| `rows` | `create`, `keep`, `remove`, `reorder`, `write` |
| `reads`, `defines` | column ids |
| `batch` | the batch of a measurement |
| `alive` | the columns a later step still reads: everything else may be freed after this step |

## 7. JSON

`uprobe-upl plan FILE --json` prints one object; keys in alphabetical order.

| Key | Content |
|---|---|
| `plan_version` | `1` |
| `file` | the path as given |
| `sha256` | the SHA-256 of this plan as a lock file records it: equal to `plan.sha256` of the lock that `uprobe-upl run` writes for the same protocol and the same passes (`lock.md` 2, which says what is hashed). It is not the hash of this output. With `--passes` it is the hash of the plan printed, which a run executes only when the list is the one a run applies |
| `protocol`, `description`, `reference` | from the protocol header and `reference`; an inline reference adds `reference_files` (`{fasta, gtf, index_dir}` as written) and the text form prints `reference NAME (inline)`; a stated `min_intron` (`upl.md` 9.2) adds the key `min_intron` (nt) and `, min_intron N nt` in the text form, and is absent otherwise, so the plan and its hash are unchanged for a protocol that does not state it |
| `passes` | the passes applied, in order; empty for `--no-opt` |
| `params`, `targets` | the per-target parameter table (section 2) |
| `columns` | section 1 |
| `nodes` | execution order; each node has `id`, `stage`, `op` and the fields of its kind (section 1) |
| `batches` | `id`, `backend`, `stage`, `measures` (output columns of the members), `sequences` (the distinct sequence columns the call needs) |
| `design` | only with design-level oligos (section 11): the groups |
| `schedule` | section 6 |
| `diagnostics` | notes of the passes, as in `check --json` |

Enumerations are lower-case words (`per_target`, `heavy-external`); tagged values are objects
with one key (`{"column": 5}`, `{"quantity": {"dim": "temperature", "value": 37.0}}`); argument
lists are arrays of `[name, value]` in signature order.

**Exact decimals.** Every number that comes from a literal of the source carries, next to its
value in base units, the literal as written: `exact: {number, unit}` (`{"float": {"value":
0.07, "exact": {"number": "7", "unit": "%"}}}`, `{"quantity": {"dim": "concentration",
"value": 2.6e-9, "exact": {"number": "2.6", "unit": "nM"}}}`, per-target parameters
`{"number": {"value": .., "exact": ..}}`, operands of conditions likewise). `exact` is absent
for computed values. All units are powers of ten, so `Exact::in_unit(unit)` converts by moving
the decimal point in the text and parsing once: `7 %` and `0.07` both reach a kernel as
exactly `7.0` percent, `2.6 nM` as `2.6`. Base values themselves are also parsed from the
shifted text (correctly rounded) instead of multiplied. `Value::number_in(unit)` uses `exact`
when present and falls back to the same text conversion of the base value.

## 8. Readings of the language

Where `upl.md` leaves a choice, the plan implements these readings.

1. **Dead measurements have no output column.** Section 11 gives `probes.tsv` a column for
   every `measure`; `DESIGN.md` 4.2 says a measurement nothing reads or reports is not
   computed. The plan follows the second: a `W0001` measurement is not computed and not
   written. Unread parts (`W0002`) are still built and written.
2. **An unread `on_error: drop` measurement still drops.** It is never dead.
3. **`summary` describes the emitted units**, not all candidates: otherwise no measurement
   could be skipped for a removed candidate. `embed_raw: true` is the exception (section 4).
4. **Scope of steps.** "Each per target unless stated": only `order` ("the whole table") and
   `cross_hybridization` ("whole set") are pool-wide. `pool_limit` is therefore planned per
   target, although its name suggests the pool.
5. **Index-dependent `on_error: drop`.** A unit dropped inside `finalize` leaves a gap in
   `index`; units are not renumbered (`W0103`).
6. **Undefined values under `not`.** "Fails every comparison" is applied to the comparison:
   `not t >= 60 C` holds for an undefined `t`.
7. **`start`/`end`** exist as position columns of every row and as measurements when declared;
   the output names of the position columns are `start`, `end`, `index`.
8. **Order of the selection steps is that of U-Probe** (`python-behaviours.md` 7, 10, 11):
   `spacing` leaves the targets in alphabetical order of their names; `order` is a stable
   sort on its keys (rows with equal keys keep their order); `index` numbers the units of a target
   along the target (by `start`), whatever the row order is.

## 9. For the executor

- Walk `schedule`; use `Plan::action(step)` (Rust) or `node` and `slot` (JSON) to find the
  operation. Free every column not in `alive` after a step.
- A measurement may be evaluated once per distinct tuple of its `dedup_key` columns, restricted
  to the rows present when it runs. A batch may be issued as one call where its first member
  stands: everything any member reads exists there.
- `param` means `targets[row.target].values[id]`. Numbers are in base units; convert at the
  wire with `external.params[i].from_base` and `external.result_to_base`.
- Apply `on_error: drop` at the measurement node (`rows: remove`), `fail` by stopping.
- A `per_target` step is called once per target with that target's rows in table order, and
  the kept rows stay in place; `take_best` and `take_evenly` with an argument `per` (a
  column) are applied to each set of the target's rows with one value of that column, the
  rows with an undefined value as one set, and the kept rows of all sets stay in table
  order (`upl.md` 10); a `pool` step is called once and may return any order (plugin
  steps: `upl.md` 15.3).
- `finalize` in an optimised plan holds only index-dependent work; in an unoptimised plan it
  repeats everything, which a literal executor may use as a cross-check.
- Not in the plan: `from` attached to single arguments (declaration-level `from` is kept on
  nodes; the rest is in `explain`), batch sizes, caching keys, and anything that needs the
  reference.

## 10. Staged re-evaluation (`relax`)

A protocol with `relax` (`upl.md` 16) compiles to the plan of the protocol as written plus one
plan per level: `Plan::relax = { threshold (per target), threshold_text, levels: [{ changes,
plan }] }` (JSON key `relax`, absent otherwise). The plan of level `k` is the protocol with the
replacements of levels 1..k, lowered and optimised by the same passes. All of them must have
the same columns and the same node order (they differ in constants only); when a pass breaks
this (a relaxed requirement that is always true is folded away), every plan is compiled without
passes and the note `W0104` is attached. `uprobe-upl plan` prints, after the plan, each level
with its replacements and the nodes that differ from the level before; `plan.sha256` of the lock
covers the levels and their plans (it hashes the plan with `relax`, not this text: `lock.md` 1).

Execution (`upl-exec`):

1. The schedule of the plan runs up to the end of `select`.
2. For each level, while a target is below its threshold: the level's schedule runs from
   `extract` to the end of `select` over the windows of those targets only. A measurement node
   first looks up each row (target, candidate number) in the memo of that node: rows measured by
   an earlier walk get their value (and detail columns) from it; only the others are sent to the
   kernel, aligner or plugin, and are added to the memo. A candidate dropped by `on_error: drop`
   stays dropped. So a candidate that failed a strict filter after its alignment is not aligned
   again, and one that failed before it is aligned once, at the first level that lets it through.
   The select steps run with the kept units fixed (`upl.md` 16.1). The rows of the relaxed
   targets replace their rows in the kept table.
3. `order` and `isoform_coverage` run on the merged table; then `finalize` and `emit` of the
   plan. `summary.json` `relax.measurements` counts values `computed` and `reused`; the stages of
   the summary describe step 1.

## 11. Design-level oligos

A protocol with design-level oligos (`upl.md` 21) has `Plan::design` (JSON key `design`,
absent otherwise): one group per level that has an oligo, in the order `design`, `target`,
then for each table in declaration order `row` and `element` of each of its columns. A group is a small plan of its own:

| Field | Content |
|---|---|
| `level`, `table`, `column` | `design`, `target`, `row` or `element`; the table of a `row` or `element` group; the column of an `element` group (the key is absent otherwise) |
| `instances` | one per row of the group's table: `name` (the target or the table row; `ROW` or `ROW[k]` for an element; empty for the design), `targets` (the targets it belongs to), `values` (one per `params` entry) |
| `params`, `columns` | as in the plan (sections 1, 2), numbered within the group; a table column is a per-instance parameter |
| `nodes` | `build` and `measure` nodes in dependency order |
| `requires` | the design-level requirements as a filter (`cond`: the conjunction, one item per `require`); it removes nothing, a failing instance is `E0568` |
| `oligos` | `name`, `column`, `modification`, `layout` (as for an emitted oligo; absent when the record names no part), `measures` (the output columns of its measurements) |

Lowering: each group is lowered as the protocol with the group's instances as targets, so
expressions, parameters and measurements take the code paths of the candidates. Inside a
group, and wherever a candidate reads a design-level oligo, a name that is not a column of
the group is written out (the expression of a part, of another design-level oligo): the plan
of the candidates has no column for a design-level oligo and none for a part only they read.
An unnamed build of a group (a sequence argument that is no column of the group: the part
named by `of:` of a modification, `rc(bridge)` as the argument of two measurements) is one
column however many arguments name it: lowering returns the column of the build with the
same name and expression (`upl.md` D87), since no pass merges builds here.
The passes do not touch the groups. `plan.sha256` covers them (they are part of the
serialised plan); the plans of `relax` levels carry none.

Execution (`upl-exec::design`): after binding and before any window, each group runs on a
table with one row per instance through `eval::build` and `measure_any`; the requirements are
evaluated per instance; the rows of `<protocol>_design_oligos.tsv` are collected.

## 12. Complexes

A protocol whose measurements read a declared complex (`upl.md` 23) has `Plan::complexes`
(JSON key `complexes`, absent otherwise, so that no other plan changes): the complexes a
measurement reads, in declaration order.

| Field | Content |
|---|---|
| `name` | the name of the declaration |
| `strands` | the strand names in order; the first is the anchor; `target` is the target strand |
| `helices` | `{"a", "b", "pair", "on_target"}`: the indices of the two strands, the helix as written, and whether one side is the target |
| `junctions` | `{"helices", "closed"}`: the derived junctions, as helix indices; `closed` for an n-way junction, open for a stacked nick or chain |
| `junction`, `junction_text`, `junction_from` | the declared energy in kcal/mol, as written, and its sources |
| `target` | `rna`, `dna` or `cdna` when `target` is a strand; `null` otherwise |
| `copies` | only for a complex with `NAME * n` (`upl.md` 23.5), absent otherwise: the copies of each strand in the order of `strands`, e.g. `[1, 4]` |

A complex measurement is a `measure` node with `function` `complex_fraction`,
`complex_dg` or `complex_occupancy`, back end `thermo/complex`, cost class `fold`. Its `args` are `complex` (the
name), `without` (a strand name, when written), `at`, and two lists the checker adds:
`strands`, one sequence column per strand, and `helices`, one per helix (the side that is
scored: the probe side of a helix on the target). They make the measurement an ordinary
reader of columns: dependencies, the dedup key, CSE, `finalize` placement for an
index-dependent complex and batching need no rule of their own. The text form prints the
section `complexes` with the helices, the derived junctions and the junction energy. Its
header names the model of what follows: declared assembly states with the supplied junction
energy; identical independent sites of one helix, with no junction energy, when every
complex has copies; both when the plan has both.

A measurement that is evaluated as identical sites (`upl.md` 23.5, `thermo.md` 17) has
three more arguments, each absent from every other complex measurement: `then`, a list of
`conditions` records (the later steps, each with all its fields); `dilution`, a number;
and `model`, the word `sites`, which the checker adds and which says which evaluation the
executor uses. The `strands` field of a `conditions` record is a map whose keys are
`{"strand": NAME}`. A `conditions` record without `strands:` and a complex without copies
serialise as they did: no plan that uses none of this changes.
