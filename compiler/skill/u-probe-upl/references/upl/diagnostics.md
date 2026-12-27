# Diagnostics cheat-sheet

Read this when `uprobe-upl check`, `plan` or `run` prints a code that SKILL.md ("Common mistakes")
does not cover. A diagnostic is `severity[CODE]: message`, then `--> file:line:col`, the source
line with a caret, and often `fix:` (apply it literally). `check --json` gives the same as JSON.
Errors (`E`) make `check` exit 1; warnings (`W`) do not, but read every one: several mean a result
that is silently wrong. Fix the first error of a declaration first; later ones may follow from it.

## Written wrong (`check`, no reference needed)

| Code | Meaning | Usual cause -> fix |
| --- | --- | --- |
| `E0001` | unexpected character | `&`, `;`, `'`, `%` as an operator -> `and`, nothing, `"..."`, `cycle(...)` |
| `E0004` | non-ASCII text outside a string | a degree sign, a dash or a Greek letter in a comment -> ASCII |
| `E0005` | unknown unit | `bp`, `mm`, `c` -> `nt`, `mM`, `C` |
| `E0010` | another token expected | an expression as a sort key (`by: a / b descending`) -> `measure score = a / b`, then `by: score descending`; `=` in a condition -> `==`; `site[1:20]` -> `site[1 .. 20]`; `gene HLA-A` -> `gene "HLA-A"` |
| `E0012` | text no declaration claims | a stray word or bracket; the rest of a line after an `E0001` |
| `E0041` | YAML `key: value` where a declaration is expected | `reference: hg38` -> `reference hg38`; `targets:` + `- GAPDH` -> `targets { gene GAPDH }`; `name:`, `genome:`, `extracts:`, `probes:`, `attributes:`, `post_process:` -> the message names the UPL declaration; a whole YAML file -> `migrate` |
| `E0042` | YAML `- item` list line | in `targets { }`: `- GAPDH` -> `gene GAPDH`; elsewhere a list is `[a, b]` |
| `E0043` | `#` comment | `# note` -> `// note` |
| `E0044` | quoted key | `"temperature": 37 C` -> `temperature: 37 C`; `"genome": "hg38"` -> `reference hg38` |
| `E0045` | YAML boolean | `True`, `yes` -> `true`; `remove_overlap: true` in `select` -> `remove_overlap(...)`, `false` -> leave the step out |
| `E0013`, `E0015` | keyword used as a name or word | a part called `sequence`, a measurement called `sample`, `order(gene ascending)` -> rename |
| `E0014` | unclosed `(`, `[` or `{` | count brackets of the declaration above the reported place |
| `E0016` | trailing comma | delete it |
| `E0030` | `targets`, `site` or `emit` missing | add it |
| `E0100` | name declared twice | one flat namespace for tables, conditions, samples, parts, oligos, measurements, templates |
| `E0106`, `E0112` | `modify` names a part; a second `modify` of one oligo | `modify` an `oligo`; one per oligo, all its modifications in it |
| `E0104` | oligo not named by `emit` | emit it, or declare it with `part` |
| `E0105` | `emit` names a part | declare it with `oligo` |
| `E0200` | value of the wrong type or form | `order(genes)` -> `order(genes ascending)`; a string where a number is expected |
| `E0201` | required argument missing | `strand:` and `method:` of `mapped_genes`, `at:` of `tm`, `min_value:` of `sample`, `seed:` of `take_uniform` |
| `E0202` | too many positional arguments | `tm(s, hyb)` -> `tm(s, at: hyb)` |
| `E0203` | bare number where a quantity is expected | add `nt`, `C`, `mM`, `nM`, `kcal/mol` |
| `E0204` | quantity of the wrong dimension | `sodium: 390 nt` |
| `E0205` | quantity where a plain number is expected | `mismatches: 2 nt`, `take_evenly(48 nt)` -> remove the unit |
| `E0206` | comparison of two different types | `require genes <= 37 C` |
| `E0207` | literal outside its bounds | `formamide: 30` -> `30 %`; `mismatches: 5`; `kmer` outside 12-32 nt |
| `E0209`, `E0210`, `E0211` | table row: wrong number of cells, cell type, list length | one cell per column, in header order |
| `E0212` | letter outside the sequence alphabet | lower case, `U`, `/5Phos/` -> upper-case DNA; modifications go to `modify` |
| `E0219` | requirement no value of the measurement can satisfy (`gc in 40 .. 60`, `genes < 0`, `tm >= 300 C`) | a fraction is `40 %` or `0.40`; ranges: `references/upl/language.md` |
| `E0300` - `E0308` | unknown name, function, argument, word, target, table, row, column, site part | the message suggests the closest one |
| `E0309` | measurement function called outside `measure` | `measure NAME = fn(...)`, then use `NAME` |
| `E0311` | name of the wrong kind | a part where a measurement is expected (`require binding ...`) |
| `E0312` | `.name` on a measurement | detail columns (`.off_targets`) are output only |
| `E0400`, `E0401` | parts cannot sum to the window length; no `length` although a part is variable | fix the lengths; give `length` |
| `E0402`, `E0403` | slice outside the sequence; position 0 or reversed | 1-based, inclusive; last n bases `s[-n .. -1]` |
| `E0405` | list element chosen by `index` | `cycle(list, index)` |
| `E0407` | table read, a target binds no row | `with TABLE ROW` on every target |
| `E0411`, `E0412` | table number column in `windows` (a part length `parts: [a TABLE.n]` included) or in a measurement | per-target numbers go to slices, select steps, the right side of `require` |
| `E0500` | target kind does not fit the source | `gene` and `transcript` with `mrna`/`cds`/`utr`, `region` with `genome`, `sequence` with `literal()` |
| `E0501` | conditions lack a field the method reads | add `temperature`, `sodium` or `probe` to the `conditions` named in `at:` |
| `E0502` - `E0504` | `mismatches` without `end_to_end` (or the reverse); `binding` without `end_to_end` or `site`; `max_gap` without `binding` | |
| `E0506` | index-dependent name read before selection | measure a part that does not use `index` |
| `E0507` | measurement of the wrong kind for a step; a `per:` key that is not discrete (a float, a temperature, a length that may be fractional) | `pool_limit` takes `mapped_genes`, `avoid_clusters` `mapped_sites` measurements; `per:` takes an int, a bool or a whole-nt position (`nearest_junction`, a `count(...)` class) |
| `E0509` | `isoform_coverage` is not the last step | move it |
| `E0510` | invalid base pattern | patterns are not regular expressions (`references/upl/catalogue.md`) |
| `E0512` | `take_evenly` / `take_uniform` / `take_best` without a count; `take_best(by: [])`; `spacing` with neither or both of a gap and `overlap:` | a number, `per_target:`, or both; at least one sort key; `spacing(2 nt)` or `spacing(overlap: 5 nt)` |
| `E0517` | no `reference` although the protocol reads one | add `reference NAME` |
| `E0518` | `sample` file not found (looked up by `check`, relative to the protocol file) | correct `file:` or put the table there |
| `E0519` | `sample` file lacks an `ids`/`value` column, or the value column is not numeric | the header's column names; `.csv` in the name of a comma-separated table |
| `E0520` - `E0527` | `relax`: empty or more than 8 levels; threshold not a count; entry not a simple bound; nothing or several things to replace (split `a and b` into two `require`); tighter than what is in force; bounds not literal; step other than `spacing`; `select` holds a step `relax` cannot combine with | `references/upl/language.md`, relax |
| `E0530` - `E0532` | `experiment`: a line twice, or `wash` without `hybridize`; a thermodynamic call with no target type (`literal()` source); `target:` on `hairpin_dg` / `dimer_dg` | one line each; write `target rna` or `target dna`; remove the argument |
| `E0533` - `E0535` | `expression:` on an off-target measurement with `scope: genome`; `offtarget_pool(min_value:)` on a measurement without `expression:`; `seed: one_mismatch` with `seed_floor` below 12 nt | `references/upl/catalogue.md` |
| `E0528` | `search: budgeted` with `method: end_to_end` | remove `search`; the end-to-end search is always complete |
| `E0115`, `E0539` | a transcript targeted twice (also `"ENST1"` beside `"ENST1.4"`); an empty id or one with a space | one target per transcript; the GTF `transcript_id` |
| `E0540` | `target cdna` (or `target: cdna` in a call) with a `genome()` or `literal()` source: first-strand cDNA exists only of a transcript | source `mrna()` / `cds()` / `utr()`; else `target dna` (genomic DNA) or `target rna` / `target dna` for a literal |
| `E0545` | `junction_distance` / `junction_overhang` of something that is not `site` or a site part | pass `site` or `site.PART`; they measure a position, not a sequence |
| `E0546`, `E0547` | a junction measurement with a source or target that has no exon structure (`utr`, `genome`, `literal`, a `sequence` or `region` target), or with `gene` targets and `transcripts: all` | `mrna` or `cds`; `transcripts: mane`, `canonical` or a list, or `transcript` targets |
| `E0550` | a `subject_*` measurement got the site (sense) and an RNA subject: it would measure the wrong strand. Under `target cdna`: it got `rc(site)` and a transcript read as cDNA | the fix: `rc(...)`; `s` is the oligo. Under `target cdna` the oligo is the sense sequence: remove the `rc` |
| `E0551`, `E0553` | the sequence of `rna`/`dna`/`dsdna` is not a literal or `seq` table column; the id of `transcript(...)` is empty or has a space | a subject is fixed per target |
| `E0552` | a `subject_*` measurement has no subject for any target (`sibling_targets()` without two transcript targets of one gene) | name a subject that exists |
| `E0408`, `E0409` | two modifications on one site (the same base, the same bond, one boundary twice); a position, or a `start`, beyond the shortest oligo or part of some target | one per site; count from 1 at the 5' end, within the part when `of:` is given |
| `E0554`, `E0555` | `of:` or `boundary` names something the oligo does not concatenate as a named part (it is inside `rc(...)`, a slice or a conditional, or not in the oligo); the two parts of `boundary` are not neighbours, or an empty part may lie between | `part arm = ...` and `oligo probe = binding + arm`; name the two parts that touch |
| `E0556`, `E0557` | a position rule names no site (an empty list, `each("T")` on a fixed sequence without T); two rules on one region whose sites cannot be told apart before the run (`every(4)` next to `each("T")`) | another rule or letters; put the two on different parts, or use numbers |
| `E0558`, `E0560` | a `text` column read outside a modification name, or declared as a list; a name that is empty, has a space at an end or a control character | `text` holds names of dyes and labels only: sequences are `seq` |
| `E0559` | a position argument that does not fit: `at:` on an end, an internal `fluorophore` without `at:`, `each` with `after:`, `boundary` with `at:` or `of:` | the table of kinds in `language.md`; a kind in the wrong place (`blocker` at the 5' end, `anchor` in `internal:`) is `E0310`, which names the place it belongs to |
| `E0562`, `E0563` | a design-level oligo (`oligo NAME per ...`) reads `site`, a part built from it or a measurement; or `index` | it is built once, not per window: keep the window-dependent piece in the probe, or drop `per ...` |
| `E0564` | a design-level oligo reads a table column its level has no value for (`per design`: any column; `per row of T`: another table), or an oligo of a finer level | declare it `per row of TABLE` or `per target` |
| `E0565` | `emit` names a design-level oligo | remove it from `emit`: it is written to `<protocol>_design_oligos.tsv` |
| `E0566` | a measurement of a design-level oligo with a function that is not sequence-only (`mapped_genes`, `start`, `subject_dg`, an external function, ...) | use a sequence-only function (`gc`, `tm`, `fold`, `hairpin_dg`, `dimer_dg`, `duplex_dg`, `bound_fraction`, ...; the message lists them); the reference check is `W0610` at run |
| `E0567` | one `require` reads a design-level measurement and a measurement of a candidate, or two levels | write two `require`s |
| `E0568` | at run: an instance of a design-level oligo fails its `require`; the run stops before any window | change the sequence or the requirement; nothing is filtered |
| `E0569` | a design-level oligo or its measurement in a select step, `summary`, `experiment`, `relax`, or such a measurement read per candidate | those work on candidates; read the oligo itself by name in a probe or a measurement of the probe |
| `E0570` | `accept reference_hits` with an empty reason | write why the sequence may share runs with the reference |
| `E0571` | `accept reference_hits` on a `part`, a per-candidate oligo or a table without a sequence column | the reference check reads design-level oligos and table sequences only; remove the clause |
| `E0572` | `per element of T.c` on a column that is not `seq` / `seq[n]` | name the sequence column; one oligo per row is `per row of T` |
| `E0573` | a candidate reads an oligo built `per element of`, or the column is read at that level outside the oligo's own expression | draw one per unit with `distinct(T.c, index)` / `cycle`; measure the oligo, not the column |
| `E0574` | `cross_dg` / `cross_bound` in a measurement of a candidate | declare the set `oligo NAME per element of T.c` (or `per row of`); one pair is `dimer_dg(a, with: b)` |
| `E0575` | `distinct` with a list that is no list of sequences, or a second argument other than `index` | `distinct(T.list, index)`; an offset is written with `cycle` |
| `E0576` | `distinct`, and nothing in `select` bounds the units of a target (a step with `per:` bounds a group, not the target) | add `take_evenly(N)` or `take_best(N, by: ...)` without `per:`, after the grouped step |
| `E0577` | `select` may keep more units than the list of `distinct` holds (per target, or all targets against a table no target binds) | lengthen the list or lower the count |
| `E0578` | the list of `distinct` holds a sequence twice | remove the repeat |
| `E0579` | at run: `distinct` past the end of its list (the checker's bound should prevent it) | lengthen the list or keep fewer units; report it if the protocol checked cleanly |
| `E0537` | `transcripts: mane`, `canonical` or a list in a protocol without a `gene` target | remove it: a `transcript` target is tiled over its own transcript |
| `E0538` | `isoform_coverage` cannot read an emitted oligo, with a `transcript` target | as `W0021`; or remove the step |
| `E0850` - `E0859` | encoding: codebook words too close (`E0850`); imaging plan conflicts (`E0851` - `E0853`); readouts of used slots share `max_shared` nt (`E0854`); an HCR half or hairpins missing (`E0855`); a standard-library placeholder used (`E0856`, SABER); too few words for the targets (`E0857`); `NAME.readout(k)` without that codebook (`E0858`); a component table without `from` (`E0859`) | the message names the bits, rows or targets; `compiler/spec/encoding.md` 9 |
| `E0860` - `E0864` | `orthogonal(...)` generation: argument, value, too few sequences found, alphabet, a table that avoids itself | longer sequences or a larger `k`; `compiler/spec/encoding.md` 4.6 |
| `E0870` - `E0872` | `if`: branches not two sequences or two ints; a condition that is not a comparison of ints or of a measurement with a constant (measurement on the left); a condition on an index-dependent measurement | `if mod(index, 2) == 1 then A else B`; `if tm > 60 C then A else B` |
| `E0873`, `E0874` | count of `repeat`, modulus of `mod` or bound of `join(for ...)` not a constant int (a table column, `index`); more than 1024 copies | a literal or a loop variable; per-target counts: one branch per value with `if` |
| `E0875`, `E0876` | a loop variable hides a name; a conditional or `mod` that is not constant as an argument of `windows`, a measurement or a select step | rename; per-target numbers come from an int table column |
| `E0877` - `E0884` | templates: name of a built-in; parameter with a default, a wrong type or a second declaration; body reads something that is not a parameter (`site`, `index`, a table column: `E0879`); unread parameter; recursion; nesting over 16; body not a sequence or int; template named without a call | pass `site`, `index` and columns as arguments; `references/upl/language.md` |
| `E0896` | a list column of a table in a measure expression outside `min(E)` / `max(E)` of one argument; such a reduction without a list column, or inside another | `measure nearest = min(abs(pos - panel.at), otherwise: 1_000_000 nt)`; of several values write `min(a, b)` |
| `E0897` | two list columns in one reduction that are of two tables or differ in length in a row | columns of one table with as many elements in every row (`starts`, `ends`) |
| `E0898` | wrong arguments of `abs` / `min` / `max`: none, `abs` of several, `otherwise:` next to several values or not a constant | `abs(x)`, `min(a, b)`, `min(E, otherwise: 100 nt)` |
| `E0899` | a list of any length (`T[]`) declared for `seq` / `text`, or read outside a measure expression | `nt[]`, `int[]`, `float[]` and a reduction; for `cycle`, `distinct`, a slice or a step argument state the length (`seq[4]`) |
| `E0710` - `E0713` | unknown plugin or function; step used as a measurement; plugin needs a reference | paste the block of `uprobe-upl plugin describe NAME` |

## Warnings of `check` and `plan`

| Code | Meaning | Do |
| --- | --- | --- |
| `W0001` | measurement nothing reads and `summary(columns:)` does not list | list it in `columns`, require it, or delete it (it gets no column) |
| `W0002` - `W0004` | part, table or sample that nothing reads | a `sample` without `expression: NAME` on a `mapped_genes` has no effect |
| `W0005` | lower-is-better measurement (`fold`, `self_match`, `kmer_count`, `mapped_genes`) sorted `descending` (`order`, `by:` of `take_best`) | `ascending` |
| `W0006` | `pool_limit` next to `require m <= 1` | the pool rule needs `<= 2` or more to act; keep one of the two |
| `W0007` | `method: local` on a sequence below 22 nt | it never aligns: `end_to_end` |
| `W0008` | `strand: both` or `antisense` on a sense sequence | `sense` |
| `W0009` | concentration outside the plausible range | `390 nM` sodium -> `390 mM` |
| `W0012` | a `relax` level changes nothing | loosen a bound or remove the level |
| `W0013` | two or more targets bind one table row that gives a sequence to an emitted oligo | one row per target (barcodes); or `table t(...) shared { ... }` when meant (common amplifier) |
| `W0014` | table row that no target binds | bind it (`with TABLE ROW`) or delete it |
| `W0015` | requirement every value satisfies (`genes >= 0`, `gc <= 60`), or one bound of `in` outside the range | delete it; a percentage is `60 %` or `0.60` |
| `W0017`, `W0018` | `target` of `experiment` disagrees with the source (`target dna` on `mrna()`: for cDNA write `target cdna`); `duplex_dg`, `bound_fraction` or `offtarget_*` of a sequence with the target's own strand (`site` on RNA; `rc(site)` on cDNA) | state the target meant; measure the probe: `rc(site)` on RNA, `site` on cDNA |
| `W0016` | inline reference `reference NAME(fasta: ..., gtf: ...)`: runs only where those files are | fine for a one-off run; for a shared protocol `uprobe-upl genome add NAME --fasta ... --gtf ...` and `reference NAME` |
| `W0019` | `search: budgeted` on `mapped_genes(method: local)` / `mapped_sites`: faster, may miss sites | fine for screening; the default `exhaustive` when every off-target site must count |
| `W0020` | template that nothing calls | call it or delete it |
| `W0021` | `isoform_coverage` cannot read an emitted oligo (gene targets): the run will report `insufficient_data` | `rc(site)` / `rc(site.PART)` operands; `rc(site.b) + rc(site.a)` for `rc(site.a + site.b)` |
| `W0022` | a literal with an ambiguity code (`R`, `N` among bases, ...) in an emitted or design-level oligo | write the base; a literal of `N` only (placeholder, spacer) is not reported and must be replaced before ordering |
| `E0541` | `hybridize` names an oligo twice, or `probes` next to a name | write each name once; `probes` alone, or the names without it |
| `W0023` | an oligo named by `hybridize` (each name is judged) has the strand of its own target: only sense pieces of the site on an RNA target, or only `rc` pieces under `target cdna`. It cannot pair. With no name (no block, or `hybridize probes`): every emitted oligo is one sense copy of the window on an RNA target | RNA target: build the binding part from `rc(site)`. Probes on reverse-transcribed cDNA (padlock ISS, HybISS): `target cdna` in `experiment`, arms without `rc` |
| `E0580` | `complex`: fewer than 2 or more than 8 strands, a strand twice, `target` not first, or a strand that is no oligo | list oligos, `target` first; declare a part with `oligo` to make it a strand |
| `E0581` | an operand of `pair` is not a piece of exactly one strand (not found, or found more than once) | name the part the strand is built from, whole; give a repeated piece its own part |
| `E0582` | the two operands of a `pair` are not reverse complements as written | pair a part with its `rc(...)`: build one side from the other |
| `E0583` | a helix within one strand, or a part used by two helices | a complex holds helices between strands; hairpins are counted by `complex_fraction` itself |
| `E0584` | the helices do not connect the strands (also: no helix; `without:` removes the only link) | declare the missing helix or drop the strand |
| `E0585` | `junction:` missing or without `from` | `junction: 0 kcal/mol from "assumed, not measured"`, or the user's value and source; there is no default |
| `E0586` | `without:` names no strand of the complex | name a listed strand |
| `E0587` | `NAME * n` that cannot be used: n not a whole number >= 2, copies on the first strand or on `target`; or `complex_dg` of a complex with copies | `strands: [CARRIER, NAME * n]`; one site is `duplex_dg` of the paired part |
| `E0588` | the paired part does not stand exactly n times (without overlap) on the first strand | make n the number of sites, or build the carrier with one site per copy |
| `E0589` | copies, `complex_occupancy`, `then:` / `dilution:` or a strand with its own concentration on a complex that is not one helix between two oligos; or touching sites with a non-zero `junction:` | declare the copies as a complex of their own; measure a larger complex at conditions whose `strands:` names none of its strands, without `then:` |
| `E0590` | a key of `strands:` on `conditions` is no declared oligo | name an `oligo` (not a part, not `target`) |
| `E0591` | `dilution:` without `then:`, an empty `then:`, or a non-constant `dilution:` | `then: [STEP, ...], dilution: d` |
| `W0024` | under `target cdna`: `mapped_genes(rc(site), strand: sense)` counts transcripts that hold the reverse complement of the window, whose cDNA the probes do not bind | the fix: `strand: antisense`; clearer: `mapped_genes(site, ..., strand: sense)` |
| `W0026` | a thermodynamic measurement (`tm`, `fold`, `duplex_dg`, ...) of a sequence that carries `nucleotide(...)` or `spacer(...)` and scores it as unmodified DNA. Not given where `nucleotide("LNA")` is scored: `duplex_dg` / `bound_fraction` with `target: dna` or `cdna`, `dimer_dg`, `cross_dg`, `cross_bound`, `dimer_limit`. For LNA the message names the reason: an RNA target (no LNA/RNA parameters exist), a hairpin or fold, `tm`, the off-target and subject searches (their recall bound is for DNA). For a complex: one per measurement, at the measurement, naming it and every modified strand. Also printed by `conditions` for a protocol that reads an oligo with LNA | say so in the report: the real duplex is more stable (LNA) or interrupted (spacer). For LNA on a DNA or cDNA target use `duplex_dg` / `bound_fraction` with that target; no correction exists for the rest |
| `W0031` | an oligo `per target` / `per row of T` that reads no table column: every instance is the same | the fix: `per design` |
| `W0032` | `audit` / `conditions` with a protocol that has design-level oligos: they are not checked there | `uprobe-upl run` builds them and checks their requirements |
| `W0033` | an emitted or design-level oligo without a `modify` concatenates an oligo that has one: the modifications are not carried over | give the oligo its own `modify` with everything it carries; nothing to do when the copy is meant to be unmodified |
| `W0034` | `cross_dg` / `cross_bound` on a level with a single instance: the value is undefined and a `require` on it fails | measure a set of at least two; one pair is `dimer_dg(a, with: b)` |
| `W0035` | every `complex_fraction` / `complex_dg` / `complex_occupancy`: the model is uncalibrated (declared helices and the user's junction energy; or, evaluated as identical sites, one helix with no junction term). The value is not comparable with `bound_fraction` of one helix | expected; rank and compare with it, tell the user it is not a yield (`language.md`, Complexes) |
| `W0036` | a `complex` no measurement reads | measure it or remove it |
| `W0037` | `conditions` with a protocol that has complex measurements: they are not swept | the recommendation is from the two-strand quantities; `run` and `audit` evaluate the complex |
| `W0038` | every complex measurement evaluated as identical sites (copies, `complex_occupancy`, `then:`, a strand with its own concentration): an equilibrium of independent sites; kinetics, modified nucleotides, bridging not modelled | expected; tell the user the value does not say whether the complex survives a wash (`language.md`, Complexes) |
| `W0039` | `conditions` with a protocol whose `conditions` carry `strands:`: ignored | the sweep uses `probe` |
| `W0040` | a measurement that would score LNA reads a part whose LNA positions are not determined: several oligos concatenate the part with different LNA (an oligo without a `modify` counts), or the positions count from before the part over a part of variable length, or the sequence is `reverse(...)` of one with LNA. Scored as unmodified DNA | measure the oligo that is meant or a slice of it (`probe[1 .. 20]`); state the positions with `of:` the part |
| `W0045` | `min(E)` / `max(E)` over a `T[]` column without `otherwise:`, and a row has an empty list: undefined for its targets, every `require` on it fails | add `otherwise:` with the value an empty list means (far away: `1_000_000 nt`) |
| `W0610` | at run: a readout, a component or a design-level oligo shares a run with a transcript of the reference that reaches its threshold. The threshold grows with the reference and the sequence: 14 nt on a small reference; on the human transcriptome 18 nt for a 20-mer, 19 nt for a 30-mer, 21 nt for 72 nt, and the whole sequence for 15 to 17 nt. The line states the threshold and why | use another sequence; if it is meant to bind there, `accept reference_hits "reason"` on its table or oligo. A run under the threshold is not warned: read it in `reference_check` of `summary.json` |
| `W0611` | at run: `accept reference_hits` on a table or oligo none of whose checked sequences has a hit (a run that reaches the threshold of `W0610`; the line gives the longest run that fell short) | remove the clause |
| `W0850` - `W0853` | encoding: patent notice of HCR / SABER (copied to `summary.json` `notices`); slot load above 1.5 x the mean with `balanced(SAMPLE)`; spots per cell above `max_spots`; at run, an encoded target with fewer probes than `min_probes` | pass the notice on to the user; another assignment or plan; report the target |
| `W0101` | (plan) requirement that always holds | harmless; often a length requirement on a fixed length |
| `W0102` | (plan) requirement no candidate can pass | the design will be empty: fix the bound |

## At `run`: reference, plugins, execution

Run-time diagnostics point at the declaration they concern: the `reference` line (`E0600` -
`E0602`, `W0600`), the target, the `measure` or select step that needs a program, an index or
failed (`E0741` - `E0746`, `E0750` - `E0754`), in YAML the matching key (`genome`,
`attributes.<name>`). One shown as `--> FILE` without a line (JSON `"span": null`) concerns no
declaration (an output file that cannot be written, the plugin cache).

| Code | Meaning | Fix |
| --- | --- | --- |
| `E0600`, `E0601` | no registry found (the message lists the places searched), or the reference is not in it | `-g genomes.yaml`, `UPL_GENOMES`, or `uprobe-upl genome fetch`/`add`; the `E0601` message lists the names it has |
| `E0602` | FASTA or GTF missing or unreadable (plain gzip FASTA; bgzip without `.fai` and `.gzi`) | decompress, or `samtools faidx` |
| `E0603` | gene not in the annotation | targets are GTF `gene_name`s, case-sensitive; the message suggests names; `--continue-invalid` skips |
| `E0604` | region outside its sequence, or a sequence name the FASTA lacks (`chr1` vs `1`) | correct it; regions are never clipped |
| `E0605` | `transcripts:` does not fit (no tagged transcript, unknown id) | list transcript ids, or `transcripts: all` |
| `E0607` | the id of a `transcript` target is not in the annotation, or fits several versions | the message lists the transcripts of the stated gene; give the version |
| `E0608` | the transcript of a `transcript` target belongs to another gene than `of GENE` says | correct the id, or the gene |
| `E0609` | a transcript id is written with a version (`"ENST....3"`) and the annotation has another version of it, or gives none (a `transcript` target, `transcripts: [ids]`, a `transcript(...)` subject) | the message names the version found: check that transcript, then write that version, or leave the version out |
| `E0613` | a junction measurement, and `canonical` / `mane` found several transcripts for a gene target | list one id per gene, or use a `transcript` target |
| `E0614` | a junction measurement on a reference without introns (registered from a transcriptome FASTA) | junctions need a genome FASTA with its GTF; say that the design cannot be made on this reference |
| `W0606` | a target has no junction that counts (single exon, or `absent_from` leaves none): `junction_distance` and `nearest_junction` are undefined for it (as a `per:` key: all its units are one group) | expected for single-exon genes; otherwise loosen `absent_from` (`sibling_targets()` instead of `sibling_transcripts()`) and report it |
| `W0607` | a target's transcript has a gap between two exons shorter than `min_intron` (default 20 nt): not a junction, listed once per run with position and coordinates | expected for annotation devices (frameshift, sequence correction); tell the user which targets, and that windows across the gap are still cut: add a `require` on `start(site)` / `end(site)` to keep off it. Only if the gap is a real junction, state `reference NAME(min_intron: N nt)` |
| `E0620`, `E0621` | a `transcript("ID", of: GENE)` subject (or one in `absent_from:`) is not in the annotation, or belongs to another gene | correct the id (give the version) or the gene |
| `E0622` | a subject has no sequence: it names an invalid target | fix that target; `--continue-invalid` does not skip this |
| `W0602` | `mane` used the canonical transcript (no `MANE_Select` tag; every non-human gene) | expected outside human; say which transcript was used |
| `W0603` | one gene name on several genes or loci, tiled together | list the transcript ids of the locus meant |
| `E0720` - `E0723` | plugin not registered, lacks the function, signature differs, did not start | `uprobe-upl plugin add`, `plugin describe`, register again after editing it |
| `E0750` | program not installed | install it, set `UPL_TOOLS_DIR`, or `--backend native` for Bowtie 1 and Jellyfish |
| `E0751` | index not built | run the printed `uprobe-upl reference build ...` command, or `run --build-missing` |
| `E0752` | index built from other FASTA/GTF files | delete the index and build again |
| `E0755` | transcriptome index (under `indexes:` or without its `.upl.json`) whose records are not `<gene_id>_<transcript_id>`: built from a plain transcriptome FASTA, so every transcript would count as a gene | remove it from `indexes:` and `reference build NAME --index bowtie` (or `native`); or `genome add NAME --transcriptome FASTA --records TABLE` (`references-setup.md` 5) |
| `W0752` | the record names of such an index could not be checked (`bowtie-inspect` missing) | install it with the aligner |
| `E0754` | expression table of a `sample` unusable (file, column, no gene of the annotation listed) | path relative to the protocol; `ids`, `value` are column names; right species and id type |
| `W0741` | candidates dropped by `on_error: drop` of an external measurement | read the plugin's message; `on_error: fail` to stop instead |
| `W0756` | `exempt: copies()` exempted no gene for a target whose windows hit other genes; the message gives the largest share and its gene, or the copies kept as coding / without biotype | `concepts/specificity.md`: tile `cds()`, lower `shared:` and say so, or report the gene |
| `W0751` | `--backend native` or `auto`, and `cross_hybridization` (default `search: seeded`) runs on blastn: its filter is calibrated to blastn | none needed; `search: exhaustive` runs in process but finds more conflicts |
| `E0760` - `E0762` | `--locked`: no lock file; an input differs from the lock; the table differs | run once without `--locked`; restore the input |
| `W0762` | `lock diff`: the runs used equivalent back ends (Bowtie 1 / Jellyfish, `--backend native`) and their tables have the same checksum: same result expected, exit code not affected | none needed |

## Findings of `audit` (given probes)

Details and the rest of the range: `audit.md`.

| Code | Meaning | Fix |
|---|---|---|
| `E0820` | the probe pairs with no target searched | check gene, species, sequence; the suggestion says where its site occurs |
| `E0821` | wrong orientation (an RNA probe given as the sense sequence) | use the reverse complement |
| `E0822` | a requirement fails (value, bound, margin, protocol line) | replace the probe by a new run |
| `E0823` | select-step conflict: overlap, cross-hybridising pair, pool limit | drop or replace one probe of each conflict |
| `E0824`, `E0825` | pairs with another target than stated; stated target unknown | correct the target, or replace the probe |
| `W0820`, `W0821` | mismatches to the target; flank/readout differs from the protocol | check the reference and the protocol's tables |
