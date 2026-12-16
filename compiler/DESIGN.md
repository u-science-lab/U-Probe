# U-Probe as a probe compiler: design proposal

Status: draft for discussion (branch `Nanguage/probe-compiler`, started from release 0.7.0).
Sections marked **Open** need a decision.

**Decided: two front ends.** U-Probe protocol YAML and UPL are both supported for good. The
compiler has one entry for protocols (crate `upl-front`) that reads either and yields the same
checked protocol; a YAML user runs `uprobe-upl run -p protocol.yaml` as a replacement for
`uprobe run` and gets the table Python writes, with diagnostics at the YAML file, without
seeing UPL. Section 4.0 and `spec/yaml.md` describe it; where the text below says "the YAML is
migrated", read: the YAML front end translates it on every run, and `migrate` remains the
explicit translation for those who want to move to UPL.

## 1. Why a compiler

U-Probe 0.7.0 is a pandas pipeline with a validator in front of it. The protocol YAML is already
a small language, but it is held as an untyped dict:

- the same rules are checked three times (normalisation, `validate`, and again at run time);
- defaults depend on the genome entry, on which tools are on `PATH`, and on name suffixes;
- a filter on a column that does not exist is skipped without a message;
- the meaning of an attribute or filter depends on DataFrame columns that exist only at run time;
- `encoding` has no schema; expressions index into arbitrary YAML values;
- probes that use `probe_index` are built twice, by a special case in the driver.

A compiler turns each of these into a stage with a defined input and output:

| Compiler stage | What it gives U-Probe |
|---|---|
| Parsing into a syntax tree with source positions | Every message points at a line and column |
| Name resolution and type checking | A wrong name, unit or part length is an error before any genome is opened |
| An explicit intermediate representation (a design plan) | Defaults are visible (`uprobe explain`); no behaviour depends on the machine |
| Plan optimisation | Cheap filters run before expensive measurements; identical sequences are measured once |
| Back ends | The same plan runs with external aligners or with built-in search |
| A lock file | Tool versions, index checksums and resolved defaults are recorded with the output |

## 2. Goals and non-goals

Goals:

1. A source language of its own, readable by a biologist and easy for an agent to write correctly.
2. Static checking: everything that can be known without the genome is checked without it.
3. Deterministic output: same source, same references, same lock file → same probes, byte for byte.
4. One self-contained binary; external tools are optional back ends.
5. Machine-readable diagnostics and plans, so an agent can repair a protocol from the message alone.
6. A migration path: every 0.7.0 protocol can be translated, and the nine bundled templates give
   the same probes as 0.7.0 on the test genomes.

Non-goals for the first version: the web server, the HTML report beyond what the summary needs,
barcode generation, genome download (kept in Python or ported later).

## 3. Source language

Working name: **UPL** (U-Probe language), files `*.upl`. The syntax below is a strawman to react
to, not a specification.

### 3.1 Design rules

- **Declarative, order-free.** Declarations can appear in any order; the compiler sorts them.
- **One way to write each thing.** `uprobe fmt` prints the canonical form. An agent that writes a
  non-canonical file gets it normalised, not rejected.
- **Small.** About a dozen keywords, one expression grammar. No loops, no user functions in v1.
- **Typed, with units.** `37 C`, `390 mM`, `25 nt`, `10 %` are literals. `tm >= 37` without a unit
  is an error.
- **No hidden defaults.** Anything the compiler fills in is shown by `uprobe explain` and written
  to the lock file. A default never depends on the machine.
- **Names are checked.** A requirement on a measurement that does not exist is an error.
- **Citations are part of the language.** A value can carry `from "<source>"`, kept in the output,
  which replaces the free-text `meta.parameter_sources` block of the templates.

### 3.2 Example: smFISH (translation of `smfish_stellaris.yaml`)

```upl
protocol smfish_stellaris

reference hg38
targets   GAPDH

conditions hyb {
  temperature 37 C
  sodium      390 mM
  formamide   10 %
  probe       2.6 nM
}

// 20-nt windows over the MANE Select mRNA, one step apart
site = windows(mrna(transcripts: mane), length: 20 nt, step: 1 nt)

oligo probe = rc(site)

measure gc    = gc(site)
measure tm    = tm(probe, at: hyb)
measure genes = mapped_genes(site, mismatches: 2, strand: sense,
                             exempt: copies(kmer: 30, shared: 0.5))

require genes <= 1
require gc in 0.40 .. 0.60
require tm >= 37 C

select {
  order genes ascending
  spacing 3 nt
  take 48 per target, evenly spaced
}

emit probe
```

### 3.3 Example: split-initiator pairs (translation of `hcr_v3.yaml`)

```upl
protocol hcr_v3

reference hg38
targets   ACTB with amplifier B1,
          GAPDH with amplifier B2

table amplifier {            // typed table: every row has the same columns
  //   init1                 spacer1  spacer2  init2
  B1 { "GAGGAGGGCAGCAAACGG"  "AA"     "TA"     "GAAGAGTCTTCCTTTACG" }
  B2 { "CCTCGTAAATCCTCATCA"  "AA"     "AA"     "ATCATCCAGTAAACCGCC" }
} from "Choi 2018, SI Table S1"

// a 52-nt site made of three named parts
site = windows(mrna(transcripts: mane), parts: [left 25 nt, gap 2 nt, right 25 nt])

oligo odd  = amplifier.init1 + amplifier.spacer1 + rc(site.left)
oligo even = rc(site.right) + amplifier.spacer2 + amplifier.init2

unit pair = [odd, even]      // the two oligos are selected and reported together

// a gene counts only if both halves have a site on one of its transcripts
measure genes = mapped_genes(pair, binding: [site.left, site.right], mismatches: 2)

require genes <= 1

select {
  spacing 2 nt from "Choi 2018 SI probe tables"
  take 20 per target
}

emit pair
```

### 3.4 What changes relative to the YAML

| 0.7.0 YAML | UPL | Reason |
|---|---|---|
| `encoding:` free-form dict indexed in expressions | `table` with declared columns, bound to targets by `with` | Lookups are checked; a missing row or column is an error with a location |
| `extracts.target_region` + `layout` | `windows(source, …)` with named `parts` | One construct; part names are in scope as `site.left` |
| `probes.<name>.template` + `parts` + `expr` (Python `str.format`, Python slices) | `oligo name = expr` with `+`, `rc()`, `[a..b]` slices (1-based, inclusive, in nt) | No Python semantics; the length of every oligo is known statically when part lengths are fixed |
| `attributes:` with `type:` and a `target:` string | `measure name = fn(args)` | Arguments are type-checked; the unit of the result is known |
| `post_process.filters` conditions parsed by regex | `require <boolean expression>` | Real expressions (`and`, `or`, `in a .. b`); unknown names are errors |
| Fixed `STEP_ORDER` regardless of YAML order | `select { … }` runs top to bottom | What is written is what happens |
| `probe_index` special case | `index` is available only inside `emit`-time expressions | The two-phase build becomes a rule of the language |
| `meta.parameter_sources` | `from "<source>"` on any value | Provenance travels with the value |
| Unknown top-level key: warning | Syntax error | Typos cannot be silently ignored |

### 3.5 Why this suits agents

- The grammar is small enough to put in a prompt (target: one page of EBNF plus one example).
- Errors carry a stable code, a position, the expected type and, where it is unambiguous, a fix
  (`E0312 unknown measurement 'gene'; did you mean 'genes'?`). `uprobe check --json` returns them
  as data.
- `uprobe explain --json` returns the resolved plan, so an agent can verify what will run before
  spending minutes on alignment.
- `uprobe fmt` removes formatting as a source of diffs between agent runs.

**Open:** keyword spelling and whether blocks use braces or indentation. Braces are proposed:
indentation-sensitive syntax is a common source of agent errors when text is re-wrapped.

## 4. Compiler architecture

```
 source.upl
    │  lexer, parser (lossless syntax tree, error recovery)
    ▼
 syntax tree ── fmt, editor support
    │  name resolution, type and unit checking, table schema checks
    ▼
 checked protocol (HIR) ── check: all diagnostics that need no reference data
    │  lowering; defaults made explicit
    ▼
 design plan (IR: typed dataflow graph) ── explain
    │  optimisation passes
    ▼
 physical plan ── binding to the reference (registry, indexes, tool versions) → lock file
    │  execution (parallel per target, batched per back end)
    ▼
 probes.tsv, summary.json, lock file
```

### 4.0 Two front ends

```
 protocol.upl ─── parse ─────────────────────────────────────┐
                                                             ├─► checked protocol (HIR) ─► plan ─► ...
 protocol.yaml ── translate (upl-migrate) ─► UPL text ─ parse ┘
                    │                                          diagnostics are mapped back to the
                    ├─ source map: UPL offset → YAML key path  file the user wrote (YAML key, line,
                    └─ the 0.7.0 column list of the protocol   column; YAML vocabulary)
```

- `upl_front::load(path, options)` decides the format (extension; `--format`; the content as a
  last resort, with a note), and returns the checked protocol, the source map and the output
  profile. `check`, `explain`, `plan` and `run` take either format; `fmt` is for UPL;
  `migrate` prints the translation.
- The YAML front end is a translation to UPL text, not a second checker: one language
  definition, one set of rules. What makes it a front end and not a converter is that the
  generated text is never the user's problem: every declaration it writes carries the YAML
  path it came from, and every diagnostic of a later stage is shown at that YAML key.
- The output profile belongs to the front end: `upl` (the table of `spec/summary.md`) for UPL
  input, `uprobe` (the table of `uprobe run`: its column names, set, order and number
  format) for YAML input. The executor is the same; only the table writer differs
  (`upl_exec::uprobe`).
- Where Python and UPL disagree (letter case of the output, attributes nothing reads), the
  `uprobe` profile follows Python and the `upl` profile follows UPL; the remaining
  differences are listed in `spec/yaml.md` 5.

### 4.1 The design plan (IR)

A typed dataflow graph over a table of candidates. Node kinds:

| Node | Scope | Notes |
|---|---|---|
| `Extract` | per target | genome region, spliced transcript, exon/CDS/UTR segments, literal sequence; emits candidate sites with coordinates |
| `Build` | per candidate | pure sequence expression; length often known statically |
| `Measure` | per unique sequence, or per set for aligner-based measurements | declares cost class (cheap / fold / align) and what it reads |
| `Filter` | per candidate | boolean expression over measurements |
| `Select` | per target or whole set | ordering, spacing, take-N, cross-hybridisation, homogeneity |
| `Finalize` | per target | assigns `index`, builds index-dependent oligos, re-measures only what depends on them |
| `Emit` | whole set | output tables and summary |

### 4.2 Optimisation passes

1. **Static evaluation**: constant folding, static oligo lengths, length and alphabet checks.
2. **Dead measurement elimination**: a measurement that nothing reads or reports is not computed.
3. **Filter ordering**: filters that depend only on cheap measurements run before fold and align
   measurements are computed. Results are unchanged because filters are conjunctive; the order
   of rows is preserved.
4. **Deduplication**: one evaluation per distinct sequence (0.7.0 does this per attribute; here
   it is a property of the plan).
5. **Batching**: all sequences that go to one aligner index are sent in one call.
6. **Explicit two-phase build**: only `Finalize` nodes are re-evaluated after selection.

Every pass must preserve the result exactly; this is tested by running each plan with and without
optimisation.

### 4.3 Diagnostics

One diagnostic type: code, severity, primary span, secondary spans, message, optional fix.
Rendered as text for people and as JSON for agents. Codes are stable across versions and
documented one per page. Run-time conditions (no candidate left after a stage, target not in the
annotation) use the same type and reuse the warning codes of the 0.7.0 `summary.json`.

## 5. Implementation language

**Recommendation: Rust.** C++ is the alternative; the trade-off is about external tools.

| Aspect | Rust | C++ |
|---|---|---|
| Linking C libraries (ViennaRNA `libRNA`, primer3 thermodynamics, htslib) | Straightforward through a C interface; a build script per library | Direct include; slightly less work |
| Linking C++ libraries (Jellyfish, SeqAn, SDSL, NCBI toolkit) | Needs a C shim or a bridge layer per library | Direct; clear advantage |
| Bowtie, Bowtie 2, BLAST+ | Programs, not libraries: called as processes | Same: called as processes; embedding their source means maintaining a fork |
| Writing the compiler itself (syntax tree, IR, passes) | Sum types and pattern matching; mature crates for lossless parsing and diagnostics | Workable, more boilerplate; fewer ready-made pieces |
| Distribution | One static binary per platform; `cargo` | CMake plus system or conda libraries on each platform |
| Embedding U-Probe in other software | C interface, Python module, WebAssembly from one code base | C interface and Python module; WebAssembly harder with native dependencies |
| Code written largely by agents | The compiler rejects whole classes of memory and threading errors | Those errors surface at run time |

The deciding fact is that the tools U-Probe depends on most (Bowtie, Bowtie 2, BLAST+) are not
libraries in either language. What can be linked is C (ViennaRNA, primer3), which both languages
handle. C++ wins only if the plan is to link deep into C++ code bases such as SeqAn or the NCBI
toolkit. The proposal instead is to replace those dependencies over time (section 6), which
removes the advantage.

## 6. External tools

A back-end interface per capability, with more than one implementation:

| Capability | 0.7.0 | Phase 1 (parity) | Phase 2 (self-contained) |
|---|---|---|---|
| Tm, RNA/DNA ΔG | primer3-py, hand-coded tables | Native nearest-neighbour code, checked against primer3 | same |
| Folding (MFE) | ViennaRNA Python module | ViennaRNA C library, optional feature | same; licence terms to check before bundling |
| All sites within N substitutions (transcriptome) | `bowtie -v N -a` | Bowtie process | Built-in FM-index search: exhaustive by construction, no process start-up |
| Local alignment to genome | `bowtie2 -k 100` | Bowtie 2 process | Keep as optional back end |
| k-mer counts | Jellyfish process | Jellyfish process | Built-in counting index |
| All-vs-all oligo complementarity | `blastn-short` | BLAST+ process | Built-in seeded alignment (set sizes are small) |
| FASTA, GTF | pyfaidx, pandas (about 23 s to parse a human GTF) | Native readers with a binary annotation cache | same |

The lock file records which back end produced each measurement, with its version. A plan that
needs a back end that is not installed fails at binding time with the install hint, before any
work is done.

## 7. Compatibility and testing

- YAML protocols are a permanent input (`spec/yaml.md`): `uprobe-upl run -p protocol.yaml -g
  genomes.yaml -o DIR` takes the flags of `uprobe run` and writes its table. The differential
  suites run every protocol in both modes; in YAML mode the table is compared with Python's
  byte for byte (`spec/parity.md` 1b).
- `uprobe-upl migrate protocol.yaml` writes the equivalent `.upl`. The nine bundled templates are the
  first test of the language: each must translate without loss.
- **Differential tests**: for every template and every test protocol, on the test genomes in
  `tests/examples/`, the Rust output must equal the 0.7.0 output (probe sequences, order, and
  measurement values to a stated tolerance). 0.7.0 has no golden files; they will be generated
  from the Python implementation once and checked in.
- Known behaviours of 0.7.0 that will **not** be reproduced are listed explicitly (for example
  silently skipped filters); each one is a diagnostic in the new implementation.
- `summary.json` keeps schema version 1 fields where they still apply, so the skill's
  `check_probes.py` and the benchmark scorer keep working.
- The Python package stays the released product until parity is reached. The benchmark result in
  the manuscript is tied to 0.6.2 and is not affected.

## 8. Proposed crate layout

```
compiler/
  crates/
    upl-syntax     lexer, parser, syntax tree, formatter
    upl-check      names, types, units, diagnostics
    upl-plan       IR, lowering, optimisation passes, explain
    upl-seq        sequence type, rc, thermodynamics, composition measures
    upl-ref        FASTA/GTF readers, transcript models, window extraction
    upl-backends   aligner, k-mer and folding back ends
    upl-exec       execution, selection algorithms, output writers (profiles upl and uprobe)
    upl-migrate    U-Probe YAML -> UPL text, with the source map and the 0.7.0 column list
    upl-front      the entry for protocols: format detection, both front ends, diagnostics
                   mapped to the user's file, output profile
    uprobe-cli     check, fmt, explain, plan, run (YAML or UPL), migrate
```

## 9. Milestones

| | Deliverable | Depends on reference data |
|---|---|---|
| M0 | Language agreed: grammar, the nine templates written by hand in UPL | no |
| M1 | `check`, `fmt`, `explain`, `migrate`; diagnostics with codes | no |
| M2 | `run` for literal targets with native measurements; differential tests | no |
| M3 | Genome and transcript extraction; aligner back ends; off-target and expression rules | yes |
| M4 | Selection steps and optimisers; `summary.json` parity; lock file | yes |
| M5 | Skill rewritten for UPL; benchmark re-run on the compiler | yes |

## 10. Open questions

1. Language choice (section 5).
2. Syntax details (section 3.5), and the name of the language.
3. ~~Whether v1 needs user-defined functions or modules.~~ **Decided:** no user functions;
   `import NAME, ... from "file.upl"` of tables, conditions, `extern` blocks and sequence
   constants from `library` files (`spec/import.md`). Still open: tables read from CSV/TSV
   files (the natural spelling `table t(...) from "panel.tsv"` collides with `from` as a
   citation), and whether `sample` declarations should be importable (base directory of
   their `file:`).
4. How the work is coordinated with ongoing Python development on `main` (0.7.0 added three
   optimisers on 2026-12-12 to 14): which side owns new features until parity.
5. Whether the off-target rules (exempt copies, expression weighting, per-oligo units) are
   frozen as a specification first. They are the part most likely to diverge between the two
   implementations.
6. `relax` (`spec/upl.md` 16) keeps earlier units and only fills. Open: (a) rules for keeping
   earlier units in `pool_limit`, `take_uniform`, `cross_hybridization`, `avoid_clusters` and
   plugin steps (today `relax` is rejected next to them, `E0527`); (b) relaxing a bound read
   from a table column (per-target relaxed values) and dropping a requirement altogether
   (`require not homopolymer`); (c) whether a `relax` threshold above the `take_evenly` count
   deserves a warning; (d) a Python counterpart, so that YAML protocols can relax too.
7. `run --locked` (`spec/lock.md`): whether a platform difference should become an error once
   float last digits are proven identical across architectures (`spec/real-genome.md`), and
   whether locked runs should recompute a sample of cached plugin results (`spec/extern.md`).

