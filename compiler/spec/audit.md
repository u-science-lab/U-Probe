# Probe audit (`uprobe-upl audit`)

Checks a given probe set (a published set, a commercial pool, an old lab set, or a design of
this compiler) with the same measurements design uses, and reports what fails, where, by how
much, and a suggestion. The thresholds come from a protocol (UPL or U-Probe YAML), or from the
default checks of section 4.

```
uprobe-upl audit PROBES [-p PROTOCOL.upl|PROTOCOL.yaml] [-r REFERENCE] [--target GENE ...]
                 [-g genomes.yaml] [-o OUTDIR] [--format text|json|tsv] [--strict]
                 [--seq-column C] [--name-column C] [--target-column C] [--as COLUMN]
                 [--conditions "..."] [--show-protocol] [--backend native|external|auto]
                 [--build-missing] [-t N] [--cache-dir DIR]
```

Code: `upl-exec::audit` (the checks), `uprobe-cli::audit` (input, report). The measurements are
the executor's own (`measure_any`, the select-step conflict search of `cross_hybridization`,
`pool_limit`, ...): there is no second implementation of any measure.

A protocol with design-level oligos (`upl.md` 21): the audit works on the probes of the
candidates. It does not build, measure or check the design-level oligos and says so on
standard error (`W0032`); a design-level oligo that a probe reads is part of that probe's
construction as in `run`.

Complex measurements (`complex_fraction`, `complex_dg`, `complex_occupancy`; `upl.md` 23)
of the candidates are computed as in `run`, by the same code, and are columns of the
audit table; they carry the same `W0035`, and `W0038` where they are evaluated as
identical sites (`upl.md` 23.5).

LNA (`upl.md` 7.2) is scored as in `run`: the plan of the protocol holds the masks, and
the audit evaluates them on the given probes (tested: the values of a design equal those
of the run that made it).

## 1. Input

`PROBES` is FASTA or a table.

- FASTA: `>name target=GENE` (also `gene=GENE`); the rest of the header is ignored. A record
  without a target is searched on `--target`, else on every target of the protocol.
  A `transcript` target of the protocol (`upl.md` 5.1) is named by its target name
  (`target=RAC1_skip`), in a FASTA header and in a table alike: the probe is placed on that
  transcript, and the off-target requirements take the stated gene as the target's own. A
  stated name that is not a target of the protocol is still read as a gene name.
- A table with a header, tab- or comma-separated (by extension, else by content). Columns:
  - sequence: `--seq-column`, else `sequence`, `seq`, `oligo`, `probe_sequence`,
    `oligo_sequence`, `probe_seq`, else the first column named after an emitted oligo or a
    part of the protocol (a design table: `probe`, `padlock`, ...);
  - name: `--name-column`, else `name`, `probe_id`, `probe_name`, `id`, else `TARGET_INDEX`
    from `target` and `index`, else `rowN`;
  - target: `--target-column`, else `target`, `gene`, `gene_name`, `target_gene`;
  - `index`: the unit number (`index` in the protocol: barcodes, readout cycles);
  - `start`: where the window starts on the target, 1-based; chooses among the copies of a
    repeated site (section 2);
  - columns named after other oligos or parts of the protocol: given parts (section 2).

A table written by `uprobe-upl run` is read as it is. An input without a sequence column is a
usage error (exit 2) that lists the columns.

Sequences are upper-cased; `U` is read as `T`; white space is dropped. An empty sequence or
one with letters outside the IUPAC nucleotide codes is `E0826`; two probes with the same sequence are `W0825`.

## 2. Matching a full-length oligo to the protocol

A given oligo is the whole molecule (binding region plus flanks, readouts, primers, spacers),
not the window. The audit finds the window and the construction that produce it, then measures
that window as design would, with the given molecule in place of the built one.

1. **Orientation of the protocol.** The emitted oligos (else the parts built from the site)
   say how the site is carried: as its reverse complement (`rc(site)`, an RNA FISH probe) or
   as itself (an Oligopaint homology). The given oligo must pair with the target in that
   orientation.
2. **Seed search.** Every 8-mer of the oligo and of its reverse complement is looked up in the
   target sequences (the protocol's extract: the transcripts or regions of its targets), and
   each hit is extended without gaps (score +1 per pairing base, -3 per mismatch, best
   stretch kept). Stretches of 10 nt or more within one window length of each other on the
   same strand form one placement: two arms of a padlock pair as one site. A stretch that
   overlaps another in the oligo is another placement (a copy of a repeat).
3. **Placement.** The placement with the most pairing bases wins; at least 15 (2 fewer than
   the oligo for an oligo shorter than 17 nt). Ties go to the one nearest the given `start`,
   then the first. The stated target is searched first; a placement only on another target
   of the protocol is `E0824`; one only in the other orientation is `E0821`; none is `E0820`.
   Further placements with the same score on the same target are noted (`W0828`): the probe
   binds every copy; the measurements are of the chosen one.
4. **Window and construction.** Around the placement the protocol's windows (every allowed
   length and layout of the site's parts, starts within 6 nt) are cut, and every build of the
   plan is evaluated on them, for each candidate unit number (the given `index`; else the
   probe's rank on its target; and all numbers when a built sequence reads `index`). Each
   built sequence of the candidate columns (the emitted oligos, then the named parts and
   oligos built from the site, or the column `--as` names) of the oligo's length is compared
   with the given oligo position by position (`N` matches anything). The best is the fewest
   differences, then the earlier column, then the given or own unit number, then the start
   nearest the given `start`, then the first window.
5. **Where the differences are.** Bases that come from the site are found by rebuilding the
   oligo from a site with every base changed. A difference at such a base is a mismatch to
   the target (`W0820`, positions 1-based on the given oligo); any other difference is in a
   flank, readout, primer or spacer (`W0821`: the oligo is not the one the protocol builds).
6. **No equal-length construction.** When no built column has the oligo's length (another
   layout, an extra base), the window under the placement is used and the given sequence
   replaces the first emitted oligo (`W0821`).

The matched column then holds the given sequence after each build, so every measurement of
the oligo (Tm, fold, cross-hybridisation) is of the molecule the user has; measurements of the
site or of parts built from it are of the target. A probe that pairs nowhere, in the wrong
orientation, or with no target in the reference is measured on a window made of its own
reverse complement (or itself, for a protocol that carries the site as itself), so its
sequence measurements and off-target searches still run.

For a design of this compiler the given oligo is the built one, and the audit's table of the
probes (`<stem>_audit_probes.tsv`) equals the design's table, value for value (tested). The
audit skips the plan passes that would drop measurements no requirement reads, so its table
can have more columns than the design's (a measurement a YAML protocol computes but no filter
uses).

## 3. Checks of a protocol

The plan is compiled with the passes `cse`, `finalize` and `batch` (no `fold` of constant
requirements, no `dead`, no `filters`), and walked once over the probes.

The audit reads the plan, not the `experiment` block: the thermodynamic calls arrive with
their `at:`, `target:` and `wash:` filled in, and a `dimer_limit` that leaves `oligos:` out
has the oligos that `hybridize` names, all of them when it names several (`hybridize odd,
even at hyb`; `upl.md` 18). Nothing else of the audit depends on those names.

- **`require`**: every item of every requirement is evaluated per probe. A failing item is
  `E0822` with the measured value, the bound as written, the margin (how far outside the
  bound, in the unit of the bound), and the protocol span. For off-target counts the
  suggestion names the genes and mismatches from the measurement's detail column (`... occurs
  in PCCOPY (perfect match), PARA2 (1 mismatch)`).
- **Select steps** are checks that report instead of removing:
  - `spacing(gap)`: two probes on one target whose windows are closer than `gap` (overlap,
    or fewer bases between them); `E0823` naming both.
  - `cross_hybridization(...)`: the step's own pair search, on the oligos it names; each pair
    over the threshold is `E0823` naming both.
  - `dimer_limit(...)` (`thermo.md` 11): the step's pair energies at the protocol's
    conditions; each pair bound at or above `max_bound` (a probe with itself included) is
    `E0823` naming both, bound `max_bound: X %`. The thermodynamic measurements are evaluated
    like any other.
  - `pool_limit(...)`, `avoid_clusters(...)`, `isoform_coverage(...)`: the probes the step
    would drop, `E0823`.
  - `take_evenly`, `take_uniform`, `take_best(count)`: a note (`W0824`) when a target has more
    or fewer probes than the count; never an error.
- The measurements against named subjects (`upl.md` 9.1) are evaluated like any other, on
  the oligo of the probe as given. A target that a subject names (`target(NAME)`, the
  `transcript` targets for `sibling_targets()`) is kept and bound although no probe states
  it: its sequence is what the probes are measured against.
- `relax` levels are not evaluated (`W0827`); the strict requirements are.
- External measurements (plugins) run as in design; a measurement that cannot be computed for
  a probe is `W0826`.

Every finding of a protocol is an error, except binding mismatches and structure differences
(warnings) and counts (notes).

## 4. The default checks

Without `--protocol` the audit generates a UPL protocol (`--show-protocol` prints it) and runs
it through the same code. The given oligo is the oligo `probe`; its site is the stretch of
target it pairs with (no construction is matched, so no `W0821`).

| Measurement | Requirement | Level |
|---|---|---|
| `binding_gc = gc(binding)` | `in 0.35 .. 0.65` | warning |
| `binding_tm = tm(binding, at: hyb)` | `>= 37 C` | warning |
| `binding_homopolymer = max_homopolymer(binding)` | `<= 4` | warning |
| `probe_fold = fold(probe, at: hyb)` | `<= 5 kcal/mol` | note |
| `mapped_genes_end_to_end = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)` | `<= 1` | error |
| `mapped_genes_local = mapped_genes(site, method: local, strand: sense)` (oligos of 22 nt or more) | `<= 1` | warning |
| `site_kmer_count = kmer_count(site, k)`, `k` = shortest oligo clamped to 12..18 nt | `<= 4` | warning |
| `spacing(0 nt)` | windows do not overlap | warning |
| `cross_hybridization(oligos: [probe])` | no pair over 80 % identity on 10 nt | warning |

Conditions: `temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %` (`--conditions`
changes them); Tm is the nearest-neighbour Tm of the executor's `tm` (`spec/upl.md`, catalogue)
under these conditions, of the binding region against its complement.

Targets: the genes the probes state, plus `--target`; with a reference but no target at all
the audit stops (exit 2). Windows: lengths from 12 nt to the longest oligo, on all transcripts
of the targets (`mrna(transcripts: all)`).

Without `--reference`: only sequence checks (GC, Tm, homopolymer, fold, cross-hybridisation),
no placement; every probe is `unplaced`.

`cross_hybridization` uses the exhaustive in-process search (`spec/cross-hybridization.md`)
unless `--backend external`.

## 5. Output

- Standard output, `--format text` (default): a header (probes, checks, reference), the counts
  (errors, warnings, notes, probes without errors or warnings), then **by probe** (placement:
  `TARGET:START-END as COLUMN`, then each finding with its location in the protocol and the
  suggestion), then **by issue** (each code and rule with the probes it concerns and the
  protocol excerpt).
- `--format json`: one object, `audit_version: 1`: `probes_file`, `protocol`, `checks`
  (`protocol` or `default`), `reference`, `summary` (`probes`, `errors`, `warnings`, `notes`,
  `probes_with_findings`, `passed`), `findings` (`code`, `severity`, `check`, `rule`, `probes`,
  `message`, `value`, `bound`, `margin`, `unit`, `suggestion`, `source` as `file:line:column`),
  `probes` (`name`, `sequence`, `stated_targets`, `placement` {`status`: `placed`,
  `other_target`, `orientation`, `not_found`, `no_target`, `unplaced`; `target`, `start`,
  `end`, `matched_as`, `index`, `mismatches`, `differences`, `measured`}, `values` (every
  measurement), indices into `findings`), `optimizer`, `notes`.
- `--format tsv`: one line per finding and probe: `probe site severity code check rule value
  bound margin unit message suggestion source`.
- `-o DIR`: all three (`audit.txt`, `audit.json`, `audit.tsv`) and the measured probes as a
  design table, `<stem>_audit_probes.tsv`.

Diagnostics of the protocol and of binding the reference go to standard error as for `run`.

## 6. Exit codes

| Code | Meaning |
|---|---|
| 0 | no finding of level error (with `--strict`: no error and no warning) |
| 1 | at least one such finding |
| 2 | usage error, unreadable input, a protocol with errors, a missing reference or index (`--build-missing` builds it) |

## 7. Diagnostic codes

| Code | Meaning |
|---|---|
| `E0820` | the probe pairs with none of the targets searched, in either orientation |
| `E0821` | the probe pairs with its target in the orientation opposite to the protocol's (an RNA probe that is the sense sequence) |
| `E0822` | a requirement fails (value, bound, margin, span) |
| `E0823` | a select step finds a conflict (overlap, cross-hybridising pair, pool limit) |
| `E0824` | the probe does not pair with its stated target; it pairs with another target of the protocol |
| `E0825` | the stated target is not in the reference, or not a target of a protocol with a per-target table |
| `E0826` | empty sequence or letters outside the IUPAC nucleotide codes |
| `W0820` | mismatches between the binding region and the target |
| `W0821` | the oligo differs from the protocol's construction outside the binding region |
| `W0822` | a requirement of level warning fails (default checks) |
| `W0823` | a select-step conflict of level warning (default checks) |
| `W0824` | a target has more or fewer probes than a `take_*` step asks for (note) |
| `W0825` | two probes have the same sequence |
| `W0826` | a measurement could not be computed for the probe |
| `W0827` | `relax` levels are not evaluated |
| `W0828` | the binding site occurs several times on the target (note) |
