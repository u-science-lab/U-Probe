# UPL language reference

Read this when you write or edit `protocol.upl` and SKILL.md ("The language") does not answer the
question. Measurement functions and select steps are in `references/upl/catalogue.md`; diagnostic
codes in `references/upl/diagnostics.md`. Every snippet here passes `uprobe-upl check`.

## Lexical rules

- A file is a list of declarations in any order. Line breaks and indentation mean nothing;
  `uprobe-upl fmt --write protocol.upl` rewrites the file in canonical form (comments are kept,
  and so is an empty line in front of a comment).
- `//` starts a comment. Outside string literals only ASCII is allowed, comments included (`E0004`).
- Names: `[A-Za-z_][A-Za-z0-9_]*`, case-sensitive, not a keyword. Things named by the outside world
  (genes, table rows, the reference) may be a quoted string: `gene "HLA-A"`, `gene "Nkx2-1"`.
- Numbers: `20`, `0.45`, `1_000_000`, `1e-5`. A quantity is a number and a unit: `20 nt`, `37 C`,
  `390 mM`, `2.6 nM`, `-33 kcal/mol`, `10 %` (= `0.10`). Units: `nt`, `C`, `M`, `mM`, `uM`, `nM`, `pM`,
  `kcal/mol`, `%`. Comparing a quantity with a bare number, or two dimensions, is an error.
- Strings: `"..."` on one line; escapes `\"` and `\\`. A string where a sequence is expected holds
  upper-case IUPAC DNA letters only (`ACGTRYSWKMBDHVN`): no `U`, no lower case, no `/5Phos/`
  (`E0212`; chemistry goes to `modify`). A letter outside `ACGT` in a literal of an emitted or
  design-level oligo is warned (`W0022`: it is synthesised as a mix of bases, and thermodynamic
  measurements are undefined for it); a literal of `N` only, the placeholder convention, is not.
- Positional arguments come before named ones; no trailing comma; a named argument is `name: value`.
- Everything is 1-based and ranges include both ends: slices, list elements, `index`, `positions:`,
  `start`/`end`, regions.
- `from "source"` may follow a declaration (not `targets`, `select`, `emit`, `summary`), a target, a
  table row, an argument or a select step; repeat it for several sources. It records where a value
  comes from (shown by `explain`, kept in the lock file) and changes nothing.

## Declarations

### protocol, reference

```upl
protocol demo_tiling "20-nt probes on a reporter"
targets { sequence reporter = "ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGG" }
site = windows(literal(), length: 20 nt)
oligo probe = rc(site)
measure target_gc = gc(site)
require target_gc in 0.40 .. 0.60
select { spacing(2 nt) }
emit probe
```

`protocol NAME ["description"]` comes first; `NAME` prefixes the output files. `reference NAME` (a
key of the registry `genomes.yaml`; or, for one-off use, an inline reference that names its files:
`reference mine(fasta: "genome.fa", gtf: "genes.gtf", index_dir: "idx")`, paths relative to the
protocol, warning `W0016`; `reference hg38(min_intron: 30 nt)` sets the shortest gap between
exons that the junction measurements take for an intron, default 20 nt, and is not an inline
reference) is required as soon as a target is a `gene` or `region`, the source is not
`literal()`, or `mapped_genes`, `mapped_sites`, `kmer_count`, `avoid_clusters`, `isoform_coverage`
is used (`E0517` otherwise); the protocol above needs none and runs without `-g`.

### targets and tables

```upl
protocol panel_demo
reference hg38
targets {
  gene GAPDH with code g1 with panel abundant
  gene "HLA-A" with code g2 with panel rare
}
table code(barcode: seq, readouts: seq[2]) {
  g1 = ["TAGACGTAGTGAGCATGACT", ["ATCCTCCTTCAATACATCCC", "ACACTACCACCATTTCCTAT"]]
  g2 = ["CCGTTACGATCAGGTCAATG", ["ACTCCACTACTACTCACTCT", "ACCCTCTAACTTCCATCACA"]]
} from "lab order sheet"
table panel(count: int, min_tm: C, gap: nt) {
  abundant = [24, 50, 3]
  rare = [48, 46.5, 2]
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
site = windows(mrna(transcripts: mane), length: 30 nt)
part binding = rc(site)
oligo probe = code.readouts[1] + binding + cycle(code.readouts, index) + code.barcode
measure binding_tm = tm(binding, at: hyb)
require binding_tm >= panel.min_tm
select {
  spacing(panel.gap)
  take_evenly(panel.count)
}
emit probe
```

- `gene NAME`: the annotation's gene name (GTF `gene_name`), case-sensitive, not an id.
  `region "chrom:start-end"`: reference (+) strand, FASTA sequence names as they are (`chr1` vs `1`).
  `sequence NAME = "ACGT..."`: a literal target, RNA sense; when `NAME` is an annotation gene id,
  off-target counting treats that gene as the target.
- `transcript NAME = "ID" of GENE`: one annotated transcript as a target of its own, so that two
  isoforms of a gene are two targets of one protocol:
  `transcript RAC1_incl = "ENST00000356142" of RAC1 with isoform A` and
  `transcript RAC1_skip = "ENST00000348035" of RAC1 with isoform B`. `NAME` is the target in the
  table, the summary and `per_target:` maps; `ID` is the GTF `transcript_id`, version optional
  (the lock file records the version used); `GENE` is the gene it belongs to and is required
  (unknown id `E0607`, another gene `E0608`, a written version the annotation does not have `E0609`, all at run; the same id twice `E0115`). The target
  needs `mrna`, `cds` or `utr` and is tiled over its own spliced sequence (`mrna`, `cds`: windows
  cross its junctions); `transcripts:` does not apply to it (`mane`, `canonical` or a list in a
  protocol without a `gene` target: `E0537`). Gene and transcript targets may be mixed.
  For every gene-level measurement the target's own gene is `GENE`: `mapped_genes` counts the
  other isoform as the own gene (`genes <= 1` reads as for a gene target), `offtarget_*` with
  `exclude: own_gene` and `specificity` do not count it as off-target. So none of them tells
  whether a probe also binds the other isoform: measure it,
  `measure leak = subject_bound(probe, on: sibling_targets())` with `require leak <= 5 %`
  (catalogue, `subject_*`). A probe is placed on an exon-exon junction, or on one the other
  isoform lacks, with `junction_distance` / `junction_overhang` (catalogue, `junction_*`):
  `require to_junction == 0 nt`. `isoform_coverage()` reports, per transcript of
  `GENE`, how many final units of the target match it exactly (`isoform_probe_counts`). With a
  transcript target, `isoform_coverage` on oligos it cannot read is an error (`E0538`).
- A table declares typed columns: `seq`, `int`, `float`, a unit (`C`, `nt`, `mM`, ...: plain
  numbers in that unit), `text` (the name of a dye or label, read only by `modify`), or a list
  `seq[4]` of exactly four cells. Every row lists one cell per
  column, in order.
- A table is always bound explicitly: `with TABLE ROW` on the target, one row per table per target.
  A table that an expression reads must be bound by every target (`E0407`). Several targets may
  bind the same row; when that row gives a `seq` column to an emitted oligo, `check` warns
  (`W0013`: the targets get the same sequence, a slip for per-gene barcodes). Where the sharing is
  meant (one amplifier for several genes), say so in the declaration:
  `table amp(init: seq) shared { B1 = [...] }`. Rows shared only for number columns are not
  reported. A row that no target binds is `W0014` (delete it or bind it).
- `TABLE.column` reads the cell of the row the current target binds.
- Number columns are per-target parameters, allowed as a slice position, as an argument of a select
  step, on the right-hand side of a comparison in `require` (bounds of `in` included), as the
  threshold of `relax`, and (`int`) in the arithmetic of a `part`/`oligo`
  (`cycle(code.readouts, code.offset + 1)`). Not as an argument of `windows` (`E0411`: the windows
  are the same for every target) or of a measurement, `conditions`, `sample`, `modify`, `summary`
  (`E0412`).

### conditions and sample

`conditions NAME(temperature: C, sodium: concentration, probe: concentration, magnesium = 0 mM,
dntp = 0 mM, formamide = 0 %)`. `temperature`, `sodium` (monovalent cations; 2x SSC = `390 mM`) and
`probe` (per oligo) have no default: a measurement that reads a missing one is `E0501`. A published
Tm window with its own design conditions gets its own `conditions`, named in `at:` of that `tm`.

`sample NAME(file: "path", ids: ["column", ...], value: "column", min_value: x, level = genes |
transcripts, absent = count | ignore, min_fraction_of_target?: x)`: the expression table of the
sample (TSV, CSV, GCT; may be `.gz`). `ids` and `value` are column names of the file and must be
written (salmon `quant.sf`: `ids: ["Name"], value: "TPM", level: transcripts`; exactly one id
column for `transcripts`); `min_value` is required. A sample has an effect only on the
`mapped_genes` measurements that name it in `expression:` (`W0004` when none does). A relative
`file:` is relative to the directory of the protocol. `check` (and every other command) opens
the file of a `.upl` protocol: a missing file is `E0518`, a missing `ids`/`value` column or a
non-numeric value column `E0519`, both at the `file:` argument. Whether the identifiers are those
of the annotation is known only at `run` (`E0754`), as is everything about the table of a YAML
protocol.

### experiment

```upl
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
conditions hyb_wash(temperature: 37 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %)
experiment {
  target rna                  // optional: inferred from the source (mrna/cds/utr rna, genome dna);
                              // `cdna` (first-strand cDNA) is never inferred: state it
  hybridize probe at hyb      // an oligo or part, several (`hybridize odd, even at hyb`), or
                              // `probes` (every emitted oligo)
  wash at hyb_wash            // optional; needs `hybridize`
}
measure on = bound_fraction(rc(site))     // = (rc(site), at: hyb, target: rna, wash: hyb_wash)
require on >= 50 %
select { spacing(2 nt)  dimer_limit()  take_evenly(30) }   // dimer_limit(oligos: [probe], ...)
```

At most one block, each line at most once (`E0530`). It only fills the `at:`, `target:`,
`wash:` and `oligos:` that thermodynamic calls (`duplex_dg`, `hairpin_dg`, `bound_fraction`,
`dimer_dg`, `dimer_limit`, the `offtarget_*` and `subject_*` measurements) leave out; written arguments win, and a call with its own `at:` gets
no wash. Wash rule: bound only if bound at the hybridisation and still bound at the wash (the
smaller bound fraction; a dimer pair conflicts only if over `max_bound` under both). With a
`literal()` source write `target` (`E0531`); `target` against the source warns (`W0017`);
`duplex_dg`/`bound_fraction` of `site` (sense) on RNA warns (`W0018`): measure `rc(site)`.
Name every oligo that binds the target (both halves of a split pair, a padlock and its
primer); a name twice or `probes` next to a name is `E0541`, and `dimer_limit()` takes the
names as its `oligos:`. When `hybridize` names an oligo or part whose pieces of the site are
all in sense on an RNA target (source `mrna` / `cds` / `utr`), `check` warns (`W0023`), for
each name: the binding part lacks its `rc`, or the design binds cDNA and must say so. With
no name (no block, or `hybridize probes`) the same warning is given only when every emitted
oligo holds exactly one piece of the site and in sense, a set of copies of the RNA; a pair
with one `rc` missing, or a padlock with sense arms, is judged only when named.

**Probes on cDNA: `target cdna`.** Padlock ISS and HybISS hybridise to the first-strand cDNA
made by in situ reverse transcription: one DNA strand, the reverse complement of the window.

```upl
experiment {
  target cdna                 // first-strand cDNA of the source transcript
  hybridize padlock at hyb
}
part padlock_arm_5 = site[16 .. 30]       // sense: no rc
part padlock_arm_3 = site[1 .. 15]
measure arm_on = bound_fraction(padlock_arm_3)     // DNA/DNA; target: cdna from the block
```

| With `target cdna` | |
| --- | --- |
| Source | `mrna()`, `cds()` or `utr()` only; `genome()` or `literal()` is `E0540` |
| Binding part | `site` or a slice of it, without `rc`; an `rc(site)` arm in the hybridised oligo is `W0023` |
| `duplex_dg`, `bound_fraction`, `offtarget_*` | DNA/DNA parameters, the values of `target: dna`; measure the sense sequence (the antisense one is `W0018`). An RT primer of the same protocol binds the RNA: `target: rna` in its call |
| `mapped_genes` | unchanged: `mapped_genes(site, ..., strand: sense)` counts the transcripts whose cDNA the padlock binds. `rc(site)` with `strand: sense` is `W0024` |
| `offtarget_dg`, `offtarget_load`, `specificity` | search the transcriptome on the cDNA strand (default scope `transcriptome`) |
| `subject_*` with `transcript(...)`, `target(...)`, `sibling_*()` | the subject is that transcript's cDNA: measure the sense arm; `rc(site)` is `E0550`. `rna(SEQ)` / `dna(SEQ)` / `dsdna(SEQ)` are what they say, as always |
| `isoform_coverage()` | not for sense oligos (it reads `rc(site)` operands: `E0538` / `W0021`); measure each arm with `subject_bound(arm, on: sibling_targets())` instead (`compiler/examples/isoform_padlock_cdna.upl`) |
| `uprobe-upl conditions` | not yet supported for cDNA targets (it stops with that message) |
| YAML | no YAML form: `migrate` never writes it; add the two lines to the UPL |

Do not write `target dna` for cDNA: on a spliced source it warns (`W0017`), reads subjects as
double-stranded and sends the off-target measurements to the genome.

### site

`site = windows(SOURCE, length: L | L .. L, step = 1 nt, parts?: [name L, name L .. L, ...])`

| Source | Targets | Windows |
| --- | --- | --- |
| `mrna(transcripts = all)` | `gene` | exons: 5' UTR + CDS + 3' UTR |
| `cds(transcripts = all)` | `gene` | CDS (exons for genes without CDS) |
| `utr(transcripts = all)` | `gene` | UTR features; never spliced |
| `genome(masked = keep, mask?: "file.bed")` | `region` | the region, + strand; `masked: drop` skips windows with a soft-masked or `N` base and bases in `mask` (BED, or FASTA of soft-masked loci; `mask` needs `drop`, `E0505`) |
| `literal()` | `sequence` | the sequence itself |

`transcripts`: `all` (union of all transcripts on the merged exon model; windows do not cross
splice junctions), `canonical` (tag `Ensembl_canonical`), `mane` (`MANE_Select`, else canonical
with warning `W0602`), or a list of transcript ids as strings (version optional; one per target).
With one transcript per target, `mrna` and `cds` tile the spliced sequence, junctions included.

`site` is the window in the target's sense orientation. With a `length` range every length is
produced at every start. `parts` names contiguous pieces, 5'->3', read as `site.NAME`; a part may
have a length range (0 nt allowed), and every combination that sums to a window length is one
candidate. `length` may be left out when every part has a fixed length.

### part, oligo, modify, emit

| Form | Meaning |
| --- | --- |
| `"ACGT"` | literal |
| `a + b` | concatenation (also integer addition) |
| `rc(s)`, `reverse(s)` | reverse complement; reversed without complement |
| `s[a .. b]` | bases `a` to `b`; negative positions count from the 3' end (`s[-13 .. -1]`); one base is `s[i .. i]`; `a`, `b` are int literals or int table columns |
| `list[i]` | element `i` of a table list column, `i` a constant in `1 .. n` |
| `cycle(list, k)` | element `((k - 1) mod n) + 1`: `cycle(l, 1)` is the first, `cycle(l, n + 1)` the first again |
| `distinct(list, index)` | element `index` of a list of sequences, never wrapping: a `seq[n]` column (no two units of a target share one) or a sequence column of a table no target binds (no two units of the design). `select` must bound the units (`E0576`, `E0577`) |
| `site`, `site.p`, `T.col` | the window, a part of it, a table cell |
| `index` | number of the unit within its target after selection: 1, 2, 3, ... |
| `if c then a else b` | conditional; both branches are sequences (or both ints); in parentheses when it is an operand of `+`. `c` compares ints (`index`, int table columns, `mod(index, 2) == 1`) or a measurement with a constant (`tm > 60 C`, the measurement on the left, not index-dependent) |
| `mod(a, n)` | remainder of `a` by the constant `n`, in `0 .. n - 1` |
| `repeat(s, n)` | `s` concatenated `n` times, `n` a constant int >= 1 |
| `join(for k in a .. b: e)` | `e` for `k = a, ..., b`, concatenated; `a`, `b` constant ints; the same protocol as the concatenation written out |
| `NAME(s, ..., p: v)` | call of `template NAME(s: seq, ..., p: int) = BODY`, a declaration of the file or imported from a library: the body with the arguments in place of the parameters, the same protocol as the body written out. `seq` arguments by position or name, others (`int`, `float`, `bool`, units) by name, no defaults. The body reads only its parameters (not `site`, `index`, tables, parts: pass them; `E0879`), must read each (`E0880`), may call other templates but not itself (`E0881`); errors of a body for one call are reported at the call |

A sequence expression has no subtraction or multiplication (arithmetic over measurements
stands in `measure`, below), no loop other than `join` over a constant range
(at most 1024 copies). A `part` or `oligo` that
depends on `index` is built after selection: no `require`, select step, or measurement read by one
may read it (`E0506`).

`oligo` names what is synthesised; every oligo built per candidate must be listed in `emit`
(`E0104`), and the emitted oligos together are one unit = one row of the table (a design-level
oligo, `oligo NAME per ...` below, is not emitted and goes to a second table). `part` names a piece (it gets a column too).
`modify OLIGO(five_prime?: END, three_prime?: END, internal?: [ITEM, ...])`: one `modify` per
oligo, and it belongs to that oligo only (`oligo b = a + tail` does not carry the modifications
of `a`: give `b` its own `modify`; `W0033` when it has none); modifications never appear in the sequence (`/5Phos/` or a dye code in a literal is
`E0212`), and the language describes them by chemical kind and position, with no vendor's code.

| Kind | Where | Form |
|---|---|---|
| `phosphate`, `hydroxyl` | an end | the bare word |
| `fluorophore`, `quencher`, `label` (biotin, digoxigenin, an amine, ...) | an end, or a base | `fluorophore(NAME)`; `fluorophore(NAME, at: P, of?: PART)` |
| `anchor` (acrydite, a thiol, ... : attaches the oligo to something) | an end | `anchor(NAME)` |
| `blocker` (inverted dT, a C3 cap, a dideoxy base: no extension, no ligation) | the 3' end | `blocker(NAME)` |
| `nucleotide` (LNA, 2'-O-methyl, ...: a modified base in place of the DNA base) | a base | `nucleotide(NAME, at: P, of?: PART)` |
| `spacer` (a non-nucleotide linker) | between two bases | `spacer(NAME, after: P, of?: PART)` |
| `phosphorothioate`, `disulfide` | between two bases | `phosphorothioate(after: P, of?: PART)` |

`NAME` is free text (`"ATTO 647N"`): the kinds are a closed list, the names are not. It may be
a `text` column of a table the targets are bound to (`table colour(dye: text, arm: seq)`,
`fluorophore(colour.dye)`): one dye per target. A `text` column can be read nowhere else
(`E0558`).

`P`, counted from 1 at the 5' end: a number, a list `[3, 7]`, `every(n, start = 1)` (`start`,
`start + n`, ... to the end), `each("T")` (every base that is one of the letters; `at:` only),
`boundary(A, B)` (the bond between parts `A` and `B`, which must be neighbours in the oligo;
`after:` only). With `of: PART` the positions count within that part, which the oligo must
concatenate with `+` as a named part (`oligo probe = binding + linker + arm`; not inside `rc`
or a slice: `E0554`).

```upl
modify probe(
  five_prime: anchor("acrydite"),
  three_prime: blocker("inverted dT"),
  internal: [
    spacer("hexaethylene glycol", after: boundary(linker, arm)),
    nucleotide("LNA", at: every(4), of: arm),
    fluorophore(colour.dye, at: each("T"), of: dye_track)
  ]
)
```

Checked before the run, for every target: a position within the shortest oligo or part
(`E0409`), one modification per site (`E0408`), a rule that names at least one site (`E0556`),
two rules whose sites can be told apart whatever the sequence (`E0557`). Measurements treat
the oligo as unmodified DNA, with one exception: `nucleotide("LNA")` (that literal name) is
scored with nearest-neighbour parameters where both strands are DNA, i.e. in `duplex_dg` and
`bound_fraction` with `target: dna` or `cdna`, `dimer_dg`, `cross_dg`, `cross_bound` and
`dimer_limit`. A measured part carries the LNA of the oligos that concatenate it; a slice or
a concatenation takes the positions that fall in it; `rc(x)` is the complementary strand
(no LNA of its own, `duplex_dg(rc(x))` is the same duplex as `duplex_dg(x)`). If two oligos
concatenate the part with different LNA, or the positions count from before the part over a
part of variable length, the measurement is scored as DNA and warned (`W0040`): measure the
oligo or a slice of it. Everything else that reads a `nucleotide` or a `spacer` is scored as
unmodified DNA and warned (`W0026`): an RNA target (no LNA/RNA parameters exist), `tm`,
`fold`, `hairpin_dg`, the complex measurements, the off-target and subject measurements, any
other `nucleotide` name, a `spacer`; there an LNA probe's real Tm is higher than the reported
one. The LNA parameters were validated on 8-10 bp duplexes, lose accuracy at 50 % LNA or
more, and use the DNA salt and formamide terms; what they did not cover in a run is in the
lock as `lna_*` flags. Examples: `compiler/examples/modified_probes.upl`,
`compiler/examples/lna_probes.upl`.

#### Design-level oligos: `oligo NAME per ...`

An oligo that exists once (an amplifier strand, a bridge, a common primer, a labelled readout
probe per readout) is not built per window. Declare its multiplicity between the name and `=`:

```upl
oligo bridge per design = tailed("GAGGAGGGCAGCAAACGG", spacer, "GAAGAGTCTTCCTTTACG", copies: 2)
oligo readout_probe per row of readout = readout.arm      // one per row, bound by a target or not
oligo displacer per target = rc(readout_probe) + "TTTTTT" // the row the target binds
modify readout_probe(three_prime: fluorophore("Cy5"))

oligo probe = rc(site) + "TT" + rc(readout_probe)         // a probe reads it by name, like a part
emit probe                                                  // design-level oligos are NOT emitted

measure readout_tm = tm(readout_probe, at: hyb)            // a measurement of that oligo
require readout_tm >= 30 C                                  // a design-level check
```

| Clause | Instances | Table columns it may read |
| --- | --- | --- |
| `per design` | one | none (`E0564`) |
| `per row of TABLE` | one per row of `TABLE` | the columns of `TABLE` |
| `per target` | one per target | any (every target binds a row) |
| `per element of TABLE.COLUMN` | one per sequence of a `seq` / `seq[n]` column, every row | the columns of `TABLE`; `TABLE.COLUMN` itself is the one sequence |

- The expression is an ordinary sequence expression: literals, `+`, `rc`, slices, `repeat`,
  `join`, `if` on constant ints, template calls, parts. `site`, a site part or a measurement
  inside is `E0562`, `index` is `E0563`: there is no window and no unit number.
- Not listed in `emit` (`E0565`). They go to `<protocol>_design_oligos.tsv` (`results.md`), not to
  the probe table; a part only they read leaves the probe table too.
- A `measure` that reads a design-level oligo and nothing of a window is a measurement of that
  oligo: one value per instance, in the second table. Functions: `gc base_fraction length
  max_homopolymer max_window_count tm fold rna_dna_dg37 self_match matches hairpin_dg dimer_dg
  duplex_dg bound_fraction cross_dg cross_bound complex_fraction complex_dg complex_occupancy` (`E0566` for the others, `subject_*` included). `dimer_dg(probe, with: bridge, at: hyb)` reads a window
  too, so it is an ordinary measurement of the probe.
- A `require` on such measurements filters nothing: an instance that fails stops `run` with
  `E0568` before any window is cut. Keep it in a `require` of its own (`E0567`); it cannot be
  used in `select`, `summary` or `relax` (`E0569`).
- With a `reference`, `run` checks each design-level sequence against the transcriptome
  (`W0610`: an exact run that reaches the threshold of the sequence, 14 nt on a small
  reference, 18 nt for a 20-mer and 19 nt for a 30-mer on the human transcriptome; the
  longest run of every checked sequence is in `summary.json`, `results.md`). `audit` and `conditions` do not cover design-level oligos (`W0032`).
- A sequence that is meant to bind broadly (a poly(T) anchor, a published amplifier) says so
  on its own declaration, with a reason: `oligo anchor per design = repeat("T", 30) accept
  reference_hits "binds poly(A) by design"`. The same clause closes a `table`, after `}` and
  before `from`, and covers every sequence the check reads from that table (readouts,
  components). The search still runs: instead of `W0610`, `run` prints a `note:` line with the
  reason and the number of transcripts, and `summary.json` lists it under
  `accepted_reference_hits`. Do not add the clause to silence a warning you have not read: an
  empty reason is `E0570`, a clause on a `part` or on a per-candidate oligo is `E0571`, and a
  clause that accepts nothing is `W0611` at run time (remove it; this includes a run that is
  under the threshold on this reference, such as 15 nt of a 36-mer on the human one). `accept` and
  `reference_hits` are not reserved words.
- `modify` works on them with every kind and position rule. A name from a `text` column
  follows the level: `oligo readout_probe per row of readout = ...` with
  `modify readout_probe(three_prime: fluorophore(readout.dye))` gives one labelled oligo per
  row, each with its own dye; on a `per design` oligo a table column is `E0564`.
- `per`, `design`, `target`, `row`, `element`, `of` are not reserved words.

A set of sequences the units draw from (the stem of a split pair, a barcode per probe) is
checked as a set, because the part a unit draws by `index` exists only after selection and no
`require` can read it (`E0506`):

```upl
table stems = orthogonal(count: 24, length: 10 nt, k: 5, seed: 1) as seq   // column `seq`, rows R1..R24
oligo stem per element of stems.seq = stems.seq                    // one per stem
measure stem_cross = cross_dg(stem, with: rc(stem), at: hyb)       // against the partner strands of the others
measure stem_same = cross_dg(stem, with: stem, at: hyb)            // against the other stems
require stem_cross >= -4 kcal/mol and stem_same >= -4 kcal/mol     // E0568 names the stems that fail
part pair_stem = distinct(stems.seq, index)                        // a different stem for every unit
```

- `per element of T.c` takes a `seq` or `seq[n]` column (`E0572`) and builds one oligo per
  sequence, every row, bound or not; the instances are named `ROW` or `ROW[k]`. In that oligo's
  expression `T.c` is the one sequence. Nothing built per candidate, per target or per row
  reads such an oligo (`E0573`, `E0564`): a unit draws its element with `distinct` or `cycle`.
- `cross_dg(x, with: y, at:)` and `cross_bound(x, with: y, at:)` are measurements of a
  design-level oligo only (`E0574`). For each instance: the most stable two-strand duplex of
  its `x` with the `y` of every **other** instance (the model of `dimer_dg`, DNA/DNA), as an
  energy or as the fraction bound; the column `NAME.partner` of the second table names the
  other instance. The instance's own pair is left out: measure that with `dimer_dg` /
  `bound_fraction`. A level with one instance has no value (`W0034`; a `require` on it fails).
- `distinct(list, index)` never wraps. A `seq[n]` column in the row a target binds: no two
  units of that target share an element. A sequence column of a table no target binds: no two
  units of the design do, the units counted through the targets in order. The second argument
  is `index` itself (`E0575`), the list holds no sequence twice (`E0578`), and `select` must
  bound the units: `take_evenly(N)`, `take_uniform`, `take_best(N, by:)` (`E0576`), with the
  bound within the list (`E0577`).
- Limits: two strands at a time (a structure of several strands is a `complex`, below); the set is checked, not the pool: a
  drawn stem against the binding arms of other probes is not measured. `audit` rebuilds a
  design-wide `distinct` per target and reports the later targets as differing (`W0821`).

Examples: `compiler/examples/design_oligos.upl`, `compiler/examples/accepted_hits.upl` (accepted
reference hits), `compiler/examples/stem_pairs.upl` (a checked set drawn with `distinct`).
Specification: `compiler/spec/upl.md` 21 (the set: 21.9).

## Complexes: more than two strands

A split probe pair closing a three-way junction, a bridge holding two oligos, an amplifier
docked on two half sites. Declare the structure; nothing is predicted.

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
measure closed = complex_fraction(twj)                  // at: from `experiment`
measure alone = complex_fraction(twj, without: target)  // the pair held by the stem alone
measure twj_dg = complex_dg(twj)
require closed >= 90 %
```

- `strands`: 2 to 8 oligos (any level), and `target` for the target strand, listed first
  (`E0580`). With `target`, the target type must be known: `experiment { target rna }` or a
  source that implies it (`E0531`). On `target cdna` the target's parts are `rc(site.up)`.
- `helices`: each `pair(a, b)` names a part of one strand and the part of another strand
  that is its `rc(...)` **as written** (`E0582`): `pair(arm_5, site.up)` holds because
  `arm_5 = rc(site.up)`. An operand must be a piece the strand is built from, found once
  (`E0581`); not a slice, not a sequence that happens to occur. No helix within one strand,
  no part in two helices (`E0583`). The helices must connect all strands (`E0584`).
- `junction:` is required, with `from "..."` (`E0585`). The compiler has no junction or
  coaxial-stacking parameters, so there is no default; `0 kcal/mol from "assumed, not
  measured"` is honest. Never invent a literature value for it: ask the user, or write the
  assumption. Showing two values side by side (two complexes) tells how far the answer
  moves.
- The checker derives the junctions (helix ends meeting on a strand with nothing between);
  `uprobe-upl explain` lists them. Each gets the declared energy when its helices are formed.
- `complex_fraction(c)`: of the first strand, the fraction in the complete complex.
  `without: X` removes strand `X` and renormalises (`E0586` for a name that is no strand;
  `E0584` when the rest falls apart). `complex_dg(c)`: the free energy of the complete
  complex. No `target:` and no `wash:`.
- Two strands and one helix give exactly `bound_fraction` / `duplex_dg` when the strand
  is the paired part. Otherwise a complex value is **not comparable** with
  `bound_fraction` of one of its helices, and the two can differ by orders of magnitude
  in one run: the complex sets each strand it recruits against the hairpin of the whole
  strand (a 100-nt amplifier, not its docking domain), counts one initiation per strand
  and adds the junction term. Do not present one as a check of the other.
- A complex that reads an index-dependent part (`cycle(..., index)`, `distinct`) is a
  reported column, not something `require` can read (`E0506`). One made of design-level
  oligos only is a column of `<protocol>_design_oligos.tsv`.
- **What to tell the user.** Every complex measurement warns `W0035`, and the warning is
  the point: the model sums over the declared helices (each all or none), with the user's
  junction energy, one concentration for all strands and no dangling ends, coaxial
  stacking, undeclared pairing, washes or kinetics. It is not calibrated against any
  measured complex. Use it to rank candidates and to compare `without: target` with the
  whole; do not report it as a yield or a signal-to-background ratio. With a junction
  energy of 0, an amplifier docked on two half sites often comes out stable without the
  target: report that column, do not filter on it without the user's say.
- `uprobe-upl conditions` does not sweep complexes (`W0037`); `audit` computes them.

Example: `compiler/examples/three_way_junction.upl`. Specification: `compiler/spec/upl.md` 23,
model and limits `compiler/spec/thermo.md` 16.

### A pre-assembled complex: copies, a concentration per strand, later steps

An amplifier mixed at primary : secondary = 1 : 4, diluted into the amplification step,
then washed.

```upl
conditions assembly(temperature: 22 C, sodium: 975 mM, strands: {primary: 1 uM, secondary: 4 uM})
oligo primary per design = landing + "TT" + arm + "TT" + arm + "TT" + arm + "TT" + arm
oligo secondary per design = rc(arm) + "TT" + readout
complex amplifier(
  strands: [primary, secondary * 4],
  helices: [pair(arm, rc(arm))],
  junction: 0 kcal/mol from "no junction: the four sites are taken as independent"
)
measure made = complex_fraction(amplifier, at: assembly)
measure occ = complex_occupancy(amplifier, at: assembly, then: [amp_step, probe_wash], dilution: 20)
measure intact = complex_fraction(amplifier, at: assembly, then: [amp_step, probe_wash], dilution: 20)
```

- `NAME * n` (n >= 2, not the first strand, not `target`: `E0587`): n copies on n
  identical sites of the first strand. The helix is written once; the paired part must
  stand exactly n times on the first strand (`E0588`).
- Only **one helix between two oligos** (`E0589` for a third strand, a second helix, the
  target). Copies inside a junction have no defined meaning here: declare that part as a
  complex of its own. Sites that touch need `junction: 0 kcal/mol`.
- `strands: {OLIGO: c}` on `conditions`: a concentration per strand (`E0590` for a key
  that is no oligo); a strand without an entry is at `probe`. Other measurements ignore it.
- `complex_occupancy`: the fraction of sites occupied. `complex_fraction`: all n sites of
  a carrier occupied, the occupancy to the power n. No `complex_dg` with copies (`E0587`).
- `then: [STEP, ...]`, `dilution: d` (only with `then:`, `E0591`): each later step at its
  own temperature, salt and formamide with the totals of `at:` divided by `d`, once; the
  lowest step is returned, as with `wash:`.
- A complex of one helix between two oligos without `* n` is one site, and is evaluated
  this way when measured with `complex_occupancy`, with `then:`, or at conditions whose
  `strands:` names one of its strands. Everything else is as before, unchanged.
- **What to tell the user.** These values draw `W0038` as well as `W0035` (whose text is
  then that of the sites model: no junction energy, no `without:`). They are
  equilibria of independent sites: each site binds as a two-state duplex, both strands
  are finite, neighbours do not interact. They are **not** lifetimes. With the free
  strand washed away the equilibrium is the complex fallen apart, and whether a
  pre-assembled amplifier survives a wash depends on how slowly it dissociates, which is
  not modelled: never report `intact` as "survives the wash" or as a yield. LNA and other
  modified nucleotides are scored as DNA (so a real LNA arm is tighter than the number),
  and a secondary that bridges two primaries is not modelled. Use the values to compare
  designs (arm length, ratio, dilution) and say what they leave out.
- `uprobe-upl conditions` ignores `strands:` (`W0039`).

Example: `compiler/examples/amplifier_complex.upl`. Specification: `compiler/spec/upl.md`
23.5, model and limits `compiler/spec/thermo.md` 17.

### measure, require, select, summary

- `measure NAME = fn(args)`. Measurement functions are called only here (`E0309` elsewhere);
  `require`, steps and `summary` use the name. A measurement nothing reads and `summary(columns:)`
  does not list is `W0001`.
- Measure expressions: `measure NAME = EXPR` computes a column from other measurements
  (`spec/upl.md` 22; example `compiler/examples/soft_score.upl`).

  ```upl
  measure junction_weight = lookup(junction, {"AT": 1.0, "TA": 1.0, "GC": 0.1}, otherwise: 0.5)
  measure flags = count(target_gc < 40 % or target_gc > 60 %, longest_run >= 4, arm_tm_gap > 5 C)
  measure score = junction_weight / (1 + flags)
  select { take_best(4, by: score descending) }
  ```

  - Operators `+ - * /`, unary `-`, parentheses. Operands: names of numeric measurements,
    numbers, quantities, `count(...)`, and the number columns of a table (`panel.max_tm -
    tm`: the cell of the target's row; every target binds the table, `E0407`). Not operands
    (`E0890`): a call (`gc(site) / 2`: give it a `measure` of its own), a `seq` column, a
    site part, a `bool` measurement, a conditional.
  - `abs(x)`, `min(a, b, ...)`, `max(a, b, ...)` (two or more values of one dimension)
    are functions of measure expressions only (`spec/upl.md` 22.6); the three words are
    not reserved.
  - A reduction over a list column: `min(E)` / `max(E)` with ONE value, where `E` names a
    list column, is the smallest / largest `E` over the elements of the target's list.

    ```upl
    table base_panel(at: nt[], margin: nt) {
      a = [[45, 210], 40]     // two positions on this target
      b = [[], 40]            // none
    }
    measure centre = end(site.up)
    measure nearest = min(abs(centre - base_panel.at), otherwise: 1_000_000 nt)
    require nearest >= 75 nt
    ```

    `T[]` (number types only) is a list of any length, `[]` included; `otherwise:` is the
    value for an empty list, a constant of the type of `E` (without it the value is
    undefined there and fails every `require`: `W0045`). Two list columns in one reduction
    are read side by side, element 1 with element 1, and must have one length per row
    (`E0897`): `min(max(busy.starts - last, first - busy.ends), otherwise: 1000 nt)` is the
    gap to the nearest listed interval (negative inside one). A list column outside a
    reduction, a reduction without a list column, or one inside another is `E0896`; a
    `T[]` column anywhere but in a measure expression is `E0899` (`cycle`, `distinct`, a
    slice and a step argument need a stated length, `nt[4]`); wrong arguments of the three
    functions are `E0898`. There is no sum or count over a list.
    Example: `compiler/examples/base_panel_keepout.upl`.
  - Units are checked (`E0891`): `+`/`-` need one dimension (`tm_a - tm_b`, `tm_gap + 2 C`;
    `tm + 2` and `tm + gc` are errors); a quantity times or divided by a plain number keeps
    its unit (`(tm_a + tm_b) / 2`); a quantity divided by one of its dimension is a float
    (`len / 30 nt`), except two temperatures; two quantities are never multiplied.
    int with int is an int, except `/`, which always gives a float.
  - `count(c1, c2, ...)`: how many of the conditions hold, an int 0 .. n. Conditions as in
    `require` (thresholds from a table column allowed). This is how a "flag" stays soft:
    counted, not required. A comparison or a bool is never a number by itself.
  - `lookup(s, {KEY: number, ...}, otherwise: number)`: a small table from sequence to
    weight. Keys are `ACGT` strings of one length, the exact length of `s` (slice the
    bases you mean: `binding[15 .. 16]`); `otherwise` is required (`E0895`, `E0201`).
  - Undefined values: a divisor that is zero for a candidate, or an undefined operand,
    gives an undefined score for that candidate: it fails every `require` on it and ranks
    last. A constant zero divisor is `E0892`; an expression without a measurement `E0893`.
  - Arithmetic stands only in `measure` (`E0894`): `require a - b <= 2 C` is written
    `measure gap = a - b` and `require gap <= 2 C`.
  - A sort key is one measurement name: `by: a / (1 + b) descending` is a syntax error
    (`E0010`, with the fix): name the expression in a `measure` first.
  - Select by it with the usual steps: `take_best(n, by: score descending)`,
    `spacing(L, prefer: penalty)` (lowest wins), `order(score descending)`.
  - Group by it: `take_best(n, by: ..., per: KEY)` and `take_evenly(n, per: KEY)` apply
    the step to each set of a target's units with one value of the measurement `KEY`
    (`spec/upl.md` 10). `KEY` is discrete (`E0507` otherwise): an int (`count(...)`,
    `max_homopolymer`, `mapped_genes`), a bool, or a whole-nt position (`start`, `end`,
    `nearest_junction`, and `+ - *`, `abs`, `min`, `max` of them; not `/`). Units whose
    key is undefined form one group. A target then has no requested number of units (no
    `partial` status from this step), the kept units stay in table order, `relax` fills
    within the groups, and `distinct` gets no bound from such a step (`E0576`). Not on
    `take_uniform` or `spacing` (`E0302`). Example: `compiler/examples/junction_groups.upl`
    (`measure junction = nearest_junction(site.up, absent_from: sibling_targets())`,
    `take_best(1, by: arm_tm_spread ascending, per: junction)`: one padlock per junction).
  - Do not invent weights or thresholds: a score needs its published table and limits,
    each with `from`.
- `require COND` keeps a candidate only if `COND` holds; all requirements apply, as one
  conjunction, before `select`. `COND`: comparisons `<`, `<=`, `>`, `>=`, `==` between a
  measurement and a value of the same type, `m in a .. b`, a `bool` measurement, combined with
  `not`, `and`, `or` and parentheses. A candidate whose measurement is undefined fails.
- `check` compares constant bounds with the range of the measurement: `gc`/`base_fraction` are
  fractions 0 .. 1, counts (`mapped_genes`, `kmer_count`, `max_homopolymer`, `max_window_count`,
  `mapped_sites`), `fold` and `spread` are 0 or more, a `length` is at least 1 nt, a `tm` lies
  between -100 C and 200 C. A bound no value can satisfy is `E0219` (`require gc in 40 .. 60`:
  write `40 % .. 60 %` or `0.40 .. 0.60`); one every value satisfies is `W0015`
  (`genes >= 0`, `gc <= 60`).
- `select { ... }` runs its steps top to bottom, each per target unless stated. Without `select`
  every candidate that passes is emitted (remove a `relax` declaration with it: its `spacing`
  level has nothing to replace, `E0523`).
- `summary(columns = every numeric measurement, stats = [count, mean, std, min, max], report =
  none, embed_raw = false)`; `stats` may also hold `median q25 q75 range`; `report: rna | dna`.
- A sort key is `m ascending` or `m descending`, `m` a numeric measurement: the arguments of
  `order`, the items of `rank:` (`pool_limit`) and `by:` of `take_best`, which takes one key or a
  list (`take_best(24, by: genes ascending)`, `take_best(24, by: [genes ascending, tm descending])`):
  the 24 best units per target, ties to the 5'-most, kept units in the order they had.

### relax

```upl
protocol relax_demo
reference hg38
targets {
  gene GAPDH
  gene MALAT1
}
site = windows(mrna(transcripts: mane), length: 20 nt)
oligo probe = rc(site)
measure target_gc = gc(site)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)
require target_gc in 0.40 .. 0.60
require genes <= 1
select {
  spacing(3 nt)
  take_evenly(48)
}
relax when count < 25 {
  level { spacing(2 nt) from "Stellaris designer default" }
  level { require target_gc in 0.35 .. 0.65 }
}
emit probe
```

- `count` is the number of units of a target when `select` is done; the threshold is an int
  literal or an int table column (`relax when count < panel.count`). It is written out: nothing is
  taken from `take_evenly`.
- Level 1 is evaluated only for targets below the threshold, level 2 for those still below, ...
  Levels are cumulative. A level keeps every unit the target already has and fills.
- A level holds, one per line: `require m < v` / `<=` (replaces the one upper bound on `m`),
  `require m > v` / `>=` (the one lower bound), `require m in a .. b` (the one `in`), or
  `spacing(gap)`. Bounds are literals and may only loosen (`E0524`); what is replaced is found by
  the measurement and the form, so a bound that is part of `a and b` cannot be relaxed: write two
  `require` declarations (`E0523`).
- `select` may then hold only `spacing`, `take_evenly`, `take_best`, `order`, `isoform_coverage`
  (`E0527`). `take_best` in a level keeps the earlier units and fills with the best new ones.
- Output: column `relaxed` (0 = as written), `summary.json` -> `relax`.

### import

`import NAME, NAME from "lab/common.upl"` brings in tables, conditions, constant parts, templates
and `extern` blocks declared in a file that starts with `library NAME` instead of `protocol NAME`
(path relative to the importing file). An imported name behaves as if declared in place; there are
no wildcards or aliases. A library holds nothing that reads a protocol (`measure`, `require`,
`select`, `oligo`, `site`, `targets`: `E0809`); a layout to share is a `template`, whose body calls
the templates of its own library. `import merfish_moffitt2016, hcr from "std:encoding"` reads the
built-in library of published readouts and amplifiers (no file; `compiler/spec/encoding.md` 3).
Examples: `compiler/examples/import_demo.upl`, `template_demo.upl`, `lab/`.

### extern

```upl
protocol extern_demo
extern demo {
  measure gc_skew(s: seq) -> float
  measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C
  step    thin(by: measure, keep_every: int, seed: int)
}
targets { sequence reporter = "ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGG" }
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM)
site = windows(literal(), length: 20 nt)
oligo probe = rc(site)
measure skew = demo.gc_skew(site)
measure tm_est = demo.toy_tm(probe, at: hyb, model: salt, on_error: fail)
require skew in -0.3 .. 0.3
select {
  spacing(2 nt)
  demo.thin(by: tm_est, keep_every: 2, seed: 7)
}
emit probe
```

- `extern NAME { ... }` declares the functions of plugin `NAME` that the protocol calls. Parameter
  types: `seq`, `int`, `float`, `bool`, a unit, `conditions`, `measure` (steps only), a word set
  `a | b`; `= value` gives a default. Flags after a signature: `heavy` (measure: computed after
  every filter that does not need it), `reference` (receives the bound reference), `per_target`
  (step: called once per target).
- Get the block from the installed plugin: `uprobe-upl plugin describe NAME`. A plugin must be
  registered by the user first (`uprobe-upl plugin add NAME -- COMMAND ARGS`; `plugin list`); a
  UPL file never names a program. `check` needs no plugin; `uprobe-upl plugin check protocol.upl`
  and `run` bind the block to the installed plugin (`E0720` not registered, `E0722` signature
  differs).
- Calls: `measure m = NAME.fn(...)` (every external measurement also takes `on_error: fail | drop`,
  default `drop`: a failing candidate is dropped with warning `W0741`), `NAME.step(...)` in `select`.
  Conditions passed to a plugin must declare `temperature`, `sodium` and `probe`.
- Results of external measurements are cached on disk (`--no-cache` to recompute).

## Defaults (all of them)

| Where | Parameter | Default |
| --- | --- | --- |
| `windows` | `step` | `1 nt` |
| `mrna`, `cds`, `utr` | `transcripts` | `all` |
| `genome` | `masked` | `keep` |
| `conditions` | `magnesium`, `dntp`, `formamide` | `0 mM`, `0 mM`, `0 %` |
| `sample` | `level`, `absent` | `genes`, `count` |
| `tm` | `method` | `primer3` |
| `max_homopolymer` | `bases` | `"ACGT"` |
| `copies` | `kmer`, `shared` | `30 nt`, `0.5` |
| `reference` | `min_intron` | `20 nt` |
| `every` (in `modify`) | `start` | `1` |
| `mapped_genes`, `mapped_sites` | `search` | `exhaustive` |
| `kmer_count` | `k`, `strand` | `35 nt`, `both` |
| `avoid_clusters` | `density`, `upstream`, `downstream`, `overlap_target` | `0.0001`, `1_000_000 nt`, `1_000_000 nt`, `true` |
| `cross_hybridization` | `identity`, `coverage`, `min_length`, `strategy`, `search`, `allow` | `80 %`, `0 %`, `10 nt`, `by_degree`, `seeded`, `[]` |
| `dimer_limit` | `max_bound`, `strategy`, `allow` | `1 %`, `by_degree`, `[]` |
| `offtarget_dg`, `offtarget_load` | `exclude` | `own_gene` |
| `offtarget_dg`, `offtarget_load`, `specificity` | `min_bound`, `seed`, `seed_floor` | `1 %`, `exact`, `12 nt` |
| `offtarget_pool` | `max_probes` | `2.0` |
| `take_uniform` | `normalize`, `iterations` | `minmax`, `1000` |
| `isoform_coverage` | `min_probes` | `1` |
| `summary` | `columns`, `stats`, `report`, `embed_raw` | every numeric measurement, `[count, mean, std, min, max]`, `none`, `false` |

Deliberately without a default: `conditions` `temperature`, `sodium`, `probe`; `mapped_genes`
`method`, `strand` and (with `end_to_end`) `mismatches`; the gap of `spacing`; `sample` `ids`,
`value`, `min_value`; `cross_hybridization` `oligos`; `take_uniform` `seed`; `take_best` `by`; `on:` of
the `subject_*` measurements. The `at:`, `target:`, `wash:` and `oligos:` that a thermodynamic call
leaves out come from the `experiment` block (or the source), not from this table. A default never
depends on the machine, the reference or another argument; `uprobe-upl fmt --explicit` writes them
all into the file.
