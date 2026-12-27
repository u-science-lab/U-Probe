# Troubleshooting `uprobe-upl` runs

Read this when `uprobe-upl check` or `run` fails, a run ends with no or too few probes, or the
result looks wrong (strand, overlaps, off-targets). Each entry: **symptom**, **cause**, **fix**.
Start every diagnosis from the exit code, the diagnostic on standard error and `summary.json`
(`status`, `message`, `stopped_at`, `error`, `warnings`, `targets.<t>.after_stage`,
`top_removal_stage`, `execution.steps`); see `references/upl/results.md`. Codes:
`references/upl/diagnostics.md`.

## Triage by status

| Exit / `status` | Look at | Usual cause |
| --- | --- | --- |
| 2, no summary | the command line | a path that does not exist, an unknown option |
| 1, no summary, `E0xxx`-`E05xx` | the diagnostic | the protocol does not check: run `uprobe-upl check` |
| 1, no summary, `E0600`-`E0602` | the diagnostic; the `note: reference registry` line | no registry found (`-g`, `$UPL_GENOMES`, `./genomes.yaml`, `~/.config/uprobe/genomes.yaml`; the message lists them), reference name not in that registry, FASTA/GTF path missing or gzip |
| 1, no summary, `E0750`, `E0751` | the diagnostic | program not installed; index not built |
| 1, no summary, `E0720`-`E0723` | the diagnostic | plugin not registered or changed |
| 1 `error`, `stopped_at: validate_targets` | `error`, `inputs.invalid_targets` | a target is not a GTF `gene_name` (`E0603`), a region is outside its sequence (`E0604`), `transcripts:` does not fit (`E0605`), the id, gene or written version of a `transcript` target does not (`E0607`-`E0609`), a junction measurement on a reference without introns (`E0614`) |
| 1 `error`, any `stopped_at` | `summary.json` is the only file: a failed run writes no table and no lock, and removes those of an earlier run in that directory | fix the cause and run again |
| 1 `error`, `E0568`, before any window | the diagnostic: the instance and its value | a design-level oligo fails its own `require`: change the sequence or the requirement (nothing is filtered) |
| 1 `error`, later | `error` | a back-end program failed (`E0753`), the expression table (`E0754`), a plugin (`E0745`) |
| 3 `no_valid_targets` | `inputs.invalid_targets` | no target is in the annotation (with `--continue-invalid`) |
| 3 `no_target_sequences` | `warnings: no_candidate_windows`, log | no window fits any target's segments (below) |
| 3 `no_probes` | `stages`, `execution.steps` | the requirements removed everything |
| 0 `partial` | `warnings`, per-target `final` | some targets short or empty |

## Check errors

- **Symptom:** `uprobe-upl check` exits 1. **Fix:** apply each `fix:` line, or look the code up
  (SKILL.md "Common mistakes", `references/upl/diagnostics.md`); rerun until `ok`. Unlike a YAML
  protocol, nothing misspelt is ignored silently: an unknown step, argument, column or word is an
  error with the closest name.
- **Symptom:** `E0041`-`E0045`. **Cause:** YAML spelling in a `.upl` file: `reference: hg38`,
  `targets:` with `- GAPDH` lines, `# comment`, `"key": value`, `True` / `yes`, `step: true`.
  **Fix:** the message shows the UPL form (`reference hg38`, `targets { gene GAPDH }`, `//`,
  bare names, `true`, the step written as a call); a whole YAML protocol goes through
  `uprobe-upl migrate` (`references/upl/from-yaml.md`).
- **Symptom:** a condition is rejected. **Cause:** `&`, `|`, text after a number. **Fix:** `and`,
  `or`, `not`, parentheses; quantities carry their unit (`dg >= -36 kcal/mol`); `fold` is >= 0, so
  `require target_fold <= 5 kcal/mol`, never `>= -5`.
- **Symptom:** `E0501` on a `tm`. **Cause:** the method reads a field the `conditions` do not
  declare (`merfish_design`: sodium, probe; `oligominer`: sodium, probe, formamide). **Fix:** give
  the measurement a `conditions` of its own with the published window's design conditions
  (`conditions design(sodium: 300 mM, probe: 5 nM)` for MERFISH, `conditions om(sodium: 390 mM,
  probe: 25 nM, formamide: 50 %)` for OligoMiner) and name it in `at:`.
- **Symptom:** `rna_dna_dg37` values are off by several kcal/mol. **Cause:** `rna_dna_dg37(s)`
  reads `s` as the DNA probe; `site` is the RNA sense sequence. **Fix:** measure the probe's
  binding part, or `rc(site)`.
- **Symptom:** `W0005`, or the top-ranked probes have the highest fold, self-match or k-mer count.
  **Cause:** lower is better for these measurements. **Fix:** `ascending`.
- **Symptom:** `E0300 unknown name` for a literal. **Fix:** sequences are quoted: `"ACGT"`.
- **Symptom:** `E0219` on a `require`. **Cause:** the bound lies outside what the measurement can
  be, most often a GC percentage without its unit (`gc in 40 .. 60`). **Fix:** `40 % .. 60 %` or
  `0.40 .. 0.60`. `W0015` is the mild form: the bound holds for every candidate (`gc <= 60`,
  `genes >= 0`), so it filters nothing.
- **Symptom:** `W0013`. **Cause:** two targets bind the same table row and an emitted oligo reads
  a sequence from it (the same barcode for two genes). **Fix:** give each target its own row; if
  the sharing is meant (one amplifier for all genes), declare `table NAME(...) shared { ... }`.
  `W0014` names a row that no target binds.
- **Symptom:** `E0518` or `E0519` on a `sample`. **Cause:** the expression table is not where
  `file:` says (relative to the protocol file), or its header lacks the `ids`/`value` columns, or
  the value column holds text. **Fix:** correct the path or the column names (a comma-separated
  table needs `.csv` in its name; `#` lines before the header are skipped).

## Optional probe-set steps

- **`cross_hybridization` fails at run.** Check `blastn -version` (NCBI BLAST+, `E0750`). The
  specificity search of the template is separate. `oligos` and `allow` pairs name oligos or parts
  that are `+` operands of an emitted oligo (`E0410`). No step accepts sequences that depend on
  `index` (`E0506`).
- **`take_uniform` fails or changes between runs.** It replaces `take_evenly` only if uniformity
  may replace even tiling. Keep `spacing`. `seed` is required, so a run is deterministic; every
  measurement in `by:` must be numeric and defined for the candidates. More iterations cannot
  recover missing candidates.
- **Coverage unavailable.** `not_applicable` is expected for regions and literal sequences
  (`W0740`). For `insufficient_data`, read `reason`. Neither status means zero coverage. Changing
  `min_probes` never changes the selected set.
- With `relax`, these steps are not allowed in `select` (`E0527`).

## Reference, indexes and programs

- **Symptom:** `E0751 ... is not built`, shown at the `measure` line that needs the index (YAML:
  at the attribute key). **Cause:** a UPL run does not build indexes. **Fix:** the
  command in the message (`uprobe-upl reference build NAME --genomes FILE --index bowtie`), or
  `--protocol protocol.upl` for all the protocol needs, or `run --build-missing`.
- **Symptom:** `E0750 the program bowtie is not installed`. **Cause:** Bowtie 1 is a separate
  package from Bowtie 2. **Fix:** `conda install -c bioconda bowtie`, set `UPL_TOOLS_DIR`, or build
  and run with `--backend native`. Never deliver short probes checked only with `method: local`.
- **Symptom:** the first build takes long. **Cause:** a genome-scale index, e.g. the Bowtie 2
  genome index for `mapped_sites` (DNA FISH; hours for a mammalian genome). **Fix:** build once
  with `uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.upl -t <cores>`.
- **Symptom:** `E0602`, or an index build fails immediately. **Cause:** gzipped or truncated
  FASTA, a Git LFS pointer file. **Fix:** `head` the FASTA (must start with `>`); decompress, or
  bgzip + `samtools faidx`.
- **Symptom:** a run spends long at the first `kmer_count` with a new `k`. **Cause:** each k-mer
  length has its own genome-wide Jellyfish table. **Fix:** for a locus-sized target `scope: locus`
  (one pass over the genome counts only the candidates' k-mers), or `--backend native` (no table).
- **Symptom:** `E0752`. **Cause:** the index was built from other FASTA/GTF files than the entry
  names now. **Fix:** delete it and build again.
- **Symptom:** `W0750` (an index without a record, older than the reference files). **Cause:**
  built by `uprobe` or by hand. It is used as it is; rebuild if the files changed.

## Targets and transcripts

- **Symptom:** `E0603 gene X is not in the annotation`. **Cause:** names are matched against GTF
  `gene_name`, case-sensitively (`GAPDH` human, `Gapdh` mouse); gene ids and old aliases do not
  match. **Fix:** the message suggests the closest name; look the gene up in the GTF; for an
  unnamed gene use a `sequence` target named after its gene id. `--continue-invalid` skips invalid
  targets and lists them (`partial`, or `no_valid_targets` with exit 3).
- **Symptom:** `E0604`. **Cause:** a region on a sequence the FASTA lacks (`chr1` vs `1`) or past
  its end; or a gene whose GTF chromosome is not in the FASTA (GTF and FASTA of different
  assemblies). Regions are never clipped. **Fix:** correct the coordinates or use a matching pair.
- **Symptom:** `W0603` / warning `duplicate_gene_names`. **Cause:** the annotation gives the name to
  several genes or loci, tiled together as one target. **Fix:** if one locus is meant, list its
  transcript ids (`transcripts: ["ENST..."]`) or give its sequence.
- **Symptom:** `E0605 no transcript of X is tagged ...`. **Cause:** non-Ensembl GTF (RefSeq,
  custom), or an old release without tags. **Fix:** list transcript ids, or `transcripts: all`;
  MANE exists only for human (`W0602` reports the fallback to canonical).
- **Symptom:** `E0609` on a transcript id written with a version (`"ENST00000356142.3"`).
  **Cause:** the annotation has that transcript in another version (or records none); another
  version may have other exons, so it is never matched silently. **Fix:** look at the transcript
  of the version the message names; write that version, or none to take the annotation's.
- **Symptom:** `E0614`, or `E0546` / `E0547` from `check`, on `junction_distance` /
  `junction_overhang`. **Cause:** no exon structure to measure: a reference registered from a
  transcriptome FASTA (`E0614`), a `utr` / `genome` / `literal` source or a `sequence` / `region`
  target (`E0546`), `gene` targets with `transcripts: all` (`E0547`). **Fix:** a genome FASTA with
  its GTF; `mrna` or `cds`; `transcript` targets or `transcripts: mane | canonical | [ids]`.
- **Symptom:** every candidate of a target fails a `require` on `junction_distance`, with `W0606`.
  **Cause:** the target has no junction that counts (one exon, or `absent_from:` leaves none).
  `W0607` lists gaps between exons shorter than `min_intron` (20 nt), which are not junctions.
  **Fix:** `references/upl/catalogue.md`, "Exon-exon junctions"; report the target.
- **Symptom:** a target has `candidate_windows: 0` (warning `no_candidate_windows`). **Cause:**
  with `cds`/`utr`/`mrna` and `transcripts: all`, windows do not cross junctions and every segment
  is shorter than the window. **Fix:** a single transcript (`mane`/`canonical`/ids: spliced tiling;
  not for `utr`) or a shorter window.
- **Symptom:** no windows with `utr(...)`. **Cause:** no UTR features (non-coding gene, or a GTF
  without UTR lines). **Fix:** `mrna(...)`.

## Too few probes

**Report the shortfall first.** The run that follows the method's published rules (its length, GC,
Tm, spacing, the sample's expression table with `min_fraction_of_target` and `exempt: copies()`) is
the result; write down probes vs requested and `top_removal_stage`, and deliver that set with the
shortfall if nothing below is justified. Then read `targets.<t>.after_stage`, `top_removal_stage`
and `execution.steps`, change one thing per run, report the yield of each change, and do not fill
the count with a different length:

| Stage that removed most | Likely cause | Fix (keep the method's specificity rule) |
| --- | --- | --- |
| `Filters` (off-target requirement) | processed pseudogenes/retrocopies that copy the target; paralogs sharing the CDS; unexpressed genes counted | `exempt: copies()` (non-protein-coding copies only; paralogs and protein-coding copies stay counted); `sample` with your sample's table (+ `min_fraction_of_target: 0.05`) named in `expression:`; `mrna` instead of `cds` (UTRs diverge more than CDS); see `references/concepts/specificity.md` |
| `Filters` (Tm/GC requirement) | measured under other conditions or formula, or the window is too narrow for the region's GC | check the `conditions` in `explain`; formamide entry below; reproduce the published window under its own conditions and formula (`method:`); do not stretch it, and do not change lengths set by the method |
| `Remove overlap` | short target: few non-overlapping sites; repeats; first-fit packing | lower the gap of `spacing` to the method's smallest published value (smFISH: 3 nt Raj, 2 nt Stellaris), longer region (`mrna` not `cds`), amplified methods for very short RNAs (`references/concepts/targets-and-isoforms.md`); the repeat and packing entries below |
| `Off-target pool limit` | many probes share one off-target gene | expected; it trades count for cleanliness |
| `Cross-hybridization` | unintended conflicts or intended partner binding | check per-target unit losses and `allow` pairs. If the method allows it, compare `strategy: by_larger_region` to protect smaller pools. Never weaken required thresholds to fill the count. |
| `Homogeneity` | too few distinct units entering selection | check the counts of the earlier stages and `per_target`. Changing weights cannot fix a shortfall. |
| `Equal spacing` | never below the request | the shortfall is upstream |

Which requirement fails: `execution.steps` lists every `require` with rows before and after, in
plan order (cheap ones first, so an alignment requirement only sees what GC and Tm left). To count
one requirement over all candidates, check a scratch copy without the other requirements.

- **Symptom:** with `relax`, `summary.json` shows `relax_level_reached: 2` for a target whose rows
  all have `relaxed` 0. **Cause:** the levels were tried and admitted nothing; `relax_level_used`
  (0 here) is the level the rows come from. **Fix:** nothing to fix in the table; the levels do not
  loosen what limits this target (read `top_removal_stage`).

### Keep the rules, change the selection

When a set is short, change how windows are chosen, never the limits they must meet.

1. **Published limits stay fixed.** Loosening one (GC, gap, Tm floor, pool cap) to fill the count
   usually costs more probes than it wins, and a check against the loosened protocol still passes.
   Verify with `check_probes.py` and the source's values, not the protocol's. Still short after 2-4:
   deliver fewer probes and report it; single mRNAs are detected with sets well under 48 (Raj A et
   al. 2008 Nat Methods 5:877).
2. **Short targets: vary the length, select the tiling as a set.** Where the method publishes a
   length range, let a site's length vary inside it to bring GC or Tm into the window (standard
   length where it passes: next section), at the smallest published gap. Variable-length designers
   pick the non-overlapping set as a whole by dynamic programming (Oligostan, Tsanov N et al. 2016
   NAR 44:e165; OligoMiner, Beliveau BJ et al. 2018 PNAS 115:E2183). `spacing` is first-fit from
   the 5' end: with one length it already finds the most windows, with a `length` or `parts` range
   it can find fewer. Then select on the passing candidates: run a scratch copy of the protocol
   whose `select` block (and `relax`, if any) is removed (every candidate that passes the requirements is written), and
   per target take the largest set that keeps the gap (sort by end; `best[i] = max(best[i-1],
   best[j] + 1)`, `j` the last window ending a gap before `i` starts; break ties toward the
   standard length). Write the chosen rows of U-Probe's table to a TSV, never retyped, and check
   it with `check_probes.py --min-gap`.
3. **Expressed paralogs and pseudogenes: cap probes per off-target gene while selecting.** One
   off-target probe gives no spot, several on one off-target transcript do (Raj 2008), so a
   per-probe pass is not enough. On many-probe methods (SKILL.md rule 5) add `pool_limit(genes,
   max_per_gene: N, rank: [genes ascending])` with a `sample`: it counts only expressed genes and
   caps per target before `take_evenly` picks the final set (`mrna` so the UTRs are candidates).
   Fix `N` before the run and never raise it to fill the count. The pool runs after `spacing`, so a
   window it drops is not replaced by an overlapping one; when you select on the passing candidates
   (2), apply the cap inside the selection. Check: count each gene of `<measure>.off_targets` per
   target in the final TSV.
4. **Tm windows: at their own conditions, per half.** Nearest-neighbour Tm moves strongly with
   [Na+] and strand concentration (SantaLucia J Jr 1998 PNAS 95:1460; Owczarzy R et al. 2004
   Biochemistry 43:3537), so a window holds only at the salt, oligo concentration and formamide its
   source states with it: measure it with a `conditions` of its own (and `method:` for a named
   formula), not under the experiment's buffer. In split units (padlock + primer, split initiators)
   each half must meet it: one `tm` measurement per half, required per half, checked with
   `--part-tm`. Lengthen a low half within its published range (`parts` with ranges) before
   accepting a low Tm.

### Length ranges are not a way to fill the count

`length: 18 nt .. 22 nt` makes a window of every length at every start, and `spacing` keeps the
shortest passing one per start. With a range around the standard length most of the set therefore
leaves the standard length (18-mers where 18 passes, 22-mers only where shorter ones fail), which
is a different set from the published one, not a rescue. Keep the standard length wherever it
passes and take another length only at the sites where it fails, by ranking the windows of each
start by their distance to the standard length with `prefer:` of `spacing` (a measurement, lower
is better; the stand-in part only supplies the reference length):

```upl
protocol standard_length_first
reference hg38
targets { gene GAPDH }
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
site = windows(mrna(transcripts: mane), length: 18 nt .. 22 nt)
part binding = rc(site)
part standard_20 = "AAAAAAAAAAAAAAAAAAAA"   // not ordered: a 20-nt stand-in whose length is the reference
oligo smfish_probe = binding
measure probe_len = length(binding)
measure standard_len = length(standard_20)
measure len_off = spread(probe_len, standard_len)   // |length - 20|, lower is better
measure probe_tm = tm(binding, at: hyb)
measure target_mapped_genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)
require target_mapped_genes <= 1
require probe_tm >= 37 C
select {
  spacing(3 nt, prefer: len_off)   // of one start's windows, the one nearest 20 nt
  take_evenly(48)
}
emit smfish_probe
summary(columns: [probe_len, probe_tm, target_mapped_genes], report: rna)
```

With only longer alternatives, `length: 20 nt .. 22 nt` needs no `prefer`: the shortest, 20 nt, wins
wherever it passes. Either way the other lengths must lie inside the method's published range, and
the final table's length distribution (`probe_len` counts) goes into the report; the
standard-length set stays the reference to compare the yield against. `prefer` chooses between
lengths of the same start only; it does not move starts (see "Overlapping or clustered probes").

### Repeats inside the target

- **Symptom:** warning `multi_site_oligos`; fewer probes than the target's length suggests.
  **Cause:** a target with tandem or internal repeats contains the same window at several
  positions, and one oligo binds every copy. U-Probe counts such an oligo once: `spacing` keeps
  identical sequences of a target once, `take_evenly` ranks it once. **Fix:** nothing to undo.
  Report the multi-site oligos (they carry more signal per probe) and count distinct oligos
  (`check_probes.py --min-probes`; with `--transcripts` it lists every site of a repeated window
  and applies `--min-gap` over all of them). If the distinct set is short, report it before adding
  anything.

## Formamide makes Tm requirements remove everything

- **Symptom:** `stage_removed_all` at `Filters`; `plan` may warn `W0102`; the Tm measurement's
  values are far below the window.
- **Cause:** a published Tm window (often computed at 0% formamide, e.g. MERFISH 66-76 C at 300 mM
  Na+) applied to Tm measured under the experiment's `conditions` with formamide. Primer3 lowers
  Tm by about 0.6-0.7 C per % formamide (`references/concepts/hybridization-and-tm.md`): a 20-mer
  at 45% GC computes about 60 C in 2x SSC, 40 C at 30% formamide, 27 C at 50%.
- **Fix:** measure with the window's own formula and design conditions: `tm(binding, at: design,
  method: merfish_design)` with `conditions design(sodium: 300 mM, probe: 5 nM)` (as the MERFISH
  template does; `oligominer` for OligoMiner's 42-47 C); or set the window relative to the real
  hybridization temperature under the real conditions. Never shift a window without saying which
  formula and conditions it refers to.

## Wrong strand

- **Symptom:** probes have the same sequence as the mRNA; the `mapped_genes` measurement is 0 on
  every row; or off-target lists contain antisense transcripts. **Causes and fixes:**
  - Binding part written as `site` for an RNA target: it must be `rc(site)` (`site` is the RNA
    sense sequence, 5'->3'). Exception: padlocks that bind **cDNA** (HybISS) carry the RNA-sense
    sequence in their arms, and the protocol says so with `experiment { target cdna  hybridize
    padlock at hyb }` (`language.md`, experiment).
  - `warning[W0023]` at `hybridize`: the named oligo has the strand of its own target. On an RNA
    target add the `rc`; for a cDNA design state `target cdna`; under `target cdna` remove an
    `rc` from the arms. Name every oligo that binds (`hybridize odd, even at hyb`): each is
    judged. Without a name it is reported, at the oligo, only when every emitted oligo is one
    sense copy of the window on an RNA target.
  - `mapped_genes` on a binding part (antisense) with `strand: sense`: use `strand: antisense`, or
    better measure `site` with `strand: sense`.
  - `strand: both` also counts transcripts antisense to the target, which the probe cannot bind
    (`W0008`): `sense` for `site`.
- Check: a correct RNA design has `binding == rc(site)` and the `mapped_genes` measurement >= 1 on
  every row (the own gene), except literal-sequence targets absent from the annotation. The own
  gene counts once even when copies of it on assembly patches or alternate haplotypes carry other
  gene ids under the same name, so do not regroup those ids or relax a `<= 1` requirement for them.

## Overlapping or clustered probes

- **Symptom:** final probes overlap. **Cause:** `take_evenly` without `spacing` picks evenly
  spaced *ranks* of overlapping windows. **Fix:** add `spacing(N nt)` before it.
- With a `length` range or `parts` with ranges, several candidates share a start; `spacing` keeps
  the first (shortest) passing one, or the lowest of `prefer:` (a measurement, e.g. a `spread` of
  two Tm, or a distance to the standard length, above). Require the lengths you want.
- `spacing` is first-fit from the 5' end: it takes a start, then the next start beyond the gap, and
  never looks back, so when the passing pool is barely enough it leaves no alternative for a weak
  window. It does not choose between different starts: put quality into `require`, and prefer a
  method's published criteria to extra ones. To keep the N best units of a
  target by a measurement, use `take_best(N, by: m ascending)` after `spacing`. If you must choose
  among overlapping candidates by an objective (`spacing` runs first and does not look at it), rank
  them yourself on the table of a scratch copy without `select` and verify the pick with
  `check_probes.py`, instead of adding a requirement the method does not publish (SKILL.md
  rule 10).
- Probes cluster in one region: the rest of the target failed requirements; `take_evenly` spaces by
  rank among survivors, not by distance.

## Off-target counts look wrong

- 22-30-nt windows with `method: local`: sites are missed (Bowtie 2 flagged only 69-88% of 25-30-nt
  windows with a site within 2 substitutions in another gene). Use `method: end_to_end`.
- Windows in repeats hit hundreds of genes; `method: local` reports at most 100 alignments, so
  counts saturate.
- Junction windows (one selected transcript): `mapped_sites` and `kmer_count` search the genome,
  where the intron splits the window; judge RNA probes by `mapped_genes`.
- A gene listed in `.copies` is exempt from the count and from `pool_limit`; read the list before
  delivery (a copy that is a real, expressed gene still produces signal).
  `off_targets.attributes.<m>.copies_not_exempt` names the copies that stay counted and why.
- `exempt: copies()` that exempts nothing for a target says so in the run log
  (`warning[W0756]` on standard error), with the reason: the largest share below `shared:` and its gene (the
  share is over all windows of the target, so a processed pseudogene holding only the CDS of an
  mRNA with long UTRs has e.g. 0.2 and stays counted), or genes that hold the share but are
  protein-coding or have no biotype (a GTF without `gene_type` / `gene_biotype` exempts nothing).
  Then: tile `cds()`, lower `shared:` and state it, or leave the requirement and report the gene.
- `sample`: warning `off_target_genes_not_in_expression_table` (genes, or with `level:
  transcripts` genes with hit transcripts the table lacks; counted unless `absent: ignore`); a
  table with no matching id stops the run (`E0754`: wrong species, identifiers or annotation
  release); `targets_not_in_expression_table` means `min_fraction_of_target` did not apply to those
  targets.
- A sample declared but named by no `mapped_genes` has no effect (`W0004`): add `expression: NAME`.
- A transcript table quantified on another annotation release misses new transcript ids (counted
  under `absent: count`); quantify on the reference's GTF, or accept `absent: ignore` knowingly.

## Readouts, amplifiers and design-level oligos

- **Symptom:** `warning[W0610]` at the end of a run. **Cause:** a readout, an amplifier component
  or a design-level oligo shares an exact run with a transcript that reaches its threshold (not a
  fixed length: 14 nt on a small reference, 18 nt for a 20-mer and 19 nt for a 30-mer on the
  human transcriptome; the line states it). **Fix:** another sequence; only when the sequence is
  meant to bind there (a poly(T) anchor, a published amplifier the user insists on), `accept
  reference_hits "reason"` on its oligo or table, and report the accepted hits
  (`summary.json` -> `accepted_reference_hits`). Never add the clause to silence the warning.
- **Symptom:** `warning[W0611]`. **Cause:** an `accept reference_hits` clause accepted nothing on
  this reference. **Fix:** remove the clause.
- **Symptom:** a readout probe, bridge or primer is missing from `*_probes.tsv`. **Cause:** it is
  a design-level oligo (`oligo NAME per ...`): one row per instance in
  `<name>_design_oligos.tsv`. `audit` and `conditions` do not check it (`W0032`).
- **Symptom:** `warning[W0033]`, or an oligo's `.modifications` column is missing. **Cause:** a
  `modify` belongs to the oligo it names; an oligo that concatenates a modified oligo is written
  unmodified. **Fix:** a `modify` of its own.
- **Symptom:** `warning[W0026]` on a Tm or dG. **Cause:** the measured sequence carries a
  `nucleotide` (LNA, 2'-O-methyl) or a `spacer` and the value is that of unmodified DNA: an
  RNA target, `tm`, a hairpin, a complex, an off-target or subject measurement, a name other
  than `"LNA"`, a spacer. **Fix:** for LNA against a DNA or cDNA target, `duplex_dg` /
  `bound_fraction` with `target: dna` or `cdna` score it; otherwise none in U-Probe, report
  the value as such.
- **Symptom:** `warning[W0040]`. **Cause:** the measured part is in several oligos with
  different LNA, or its LNA positions count from outside it over a part of variable length;
  it was scored as DNA. **Fix:** measure the oligo or a slice of it, or state the positions
  with `of:` the part.

## Output files

- A run that ends without probes writes `summary.json` but no table, and removes a table left by
  an earlier run in the same directory.
- One probe table per output directory (no time stamps): a second run into the same `-o`
  overwrites the first. Trust `summary.json` -> `output_files`. A protocol with design-level
  oligos also writes `<name>_design_oligos.tsv`; `lock verify` re-hashes both.
- `run --locked` fails with `E0761`: an input changed since the lock was written (the list says
  which); run without `--locked` to write a new lock.
- `lock diff` between a Bowtie/Jellyfish run and a `--backend native` run: `note[W0762]` lines
  ("same result expected") and exit 0 when the two tables have the same checksum. `error[E0761]`
  on `backends[...]` together with `error[E0762]: lock: output.sha256` means the tables really
  differ: compare them and report it. `run --locked` with the other `--backend` is always `E0761`.
- `--profile uprobe` on a `.upl` file: the table starts with the U-Probe 0.7.0 columns and
  continues with the UPL columns (`references/upl/results.md`); omit the option for the table
  the scripts of this skill read.
