---
name: u-probe-upl
description: Design and check FISH and in situ hybridization probes with the U-Probe compiler (`uprobe-upl`) and its protocol language UPL (smFISH and Stellaris, smiFISH, HCR v3, MERFISH, seqFISH+, padlock probes for in situ sequencing such as ISS and HybISS, STARmap, MiP-seq, targeted ExSeq, PRISM, RAEFISH, OpenFISH and other RCA designs, TDDN-FISH, Oligopaint and DNA FISH, oligo pools and libraries for them). Use when a user wants probes against an RNA (gene, transcript, isoform, intron) or a genomic DNA locus or chromosome, asks which binding length, Tm, GC, formamide, spacing, probe count or off-target rule to use, requests probe-set optimization (cross-hybridization, property homogeneity or isoform coverage), names a FISH or imaging-based spatial transcriptomics method, or mentions uprobe-upl, UPL, a `.upl` protocol or the U-Probe compiler. Not for PCR or qPCR primers or CRISPR guides.
---

# U-Probe with UPL: FISH and in situ probe design

`uprobe-upl` turns a declarative protocol written in UPL (`protocol.upl`) into probes: it cuts
windows from the target (`site`), builds each oligo from parts (binding region, readouts, initiators,
primers, padlock backbones), computes measurements (GC, Tm under the stated conditions, off-target
genes, genome k-mer counts), then applies requirements and selection steps. The protocol is checked
statically before anything runs, and every run that does not fail writes a lock file that makes it repeatable. Design
with it instead of writing your own scripts or aligner.

Paths are relative to this skill folder (the directory of this file). Read references only as directed.

## Setup

```bash
uprobe-upl --version                 # or build: cd compiler && cargo build --release -p uprobe-cli
                                     #           (binary: compiler/target/release/uprobe-upl)
which bowtie bowtie-build bowtie2 bowtie2-build jellyfish RNAfold blastn   # or: export UPL_TOOLS_DIR=<dir>
uprobe-upl reference hg38 -g genomes.yaml          # the reference: sequences, genes, transcripts
```

- The reference registry is a `genomes.yaml` (`NAME: {fasta: PATH, gtf: PATH, index_dir: DIR}`);
  `reference NAME` in the protocol is a key of it (`references/upl/workflow.md`, section 1).
  Without `-g` it is `$UPL_GENOMES`, else `./genomes.yaml`, else `~/.config/uprobe/genomes.yaml`
  (the run prints which). `uprobe-upl genome fetch | add | list` download and register genomes.
- Searches need an index. Build the ones the protocol uses once, after step 4:
  `uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.upl -t 16`. A run stops with
  `E0751` (it prints the build command) when one is missing, unless `--build-missing` is given.
- `--backend native` (the default, on `reference build` and on `run`) answers the exhaustive
  transcriptome search (`mapped_genes(method: end_to_end)`, rule 4) and `kmer_count` inside the
  program, with the same results: no Bowtie 1, no Jellyfish; `fold` too, without RNAfold. Local
  searches (`method: local`, `mapped_sites`) run as an exhaustive local alignment (Bowtie 2's hits
  and more) on a native genome index; `--backend external` or `auto` uses Bowtie 2 instead.
  `cross_hybridization` (blastn) always needs its program.
- Files already on disk (genome or transcriptome FASTA, GTF or transcript table, prebuilt
  indexes): `references/upl/references-setup.md` says how to register them, which indexes can be
  reused and which must be built.
- A missing program (`E0750`) is installed (`conda install -c bioconda bowtie bowtie2
  kmer-jellyfish viennarna blast`) or replaced by `--backend native` where that applies, never by
  your own code.

## Workflow

Copy this checklist into your notes and tick it off:

```text
- [ ] 1. Clarify: organism, cell type, technology, targets, probes per target, conditions, deliverable
- [ ] 2. Choose the technology and template (references/techniques/README.md)
- [ ] 3. Reference: genome + annotation in genomes.yaml (files given: references/upl/references-setup.md); indexes
- [ ] 4. Copy the template; edit reference, targets, tables, conditions, sample, probe count
- [ ] 5. uprobe-upl check: no errors, every warning read; explain: confirm what will run; plan: cost
- [ ] 6. uprobe-upl run --json into a fresh output directory (after step 5)
- [ ] 7. Inspect summary.json (optimizer, relax, reference_check when present), *_probes.tsv, *_design_oligos.tsv
- [ ] 8. Verify with check_probes.py (the method's own values), then the technique checklist
- [ ] 9. Short: report it, then only the allowed levers, one per run; never relax a rule
- [ ] 10. Deliver in the requested format, with the protocol, summary.json and the lock file
```

Feedback commands: use the cheapest one that answers the question, and know its limits.

| Command | Tells | Does not tell |
| --- | --- | --- |
| `check FILE` (ms, no reference) | every static error and warning: syntax, names, units, lengths, modification positions, strand of the hybridised oligo (`W0023`, `W0024`) | anything about the reference: genes, transcript ids and versions (`E0603`, `E0607`-`E0609`), introns (`E0614`), indexes, shared runs (`W0610`) |
| `explain FILE` | every argument, written or defaulted; static lengths; what `run` will still check | whether the design yields probes |
| `plan FILE` | order of work, cost class of each measurement, columns, the design-level groups; `--json`: `sha256`, equal to `plan.sha256` of the lock `run` writes | counts, run time |
| `run` | the probes, `summary.json`, the lock; design-level oligos and their `require`s first (`E0568`); the reference check (`W0610`, `W0611`); `--timings`: seconds per step and of that check | nothing about oligos changed afterwards |
| `audit PROBES -p FILE` | given oligos against the protocol's measurements and rules: value, bound, margin, line | design-level oligos (`W0032`: only `run` builds and checks them) |
| `conditions PROBES -p FILE` | a model-based range of temperature, formamide, salt, probe concentration | calibrated answers; design-level oligos (`W0032`); cDNA targets (`target cdna`: it stops, exit 2) |
| `lock verify DIR` | the tables in `DIR` still have the hashes of their lock | that the inputs are unchanged: `run --locked` |

### 1. Clarify the request

- organism (and the genome assembly or annotation release, if the user has one);
- sample and cell type, and whether expression data exist for it;
- technology, or the experimental goal it must serve (step 2);
- targets: gene symbols, a named isoform or exon-exon junction, a region (mRNA, CDS, UTR, intron) or a genomic interval;
- probes per target; hybridization conditions (formamide %, SSC or Na+, temperature, probe
  concentration); the deliverable (step 10).

Ask when the answer changes the design and cannot be inferred (organism, technology, isoform);
otherwise take the method's published default and say so.

### 2. Choose the technology and template

Read `references/techniques/README.md` (goal -> technology -> file -> template), then the technique
file. `ls templates/` shows the templates; smiFISH has none, its file gives a protocol.

### 3. Reference and indexes

```bash
uprobe-upl reference NAME -g genomes.yaml                     # is the entry readable? what does it hold?
uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.upl -t 16   # after step 4
uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.upl --backend native -t 16
```

- Write the registry entry by hand, with `uprobe-upl genome fetch -s SPECIES -r RELEASE` (Ensembl;
  pin `--release`; `--index native` also builds the native index) or `uprobe-upl genome add NAME
  --fasta F --gtf G` (files on disk); a transcriptome FASTA with a transcript table and no GTF:
  `uprobe-upl genome add NAME --transcriptome T.fa --records T.tsv`. Given files and prebuilt
  indexes: `references/upl/references-setup.md` (a Bowtie index of a plain transcriptome FASTA
  cannot be reused). `uprobe-upl genome list` shows the entries and their indexes.
  MANE Select tags exist for human only; Ensembl canonical for every species
  (`references/upl/workflow.md`, section 1).
- One-off run on files without a registry: `reference NAME(fasta: "g.fa", gtf: "g.gtf")` (paths
  relative to the protocol; warning `W0016`). Use a registry name for a protocol meant to be shared.
- RNA probes of ~30 nt or less need the exhaustive search: the Bowtie 1 transcriptome index
  (`--index bowtie`) or the native one. A genome index (`native:genome`, or Bowtie 2's
  `bowtie2-genome`, slow to build; an existing one can be reused) is needed only for
  `mapped_sites` (DNA FISH); a locus counts only its own k-mers (`kmer_count(..., scope: locus)`,
  no index). Check free disk first.

### 4. Copy and edit the template

```bash
cp <skill>/templates/smfish_stellaris.upl protocol.upl
```

Read its header (`Limitations`, `Replace`), then set:
- `reference`, `targets` (GTF `gene_name`, case-sensitive: `gene GAPDH` in human, `gene Gapdh` in
  mouse; `gene "HLA-A"` in quotes when the name is not an identifier) and the tables (real readout,
  initiator, barcode or primer sequences; no `N` left), each target bound to its row with `with`;
- the designated transcript in the source of `site`: `mrna(transcripts: mane)` (human) or
  `canonical`, or `["ENST..."]` for an isoform the user names; the source as the technique file says.
  When two isoforms of one gene are separate targets (each with its own probes, table row and
  rules), write each as `transcript NAME = "ENST..." of GENE` instead and leave `transcripts:`
  out; "must not bind the other isoform" is `subject_bound(probe, on: sibling_targets())`, "on a
  junction" `junction_distance` / `junction_overhang` (`references/concepts/targets-and-isoforms.md`);
- `conditions`: the user's conditions (`temperature`, `sodium` with 2x SSC = `390 mM`, `formamide`,
  `probe` per oligo, `magnesium`); keep a second `conditions` and a `method:` of `tm` that reproduce
  a published Tm window under its own conditions and formula;
- `sample` with the sample's expression table (`level: transcripts`, `min_value: 1`,
  `min_fraction_of_target: 0.05`), named in `expression:` of each `mapped_genes`, and
  `exempt: copies()` there: the default configuration (rules 5-6; "Expression profile" below);
- `take_evenly(N)`: the probe count, after `spacing(G nt)` at the method's spacing (the stricter
  published value when sources differ, and say so).

Nothing is generated behind your back: a protocol has exactly the measurements, requirements and
steps it declares. Only if the user or method calls for set optimization, read
`references/concepts/probe-set-optimization.md`: `cross_hybridization` needs `blastn`,
`take_uniform` replaces `take_evenly`, and `isoform_coverage` only evaluates the final set. Keep all
hard rules. The language is below; details in `references/upl/language.md` and
`references/upl/catalogue.md`.

### 5. Check, explain, plan

Run steps 4-6 one after another, never in parallel.

```bash
uprobe-upl check protocol.upl            # exit 0: no errors; warnings are printed and must be read
uprobe-upl explain protocol.upl          # every argument, written or defaulted; static lengths
uprobe-upl plan protocol.upl             # the order of work and the columns of the table (--json: sha256)
```

- `check` needs no reference. Each error has a code, the line and often a `fix:`; apply it and
  rerun until `protocol.upl: ok` (codes: "Common mistakes" below, `references/upl/diagnostics.md`).
- In `explain`, confirm: the transcripts option and window length of `site`; the length of every
  oligo (`[length 20 nt]`); the `conditions` each `tm` reads; `method`, `mismatches`, `strand` of
  each `mapped_genes`; every value marked `[default; ...]`; and the list "known only after binding
  to a reference", which is what `run` will still check (genes in the annotation, tags, indexes).
- In `plan`, each measurement shows its cost class (`cheap`, `fold` for folding and plugin calls,
  `align`, `heavy`) and the filters that run before it; `W0102` means a requirement no candidate can pass, `W0101` one that always holds.
- Targets are checked against the annotation when `run` binds the reference (seconds, before any
  search): a misspelt gene is `E0603` with the closest names.

### 6. Run

```bash
uprobe-upl run protocol.upl -g genomes.yaml -o out/run1 -t 8 --json > out/run1.json 2> out/run1.log
```

Exit 0: probes designed (`ok`, or `partial` when a target is short); 1: failed (the log has the
diagnostic; `summary.json` has `stopped_at`, `error` once the run had started); 2: bad command line;
3: no probes. New `-o` per run. Add `--backend native` when the reference was built so.

### 7. Inspect

`summary.json`: `status`, `warnings[].code`; per target `final` vs `requested_probes`,
`top_removal_stage`, `after_stage`, `transcripts` (`chosen_by`, `ids`); `attributes`; `off_targets`;
`reference_check` and `accepted_reference_hits` (readouts, components and design-level oligos against
the transcriptome), `modifications`, `encoding` when the protocol has them; with `relax`, `relax.targets.<t>` (`level_reached`, `level_used`, `by_level`, `reached_threshold`). The table
`<name>_probes.tsv` (and `<name>_design_oligos.tsv` when the protocol has design-level oligos: one
row per reagent and instance) has one row per unit in the order `select` leaves it (`order(...)` sorts the
whole table across targets: sort by `target`, `start` for the tiling). Columns, `optimizer` and the
lock file: `references/upl/results.md`.

### 8. Verify

```bash
python <skill>/scripts/check_probes.py out/run1/<name>_probes.tsv \
    --summary out/run1/summary.json --transcripts <index dir>/transcript.fa
```

The script (standard library only; `--help`) fails when a binding part is not the reverse
complement of `site`, a window is not on the transcript U-Probe designed on, or a sequence holds
non-ACGT letters; it reports per target the count vs request, distinct oligos, windows found at more
than one place (repeats), the span along the transcript, gaps and overlaps, binding length, GC, Tm
and off-target columns. Add `--gc`, `--tm`, `--min-gap`, `--min-probes`, `--part-gc`/`--part-tm`
(per half of split units), `--range` (any column, e.g. a dG), `--sense` (padlock arms that bind cDNA)
with the method's published values copied from its technique file, never from the protocol you
wrote: each technique checklist ends with the exact command (`references/upl/template-qa.md`). Only
a value the user set explicitly (a probe count, a spacing) replaces the method's in that command.
Binding parts are found by a name ending in `binding`; name others with `--binding COLUMN`
(reverse-complement parts, e.g. padlock arms on RNA) or `--sense COLUMN`.
`transcript.fa` (records `<gene_id>_<transcript_id>`) lies next to the genome FASTA, or in
`index_dir`. Then confirm strand, transcript (`chosen_by`), empty `<measure>.off_targets` with
`.copies` and `.unexpressed` named, counts, Tm/GC under the declared conditions and spacing; finish
with the technique checklist and `references/upl/workflow.md` (section 8).

After any change to the delivered sequences (trimmed, flank or readout swapped, a probe added by
hand), or for probes the user brings, run `uprobe-upl audit PROBES -p protocol.upl -g genomes.yaml
-o audit` (`references/upl/audit.md`). To choose hybridisation conditions for a probe set, or to
check the protocol's, run `uprobe-upl conditions PROBES -p protocol.upl -g genomes.yaml -o cond`:
the conditions with the widest margin and where the declared ones fall; thresholds uncalibrated,
a range for a pilot experiment (`references/upl/conditions.md`). Limits of both: table above.

### 9. Too few probes: change the selection, not the rules

Report the shortfall of the run that keeps every hard rule (rule 10), per target with `top_removal_stage`
(`references/upl/troubleshooting.md`, "Too few probes"); then only these levers, one per run, with yields:
1. Specificity settings left out in step 4: `sample` + `expression:`, `exempt: copies()` (rule 6).
2. A longer region (`cds` -> `mrna`: Stellaris, Oligostan add UTRs) or one shared by the isoforms to count.
3. Spacing down to the method's smallest published value (smFISH: 3 nt Raj 2008, 2 nt Stellaris).
4. Another length only at sites where the standard one fails, inside the published range.
5. Fewer probes: deliver the best set that meets every hard rule; report the shortfall and its cause.

In a panel, write lever 3 (or a loosening the user asked for) as `relax when count < N { level {
spacing(2 nt) } }`: only the targets below `N` get the level, the units of the strict design are
kept, and the column `relaxed` records the level of every probe (0 = as written). A level may hold
only what rule 10 allows; `relax` is a way to state an allowed lever, not a licence.

### 10. Deliver

Produce the format the user asks for (TSV, CSV, FASTA, an order sheet) from the final TSV with code,
never by retyping: sequences 5'->3' with probe ids (`<target>_<index>`) and targets; `protocol.upl`,
`summary.json`, `<name>_design_oligos.tsv` when there is one, and `<name>.lock.json` (compiler version, hashes of protocol, reference, indexes and
table; `uprobe-upl run ... --locked` repeats the run and fails on any difference, `uprobe-upl lock
verify out/run1` re-hashes the table, `uprobe-upl lock diff A B` compares two runs: exit 0 and
`W0762` notes when only the back end differs and the tables are equal); the reference (`summary.json` -> `reference`) and transcript
ids; the conditions the Tm values refer to; modifications (a `modify` declaration gives the column
`OLIGO.modifications` of the table, one JSON record per modified site, and `modifications` in
`summary.json`; a dye or 5' phosphate the protocol does not declare is in neither, so name it); every non-default choice, template departure and shortfall.

## The language

A file is `protocol NAME "description"` followed by declarations in any order; line breaks do not
matter; `//` starts a comment (ASCII only: write `37 C`, not the degree sign). One complete protocol
(HCR v3 split-initiator pairs, initiators per target from a table):

```upl
protocol hcr_pairs "HCR v3.0 split-initiator probe pairs"
reference hg38                              // a key of genomes.yaml

targets {                                   // gene | transcript NAME = "ENST..." of GENE | region "chr:start-end" | sequence NAME = "ACGT"
  gene GAPDH with amplifier B1              // `with TABLE ROW` binds one row of a table to the target
  gene ACTB with amplifier B2
}

table amplifier(init_odd: seq, spacer_odd: seq, spacer_even: seq, init_even: seq) {
  B1 = ["GAGGAGGGCAGCAAACGG", "AA", "TA", "GAAGAGTCTTCCTTTACG"]
  B2 = ["CCTCGTAAATCCTCATCA", "AA", "AA", "ATCATCCAGTAAACCGCC"]
} from "insitu_probe_generator v0.3.2"      // `from` records a source; it changes nothing

conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 4 nM, formamide: 30 %)

// The window on the target, sense strand, 5'->3'; `parts` names contiguous pieces of it.
site = windows(mrna(transcripts: mane), length: 52 nt,
               parts: [left 25 nt, gap 2 nt, right 25 nt])

part odd_binding = rc(site.left)            // a probe that binds RNA is rc(...)
part even_binding = rc(site.right)
oligo probe_odd = amplifier.init_odd + amplifier.spacer_odd + odd_binding   // TABLE.column
oligo probe_even = even_binding + amplifier.spacer_even + amplifier.init_even

measure odd_tm = tm(odd_binding, at: hyb)   // measurement functions are called only in `measure`
measure even_tm = tm(even_binding, at: hyb)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense,
                             binding: [site.left, site.right])   // each oligo searched on its own; a gene
                                                 // counts when every oligo of the unit has a site in it

require genes <= 1                          // every `require` applies, then `select` top to bottom
require odd_tm >= 37 C
require even_tm >= 37 C

select {
  spacing(2 nt)                             // min gap between kept sites, first fit from the 5' end
  take_evenly(20)                           // probes per target
  order(genes ascending)
}

emit probe_odd, probe_even                  // the oligos of one unit = one row of the table
summary(columns: [odd_tm, even_tm, genes], report: rna)
```

### Compact reference

Required: `protocol`, `targets`, `site`, `emit`; `reference` whenever a gene, a transcript, a region
or a reference search is used. At most one each of `reference`, `targets`, `site`, `experiment`,
`select`, `relax`, `emit`, `summary`.

| Declaration | Form |
| --- | --- |
| targets | `gene NAME`, `transcript NAME = "ENST00000348035" of GENE` (one annotated transcript as a target of its own: several isoforms of a gene in one protocol; `transcript`, `of` are not reserved), `region "chr1:1000-2000"` (1-based, inclusive, + strand), `sequence NAME = "ACGT..."` (RNA sense); each may add `with TABLE ROW` (one row per table) |
| reference | `reference hg38`; `reference hg38(min_intron: 30 nt)` (shortest gap the junction measurements take for an intron, default 20 nt) |
| table | `table T(col: seq, n: int, x: float, min_tm: C, dye: text, list: seq[4]) { ROW = ["ACGT", 3, 0.5, 47.5, "Cy5", ["A", "C", "G", "T"]] }`; unit columns hold plain numbers; `text` is read only by `modify`; after the columns `shared` (several targets on one row is meant), after `}` `accept reference_hits "reason"` and `from "source"` |
| conditions | `conditions N(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, magnesium = 0 mM, dntp = 0 mM, formamide = 0 %)`; several may be declared |
| experiment | `experiment { target rna \| dna \| cdna  hybridize OLIGO at CONDITIONS  wash at CONDITIONS }` (each line optional; several oligos: `hybridize odd, even at hyb`): gives the thermodynamic calls their `at:`, `target:`, `wash:`; `target cdna` (padlocks on first-strand cDNA: arms are `site` without `rc`) is never inferred |
| sample | `sample N(file: "quant.sf", ids: ["Name"], value: "TPM", min_value: 1, level = genes \| transcripts, absent = count \| ignore, min_fraction_of_target?: 0.05)` |
| site | `site = windows(SOURCE, length: 20 nt \| 18 nt .. 22 nt, step = 1 nt, parts?: [a 20 nt, gap 0 nt .. 2 nt, b 20 nt])`; SOURCE: `mrna(transcripts = all)`, `cds(...)`, `utr(...)` with `transcripts: all \| canonical \| mane \| ["ENST..."]`; `genome(masked = keep \| drop, mask?: "repeats.bed")`; `literal()` |
| part, oligo | `part NAME = EXPR` (a named piece, a table column), `oligo NAME = EXPR` (synthesised; must be in `emit`, except `oligo NAME per design \| per row of TABLE \| per target \| per element of TABLE.COLUMN = EXPR`: built once, second table) |
| modify | `modify OLIGO(five_prime?: END, three_prime?: END, internal?: [ITEM, ...])`; END: `phosphate \| hydroxyl \| fluorophore(NAME) \| quencher(NAME) \| label(NAME) \| anchor(NAME) \| blocker(NAME)` (3' only); ITEM on a base: `fluorophore \| quencher \| label \| nucleotide (NAME, at: P, of?: PART)`, between bases: `spacer(NAME, after: P, of?: PART)`, `phosphorothioate \| disulfide (after: P, of?: PART)`; NAME: `"Cy5"` or a `text` column `TABLE.dye`; P: `3`, `[3, 7]`, `every(4, start = 1)`, `each("T")` (`at:`), `boundary(A, B)` (`after:`). Chemistry by kind and position only, no vendor codes (`references/upl/language.md`) |
| measure | `measure NAME = FUNCTION(...)` (catalogue below) |
| require | `require COND`: `m <= 1`, `m >= 37 C`, `m in 0.40 .. 0.60`, `not m`, joined by `and` / `or`; names of measurements only |
| select | `select { STEP ... }`, steps run top to bottom |
| relax | `relax when count < N { level { require m in 0.35 .. 0.65 } level { spacing(1 nt) } }` |
| emit, summary | `emit a, b`; `summary(columns: [m1, m2], stats = [count, mean, std, min, max], report = none \| rna \| dna)` |
| import | `import readout, hyb from "lab/common.upl"` (a file starting with `library NAME`; tables, conditions, constant parts, templates, extern blocks); `from "std:encoding"`: the built-in readouts and amplifiers |
| generated readouts | `table extra = orthogonal(count: 8, length: 20 nt, avoid: [merfish_moffitt2016], seed: 1) as readout` after importing the avoided table. Use `readouts: extra` in the codebook. Omit `k` to search. `run` writes `extra.tsv` and records its checksum in the summary and lock. See `examples/encoding/orthogonal.upl`. |
| a set the units draw from (stems, barcodes) | `table stems = orthogonal(count: 24, length: 10 nt, k: 5, seed: 1) as seq` (one plain `seq` column named `seq`); `oligo stem per element of stems.seq = stems.seq`; `measure stem_cross = cross_dg(stem, with: rc(stem), at: hyb)` (each stem against the others) with `require stem_cross >= -4 kcal/mol`; `part s = distinct(stems.seq, index)` (never the same stem twice; needs `take_evenly(N)` in `select`). See `examples/stem_pairs.upl`. |
| several strands in one structure (split probes closing a three-way junction, a bridge, a docked amplifier) | `complex twj(strands: [target, probe_5, probe_3], helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)], junction: 0 kcal/mol from "assumed, not measured")`; `measure closed = complex_fraction(twj)`; `measure alone = complex_fraction(twj, without: target)`; `measure dg = complex_dg(twj)`. Each `pair` names a part and its `rc(...)`; `junction:` has no default and needs `from`. The value is uncalibrated (`W0035` on every such measurement): rank with it and compare `without:` with the whole; tell the user it is not a yield. See `examples/three_way_junction.upl`, `references/upl/language.md`. |
| a pre-assembled complex with a mixing ratio (an amplifier, primary : secondary = 1 : 4), followed through dilution and wash | `conditions assembly(temperature: 22 C, sodium: 975 mM, strands: {primary: 1 uM, secondary: 4 uM})`; `complex amplifier(strands: [primary, secondary * 4], helices: [pair(arm, rc(arm))], junction: 0 kcal/mol from "no junction: independent sites")`; `measure occ = complex_occupancy(amplifier, at: assembly, then: [amp_step, probe_wash], dilution: 20)`; `measure intact = complex_fraction(amplifier, at: assembly, then: [amp_step, probe_wash], dilution: 20)`. Only one helix between two oligos (`E0589` otherwise); the arm must stand exactly n times on the first strand (`E0588`). It is an equilibrium of independent sites (`W0038` besides `W0035`): **it does not say whether the complex survives a wash**, which is kinetic; tell the user so. See `examples/amplifier_complex.upl`, `references/upl/language.md`. |
| codebook | `codebook code(binary(bits: 16, weight: 4, distance: 4) \| pseudocolour(rounds: 4, colours: 16, parity?: true) \| words: TABLE, readouts: TABLE, assign = declaration \| seeded(N) \| balanced(SAMPLE), blanks = all \| N, min_probes = take of select, channels = 1, distance?: N, max_shared = 12 nt) from "..."`; one per protocol; probes read `code.readout(k)` |
| imaging | `imaging plan(rounds: 8, channels: ["Cy5", "Alexa750"], map: sequential \| TABLE(round: int, channel: int) \| {B1: [1, 1], ...}, max_spots?: 3000)`; tied by `experiment { image code with plan }` or `image AMPLIFIER_TABLE with plan` |
| extern | `extern demo { measure gc_skew(s: seq) -> float  step thin(by: measure, keep_every: int, seed: int) }`, called as `demo.gc_skew(site)` in `measure`, `demo.thin(...)` in `select` |

`name = value` above is a default and may be omitted; `name?` may be omitted (feature off);
everything else is required. `uprobe-upl explain` shows every resolved default.

**Units.** Every quantity carries its unit: lengths and distances `nt`, temperatures `C`,
concentrations `M`, `mM`, `uM`, `nM`, `pM`, energies `kcal/mol`; `10 %` is `0.10`. Counts (mismatches,
probes) are plain integers. GC is a fraction: `0.40 .. 0.60` or `40 % .. 60 %`, never `40 .. 60`.

**Sequence expressions** (in `part` and `oligo`): `"ACGT"` (upper-case DNA), `a + b`, `rc(s)`,
`reverse(s)`, slices `s[1 .. 13]` (1-based, both ends included; last 13 nt `s[-13 .. -1]`),
`site`, `site.PART`, `TABLE.column`, a list element `TABLE.list[1]`, and by unit number
`cycle(TABLE.list, index)` (`index` = 1, 2, 3, ... along each target after selection; nothing that
depends on it can be read by `require` or `select`). `distinct(TABLE.list, index)` is the same
choice without wrapping: no two units get the same element, and `select` must bound the units
(`E0576`, `E0577`); what the list must satisfy is checked on the list (`per element of`,
`cross_dg`, `references/upl/language.md`). Choice and repetition:
`if mod(index, 2) == 1 then A else B` (both branches; in parentheses when it is an operand),
`repeat(s, 3)`, `join(for k in 1 .. 3: rc(cycle(T.list, index + k)))`; counts and bounds are
constant ints. A layout used more than once is a template:
`template tailed(binding: seq, arm: seq, copies: int) = binding + join(for k in 1 .. copies: "TT" + arm)`,
called as `tailed(rc(site), T.arm, copies: 2)` (sequences by position, the rest by name; the
body reads only its parameters, so `site`, `index` and table columns are passed in; no
recursion; importable from a library). No other operators, no general loops.

**Measurements** (first argument: any sequence expression; units and options in
`references/upl/catalogue.md`):

```text
gc(s)  base_fraction(s, bases: "G")  length(s)  start(site)  end(site)
max_homopolymer(s)  max_window_count(s, bases: "GC", window: 8 nt)  matches(s, "A{5}|T{5}|C{5}|G{5}") -> bool
max_tandem_repeat(s, unit: 3 nt .. 4 nt)   -> int, most copies in a row of one 3- or 4-nt motif ("no motif three times": require r < 3)
tm(s, at: CONDITIONS, method = primer3 | multi_padlock_design | merfish_design | oligominer)   -> C
fold(s, at: CONDITIONS)  rna_dna_dg37(s)                                                       -> kcal/mol
self_match(s)  spread(m1, m2)   (max - min of measurements of one type)
lookup(s, {"AT": 1.0, "GC": 0.1}, otherwise: 0.5)   -> float (keys ACGT, all the length of s)
measure NAME = m1 / (1 + m2)    + - * / ( ) over measurement names, numbers, quantities; units checked
measure NAME = count(COND, COND, ...)             -> int, how many of the conditions hold (soft flags)
measure NAME = panel.max_tm - m1                  a number column of the target's row is an operand; also abs(x), min(a, b), max(a, b)
measure NAME = min(abs(m1 - panel.at), otherwise: 1_000_000 nt)   min / max of ONE value: over the elements of a list column (at: nt[])
mapped_genes(s, method: end_to_end | local, mismatches: 0-3 (end_to_end only), strand: sense | antisense | both,
             exempt?: copies(), binding?: [site.a, site.b], max_gap?: 10 nt, expression?: SAMPLE)  -> int, target included
mapped_sites(s)  kmer_count(s, k = 35 nt, strand = both, scope?: genome | locus)                -> int
junction_distance(site.PART, absent_from?: OTHERS)  junction_overhang(site, absent_from?: OTHERS) -> nt
nearest_junction(site.PART, absent_from?: OTHERS)   -> nt, the position of that nearest junction: which junction a candidate is on (for `per:`)
subject_mismatches(oligo, on: SUBJECTS) -> int   subject_dg(oligo, on:, at:) -> kcal/mol   subject_bound(oligo, on:, at:) -> 0-1
  SUBJECTS / OTHERS: sibling_targets() | sibling_transcripts() | transcript("ENST...", of: GENE); on: also target(NAME), rna("ACGT") | dna(..) | dsdna(..)
duplex_dg(s, at:, target:)  hairpin_dg(s, at:)  dimer_dg(s, with?: OLIGO, at:) -> kcal/mol   bound_fraction(s, at:, target:, wash?:) -> 0-1
cross_dg(s, with: SEQ, at:) -> kcal/mol   cross_bound(s, with: SEQ, at:) -> 0-1   (design-level oligos only: each instance against the others)
complex_fraction(c, without?: STRAND, at:) -> 0-1   complex_dg(c, without?: STRAND, at:) -> kcal/mol   (c: a declared `complex`; uncalibrated, W0035)
complex_occupancy(c, at:, then?: [CONDITIONS], dilution?: d) -> 0-1   (c: one helix between two oligos, `[CARRIER, NAME * n]`; equilibrium of independent sites, W0038; `complex_fraction` takes `then:` / `dilution:` too)
offtarget_dg(s)  offtarget_load(s, expression?: SAMPLE)  specificity(s, expression: SAMPLE)   (native index; at:, target:, wash: as above)
```

`at:`, `target:` and `wash:` of the last three lines come from `experiment` when left out. A
junction measurement needs one spliced transcript per target (`transcript` targets, or
`transcripts: mane | canonical | [ids]`) and a genome reference with introns (`E0614`).

**Select steps:** `spacing(2 nt, prefer?: m)` (`spacing(overlap: 5 nt)`: may share 5 nt), `take_evenly(N)` or `take_evenly(per_target: {GAPDH:
48, ACTB: 24})`, `take_uniform(N, by: {m: 1.0}, seed: 1)`, `pool_limit(m, max_per_gene: 2, rank?:
[m ascending])`, `cross_hybridization(oligos: [a, b])`, `dimer_limit(oligos: [a, b], at: C)`, `offtarget_pool(m)`, `avoid_clusters(m, on_target: {...})`,
`take_best(N, by: m ascending)` or `by: [m ascending, n descending]`, `order(m ascending, n
descending)`, `isoform_coverage()` (last). `take_evenly` picks by position, `take_best` the N best
per target by a ranking (ties to the 5'-most; it filters, the kept units keep their order). Use
`take_best` only when the user or the method asks for a ranking; otherwise quality goes into
`require`, and `prefer:` ranks among windows of one start. `take_best(1, by: m ascending, per:
KEY)` and `take_evenly(N, per: KEY)` select within the units of a target that share the value
of the measurement `KEY`, which must be discrete (an int, a bool, a position; a float is
`E0507`): "one probe per junction" is `measure junction = nearest_junction(site.up)` and `per:
junction`; "the best of each class" is a `count(...)` measurement as `KEY`. With `per:` the
number of units per target is not fixed: no shortfall is reported, and `distinct` needs a later
step without `per:` (`E0576`).

**Per-target parameters.** A number column of a table (`panel.count`, `panel.min_tm`,
`panel.len`) may stand as a slice position (`rc(site)[1 .. panel.len]`), as an argument of a
select step (`take_evenly(panel.count)`, `spacing(panel.gap)`), on the right of a comparison in
`require` (`require probe_tm >= panel.min_tm`), as an operand of a measure expression
(`measure room = panel.max_tm - probe_tm`) and as the threshold of `relax`. Not in `windows`
(`E0411`) or in a measurement's arguments (`E0412`). Every target must bind the table. A list of
numbers whose length differs per target is a column `at: nt[]` (cells `[310, 742]`, `[]`), read
only by `min(...)` / `max(...)` of one argument in a measure expression: "at least 75 nt from
every position listed for the target" is `measure nearest = min(abs(pos - panel.at), otherwise:
1_000_000 nt)` and `require nearest >= 75 nt`, for any number of positions.

**relax.** After `select`, a target with fewer than `N` units is designed again with level 1, if
still short with level 2 (cumulative, at most 8). A level restates, one per line, a `require` that
is a simple bound on one measurement (`m <= v`, `m >= v`, `m in a .. b`; it replaces the one of the
same form) or `spacing(G nt)`, and may only loosen. Only with the steps `spacing`, `take_evenly`,
`take_best`, `order`, `isoform_coverage`.

**Design-level oligos** (`spec/upl.md` 21). A reagent that exists once is not a constant
`part` repeated on every probe row: `oligo bridge per design = ...`, `oligo readout_probe per
row of readout = readout.arm`, `oligo primer per target = ...`. Not emitted; written to
`<protocol>_design_oligos.tsv`; measured with sequence-only functions; a `require` on such a
measurement stops the run when an instance fails (`E0568`); `modify` applies
(`modify readout_probe(three_prime: fluorophore(readout.dye))`). `run` searches them, readouts and
amplifier components in the transcriptome: a shared run that reaches the threshold is `W0610`
(14 nt on a small reference, 18 nt for a 20-mer on the human transcriptome); a sequence meant to
bind there carries `accept reference_hits "reason"` on its oligo or table (`W0611` when it accepts
nothing). See `references/upl/language.md`.

**Encoding** (`spec/encoding.md`). Readouts and amplifiers come from the standard library,
`import merfish_moffitt2016, merfish_chen2015, seqfish_takei2025, hcr from "std:encoding"` (no
file; SABER sequences are placeholders: `E0856` until transcribed), or from the user's
table with a component column type (`readout`, `hcr_initiator`, `hcr_hairpin`, `saber_primer`,
`saber_imager`, `saber_hairpin`, `rca_backbone`) and a `from` (`E0859`). A `codebook` gives every
target (except `gene X not encoded`) a word; the probe reads `rc(code.readout(index + 1))` (the
readout of the word's k-th slot, cyclically) and the target needs no `with`. `check` reports
code size (`E0857`), imaging conflicts (`E0851`-`E0853`), readout cross-homology (`E0854`), HCR
pairing (`E0855`) and the HCR/SABER patent notice (`W0850`); with `balanced(SAMPLE)` the words
are assigned by expression when the file is read (`W0851`, `W0852`). `run` writes
`PROTOCOL.codebook.merlin.csv`, `.codebook.starfish.json`, `.rounds.tsv` (readout probes to
order per round), `.codebook.tsv` and `summary.json` `encoding`; `W0853` flags targets with
fewer probes than `min_probes`. Examples: `examples/merfish.upl`, `seqfish_plus_codebook.upl`,
`hcr_multiplex.upl`.

**extern.** A plugin is a program the user registered (`uprobe-upl plugin add NAME -- COMMAND`);
`uprobe-upl plugin describe NAME` prints the `extern NAME { ... }` block to paste, and
`uprobe-upl plugin check protocol.upl` binds it. An external measurement is used like any other.

### Common mistakes (code that `check` prints, and the fix)

| Mistake | Diagnostic | Fix |
| --- | --- | --- |
| `require probe_tm >= 37`, `length: 20`, `spacing(2)` | `E0203` needs a unit | `37 C`, `20 nt`, `2 nt` |
| `sodium: 390` | `E0203` (no fix offered) | `390 mM`; `390 nM` only warns (`W0009`) |
| `length: 20 bp` | `E0005` unknown unit | `nt` |
| `formamide: 30` | `E0207` must be between 0 and 1 | `30 %` |
| `require gc(site) in 0.4 .. 0.6` | `E0309` | `measure target_gc = gc(site)`, then `require target_gc in ...` |
| `require target_gc in 40 .. 60` | `E0219` no value can satisfy it (`gc <= 60` alone: `W0015`, always true) | `40 % .. 60 %` or `0.40 .. 0.60` |
| two targets `with code g1` (same barcode row) | `W0013` | one row per target; `table amp(...) shared { ... }` for a common amplifier |
| a table row no target binds | `W0014` | bind it or delete it |
| `sample s(file: "quant.sf", ...)` with no such file, or `ids`/`value` not in its header | `E0518`; `E0519` | path relative to the protocol file; the header's column names |
| an `oligo` missing from `emit`; a `part` in `emit` | `E0104`; `E0105` | emit every oligo; declare pieces with `part` |
| `mapped_genes(site, method: end_to_end, mismatches: 2)` | `E0201` needs `strand:` | `strand: sense` on `site` (rule 4) |
| `tm(s, hyb)` or `tm(s)` | `E0201`/`E0202` | `tm(s, at: hyb)` |
| `a >= 37 C & b >= 37 C`, `;`, `'AA'` | `E0001` | `and`; no terminators; double quotes |
| `require genes = 1` | `E0010` | `==` |
| `site[0 .. 19]`, `site[1:20]` | `E0403`; `E0010` | `site[1 .. 20]` |
| `gene HLA-A`, a name that is a keyword (`part sequence = ...`, `order(gene ascending)`) | `E0010`; `E0013`/`E0015` | `gene "HLA-A"`; another name (keywords: `protocol extern reference targets gene region sequence with table conditions sample site part oligo modify measure require select emit summary from and or not in ascending descending if then else for`) |
| a table read, a target without `with TABLE ROW` | `E0407` | bind every target |
| `table.list[index]` | `E0405` | `cycle(table.list, index)` |
| `cycle(stems, index)` where every unit needs its own stem; a `require` on the stem a unit drew | wraps silently; `E0506` | `distinct(stems.seq, index)` with `take_evenly(N)`; check the set: `oligo stem per element of stems.seq`, `cross_dg` |
| a measurement of an `index`-dependent oligo in `require` | `E0506` | measure the parts that do not depend on `index` |
| `"acgu"`; `"/5Phos/ACGT"`, a dye code in a sequence | `E0212` | upper-case DNA; `modify OLIGO(five_prime: phosphate)` |
| padlock arms on cDNA written `site` under an RNA target, or `rc(site)` under `target cdna` | `W0023` | state `experiment { target cdna  hybridize padlock at hyb }`; arms without `rc` |
| `oligo b = a + tail` where `a` has a `modify` | `W0033` | a `modify` belongs to one oligo: give `b` its own |
| `region` target with `mrna(...)`, `gene` with `genome()` | `E0500` | `genome()` for regions, `mrna`/`cds`/`utr` for genes |
| `mismatches` with `method: local`; `binding` on something else than `site` | `E0502`; `E0503` | `end_to_end`; first argument `site` |
| parts that do not sum to `length` | `E0400` | fix the lengths, or leave `length` out when all parts are fixed |
| `order(genes)` | `E0200` | `order(genes ascending)` |
| `require genes.off_targets ...` | `E0312` | detail columns are output only |
| YAML habits: `reference: hg38`, `- GAPDH`, `# comment`, `"key":`, `True`; trailing comma; a non-ASCII character in a comment | `E0041`-`E0045` (the message shows the UPL spelling); `E0016`; `E0004` | no colon after a declaration keyword, `gene GAPDH`, `//`, bare names, `true`; delete; ASCII |
| `strand: both` on `site`; `order(genes descending)` | `W0008`; `W0005` | `sense`; `ascending` (lower is better) |
| gene not in the annotation (at `run`) | `E0603`, closest names | the GTF `gene_name`, case-sensitive |
| `"ENST00000356142.3"` and the annotation has version 4 (at `run`) | `E0609` | check that transcript, then write its version or none |
| index not built; program missing (at `run`) | `E0751`; `E0750` | the printed `reference build` command, `--build-missing` or `--backend native`; install |

## Core rules

1. A probe binds its reverse complement: an RNA probe's binding part is `rc(site)`, readout
   sites rc of the labelled oligo; only cDNA padlock arms carry the RNA sense, and such a protocol states
   `experiment { target cdna ... }` (`references/concepts/probe-architecture.md`, `references/upl/language.md`).
2. Design on the reference transcript (`transcripts: mane` in human, `canonical` elsewhere) unless
   the user names isoforms; not the longest isoform and not `all`, which add alternative exons, 3'
   ends and retained introns the reference mRNA lacks. Isoform coverage only breaks ties; a reference
   transcript at ~0 TPM stays the design transcript (`references/concepts/targets-and-isoforms.md`).
3. Geometry comes from the method: the technique file's published windows (binding and arm length,
   GC, spacing, probes per target, formamide) and design conditions are hard rules (rule 10). Tm under
   the stated conditions is a check or a floor: never derive a length from a Tm you chose; reproduce a
   published Tm window under its own conditions and formula (a second `conditions` and `method:` of
   `tm`; `references/techniques/`, `references/concepts/hybridization-and-tm.md`).
4. Windows of ~30 nt or less need an exhaustive off-target search: `mapped_genes` with `method: end_to_end`,
   `mismatches: 2`, `strand: sense` on `site` (`method: local` cannot align < 22 nt, misses sites up to 30 nt); never write your
   own aligner; units of several oligos (HCR v3, SNAIL, MiP-seq) search each oligo with `binding:` (a gene counts when
   every oligo of the unit has a site in it; one `mapped_genes` per half when each half alone must be unique; `references/concepts/specificity.md`).
5. A near-match (<= 2 substitutions) in another expressed gene excludes the probe
   (`require target_mapped_genes <= 1` as a requirement, not a score); only many-probe methods (smFISH, smiFISH,
   MERFISH, seqFISH+, Oligopaint) may add the pool rule (`pool_limit`); HCR pairs and
   padlock/RCA units stay strict per unit (`references/concepts/specificity.md`).
6. "Expressed" means expressed in the user's sample: the `sample` table with `exempt: copies()` and
   `min_fraction_of_target` (`level: transcripts`) is the starting configuration, not a relaxation.
   `exempt` exempts only non-protein-coding genes that contain most of the target (processed
   pseudogenes, retrocopies: they are hit by every probe); paralogs, protein-coding copies and
   partial copies (a pseudogene of the CDS alone, of an mRNA with long UTRs) stay
   counted and copies are named in the report; a run that exempts nothing says why (`W0756`). Without a table every annotated gene counts (`references/concepts/specificity.md`).
7. Give every Tm with its conditions; a Tm window without them is meaningless (`references/concepts/hybridization-and-tm.md`).
8. U-Probe's output is the source of truth: never hand-edit or retype sequences; after any change
   (trim, flank, readout swap) re-run or re-check with `scripts/check_probes.py` and the
   off-target search (`references/upl/workflow.md`).
9. Report shortfalls before changing anything (target, probes vs request, cause); never pad a set with
   probes that fail a hard rule (`references/upl/troubleshooting.md`, "Keep the rules, change the selection").
10. Do not relax: the user's rules and the chosen method's published rules (length, arms, GC, Tm or dG,
    sequence rules, spacing, off-target rule) are hard constraints. Do not loosen one, or take another
    method's or tool's preset (another length range or GC window), unless the user asks; other sources in
    a technique file are context, not a menu. Add no check the method does not publish (composition,
    structure, position, coverage, Tm bands; validated sets violate them) or trade one against a
    published rule. The off-target search of rules 4 and 5 (each oligo, up to 2 substitutions) defines
    "unique" for every method; it is no added check. An unmet request gets the best compliant set + step 9.
    A `relax` declaration is bound by this rule like any other edit.

## Where to read what

| Situation | Read |
| --- | --- |
| Choosing a technology and template | `references/techniques/README.md` |
| smFISH, Stellaris, Raj-style probes | `references/techniques/smfish.md` |
| smiFISH, FLAP readout (no template; protocol in the file) | `references/techniques/smifish.md` |
| HCR v3 split-initiator pairs, amplifiers B1-B5 | `references/techniques/hcr-v3.md` |
| MERFISH encoding probes, readouts, codebooks, abundance limits | `references/techniques/merfish.md` |
| seqFISH+ primary probes, readout rotation | `references/techniques/seqfish-plus.md` |
| Padlock probes, ISS, HybISS, direct-RNA padlocks | `references/techniques/padlock-iss-hybiss.md` |
| STARmap SNAIL padlock + primer pairs | `references/techniques/starmap.md` |
| MiP-seq padlock + RCA primer | `references/techniques/mip-seq.md` |
| `double_hyb_rca` circle + amplification probe | `references/techniques/double-hyb-rca.md` |
| Targeted ExSeq padlocks (expanded tissue, SplintR, SBS/SOLiD barcodes) | `references/techniques/exseq.md` |
| PRISM colour-intensity padlocks (one imaging round) | `references/techniques/prism.md` |
| RAEFISH reverse padlock + priming probe + encoding probe | `references/techniques/raefish.md` |
| OpenFISH split probe pairs + reusable padlock | `references/techniques/openfish.md` |
| TDDN-FISH primary probes (DNA-nanostructure amplifier) | `references/techniques/tddn-fish.md` |
| Oligopaint, DNA FISH, chromosome paints, chromatin tracing, repeats | `references/techniques/oligopaint-dna-fish.md` |
| Commands, registry, indexes, pre-delivery checks | `references/upl/workflow.md` |
| Runtimes, probe yields and `check_probes.py` options of each template on real genes | `references/upl/template-qa.md` |
| Writing `protocol.upl`: every declaration, types, slices, tables, `experiment` (cDNA), `modify`, design-level oligos, templates, `relax`, `import`, `extern` | `references/upl/language.md` |
| A measurement or select step (junction and subject measurements included): arguments, units, defaults, index it needs, columns it writes | `references/upl/catalogue.md` |
| A diagnostic code (`E....`, `W....`) | `references/upl/diagnostics.md` |
| Table columns, `summary.json`, `explain`, `plan`, lock file | `references/upl/results.md` |
| `check` or `run` fails, too few probes, wrong strand, odd off-target counts | `references/upl/troubleshooting.md` |
| You know protocol YAML, or were handed a `.yaml` protocol | `references/upl/from-yaml.md` |
| Checking probes someone already has (a published, commercial or old set; a hand-edited table) | `references/upl/audit.md` |
| Which temperature, formamide, salt or probe concentration to hybridise at; are the protocol's conditions stringent enough | `references/upl/conditions.md` |
| Probe parts, orientation, split pairs, padlock arms | `references/concepts/probe-architecture.md` |
| Cross-hybridization, property homogeneity, isoform coverage | `references/concepts/probe-set-optimization.md` |
| Tm window, salt, formamide, GC, structure, homopolymers | `references/concepts/hybridization-and-tm.md` |
| Aligners, mismatches, expression tables, pseudogenes, paralogs, pool rule, repeats | `references/concepts/specificity.md` |
| mRNA vs CDS vs UTR vs intron, MANE/canonical, isoforms, junctions, short targets | `references/concepts/targets-and-isoforms.md` |

## Expression profile for a named cell type

When the user names a cell type or tissue but gives no expression table:

1. Ask for their own RNA-seq of the same cells (bulk or single-cell): the best source.
2. Otherwise find a public dataset that matches the species, the cell line, primary cell type or
   tissue (and its state) and the identifiers of the genome's annotation (Ensembl/GENCODE ids,
   ideally the same release), with TPM or another per-gene abundance: processed RNA-seq of consortia
   and repositories (ENCODE, GEO, ArrayExpress), cell-line and tissue panels of expression atlases
   (Human Protein Atlas, GTEx), single-cell atlases aggregated to pseudobulk per cell type. No dataset
   is the default: choose one that fits and record its accession.
3. Mixed tissue: take per gene the maximum over the cell types present, so an off-target expressed in
   a minority population still counts (`references/concepts/specificity.md`).
4. With reads, quantify at transcript level with salmon (Patro R et al. 2017 Nat Methods 14:417,
   doi:10.1038/nmeth.4197) or kallisto (Bray NL et al. 2016 Nat Biotechnol 34:525,
   doi:10.1038/nbt.3519) against the transcript FASTA of the genome's release and set
   `level: transcripts`: only the isoforms that carry a site then count.
5. Declare the `sample` as the template comments show (`min_value: 1` TPM,
   `min_fraction_of_target: 0.05`; `absent: count` unless the table covers the whole annotation),
   name it in `expression:`, and read the `off_target_genes_not_in_expression_table` warning
   (`references/upl/catalogue.md`).
6. With no fitting dataset, run without a table (every annotated gene counts) and say so. Never
   estimate expression from memory.
