# U-Probe workflow with UPL: from a request to delivered probes

Read this before running `uprobe-upl` for a design request, and again before you hand results back.
It covers the reference registry and indexes, templates, editing the protocol, `check`, `explain`,
`plan`, `run`, iterating, and the checks to make before delivery. Language details:
`references/upl/language.md` and `references/upl/catalogue.md`; outputs: `references/upl/results.md`;
failures: `references/upl/troubleshooting.md`. Paths are relative to the skill folder.

## 0. Environment

- `uprobe-upl --version`. Built from the repository: `cd compiler && cargo build --release -p
  uprobe-cli` (a Rust toolchain and a C compiler), binary `compiler/target/release/uprobe-upl`.
- External programs, looked up in `UPL_TOOLS_DIR`, then on `PATH`: `bowtie` and `bowtie-build`
  (Bowtie 1, bioconda package `bowtie`), `bowtie2`/`bowtie2-build`, `jellyfish` (Jellyfish 2, only
  for `kmer_count`), `RNAfold` (ViennaRNA, only for `fold` with `--backend external`), `blastn` (only for
  `cross_hybridization`). Install missing ones with `conda install -c bioconda bowtie bowtie2
  kmer-jellyfish viennarna blast`; `uprobe-upl` never installs them. When conda is slow or lacks a
  package, Bowtie 1 also comes as prebuilt binaries in the release assets of
  github.com/BenLangmead/bowtie (zip per platform); unzip and put the folder on `PATH`.
- Without Bowtie 1 or Jellyfish: `--backend native` (section 1, Indexes) gives the same results
  from an index built into the program. Never replace a search with your own scanner.
- Relative paths: registry entries are relative to `genomes.yaml`; `file:` of a `sample`, `mask:`
  and `import` paths are relative to the protocol file. Run from a writable directory.

## 1. The reference

Sequences already on disk (a genome or transcriptome FASTA, a GTF or a transcript table,
prebuilt Bowtie indexes): follow `references/upl/references-setup.md`, which covers registering
them, which existing indexes can be reused, and the back ends.

`reference NAME` in the protocol is a key of the registry, a `genomes.yaml`:

```yaml
hg38:
  fasta: genomes/hg38/genome.fa        # plain text, or bgzip with .fai and .gzi (samtools faidx)
  gtf: genomes/hg38/annotation.gtf     # may be .gz
  index_dir: /fast/disk/hg38           # optional: where indexes and transcript.fa are kept
```

```bash
uprobe-upl reference hg38 -g genomes.yaml     # sequences, genes, transcripts; reads and caches the GTF
```

- Which registry: `-g FILE`; else the file named by `$UPL_GENOMES`; else `./genomes.yaml`; else the
  user's `$XDG_CONFIG_HOME/uprobe/genomes.yaml` (`~/.config/uprobe/genomes.yaml`). `run` prints
  `note: reference registry FILE (...)` and the lock records it; `E0600` lists the places searched.
- Getting a genome: `uprobe-upl genome search mouse`, then `uprobe-upl genome fetch --species
  mus_musculus --release 113` downloads the Ensembl FASTA + GTF to `./genomes/<name>/` (resumable,
  checked against Ensembl's CHECKSUMS) and writes the entry to the registry found as above (the
  user's registry when there is none; `-g FILE` to choose). `--soft-masked` for repeats in lower
  case (needed by `genome(masked: drop)`); `--index native` (or `--build-index`) also builds the
  indexes. `uprobe-upl genome add NAME --fasta genome.fa --gtf genes.gtf` registers files already
  on disk; `uprobe-upl genome list` shows every entry, its files and indexes. For transcript
  sequences without a genome: `uprobe-upl genome add NAME --transcriptome tx.fa --records tx.tsv`
  (transcript table with ids and gene names, optional gene ids, MANE/canonical tags, CDS span)
  writes a single-exon synthetic GTF and `transcript.fa` as `uprobe genome add` does, so
  `mrna(transcripts: mane)` and the transcriptome off-target search work. Pin
  the release for reproducible work.
- One-off use without a registry: `reference mine(fasta: "genome.fa", gtf: "genes.gtf")` in the
  protocol (optional `index_dir:`; paths relative to the protocol file). `check` warns `W0016`;
  `uprobe-upl reference build --protocol protocol.upl` builds its indexes. A protocol meant to be
  shared names a registry entry instead.
- GTF `gene_name` attributes are what `gene` targets match; `mane`/`canonical` need `tag
  "MANE_Select"` / `tag "Ensembl_canonical"` on the transcript lines (Ensembl and GENCODE write
  them; MANE exists for human only). Regions use the FASTA's sequence names as they are.
- Of an entry, `fasta`, `gtf`, `index_dir` and `indexes` (existing indexes, used as they are) are
  read; `align_index`, `jellyfish`, `description`, `species`, `out` and `source` (keys `genome
  fetch` writes) are accepted and have no effect.

### Indexes

A UPL run uses the indexes that exist and stops with `E0751` (the message is the build command)
when one is missing; `--build-missing` builds it during the run instead.

```bash
uprobe-upl reference build hg38 -g genomes.yaml --protocol protocol.upl -t 16      # what this protocol searches
uprobe-upl reference build hg38 -g genomes.yaml --index bowtie,bowtie2 -t 16       # by name
uprobe-upl reference build hg38 -g genomes.yaml --protocol protocol.upl --backend native -t 16
```

| `--index` | Builds (next to the FASTA, or in `index_dir`) | Needed by |
| --- | --- | --- |
| `bowtie` | `bowtie_transcript/` | `mapped_genes(method: end_to_end)` |
| `native` | `upl_transcript/NAME.fmi` (in-process FM-index) | the same, with `--backend native` |
| `bowtie2` | `bowtie2_transcript/` | `mapped_genes(method: local)` |
| `bowtie2-genome` | `bowtie2_genome/` | `mapped_sites` |
| `native:genome` | `upl_genome/NAME.fmi` | `mapped_sites` with `--backend native` |
| `jellyfish:K[:stranded]` | `jf_genome/NAME.kK.jf`, one per k-mer length | `kmer_count` with `scope: genome` (the default scope) |
| none | nothing kept | `kmer_count(..., scope: locus)`; every `kmer_count` with `--backend native` |

- The transcriptome is `transcript.fa` (every GTF transcript, spliced, records
  `<gene_id>_<transcript_id>`), extracted next to the FASTA (or in `index_dir`) once; it is also
  what `check_probes.py --transcripts` reads.
- `--backend native` (default) answers the Bowtie 1 searches and k-mer counts in the program;
  `external` runs Bowtie 1 and Jellyfish (same hits and counts, same table); `auto` uses whichever index is ready. Local
  searches (`method: local`, `mapped_sites`) run on bowtie2 with `external`, and as an exhaustive
  local alignment (Bowtie 2's hits and more) on the native index with `native`. Use the same
  `--backend` on `reference build` and `run`.
- Sizes to expect (measured with Bowtie): Bowtie 1 transcriptome index of human Ensembl 113 about
  5 min and 650 MB; a Bowtie 2 *genome* index of a mammalian genome much longer (mouse GRCm39:
  13.5 min, 3.5 GB). RNA designs only search the transcriptome and never need it. Before any
  genome-scale build (Bowtie 2 genome index, genome-wide Jellyfish table) compare the size with
  the free disk (`df -h .`); prefer an existing index (`indexes:`). A locus-sized DNA FISH target
  needs no genome-wide k-mer table: `scope: locus`
  (`references/techniques/oligopaint-dna-fish.md`, section 6). Never copy a genome to mask it:
  give a repeat BED as `genome(masked: drop, mask: "repeats.bed")`.
- `-t/--threads` sets the threads of index builders and searches; results do not depend on it.

## 2. Start from a template

```bash
ls <skill>/templates/
cp <skill>/templates/smfish_stellaris.upl protocol.upl
```

Templates: `smfish_stellaris`, `merfish`, `seqfish_plus`, `hcr_v3`, `padlock_iss` (HybISS),
`starmap`, `mipseq`, `oligopaint` (DNA), `double_hyb_rca`. Each starts with a comment header:
description, citations, hybridization, `Limitations` and `Replace` (what you must change); the
source of every parameter stands as a comment and a `from "..."` next to it. Read `Replace` and
`Limitations` before editing. Each designs the same probes as the YAML template of the same name.
The technology-specific choices are in `references/techniques/`.

## 3. Edit the protocol

Always change: `reference` (a key of `genomes.yaml`), `targets` (`gene NAME`: GTF `gene_name`,
case-sensitive; or `transcript NAME = "ENST..." of GENE`, one annotated isoform as a target of its
own; or `region "chrom:start-end"`, 1-based inclusive as in a genome browser, with
`genome(...)`; or `sequence NAME = "ACGT..."`), the table rows and their `with` bindings (one row
per target for per-gene barcodes and readouts), placeholder `N` sequences (primers, readouts).

Then decide, with the concept files:
- target region and transcripts (`references/concepts/targets-and-isoforms.md`);
- window length, Tm window under the real hybridization conditions (`references/concepts/hybridization-and-tm.md`);
- off-target measurement, threshold, expression table, copies, pool rule (`references/concepts/specificity.md`);
- probes per target (`take_evenly` or, on request, `take_uniform`), spacing (`spacing`);
- what the method's oligos carry and share: end and internal modifications (`modify`), reagents
  that exist once (`oligo NAME per design | per row of TABLE | per target`: readout probes,
  bridges, primers), a first-strand cDNA target (`experiment { target cdna ... }`); all in
  `references/upl/language.md`. The templates state the cDNA target where the method has one
  (`padlock_iss`) but declare no `modify` and no design-level oligo (each designs the table of
  the YAML template of the same name): add what the user's experiment needs.

A UPL protocol has no generated defaults: it measures, requires and selects exactly what is
written, and `explain` shows every default of an argument. An RNA design without a `mapped_genes`
measurement and a `require` on it has no specificity check at all.

## 4. Check, explain, plan

Write the protocol file first, then check, then run, one command after the other.

```bash
uprobe-upl check protocol.upl [--json]
uprobe-upl explain protocol.upl
uprobe-upl plan protocol.upl
```

- `check`: exit 0 no errors (warnings may remain), 1 errors, 2 unreadable file. It checks syntax,
  names, types and units, bounds of literals, table rows, static lengths of every part and oligo
  (slices, part sums, modification positions), target kind against source, conditions against the
  Tm method, `relax` levels, design-level oligos, codebooks and imaging plans. It needs no
  reference and takes milliseconds: run it after every edit.
- Fix every error. Read every warning: `W0007` (`method: local` below 22 nt), `W0008` (strand),
  `W0005` (sort direction), `W0009` (concentration unit), `W0004` (a sample nothing names),
  `W0023` / `W0024` (the hybridised oligo or the search has the wrong strand for an RNA or cDNA
  target), `W0033` (a modification not carried over) change results silently; `W0022` (an
  ambiguity code in an oligo) and `W0026` (a thermodynamic value of a modified oligo scored as unmodified DNA) and `W0040` (LNA
  that could not be placed in the measured part) go into the report.
- `check` does not know the reference: gene names, transcript ids and their versions, transcript
  tags, introns (junction measurements), region bounds, indexes, programs and the expression
  table are checked when `run` binds the protocol, before any search (`E0600`-`E0614`,
  `E0750`-`E0754`), within seconds on a cached annotation.
- `explain` and `plan`: `references/upl/results.md`; `plan --json` has the `sha256` that the
  lock of a run records as `plan.sha256`. `uprobe-upl fmt --write protocol.upl` puts the
  file in canonical form.

## 5. Run

```bash
uprobe-upl run protocol.upl -g genomes.yaml -o out/run1 -t 8 --json > out/run1.json 2> out/run1.log
echo $?
```

- Order of work: bind the reference and the back ends -> validate targets -> design-level
  oligos built, measured and checked (a failing `require` stops here, `E0568`) -> extract windows ->
  measurements and requirements interleaved, cheapest first (`plan` shows the order) -> `select`
  steps top to bottom -> `relax` levels for short targets -> numbering (`index`), index-dependent
  parts -> tables -> the reference check of readouts, components and design-level oligos (`W0610`,
  `W0611`; it reads every transcript: about 7 s on the human transcriptome) -> `summary.json`,
  lock file. `--timings` writes `timings.json`: seconds per step and of the reference check.
- A target missing from the annotation stops the run before anything is designed (`E0603`, status
  `error`, `stopped_at: validate_targets`, exit 1). `--continue-invalid` skips such targets and
  lists them (`inputs.invalid_targets`, warning `invalid_targets`; status `partial`, or
  `no_valid_targets` with exit 3 when none is left).
- Other options: `--backend external|native|auto`, `--build-missing`, `--timings`, `--locked`
  (`references/upl/results.md`), `--no-opt` (run the plan as written, without reordering; same table).
- Exit codes and files: `references/upl/results.md`. Use a fresh `-o` per run.
- For people who review in Excel or a browser: `--report` adds `<name>.xlsx` and the HTML report
  `<name>_report.html` (a YAML run writes them as `uprobe run` does; `--no-report` skips them and
  the second pass the report costs). `uprobe-upl report -p protocol --probes table.tsv` reports
  an existing table.

## 6. Read the outputs

`references/upl/results.md` describes the table, `summary.json` and the lock file. First look:
`status`, `warnings[].code`, per target `final` vs `requested_probes` and `top_removal_stage`,
`transcripts.chosen_by`, then the table sorted by `target`, `start`.

## 7. Report, then change the selection (never the rules)

Change one thing at a time and rerun into a new `-o`. Typical loop:
1. Run with the method's published rules, the sample's expression table (`sample` +
   `expression:`), `min_fraction_of_target` and `exempt: copies()` already in place (they are the
   specificity model, not relaxations). If a target has fewer probes than requested, write the
   shortfall down first (probes, requested, `top_removal_stage`).
2. Look at `top_removal_stage` and `execution.steps`, then `references/upl/troubleshooting.md`
   ("Too few probes"). Use only the levers of SKILL.md step 9, one per run, each reported with its
   yield: the expression settings of step 1 if they were missing; a longer region (`cds` -> `mrna`)
   or one shared by the isoforms to count; the gap of `spacing` down to the method's smallest
   published value; another length only at sites where the standard one fails, inside the
   published range.
3. The user's rules and the method's published rules stay fixed (SKILL.md rule 10): no wider Tm/GC
   window, no other tool's preset, no looser specificity than SKILL.md rule 5 allows, no
   unpublished extra requirement. Still short: deliver the best set that meets every rule and
   report the shortfall and its cause.

For a panel, an allowed lever can be stated once for the targets that need it with `relax`
(`references/upl/language.md`): the strict units are kept, the column `relaxed` and
`summary.json` -> `relax` say which probes of which target came from which level. Report those
numbers; a level is still a departure from the first design and is named as one.

## 8. Check before delivering

Do these on the final TSV and `summary.json`; report any failure instead of hiding it.

| Check | How | Expect |
| --- | --- | --- |
| Status | `status`, exit code | `ok`; `partial` only with an explanation per target |
| Probes per target | `targets.<t>.final` vs `requested_probes`; `check_probes.py` distinct oligos | the technique's minimum (technique file; e.g. Stellaris recommends at least 25 of up to 48 smFISH probes); an oligo with several sites counts once |
| Right transcripts | `targets.<t>.transcripts`, column `transcripts` | the isoform the user asked for (`chosen_by`) |
| Strand | for a few rows: binding part == reverse complement of `site` (RNA probes; `references/concepts/probe-architecture.md`) | true; padlocks on cDNA are the exception (binding part == `site`; the protocol states `target cdna`) |
| Own-gene hit | the `mapped_genes` measurement on `site` with `strand: sense` | >= 1 on every row (0 means the window was not found in its own gene: wrong `strand`, wrong measured sequence, or `method: local` on < 22 nt); literal-sequence targets absent from the annotation are 0 by design |
| Off-targets | `<measure>.off_targets`, `off_targets.attributes.*`, `.copies` | empty for `<= 1`; copies named and acceptable |
| Tm, GC | `attributes` stats; histogram from TSV | inside the windows you set; Tm computed under the declared conditions |
| Spacing | next `start` - previous `end` - 1 per target; `check_probes.py --min-gap` (with `--transcripts` also over every site of a repeated window) | >= the gap of `spacing` |
| Method's own values | the last command of the technique checklist (`--gc`, `--tm`, `--min-gap`, per-half `--part-gc`/`--part-tm`) | the values of the technique file's table, not those of the protocol you wrote |
| Sequences | oligo columns | only ACGT (no `N` placeholders left), the lengths `explain` showed |
| Barcodes | table rows per target | the intended readout/initiator per gene; no two genes bind the same row unless intended (`check` warns with `W0013` unless the table is declared `shared`) |
| Relaxation | column `relaxed`, `summary.json` -> `relax` | 0 everywhere, or every level reported per target |
| Shared reagents | `<name>_design_oligos.tsv`; `summary.json` -> `reference_check`, `accepted_reference_hits`; `W0610` / `W0611` in the log | every instance present with its modifications; no unread `W0610`; every accepted hit reported with its reason; `audit` and `conditions` do not look at these oligos (`W0032`) |
| Modifications | columns `<oligo>.modifications`, `summary.json` -> `modifications` | what the method needs (a 5' phosphate for ligation, a dye) is declared with `modify`, or named in the report as not declared |

Deliver: the TSV (or a derived order sheet), `<name>_design_oligos.tsv` and the codebook files
when the run wrote them, `protocol.upl` (and imported libraries),
`summary.json`, `<name>.lock.json`, the compiler version (`generator`), the reference (`reference`:
files and hashes; the release you fetched), and a short note of every non-default choice.

## Other commands (rarely needed)

`uprobe-upl migrate protocol.yaml -o protocol.upl` translates a U-Probe YAML protocol
(`references/upl/from-yaml.md`); `uprobe-upl run protocol.yaml` runs one directly. `uprobe-upl plugin
add|list|describe|check|remove` manages plugins, `uprobe-upl cache stats|clear` their result cache.
`uprobe-upl audit` checks given probes (`references/upl/audit.md`), `uprobe-upl conditions` sweeps
hybridisation conditions (`references/upl/conditions.md`), `uprobe-upl lock verify|diff` re-hashes
and compares runs (`references/upl/results.md`). Orthogonal readout or barcode sequences:
`uprobe-upl generate-readouts` for a standalone table, or `table NAME = orthogonal(...) as readout`
in the protocol (SKILL.md, compact reference); it replaces `uprobe generate-barcodes`.
