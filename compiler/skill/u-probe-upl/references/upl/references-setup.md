# Setting up the reference from files you already have

Read this when the sequences are already on disk (a genome or transcriptome FASTA, a GTF or a
transcript table, maybe prebuilt Bowtie / Bowtie 2 indexes) and `uprobe-upl` must use them. Every
command below is in `uprobe-upl genome add --help`, `reference --help` and `run --help`; nothing
here needs the U-Probe sources. Downloading a genome instead: `references/upl/workflow.md`, section 1.

## 1. Which case

| You have | Register with | Then |
| --- | --- | --- |
| genome FASTA + GTF | `genome add NAME --fasta G.fa --gtf G.gtf` | section 3 |
| transcriptome FASTA + transcript table, no GTF | `genome add NAME --transcriptome T.fa --records T.tsv` | section 2 |
| genome FASTA only (DNA `region` targets) | `genome add NAME --fasta G.fa` | section 3 |
| any of these, one protocol, nothing to share | inline `reference NAME(fasta: ..., gtf: ...)` | section 4 |
| prebuilt Bowtie / Bowtie 2 indexes as well | add `--existing-index KIND=PREFIX` if they qualify | section 5 |

Always pass `-g genomes.yaml` (a file in your working directory) to `genome add`, `reference`
and `run`. Without `-g` the registry is `$UPL_GENOMES`, else `./genomes.yaml`, else
`~/.config/uprobe/genomes.yaml`, and `genome add` writes to the user's registry when none exists.
`run`, `reference` and `genome list` print `note: reference registry FILE (...)`.

## 2. Transcriptome FASTA + transcript table (no GTF)

```bash
uprobe-upl genome add tx --transcriptome supplied/transcriptome.fa \
    --records supplied/transcripts.tsv -g genomes.yaml --dry-run    # prints the entry, writes nothing
uprobe-upl genome add tx --transcriptome supplied/transcriptome.fa \
    --records supplied/transcripts.tsv -g genomes.yaml              # writes ./genomes/tx/ (-o DIR to move it)
uprobe-upl genome list -g genomes.yaml                              # files (ok) and indexes (ready/missing)
uprobe-upl reference tx -g genomes.yaml                             # sequences, genes, transcripts
```

- FASTA: one record per transcript; the record name (header up to the first space) is the
  transcript id, e.g. Ensembl cDNA/ncRNA FASTA as downloaded. Plain text.
- Table: TSV (CSV when named `.csv`, `.gz` accepted), `#` comment lines allowed. Columns are found
  by name, case-insensitively: transcript id `transcript_id`/`transcript`/`ensembl_transcript_id`/
  `enst`/`refseq_transcript_id`/`id`; gene name `gene_name`/`gene`/`gene_symbol`/`symbol`/
  `hgnc_symbol`/`external_gene_name`; gene id (optional, default the name) `gene_id`/
  `ensembl_gene_id`/`ensg`; MANE (optional) `mane_select`/`mane`/`is_mane_select`/`mane_status`;
  canonical (optional) `ensembl_canonical`/`canonical`/`is_canonical`/`is_ensembl_canonical`
  (values `1`/`true`/`yes`); or a `tag`/`tags` column (`MANE_Select,Ensembl_canonical`); CDS span
  (optional) `cds_start`+`cds_end`. Other names: `--transcript-column`, `--gene-column`,
  `--gene-id-column`, `--mane-column`, `--canonical-column`, `--tag-column`.
- Transcript ids must match between FASTA and table exactly (with or without the `.N` version,
  but the same in both). FASTA records missing from the table are left out (`--unlisted include`
  keeps each as a gene of its own); table rows missing from the FASTA only warn.
- What it writes in `genomes/tx/`: a link to the FASTA, `annotation.gtf` (every transcript a
  single-exon, plus-strand sequence named by its transcript id, with the table's gene name, gene
  id and tags) and `transcript.fa` (records `<gene_id>_<transcript_id>`, what the off-target search
  reads). The entry in `genomes.yaml` uses absolute paths.
- In the protocol: `reference tx`; `gene NAME` matches the gene-name column (case-sensitive);
  `mrna(transcripts: mane)` / `canonical` use the MANE / canonical columns; `mapped_genes`
  counts genes by the gene-id column, so isoforms of one gene are one gene. Part of one
  transcript: `region "TRANSCRIPT_ID:1-500"` (transcript coordinates) with the site source
  `genome()` instead of `mrna(...)`. One isoform as a target: `transcript NAME = "ID" of GENE`
  (an id written with a version must be the version of the FASTA and table: `E0609`).
- What this reference cannot do: it records no exon structure. `junction_distance` and
  `junction_overhang` stop the run with `E0614` (use a genome FASTA + GTF for junction-spanning or
  junction-avoiding designs), `segment` does not show which windows cross a junction, and
  `exempt: copies(...)` exempts nothing (no biotype). `subject_*` against other transcripts works.
- The warning `bowtie-build (Bowtie 1) is not on PATH, so the entry's align_index has no bowtie`
  concerns the YAML runner's `align_index` key, which a UPL run does not read: UPL finds indexes on
  disk, and the default `--backend native` needs no Bowtie (section 5).

## 3. Genome FASTA (+ GTF)

```bash
uprobe-upl genome add hg --fasta supplied/genome.fa --gtf supplied/genes.gtf -g genomes.yaml --index-dir idx/hg
uprobe-upl genome add hg --fasta supplied/genome.fa -g genomes.yaml --index-dir idx/hg   # region targets only
```

- `--index-dir DIR` keeps `transcript.fa` and every index the compiler builds out of the FASTA's
  directory (needed when that directory is read-only). The GTF's `gene_name` is what `gene`
  targets match; `region "chrom:start-end"` uses the FASTA's sequence names as they are.
- A soft-masked FASTA (repeats in lower case) can be the entry's `fasta`: `genome(masked: drop)`
  needs one, or an unmasked FASTA plus `mask: "repeats.bed"`. Never copy a genome to mask it.
- By hand, the same entry (paths relative to `genomes.yaml`):

```yaml
hg:
  fasta: supplied/genome.fa
  gtf: supplied/genes.gtf          # optional for region-only designs
  index_dir: idx/hg                # optional: where transcript.fa and built indexes go
  indexes:                         # optional: existing indexes, used as they are (section 5)
    bowtie2_genome: supplied/bowtie2/index
```

## 4. Inline reference (one protocol, no registry)

```upl
reference mine(fasta: "../supplied/genome.fa", gtf: "../supplied/genes.gtf", index_dir: "../idx/mine")
```

Paths are relative to the protocol file; `check` warns `W0016` (expected). Build its indexes with
`uprobe-upl reference build --protocol protocol.upl` and run without `-g`. A transcriptome +
table cannot be inline: register it (section 2), then use the files it wrote, or `reference tx`.

## 5. Indexes: reuse or build

| Index you were given | Reuse? | How |
| --- | --- | --- |
| Bowtie 2 index of the same genome FASTA | yes | `--existing-index bowtie2_genome=PREFIX` on `genome add`, or `indexes: {bowtie2_genome: PREFIX}`; run with `--backend auto` or `external` |
| Bowtie 1 / Bowtie 2 index of a plain transcriptome FASTA (records named by transcript id) | **no** | build from the compiler's `transcript.fa` (below) |
| Bowtie / Bowtie 2 index built from the entry's `transcript.fa` | yes | `--existing-index bowtie_transcript=PREFIX` (or `bowtie2_transcript`) |

- Why not the plain transcriptome index: `mapped_genes` reads each hit's gene from the record
  name `<gene_id>_<transcript_id>`. `genome add --existing-index bowtie_transcript=...` refuses an
  index whose names do not have that form (it says how many records are wrong), and so does a
  run: written into `indexes:` by hand (or left in `bowtie_transcript/` without its
  `.upl.json`), it stops with `error[E0755]` (the native `upl_transcript` index too). The check
  runs once per index (`bowtie-inspect -n`; the result is kept in `<index>.upl.names.json`).
  Remove the entry from `indexes:` and `reference build` the index, or register a transcriptome
  with `genome add --transcriptome ... --records ...`. Never rename records inside an index file;
  build the index instead (seconds to minutes).
- Build what the protocol searches (after writing it), for the back end you will run with:

```bash
uprobe-upl reference build tx -g genomes.yaml --protocol protocol.upl -t 8                     # native (default)
uprobe-upl reference build tx -g genomes.yaml --protocol protocol.upl --backend external -t 8  # Bowtie 1/2
uprobe-upl reference build hg -g genomes.yaml --index native:genome -t 8 --memory 8G           # by name
```

- Indexes go to `index_dir` (or next to the FASTA): `upl_transcript/`, `upl_genome/`,
  `bowtie_transcript/`, `bowtie2_transcript/`, `bowtie2_genome/`. `genome list` shows them as
  `ready`/`missing`. A run with a missing index stops with `E0751` and prints the build command;
  `run --build-missing` builds it during the run instead.
- Cost of the native index: a ~400 Mb transcriptome about 25 s and 2.6 GB; a mammalian genome
  about 5 min and 27-31 GB in memory, or sorted in parts within `--memory` (`8G -t 8`: about
  3 min, 8.6 GB, the same index; slower below 4 threads). `reference build` defaults to `-t 1`:
  give `-t`. Memory budget: `--memory`, else `$UPL_INDEX_MEMORY`, else half the machine's
  memory. Check `df -h .` before a genome-scale build; RNA designs never need a genome index.

## 6. Back ends (`--backend`, on `reference build` and `run` alike)

- `native` (default): the program's own FM-index, k-mer scan and folding; needs no Bowtie,
  Jellyfish or RNAfold. Same hits as Bowtie 1 for `method: end_to_end` and the same k-mer
  counts; for `mapped_genes(method: local)` and `mapped_sites` an exhaustive local alignment that
  finds every site Bowtie 2 reports plus those its heuristics miss. You do not need your own
  near-match scanner or a plugin for an exhaustive check.
- `external`: Bowtie 1, Bowtie 2, Jellyfish and RNAfold (each must be on `PATH` or in
  `UPL_TOOLS_DIR`; `E0750` names a missing one).
- `auto`: per search, whichever index is ready (native first, else the external one, else it
  builds the native one). Use it to run on a supplied Bowtie 2 genome index while k-mer counts
  and folding stay native.
- `cross_hybridization` runs blastn under every back end unless the step says `search: exhaustive`.
- The lock file records the back end of every search; `uprobe-upl lock diff A B` of two runs on
  different back ends reports `W0762` notes (same result expected) or real differences.

## 7. Before you design

```bash
uprobe-upl genome list -g genomes.yaml          # fasta/gtf (ok), indexes ready/missing
uprobe-upl reference NAME -g genomes.yaml       # counts of sequences, genes, transcripts
uprobe-upl check protocol.upl                   # then run with the same -g and --backend
```

`E0600`: no registry found (pass `-g`). `E0601`: name not in the registry. `E0603`: gene not
in the annotation (the name column of the table, case-sensitive). `E0751`: index not built.
`W0750`: an index not built by `reference build` is used as it is. `E0755`: a transcriptome index
whose record names are not `<gene_id>_<transcript_id>` (built from a plain FASTA; section 5).
