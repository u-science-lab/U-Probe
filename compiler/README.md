# The U-Probe compiler (`uprobe-upl`)

A Rust implementation of the U-Probe design pipeline as a compiler: a protocol is parsed,
checked, lowered to a design plan, optimised and executed. It reads two languages, both
supported for good:

- **U-Probe protocol YAML** (`.yaml`, `.yml`), the format of `uprobe run`;
- **UPL** (`.upl`), the compiler's own typed language (`spec/one-page.md`, `spec/upl.md`).

Design: `DESIGN.md`. Equivalence with the Python implementation: `spec/parity.md`.

## Build

```
cd compiler
cargo build --release          # the binary is target/release/uprobe-upl
```

Alignment attributes (`mapped_genes`, `mapped_sites`, `kmer_count`, `fold_score`,
`cross_hybridization`) call bowtie, bowtie2, jellyfish, RNAfold and blastn: put them on `PATH`
or set `UPL_TOOLS_DIR` to their directory. Bowtie 1 and Jellyfish are optional: with
`--backend native` their searches run inside the program, with the same results (below);
so does `fold_score`, without RNAfold.

The build compiles the C library libsais (suffix arrays; Apache-2.0, through the crate
`libsais-sys`), so a C compiler is needed.

## Running a YAML protocol

`uprobe-upl run` takes the command line of `uprobe run`:

```
uprobe-upl run -p protocol.yaml -g genomes.yaml -o results
```

- Output: `results/<name>_probes.tsv` with the columns of `uprobe run` (same names, set,
  order and number format), `results/summary.json` (schema 1), `results/<name>.lock.json`.
  The file name has no time stamp so that a run is reproducible; `--python-names` gives
  `<name>_<YYYYmmdd_HHMMSS>_probes.tsv` as Python does.
- `-g` (and the `genome:` key) may be left out when every target is a literal sequence and
  no attribute searches the genome. Without `-g` the registry is the file named by
  `$UPL_GENOMES`, else `./genomes.yaml`, else the user's
  `$XDG_CONFIG_HOME/uprobe/genomes.yaml` (`~/.config/uprobe/genomes.yaml`); the run says which
  (`note: reference registry ...`) and the lock file records it (`spec/yaml.md` 4).
- Also as `uprobe run`: the workbook `results/<name>.xlsx` and, when `summary.report_name` is
  set (or the protocol has no `summary`), the HTML report `results/<name>_report.html`
  (`--no-report`: neither; `--report`: both for UPL input). `uprobe-upl report -p protocol
  --probes table.tsv` is `uprobe generate-report` (`spec/yaml.md` 3b).
- `--continue-invalid`, `-t/--threads`, `--json` as in `uprobe run`; `--raw` writes
  `results/<name>_raw.xlsx`, the candidates before post-processing. Exit codes: 0 probes designed, 1 error, 2 usage, 3 no probes.
- The run log ends every step with its wall-clock seconds (and the parts of an alignment
  measurement, and the reference check of auxiliary sequences and design-level oligos);
  `--timings` also writes them to `results/timings.json` (`spec/summary.md` 4c).
  A large synthetic reference for timing: `tools/gen_perf_ref.py` (writes `.perf/`).
- A YAML run builds a missing index as `uprobe run` does (a UPL run with `--build-missing`);
  to build ahead: `uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.yaml`.

### Genomes (`uprobe-upl genome`)

```
uprobe-upl genome fetch -s homo_sapiens -r 116 --index native   # Ensembl FASTA + GTF, verified, registered
uprobe-upl genome add mylab --fasta genome.fa --gtf genes.gtf     # files already on disk
uprobe-upl genome add tx --transcriptome tx.fa --records tx.tsv   # transcripts only
uprobe-upl genome list                                            # entries, files, indexes
```

`genome add NAME --transcriptome transcripts.fa --records transcripts.tsv` registers a
transcriptome FASTA with a transcript table (TSV, or CSV when named `.csv`, optionally
gzipped) as `uprobe genome add` does: it writes a single-exon synthetic `annotation.gtf`
carrying the table's gene names, gene ids and MANE_Select / Ensembl_canonical tags, and a
`transcript.fa` named `<gene_id>_<transcript_id>`, both byte-identical to U-Probe's, so
`source: mRNA` with `transcripts: mane|canonical` and the transcriptome off-target search work
as with a genome. Same options as Python (`--out`, `--index-dir`, `--existing-index`, the
`--*-column` overrides, `--unlisted skip|include`, `--align-index`, `--jellyfish`,
`--species`, `--dry-run`); the registry entry has Python's keys and values.

The commands of `uprobe genome` (same options, entry format and Ensembl / Ensembl Genomes
sources; downloads resume, are checked against Ensembl's `CHECKSUMS` and decompressed). They
write the registry found as above, creating the user's registry when there is none. A UPL
protocol can also name its files for one-off use, `reference mine(fasta: "genome.fa", gtf:
"genes.gtf")` (warning `W0016`; `spec/upl.md` 5). Differences from Python: `spec/yaml.md` 4a.

### In-process search (`--backend`)

```
uprobe-upl reference build hg38 -g genomes.yaml --index native -t 8   # once: the FM-index
uprobe-upl run -p protocol.yaml -g genomes.yaml -o results -t 8 --backend native
```

`--backend native` answers `mapped_genes` with `aligner: bowtie` from an FM-index of the
transcriptome built into the program, and `kmer_count` by one pass over the genome FASTA:
no Bowtie 1, no Jellyfish, the same hits and counts, so the same table (every protocol of the
alignment suite is checked with both back ends). `--backend auto` uses whichever index is
ready; `external` is the behaviour of `uprobe run`. `native` is the default. Bowtie 2 searches
(`aligner: bowtie2`, `mapped_sites`) run as an exhaustive local alignment on the same index: it
finds every site Bowtie 2 reports and those its heuristics miss, so these columns can differ
from `uprobe run` (`spec/native-local.md`). `search: budgeted` on `mapped_genes(method: local)`
or `mapped_sites` bounds the work per sequence instead, as Bowtie 2 does: about 6 times faster
on a genome, at or below Bowtie 2's CPU time, and it may miss sites (section 6 there). A missing native index is built
during the run under the same rules as the others. Details, limits and timings:
`spec/native-index.md`. With `--backend native` or `auto`, `fold_score` is computed in
process too, equal to RNAfold 2.8.0 to the 0.01 kcal/mol (`spec/native-fold.md`).

Check a protocol without running it; mistakes are reported at the YAML key, line and column:

```
uprobe-upl check protocol.yaml
uprobe-upl check protocol.yaml --notes      # also the informational notes
uprobe-upl check protocol.yaml --show-upl   # the UPL the protocol means, for the curious
uprobe-upl explain protocol.yaml            # every default, resolved
uprobe-upl plan protocol.yaml               # the design plan
```

`plan --json` carries `sha256`, the hash of the plan that the lock file of a run records
(`plan.sha256`; `spec/plan.md`).

What is supported and what differs from Python: `spec/yaml.md`.

## Running a UPL protocol

```
uprobe-upl check protocol.upl
uprobe-upl fmt --write protocol.upl
uprobe-upl run protocol.upl -g genomes.yaml -o out
```

Output: `out/<name>_probes.tsv` with the UPL columns (`spec/summary.md`), `summary.json`, the
lock file, and `out/<name>_design_oligos.tsv` when the protocol declares design-level oligos
(`spec/upl.md` 21.3). `--profile uprobe|upl` chooses the table for either input; for a UPL file `uprobe` writes
the 0.7.0 columns that exist for any protocol (`probe_id`, `target_region`, `sub_region`, ...)
followed by every other UPL column under its UPL name (`spec/yaml.md` 3a).

Language features beyond a 0.7.0 protocol (`spec/upl.md`): per-target parameters from tables,
plugins (`extern`, section 15), stepwise relaxation for targets with too few probes (`relax`,
section 16; example `examples/relax/relax_panel.upl`; the table gets a column `relaxed`),
`import` of shared tables, conditions and templates from a library (`spec/import.md`),
conditionals and compile-time repetition in sequence expressions (`if ... then ... else`,
`mod`, `repeat`, `join(for ...)`, section 19) and templates (`template NAME(...) = ...`,
section 20; example `examples/template_demo.upl`), one annotated transcript as a target
(`transcript NAME = "ENST..." of GENE`, section 5.1; a written version the annotation does not
have is `E0609`), measurements against named sequences or transcripts (`subject_mismatches`,
`subject_dg`, `subject_bound`, section 9.1) and of the position relative to exon-exon
junctions (`junction_distance`, `junction_overhang`, section 9.2; `min_intron` on the
reference, `W0607`; not on a reference registered from a transcriptome FASTA, `E0614`;
examples `examples/isoform_specific.upl`, `isoform_padlock.upl`), modifications by chemical
kind and position (`modify`, section 7.1: column `OLIGO.modifications`; `W0026`, `W0033`;
examples `examples/modified_probes.upl` and `examples/lna_probes.upl`: LNA is scored where both strands are DNA), codebooks, imaging plans and a standard library of
published readouts and amplifiers (`spec/encoding.md`), and design-level oligos: an
amplifier, bridge or readout probe that exists once per design, per target or per table row
(`oligo NAME per design | per target | per row of TABLE`, `spec/upl.md` 21; example
`examples/design_oligos.upl`), written to `<protocol>_design_oligos.tsv` beside the probe
table; a set of sequences the units draw from (stems, barcodes) checked as a set and handed
out without repeats (`per element of TABLE.COLUMN`, `cross_dg`, `distinct`, `orthogonal(...)
as seq`, `spec/upl.md` 21.9; example `examples/stem_pairs.upl`), declared complexes of more
than two strands (a three-way junction closed by a split probe pair, with or without the
target: `complex NAME(strands:, helices:, junction:)`, `complex_fraction`, `complex_dg`;
the junction energy is supplied by the protocol and the model is uncalibrated,
`spec/upl.md` 23 and `spec/thermo.md` 16; example `examples/three_way_junction.upl`),
copies of a strand on identical sites with a concentration per strand, followed through
dilution and later steps at equilibrium (`strands: [primary, secondary * 4]`, `strands:`
on `conditions`, `complex_occupancy`, `then:` / `dilution:`; independent sites, no
kinetics, `spec/upl.md` 23.5 and `spec/thermo.md` 17; example
`examples/amplifier_complex.upl`), and measure expressions: a score computed from other measurements with `+ - * /`,
`count(...)` of soft flags and `lookup` of a small sequence table
(`measure score = weight / (1 + flags)`, `spec/upl.md` 22; example
`examples/soft_score.upl`); the number columns of the target's table row as operands, with
`abs`, `min`, `max` and a reduction over a list column of any length
(`measure nearest = min(abs(centre - base_panel.at), otherwise: 1_000_000 nt)`: the distance
to the nearest listed position, `spec/upl.md` 22.6), tandem repeats of a short motif
(`max_tandem_repeat(site, unit: 3 nt .. 4 nt)`; example `examples/base_panel_keepout.upl`),
and selection within groups of a target's candidates (`take_best(1, by: ..., per: junction)`
with `nearest_junction`: one probe per junction, `spec/upl.md` 10; example
`examples/junction_groups.upl`).

**Accepted reference hits.** With a reference, `run` reports a readout, an amplifier
component or a design-level oligo that shares more with a transcript than a random sequence
of its length would (`W0610`: 14 nt or more on a small reference, 18 nt for a 20-mer on the
human transcriptome; `spec/encoding.md` 7), and records the longest shared run of every
checked sequence in `summary.json` (`reference_check`). A
sequence that is meant to bind there says so on its own declaration, with a reason:
`oligo anchor per design = repeat("T", 30) accept reference_hits "binds poly(A) by design"`
(the same clause closes a `table`). The search still runs; the hits are counted in a `note:`
line and under `accepted_reference_hits` of `summary.json`, the clause is recorded in the
lock, and a clause that accepts nothing is `W0611` (`spec/upl.md` 21.8; example
`examples/accepted_hits.upl`).

**Plugin result cache.** External measurements are pure functions (`spec/upl.md` 15.3), so
`uprobe-upl run` keeps their results on disk and sends a plugin only the items it has not
computed before; table, `summary.json` and lock file are byte-identical with or without it.
The cache lives in `plugins/` under `--cache-dir DIR`, else `$UPL_CACHE_DIR`, else the per-user
cache directory; `--no-cache` neither reads nor writes it. `uprobe-upl cache stats [--json]`
shows entries and bytes per plugin and function, `uprobe-upl cache clear [--plugin NAME]`
empties it. Hits, misses and plugin calls per measurement are in the run log and in
`timings.json` (`--timings`). Details: `spec/extern.md` section 7.

A file with another extension is read by its content, with a note; `--format yaml|upl`
decides explicitly.

### Generating readouts

```upl
import merfish_moffitt2016 from "std:encoding"

table extra = orthogonal(count: 6, length: 20 nt, k: 8, avoid: [merfish_moffitt2016], seed: 1) as readout
codebook code(binary(bits: 6, weight: 2, distance: 2), readouts: extra)
```

Run `uprobe-upl run examples/encoding/orthogonal.upl -o out` for the complete example.
It writes `extra.tsv`, the probes, MERlin and starfish codebooks and the round list.
The lock and summary record the arguments, chosen k and table checksum. Omit `k` to
search or use `preset: pcr` or `preset: sequencing` with a count. See `spec/encoding.md`
section 4.6. For a standalone table use `uprobe-upl generate-readouts`.

## Repeating a run

Every run that does not fail writes `<name>.lock.json` (`spec/lock.md`): hashes of the protocol file and its
imports, the reference, the plan, the plugins, the back ends, the probe table and the table of
design-level oligos when there is one. `uprobe-upl
run ... --locked` (lock: `--lock FILE`, else the one in the output directory) compares the
inputs with it before anything is computed and the new table after; on a difference it lists
each one (what, locked value, current value), writes nothing and exits with 1. Platform and
file locations are notes. `uprobe-upl lock diff A B` compares two lock files with the same
classes (exit 0/1) and one more: when the two runs used equivalent back ends (Bowtie 1 or
Jellyfish against the in-process index, `--backend`) and recorded the same table, the
`backends` differences are notes `W0762` ("same result expected") and do not count for the
exit code; with differing tables they are errors. `run --locked` stays strict about the back
end. `uprobe-upl lock verify DIR` hashes the table in `DIR` (and its table of design-level
oligos) again against its lock.

## Auditing existing probes

```
uprobe-upl audit probes.fa -p protocol.upl -g genomes.yaml -o audit   # a protocol's checks
uprobe-upl audit probes.tsv -r GRCh38 --target ACTB                    # the default checks
```

Checks a given probe set (FASTA `>name target=GENE`, or a TSV/CSV with a sequence column; a
table written by `run` is read as it is) with the measurements, requirements and select steps
of a UPL or YAML protocol, or with a default set (GC, Tm, homopolymers, fold, off-target genes,
repeated k-mers, overlap, cross-hybridisation; `--show-protocol` prints it). Each full-length
oligo is placed on its target and matched to the protocol's construction: wrong orientation,
no binding site, another gene, mismatches in the binding region and changed flanks are
findings of their own. Every failing requirement is reported with value, bound, margin and the
line of the protocol; select steps report conflicts (overlapping probes, cross-hybridising
pairs) instead of dropping probes. Output: a report by probe and by issue, `--format json|tsv`,
and with `-o` all three plus the measured probe table. Exit 1 when there is an error (with
`--strict`, a warning). A design audited against its own protocol passes with the same table.
Design-level oligos of the protocol are not built or checked (`W0032`).
Details: `spec/audit.md`.

## Recommending hybridisation conditions

```
uprobe-upl conditions out/name_probes.tsv -p protocol.upl -r GRCh38 -o cond -t 4
uprobe-upl conditions probes.fa --index tx.uplidx --genes records.tsv --temperature 30:60:2 --formamide 0:50:5
```

Sweeps temperature, formamide, Na+ and probe concentration over a probe set (read as `audit`
reads it) and measures, per grid point, the on-target bound fraction (`bound_fraction`), the
off-target load (`offtarget_load`; one recall for the whole grid) and the dimers of the oligos
(`dimer_limit`'s energies). Recommends the feasible point with the widest margin, its ranges,
and where the protocol's own conditions fall; `-o` writes the grid as TSV and JSON and the
curves as HTML. The TSV `fails` column lists `on` (on-target), `off` (off-target) and
`dimer` (set-wide) failures, separated by commas.
Model-based, thresholds uncalibrated: it narrows the range for a pilot
experiment. Exit 1 when no point is feasible. Not yet supported for a protocol that states
`target cdna` (exit 2); design-level oligos take no part in the sweep (`W0032`).
Details: `spec/conditions.md`.

## Thermodynamic measurements

Opt-in nearest-neighbour energies (`upl-thermo`, in process, every parameter with its source):
`duplex_dg`, `hairpin_dg`, `bound_fraction` (fraction of targets bound at the probe
concentration) and `dimer_dg`, and the select step `dimer_limit`, the energy-based successor of
`cross_hybridization`; against the indexed reference `offtarget_dg`, `offtarget_load`,
`specificity` and the select step `offtarget_pool` (`spec/thermo.md` 12). A modified oligo is
measured as unmodified DNA (`W0026` for a `nucleotide` or a `spacer`). An `experiment { target rna  hybridize probe at hyb  wash at hyb_wash }`
block gives them their conditions (`hybridize` names every oligo that binds the target:
`hybridize probe_odd, probe_even at hyb`); with a wash, a site counts as bound only if it is still bound
after the wash. `target cdna` states that the probes bind reverse-transcribed first-strand cDNA
(padlock ISS, HybISS): the binding part is the sense sequence, scored DNA/DNA, and `check`
warns when the hybridised oligo has the strand of its own target (`spec/upl.md` 18.1). YAML protocols get them with `wash:`, `target_type:`, attributes of the same
names and `post_process.dimer_limit`. The lock file records the parameter sets and every
approximation used. Details: `spec/thermo.md` 11, `spec/upl.md` 18.

## Migrating YAML to UPL

Nobody has to. For those who want the typed language:

```
uprobe-upl migrate protocol.yaml -o protocol.upl
```

The UPL goes to the file (or standard output), the migration report (`M0001`...,
`spec/diagnostics.md`) to standard error; `spec/yaml-mapping.md` is the key-by-key mapping.
`uprobe-upl run protocol.upl --profile upl` and `uprobe-upl run protocol.yaml --profile upl`
then write the same table.

## Tests

```
export UPL_TOOLS_DIR=/path/to/tools/bin PATH=/path/to/tools/bin:$PATH
cargo test --workspace
cargo clippy --all-targets -- -D warnings
cargo fmt --check
.ref-venv/bin/python tools/parity_report.py --check     # spec/parity.md is up to date
```

The differential suites (`crates/upl-exec/tests/{differential,reference,align}.rs`) run 415
YAML protocols through the front end in both profiles and compare with golden output of the
Python implementation; with the `uprobe` profile all 415 tables are byte-identical
(`spec/parity.md` 1b; what still differs from `uprobe run`: `spec/yaml.md` 3 and 5).
