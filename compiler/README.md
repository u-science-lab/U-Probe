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
or set `UPL_TOOLS_DIR` to their directory.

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
  no attribute searches the genome; `-g` also when `genomes.yaml` is in the current directory.
- `--continue-invalid`, `-t/--threads`, `--json` as in `uprobe run`; `--raw` writes
  `results/<name>_raw.tsv`, the candidates before post-processing. Exit codes: 0 probes designed, 1 error, 2 usage, 3 no probes.
- The run log ends every step with its wall-clock seconds (and the parts of an alignment
  measurement); `--timings` also writes them to `results/timings.json` (`spec/summary.md` 4c).
  A large synthetic reference for timing: `tools/gen_perf_ref.py` (writes `.perf/`).
- A YAML run builds a missing index as `uprobe run` does (a UPL run with `--build-missing`);
  to build ahead: `uprobe-upl reference build NAME -g genomes.yaml --protocol protocol.yaml`.

Check a protocol without running it; mistakes are reported at the YAML key, line and column:

```
uprobe-upl check protocol.yaml
uprobe-upl check protocol.yaml --notes      # also the informational notes
uprobe-upl check protocol.yaml --show-upl   # the UPL the protocol means, for the curious
uprobe-upl explain protocol.yaml            # every default, resolved
uprobe-upl plan protocol.yaml               # the design plan
```

What is supported and what differs from Python: `spec/yaml.md`.

## Running a UPL protocol

```
uprobe-upl check protocol.upl
uprobe-upl fmt --write protocol.upl
uprobe-upl run protocol.upl -g genomes.yaml -o out
```

Output: `out/<name>_probes.tsv` with the UPL columns (`spec/summary.md`), `summary.json`, the
lock file. `--profile uprobe|upl` chooses the table for either input.

A file with another extension is read by its content, with a note; `--format yaml|upl`
decides explicitly.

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
