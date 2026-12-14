# External measurements and selection steps: plugins

The language side is part of `upl.md`: section 2 (grammar of `extern` blocks and `plugin.fn`
calls), section 15 (declarations, calls, the normative semantic contract, binding and trust) and
checks 27-30 of section 13. This document holds what a plugin author and the tool need beyond
the language: the wire protocol, the Python helper, registration, and what the executor still
has to do. Diagnostics are in `diagnostics.md` (`E0700`-`E0723`).

## 1. Purpose

A probe design sometimes needs a quantity or a selection rule that the compiler does not have:
a thermodynamic model, a laboratory's specificity score, an optimiser. A plugin provides it as
a program that answers requests on standard input and output. The protocol file declares the
interface it expects (`extern NAME { ... }`), so `check` and `explain` work without the plugin.

## 2. Language

See `upl.md` section 15. In short:

```upl
extern demo {
  measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C
  step    thin(by: measure, keep_every: int, seed: int)
}
measure tm_est = demo.toy_tm(binding, at: hyb, model: salt, on_error: fail)
select { demo.thin(by: tm_est, keep_every: 2, seed: 7) }
```

`compiler/examples/extern_demo.upl` is a complete protocol against the demo plugin
`compiler/python/examples/demo_plugin.py`.

## 3. Semantic contract

Normative text: `upl.md` section 15.3. Measurements are pure functions of their arguments (and
of the reference, with the flag); steps return a duplicate-free subset of the candidates they
receive and are deterministic. The client verifies what can be verified per response (section
4); purity is checked only through the lock file.

## 4. Wire protocol

One long-lived child process per plugin per run. Messages are JSON, one object per line
(UTF-8), requests on the plugin's standard input, responses on its standard output. Standard
error is forwarded to the log. Every request has an `id`; the response repeats it.

### 4.1 Handshake

```json
→ {"id":0,"op":"hello","protocol":1,"compiler":"0.1.0"}
← {"id":0,"ok":true,"plugin":"nupack","version":"0.3.1","protocol":1,
   "signatures":["measure complex_dg(a: seq, b: seq, at: conditions, material: dna | rna = dna) -> kcal/mol",
                 "measure pair_fraction(a: seq, b: seq, at: conditions) -> float"]}
```

Signatures are compared with the `extern` block in canonical form: white space collapsed and
removed except between two word characters, flags in the order `heavy reference per_target`.
A function the file declares but the plugin lacks (`E0721`), or with a different signature
(`E0722`, quoting both forms), is a binding error. Extra functions in the plugin are ignored.
The `plugin` name of the response must be the registered name.

### 4.2 Measurement batch

```json
→ {"id":7,"op":"measure","fn":"complex_dg",
   "args":{"material":"dna","at":{"temperature_c":37,"sodium_mM":975,"magnesium_mM":0,
                                   "dntp_mM":0,"probe_nM":4,"formamide_pct":30}},
   "items":[{"k":0,"a":"GAGG…","b":"CCTC…"},{"k":1,"a":"…","b":"…"}]}
← {"id":7,"ok":true,"results":[{"k":0,"v":-6.42},
                               {"k":1,"error":"sequence too short for model"}],
   "details":{"0":{"structure":"((..))"}}}
```

- `args` holds the arguments that are the same for the whole batch; `items` holds the
  per-candidate ones (all `seq` parameters). Batch size is chosen by the compiler.
- Numbers are in the declared units. Sequences are upper-case DNA letters as built.
- A whole-batch failure is `{"id":7,"ok":false,"error":"…"}` and stops the run.
- The client rejects a response that does not hold exactly one result per item sent, a `k` it
  did not send, a value that is not a finite number of the declared type (a whole number for
  `int`, `true`/`false` for `bool`; `NaN` and infinities are not valid JSON and are protocol
  errors), or `details` for an unknown `k`.

### 4.3 Reference

With flag `reference`, the request carries
`"reference":{"name":"hg38","fasta":"…","annotation":"…","index_dir":"…","sha256":{…}}`. Paths
are read-only inputs.

### 4.4 Selection step

```json
→ {"id":9,"op":"step","fn":"thin_by_family",
   "args":{"max_per_family":2,"seed":1},
   "candidates":[{"id":"GAPDH:118","target":"GAPDH","start":118,"end":169,
                  "oligos":{"probe_odd":"…","probe_even":"…"},"by":1}, …]}
← {"id":9,"ok":true,"keep":["GAPDH:118","GAPDH:240"]}
```

A `measure` parameter appears in each candidate under the parameter's name. `keep` must be a
subset of the identifiers sent, without duplicates; anything else is rejected by the client.

### 4.5 Shutdown

`{"id":n,"op":"bye"}`; the plugin exits. The compiler kills a plugin that does not answer
within the per-request timeout (default 600 s, set per plugin at registration with
`--timeout SECS`). A plugin that exits or closes its output in the middle of a request is an
error of that request, not a hang.

## 5. Writing a plugin

The protocol is small enough to implement directly. For Python, `compiler/python/upl_plugin`
(standard library only, Python 3.9 or later) turns decorated functions into a plugin and
derives the `extern` block from the annotations:

```python
from typing import Literal
from upl_plugin import C, Conditions, Measure, Nt, Plugin, Seq

p = Plugin("demo", version="0.1.0")

@p.measure
def toy_tm(s: Seq, at: Conditions, model: Literal["basic", "salt"] = "basic") -> C:
    ...                      # called once per item; an exception is that item's error

@p.measure(heavy=True)
def pair_score(a: Seq, b: Seq, window: Nt = 2) -> int:
    ...                      # may return (value, {"detail": ...})

@p.step
def thin(candidates, by: Measure, keep_every: int, seed: int):
    ...                      # `by` is the list of values aligned with `candidates`;
                             # return the ids to keep

if __name__ == "__main__":
    p.run()                  # speaks the wire protocol
                             # `python plugin.py --describe` prints the extern block
```

Types: `Seq`, `int`, `float`, `bool`, the units `Nt`, `C`, `M`, `MM`, `UM`, `NM`, `KcalPerMol`,
`Conditions`, `Measure` (steps), `Literal[...]` for a word set. Flags are decorator arguments
(`heavy=True`, `reference=True`, `per_target=True`). Standard output belongs to the protocol;
the helper redirects `print` to standard error. Tests: `python3 -m unittest discover -s
compiler/python/tests`.

Existing Python code in U-Probe 0.7.0 (for example the three probe-set optimisers) can be
exposed this way without being rewritten.

## 6. Registration and trust

A UPL file may come from another person or from an agent. Running it must not run a program the
user did not choose.

| Command | Effect |
|---|---|
| `uprobe-upl plugin add NAME [--timeout SECS] -- COMMAND [ARGS…]` | Registers the plugin: resolves `COMMAND` to an absolute path, records its SHA-256 and that of every argument that is an existing file (the script of an interpreter), and the per-request timeout. Replaces an earlier registration of `NAME`. |
| `uprobe-upl plugin list [--json]` | The registered plugins with command, hashes and timeout. |
| `uprobe-upl plugin remove NAME` | Removes the registration. |
| `uprobe-upl plugin describe NAME` | Starts the plugin and prints the `extern` block it reports, in canonical form, ready to paste. |
| `uprobe-upl plugin check FILE.upl` | Static check, then binding: every `extern` block against its installed plugin. `--json` as for `check`. Exit 0, 1 (diagnostics) or 2 (usage, unreadable file). |

- The registry is `plugins.toml` in the user's configuration directory (`uprobe-upl/` under the
  platform's configuration directory, or `$UPL_CONFIG_DIR`): one `[[plugin]]` table per plugin
  with `name`, `command`, `args`, `sha256`, `timeout_secs` and `[[plugin.files]]` (`path`,
  `sha256`).
- `extern NAME { … }` resolves only against that registry. An unregistered name is the binding
  error `E0720`, with the registration command as the hint. There is no lookup on `PATH`.
- Before every start the recorded hashes are compared with the files. A changed or missing file
  is an error (`E0723`): an edited plugin has to be registered again. Modules that a script
  imports are not hashed.
- A plugin runs with the user's own rights; the compiler does not sandbox it. Registration is
  the trust decision.

## 7. Implementation state and what the executor must still do

Implemented: the language (`upl-syntax`, `upl-check`), the registry and the client (crate
`upl-plugin`: `Registry`, `Client::start`, `bind`, `measure_batch`, `step`, `shutdown`), the
`plugin` commands and the Python helper. The checked protocol (HIR) records for every call
whether it is external, its plugin, cost class, whether it needs the reference, and for external
calls the declared parameter types and units, `on_error` and `per_target`.

Left to the plan and execution work:

- **Value conversion.** Convert quantities to the declared unit of each parameter, build the
  `conditions` record (`temperature_c`, `sodium_mM`, `magnesium_mM`, `dntp_mM`, `probe_nM`,
  `formamide_pct`), the `reference` object (4.3) and the candidate objects (4.4); read results
  back as quantities of the declared unit.
- **`on_error`.** `measure_batch` returns one `Result` per item; apply `drop` (remove the
  candidate, one warning per measurement with the plugin's message and a count) or `fail`.
- **Caching.** Key results by plugin hash (executable and file hashes of the registry entry),
  function, signature, batch arguments and item; with `reference`, also the reference hashes.
- **Lock file entries.** Record per plugin: name, reported version, hashes, the bound
  signatures; `run --locked` refuses other hashes and recomputes a sample of cached results.
- **Batch sizing.** The client sends what it is given as one request; choose batch sizes (and
  split by timeout budget), deduplicate argument tuples first.
- **Parallelism.** One `Client` is one process and one request at a time; for parallel batches
  start several clients of the same entry. `per_target` steps are one `step` call per target.
- **Details.** Write the `details` of a batch to the output table as extra columns.
- **Ordering.** Use the cost class (`heavy` after every independent filter) and
  `needs_reference` exactly as for built-ins.

## 8. Not in this version

- External sources for `windows(…)` and external oligo-building functions.
- Plugins that return new candidates or modify sequences.
- Sandboxing; remote plugins.
- Streaming of very large candidate sets to selection steps (the whole set is sent at once).
