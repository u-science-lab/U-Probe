# External measurements and selection steps: plugins

The language side is part of `upl.md`: section 2 (grammar of `extern` blocks and `plugin.fn`
calls), section 15 (declarations, calls, the normative semantic contract, binding and trust) and
checks 27-30 of section 13. This document holds what a plugin author and the tool need beyond
the language: the wire protocol, the Python helper, registration, and what the executor still
has to do. Diagnostics are in `diagnostics.md` (`E0700`-`E0723`; the result cache of section 7:
`E0770`, `W0770`, `W0771`).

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

## 7. Cache of measurement results

An external measurement is a pure function of its arguments (`upl.md` 15.3), so its results are
kept on disk and reused by later runs. Every external `measure` is cached; there is no flag in
the language. Selection steps are never cached. The cache changes no result: with a cold cache,
a warm one or none, the table, `summary.json` and the lock file have the same bytes.

### 7.1 Key

A result is addressed by a SHA-256. The *scope* is what the items of one measurement share; its
canonical form is JSON without white space, the keys of every object sorted:

| Member | Content |
|---|---|
| `format` | `1`, the version of this key composition and of the files |
| `plugin.name` | the registered name |
| `plugin.version` | the version the plugin reports in the handshake of this run |
| `plugin.executable_sha256` | the registry hash of the executable |
| `plugin.args` | the registered arguments in order; an argument recorded as a file is `{"file_sha256": …}` (its content, not its path), any other is the string |
| `function` | the function name on the wire |
| `signature` | the canonical bound signature (4.1) |
| `args` | the batch arguments exactly as sent on the wire: in the declared units, the `conditions` record included |
| `reference` | only for a function with the flag `reference`: `fasta` and `gtf` of the lock file (`size`, `sha256`, `checksum_scope`), without paths |

The scope id is the SHA-256 of that text. The key of an item is the SHA-256 of the scope text,
a line feed, and the canonical JSON of the item's sequence arguments (the wire item without
`k`). Not part of the key: paths, the timeout, `on_error`, the batch size, the name of the
measurement in the UPL file, the protocol. Modules a plugin imports are not hashed (section 6);
a plugin whose results change without its files changing must report another version.

The value is the scalar result as the plugin gave it, in the declared unit, and the `details`
of the item. Not cached: an item that failed (`on_error` applies again in every run, and the
item is sent again), and anything of a request that failed as a whole. A function with the flag
`reference` is cached only when the reference identity is known.

### 7.2 Use during a run

Binding is unchanged and is the trust check: every plugin of the plan is started, its hashes
are compared with the registry, the handshake and the signatures are checked, whatever the
cache holds. Then, per external measurement, the distinct items are looked up; only the missing
ones are sent, in batches, with their original `k`. When nothing is missing the plugin receives
no `measure` request. A stored value that is not of the declared result type is a miss. The
answer to each request is stored when it arrives, so a run that stops later keeps what it
computed.

### 7.3 Store

The cache directory is `plugins/` under `--cache-dir DIR` of `run`, else under
`$UPL_CACHE_DIR`, else under `uprobe-upl/` of the platform's per-user cache directory
(`~/.cache`, `~/Library/Caches`). It is never inside the output directory.

```
plugins/<plugin>/<function>/<first 32 hex digits of the scope id>/
    scope.json            the scope (7.1) and its id, for people; not read back
    <32 hex digits>.jsonl one shard: the results of one request (or of a merge)
```

A shard is JSON lines: `{"scope":"<scope id>","upl_plugin_cache":1}`, then one line per item,
`{"i":"<item key>","v":<value>,"d":<details>}` (`d` only when the plugin gave details). A
number that is not an integer is written as `{"$f64":"<16 hex digits>"}`, the bits of the
double, so that reading it back does not depend on decimal parsing. A shard is named after the
SHA-256 of its content and is never changed.

- **Reading.** A measurement reads every shard of its scope directory into memory once (one
  hash-map entry per item; about 10^6 items per scope are fine) and answers its lookups from
  there. A shard whose first line names another format or scope is ignored; a line that does
  not parse, has no valid key or value (a truncated file) is ignored; an unreadable file is
  ignored. Each of these is a miss, never an error.
- **Writing.** Each shard is written to a temporary file (`.tmp-<pid>-…`) in the same
  directory and renamed. No lock exists, so none is held across a plugin call. Concurrent runs
  may compute the same item twice; both write the same value. A run killed half-way leaves
  complete shards and at most one temporary file, which readers skip and `cache clear` removes.
- **Merging.** When a measurement ends with more than 32 shards in its scope, it writes one
  shard with every entry it holds and then removes the shards it read or wrote. A concurrent
  reader that finds a listed shard gone has misses.
- **Failures.** A cache directory that cannot be created or written is the warning `W0770`;
  the run continues without the cache. A shard that cannot be written is the warning `W0771`;
  the run continues and writes no more. These warnings go to standard error only.
- Nothing is evicted. `cache clear` is the way to make room.

### 7.4 Command line

| Command | Effect |
|---|---|
| `uprobe-upl run … --cache-dir DIR` | The plugin results are kept in `DIR/plugins` (the same option moves the cache of the parsed annotation). |
| `uprobe-upl run … --no-cache` | Plugin results are neither read from the cache nor written to it. |
| `uprobe-upl cache stats [--cache-dir DIR] [--json]` | Per plugin and function: entries (distinct items), argument sets (scopes), files, bytes; and the totals. JSON: `{"dir","entries","files","bytes","functions":[{"plugin","function","scopes","entries","files","bytes"}]}`. |
| `uprobe-upl cache clear [--cache-dir DIR] [--plugin NAME]` | Removes the results of every plugin, or of `NAME`, and prints what was removed. |

`cache` exits with 0, or with 1 and `E0770` when no cache directory can be determined or it
cannot be emptied. A cache that does not exist is empty.

### 7.5 What is recorded where

- The run log (standard error): after the line of an external measurement,
  `(plugin cache: N item(s), H hit(s), M miss(es), C plugin call(s))`.
- `timings.json` (`run --timings`): the step of an external measurement has
  `"cache": {"items", "hits", "misses", "plugin_calls", "stored"}`; the top level has
  `"plugin_cache": {"enabled", "dir", "items", "hits", "misses", "plugin_calls", "stored",
  "measures": [{"measure", "plugin", "function", …the five counts}]}`. `items` are distinct
  argument tuples, `plugin_calls` the `measure` requests sent, `stored` the results written.
  With `--no-cache` the counts are there with `enabled: false` and no hits.
- `summary.json` and the lock file: nothing. They do not say whether a value was computed or
  read.

## 8. Implementation state and what the executor must still do

Implemented: the language (`upl-syntax`, `upl-check`), the registry and the client (crate
`upl-plugin`: `Registry`, `Client::start`, `bind`, `measure_batch`, `step`, `shutdown`), the
`plugin` commands and the Python helper. The checked protocol (HIR) records for every call
whether it is external, its plugin, cost class, whether it needs the reference, and for external
calls the declared parameter types and units, `on_error` and `per_target`. In the executor
(`upl-exec`): value conversion, `on_error`, batching with deduplicated argument tuples, the
details as columns, and the cache of measurement results (section 7: keys and store in
`upl_plugin::cache`, use during a run in `upl-exec/src/extcache.rs`, the commands in
`uprobe-cli/src/cache.rs`).

Left to the plan and execution work:

- **The reference object.** Build the `reference` object (4.3); until then a function with the
  flag `reference` is not executable (`E0743`). The cache key already has its place for the
  reference identity.
- **Lock file entries.** Record per plugin: name, reported version, hashes, the bound
  signatures; `run --locked` refuses other hashes and recomputes a sample of cached results.
- **Batch sizing.** Split batches by timeout budget.
- **Parallelism.** One `Client` is one process and one request at a time; for parallel batches
  start several clients of the same entry. `per_target` steps are one `step` call per target.
- **Ordering.** Use the cost class (`heavy` after every independent filter) and
  `needs_reference` exactly as for built-ins.
- **Cache eviction.** The cache only grows until `cache clear`.

## 9. Not in this version

- External sources for `windows(…)` and external oligo-building functions.
- Plugins that return new candidates or modify sequences.
- Sandboxing; remote plugins.
- Streaming of very large candidate sets to selection steps (the whole set is sent at once).
