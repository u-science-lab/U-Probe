#!/usr/bin/env python3
"""Demo UPL plugin: three toy measurements and one selection step.

    python3 demo_plugin.py --describe     # prints the extern block
    uprobe-upl plugin add demo -- python3 demo_plugin.py

The environment variable UPL_DEMO_FAULT (read at start-up) makes the plugin misbehave on
measure/step requests, for the protocol-failure tests of the client:
hang, exit, extra_id, dup, nan, flood.
"""

import math
import os
import random
import sys
import time
from typing import Literal

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from upl_plugin import C, Conditions, Measure, Nt, Plugin, Seq  # noqa: E402

p = Plugin("demo", version="0.1.0")

_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _revcomp(s):
    return "".join(_COMPLEMENT.get(base, "N") for base in reversed(s))


@p.measure
def gc_skew(s: Seq) -> float:
    """(G - C) / (G + C)."""
    g, c = s.count("G"), s.count("C")
    if g + c == 0:
        raise ValueError("no G or C in sequence")
    return (g - c) / (g + c)


@p.measure
def toy_tm(s: Seq, at: Conditions, model: Literal["basic", "salt"] = "basic") -> C:
    """Wallace rule, 2*(A+T) + 4*(G+C); `salt` adds 16.6*log10(sodium_mM / 1000)."""
    at_count = s.count("A") + s.count("T")
    gc_count = s.count("G") + s.count("C")
    tm = 2.0 * at_count + 4.0 * gc_count
    if model == "salt":
        tm += 16.6 * math.log10(at["sodium_mM"] / 1000.0)
    return tm


@p.measure(heavy=True)
def pair_score(a: Seq, b: Seq, window: Nt = 2) -> int:
    """Number of start positions i (0 <= i <= len(a) - window) whose window
    a[i:i+window] occurs somewhere in the reverse complement of b."""
    w = int(window)
    if w < 1:
        raise ValueError("window must be at least 1 nt")
    target = _revcomp(b)
    return sum(1 for i in range(len(a) - w + 1) if a[i:i + w] in target)


@p.step
def thin(candidates, by: Measure, keep_every: int, seed: int):
    """Order the candidates by `by` (ties by id), then keep every `keep_every`-th one,
    starting at an offset drawn from random.Random(seed). Kept ids are in that order."""
    if keep_every < 1:
        raise ValueError("keep_every must be at least 1")
    offset = random.Random(seed).randrange(keep_every)
    order = sorted(range(len(candidates)), key=lambda i: (by[i], candidates[i]["id"]))
    return [candidates[i]["id"] for rank, i in enumerate(order) if rank % keep_every == offset]


def _install_fault(plugin, fault):
    inner = plugin.handle
    state = {"first": True}

    def handle(request):
        op = request.get("op") if isinstance(request, dict) else None
        if op not in ("measure", "step"):
            return inner(request)
        first, state["first"] = state["first"], False
        if fault == "hang" and first:
            while True:
                time.sleep(3600)
        if fault == "exit" and first:
            sys.stderr.flush()
            os._exit(3)
        if fault == "flood":
            # About 2 MB on standard error (through print, which the helper redirects).
            for i in range(20000):
                print("flood %05d %s" % (i, "x" * 90))
        response = inner(request)
        if not response.get("ok"):
            return response
        if fault == "extra_id" and op == "step":
            response["keep"].append("never-sent")
        results = response.get("results") or []
        if fault == "dup" and results:
            results.append(dict(results[0]))
        if fault == "nan" and results:
            results[0] = {"k": results[0]["k"], "v": float("nan")}
            plugin._allow_nan = True
        if fault == "flood" and results:
            response["details"] = dict((str(r["k"]), {"blob": "y" * 2000}) for r in results)
        return response

    plugin.handle = handle


_FAULT = os.environ.get("UPL_DEMO_FAULT", "")
if _FAULT:
    _install_fault(p, _FAULT)

if __name__ == "__main__":
    p.run()
