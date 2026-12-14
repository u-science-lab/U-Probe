"""Tests of the upl_plugin helper. Run: python3 -m unittest discover -s compiler/python/tests"""

import json
import os
import subprocess
import sys
import unittest
from typing import Literal

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DEMO = os.path.join(ROOT, "examples", "demo_plugin.py")
sys.path.insert(0, ROOT)

from upl_plugin import (  # noqa: E402
    Conditions, KcalPerMol, Measure, Nt, Plugin, Seq,
)

DESCRIBE = """extern demo {
  measure gc_skew(s: seq) -> float
  measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C
  measure pair_score(a: seq, b: seq, window: nt = 2 nt) -> int heavy
  step    thin(by: measure, keep_every: int, seed: int)
}
"""

HYB = {"temperature_c": 37, "sodium_mM": 100, "magnesium_mM": 0}


def converse(requests, env=None):
    """Send request dicts to the demo plugin; return (responses, stderr, exit status)."""
    environment = dict(os.environ)
    environment.pop("UPL_DEMO_FAULT", None)
    environment.update(env or {})
    text = "".join(json.dumps(r) + "\n" for r in requests)
    done = subprocess.run([sys.executable, DEMO], input=text.encode("utf-8"),
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          env=environment, timeout=60)
    lines = done.stdout.decode("utf-8").splitlines()
    return [json.loads(line) for line in lines], done.stderr.decode("utf-8"), done.returncode


class DescribeTest(unittest.TestCase):
    def test_demo_describe_is_exact(self):
        out = subprocess.run([sys.executable, DEMO, "--describe"],
                             stdout=subprocess.PIPE, check=True, timeout=60).stdout
        self.assertEqual(out, DESCRIBE.encode("utf-8"))

    def test_signatures_flags_defaults(self):
        p = Plugin("lab", version="2")

        @p.measure(heavy=True, reference=True)
        def hits(s: Seq, panel: int, strict: bool = False, cut: float = 0.5,
                 reference=None) -> int:
            return 0

        @p.measure
        def dg(a: Seq, b: Seq, at: Conditions,
               material: Literal["dna", "rna"] = "dna") -> KcalPerMol:
            return 0.0

        self.assertEqual(p.signatures(), [
            "measure hits(s: seq, panel: int, strict: bool = false, cut: float = 0.5)"
            " -> int heavy reference",
            "measure dg(a: seq, b: seq, at: conditions, material: dna | rna = dna)"
            " -> kcal/mol",
        ])
        self.assertEqual(p.describe().splitlines()[0], "extern lab {")
        self.assertTrue(all(line.startswith("  measure ")
                            for line in p.describe().splitlines()[1:-1]))

    def test_steps_only_block_uses_one_space(self):
        p = Plugin("sel")

        @p.step(per_target=True, reference=True)
        def pick(candidates, by: Measure, gap: Nt = 2.5, reference=None):
            return []

        self.assertEqual(
            p.describe(),
            "extern sel {\n  step pick(by: measure, gap: nt = 2.5 nt) reference per_target\n}")

    def test_bad_declarations_are_rejected(self):
        p = Plugin("bad")
        with self.assertRaises(TypeError):
            @p.measure
            def no_return(s: Seq):
                return 1
        with self.assertRaises(TypeError):
            @p.measure
            def plain_str(s: Seq, mode: str = "a") -> int:
                return 1
        with self.assertRaises(TypeError):
            @p.measure
            def measure_param(s: Seq, by: Measure) -> int:
                return 1
        with self.assertRaises(TypeError):
            @p.measure
            def bad_default(s: Seq, m: Literal["a", "b"] = "c") -> int:
                return 1
        self.assertEqual(p.signatures(), [])


class HandleTest(unittest.TestCase):
    def test_details_reference_and_per_target(self):
        p = Plugin("t")
        calls = []

        @p.measure(reference=True)
        def length(s: Seq, reference=None) -> int:
            return len(s), {"ref": reference["name"]}

        @p.step(per_target=True)
        def best(candidates, by: Measure):
            calls.append([c["id"] for c in candidates])
            return [max(zip(by, candidates), key=lambda pair: pair[0])[1]["id"]]

        r = p.handle({"id": 4, "op": "measure", "fn": "length", "args": {},
                      "items": [{"k": 0, "s": "ACGT"}], "reference": {"name": "hg38"}})
        self.assertEqual(r, {"id": 4, "ok": True, "results": [{"k": 0, "v": 4}],
                             "details": {"0": {"ref": "hg38"}}})
        r = p.handle({"id": 5, "op": "step", "fn": "best", "args": {}, "candidates": [
            {"id": "a1", "target": "A", "by": 1}, {"id": "b1", "target": "B", "by": 5},
            {"id": "a2", "target": "A", "by": 3}, {"id": "b2", "target": "B", "by": 2}]})
        self.assertEqual(r, {"id": 5, "ok": True, "keep": ["a2", "b1"]})
        self.assertEqual(calls, [["a1", "a2"], ["b1", "b2"]])

    def test_result_type_is_enforced_per_item(self):
        p = Plugin("t")

        @p.measure
        def ratio(s: Seq) -> float:
            return float("nan") if s == "N" else "text" if s == "T" else 1

        r = p.handle({"id": 1, "op": "measure", "fn": "ratio", "args": {},
                      "items": [{"k": 0, "s": "A"}, {"k": 1, "s": "N"}, {"k": 2, "s": "T"}]})
        self.assertEqual(r["results"][0], {"k": 0, "v": 1.0})
        self.assertIn("error", r["results"][1])
        self.assertIn("error", r["results"][2])


class WireTest(unittest.TestCase):
    def test_round_trip(self):
        responses, _, status = converse([
            {"id": 0, "op": "hello", "protocol": 1, "compiler": "0.1.0"},
            {"id": 1, "op": "measure", "fn": "gc_skew", "args": {},
             "items": [{"k": 0, "s": "GGGC"}, {"k": 1, "s": "AATT"}]},
            {"id": 2, "op": "measure", "fn": "toy_tm", "args": {"at": HYB, "model": "salt"},
             "items": [{"k": 7, "s": "ACGT"}]},
            {"id": 3, "op": "measure", "fn": "pair_score", "args": {"window": 2},
             "items": [{"k": 0, "a": "ACGTAC", "b": "ACGT"}]},
            {"id": 4, "op": "step", "fn": "thin", "args": {"keep_every": 1, "seed": 3},
             "candidates": [{"id": "x", "by": 2.0}, {"id": "y", "by": 1.0},
                            {"id": "z", "by": 3.0}]},
            {"id": 5, "op": "measure", "fn": "nope", "args": {}, "items": []},
            {"id": 6, "op": "measure", "fn": "thin", "args": {}, "items": []},
            {"id": 7, "op": "dance"},
            {"id": 8, "op": "measure", "fn": "gc_skew", "args": {"bogus": 1}, "items": []},
            {"id": 9, "op": "bye"},
            {"id": 10, "op": "hello"},
        ])
        self.assertEqual(status, 0)
        self.assertEqual([r["id"] for r in responses], list(range(10)))
        hello = responses[0]
        self.assertEqual((hello["ok"], hello["plugin"], hello["version"], hello["protocol"]),
                         (True, "demo", "0.1.0", 1))
        self.assertEqual(["  " + s.replace("step ", "step    ") for s in hello["signatures"]],
                         DESCRIBE.splitlines()[1:-1])
        self.assertEqual(responses[1]["results"],
                         [{"k": 0, "v": 0.5}, {"k": 1, "error": "no G or C in sequence"}])
        self.assertAlmostEqual(responses[2]["results"][0]["v"], 12.0 - 16.6)
        # revcomp(ACGT) = ACGT; windows AC, CG, GT, TA, AC -> all but TA occur.
        self.assertEqual(responses[3]["results"], [{"k": 0, "v": 4}])
        self.assertEqual(responses[4], {"id": 4, "ok": True, "keep": ["y", "x", "z"]})
        for i in (5, 6, 7, 8):
            self.assertIs(responses[i]["ok"], False)
            self.assertIsInstance(responses[i]["error"], str)
        self.assertEqual(responses[9], {"id": 9, "ok": True})

    def test_end_of_input_exits_cleanly(self):
        responses, _, status = converse([])
        self.assertEqual((responses, status), ([], 0))

    def test_prints_go_to_stderr_not_into_the_protocol(self):
        responses, stderr, status = converse(
            [{"id": 0, "op": "measure", "fn": "gc_skew", "args": {},
              "items": [{"k": 0, "s": "GC"}]}],
            env={"UPL_DEMO_FAULT": "flood"})
        self.assertEqual(status, 0)
        self.assertEqual(len(responses), 1)
        self.assertEqual(responses[0]["results"], [{"k": 0, "v": 0.0}])
        self.assertEqual(stderr.count("\n"), 20000)

    def test_thin_is_deterministic(self):
        candidates = [{"id": "c%d" % i, "by": (i * 7) % 11} for i in range(30)]
        request = {"id": 0, "op": "step", "fn": "thin",
                   "args": {"keep_every": 3, "seed": 11}, "candidates": candidates}
        first, _, _ = converse([request])
        second, _, _ = converse([request])
        self.assertEqual(first, second)
        self.assertEqual(len(first[0]["keep"]), 10)


if __name__ == "__main__":
    unittest.main()
