#!/usr/bin/env python3
"""Tables from the output of measure.py: the distribution of the longest shared run per
set and length, the fraction that a threshold of 14..20 nt would warn, and two chance
expectations for a random sequence of the same length.

  uniform    every position of the transcriptome, both strands, as independent uniform
             bases: the expected number of shared k-runs is E = (L - k + 1) * 2N / 4^k and
             P(longest >= k) = 1 - exp(-E)
  occupancy  the fraction f of the 4^k k-mers that occur in the transcriptome (either
             strand), counted by measure.py: P(longest >= k) = 1 - (1 - f)^(L - k + 1)

Usage: summarise.py DIR   (reads DIR/longest_run.tsv and DIR/distinct_kmers.tsv, writes
DIR/summary.tsv and prints it)
"""
import collections
import csv
import math
import sys

KS = range(14, 21)


def main():
    d = sys.argv[1]
    rows = list(csv.DictReader(open(f"{d}/longest_run.tsv"), delimiter="\t"))
    occupancy, bases = {}, 0
    for line in open(f"{d}/distinct_kmers.tsv"):
        if line.startswith("#"):
            bases = int(line.split(",")[1].split()[0])
        elif not line.startswith("k\t"):
            k, _, _, f = line.split("\t")
            occupancy[int(k)] = float(f)
    groups = collections.defaultdict(list)
    for r in rows:
        run = r["longest_shared_run"]
        groups[(r["set"], int(r["length"]))].append(11 if run.startswith("<") else int(run))
    out = ["set\tlength\tn\tquantity\tmedian\tmax\t" + "\t".join(f">={k}" for k in KS)]
    for (name, length), runs in groups.items():
        if name == "extra":
            continue
        runs.sort()
        n = len(runs)
        frac = [sum(r >= k for r in runs) / n for k in KS]
        out.append(
            f"{name}\t{length}\t{n}\tobserved\t{runs[n // 2]}\t{runs[-1]}\t"
            + "\t".join(f"{x:.3f}" for x in frac)
        )
        if name.startswith("random"):
            uniform = [
                1 - math.exp(-max(length - k + 1, 0) * 2 * bases / 4**k) for k in KS
            ]
            expected = sum(
                1 - math.exp(-(length - k + 1) * 2 * bases / 4**k) for k in range(1, length + 1)
            )
            out.append(
                f"{name}\t{length}\t-\tchance, uniform (mean longest {expected:.1f})\t-\t-\t"
                + "\t".join(f"{x:.3f}" for x in uniform)
            )
            occ = [
                1 - (1 - occupancy[k]) ** max(length - k + 1, 0) if k in occupancy else float("nan")
                for k in KS
            ]
            out.append(
                f"{name}\t{length}\t-\tchance, occupancy\t-\t-\t"
                + "\t".join(f"{x:.3f}" for x in occ)
            )
            mean = sum(runs) / n
            out[-3] = out[-3].replace("observed", f"observed (mean longest {mean:.1f})")
    text = "\n".join(out) + "\n"
    open(f"{d}/summary.tsv", "w").write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
