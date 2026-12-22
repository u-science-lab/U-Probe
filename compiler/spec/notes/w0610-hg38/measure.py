#!/usr/bin/env python3
"""Longest exact run shared between short oligos and a transcriptome (W0610, encoding.md 7).

For every query sequence: the length of the longest run it shares with any record of a
transcript FASTA, in either orientation (the query as written, or its reverse complement,
occurs in the record). This is the quantity the reference check `W0610` compares with its
threshold. The script shares no code with the compiler.

Queries:
  random20, random30  N random sequences of 20 and 30 nt, uniform bases, kept when their GC
                      content is 40-60 % (fixed seed)
  stdlib:<kind>       the sequences of compiler/stdlib/encoding/components.tsv, 14 nt or more

Also counted: the distinct k-mers of the transcriptome over both strands, k = 14..20, which
give the chance that a random k-mer occurs in it and from that the expected distribution of
the longest run for a random sequence of a given length.

Usage:
  measure.py --transcripts transcript.fa --components components.tsv --out DIR [--n 1000]

`transcript.fa` is the transcriptome of the reference as the compiler writes it next to the
reference files (`uprobe-upl genome add`; one record per annotated transcript, spliced
exons). Needs numpy; on the human transcriptome it took 23 minutes and 43 GB of memory (most of it
for the distinct 17- to 20-mers).
"""
import argparse
import random
import sys

import numpy as np

KMIN, KMAX = 12, 32


def read_transcripts(path):
    """All records as one uint8 array, bases 0..3, 4 for anything else and between records."""
    table = bytearray([4] * 256)
    for i, pair in enumerate((b"Aa", b"Cc", b"Gg", b"TtUu")):
        for c in pair:
            table[c] = i
    parts, count, total = [], 0, 0
    with open(path, "rb") as f:
        data = f.read()
    for record in data.split(b">"):
        if not record:
            continue
        _, _, body = record.partition(b"\n")
        seq = body.replace(b"\n", b"")
        parts.append(seq)
        parts.append(b"N")
        count += 1
        total += len(seq)
    del data
    joined = b"".join(parts).translate(bytes(table))
    return np.frombuffer(joined, dtype=np.uint8), count, total


def rolling(seq, k, dtype):
    """(codes, valid): the 2-bit code of the k-mer at each start, and whether it is all ACGT."""
    n = len(seq) - k + 1
    codes = np.zeros(n, dtype=dtype)
    for i in range(k):
        codes <<= dtype(2)
        codes |= (seq[i : n + i] & 3).astype(dtype)
    bad = np.concatenate(([0], np.cumsum(seq == 4, dtype=np.int64)))
    valid = (bad[k:] - bad[:-k]) == 0
    return codes, valid


def code_of(s):
    c = 0
    for ch in s:
        c = (c << 2) | "ACGT".index(ch)
    return c


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def kmers_of(s, k):
    """Codes of the k-mers of s and of its reverse complement."""
    out = set()
    for t in (s, revcomp(s)):
        for i in range(len(t) - k + 1):
            out.add(code_of(t[i : i + k]))
    return out


def random_queries(n, length, rng):
    out = []
    while len(out) < n:
        s = "".join(rng.choice("ACGT") for _ in range(length))
        gc = sum(c in "GC" for c in s) / length
        if 0.4 <= gc <= 0.6:
            out.append(s)
    return out


def longest_runs(seq, queries):
    """Per query: the longest shared run, KMIN - 1 when below KMIN, capped at KMAX."""
    longest = [KMIN - 1] * len(queries)
    per_k = {k: [kmers_of(q, k) for q in queries] for k in range(KMIN, KMAX + 1)}
    table = np.zeros(4**KMIN, dtype=bool)
    table[np.fromiter(set().union(*per_k[KMIN]), dtype=np.int64)] = True
    codes, valid = rolling(seq, KMIN, np.uint32)
    at = np.nonzero(valid & table[codes])[0]
    codes = codes[at].astype(np.uint64)
    del table, valid
    for k in range(KMIN, KMAX + 1):
        found = set(np.unique(codes).tolist())
        if not found:
            break
        for q, own in enumerate(per_k[k]):
            if not own.isdisjoint(found):
                longest[q] = k
        if k == KMAX:
            break
        inside = at + k < len(seq)
        at, codes = at[inside], codes[inside]
        nxt = seq[at + k]
        keep = nxt < 4
        at, codes, nxt = at[keep], codes[keep], nxt[keep]
        codes = (codes << np.uint64(2)) | nxt.astype(np.uint64)
        wanted = np.fromiter(set().union(*per_k[k + 1]), dtype=np.uint64)
        keep = np.isin(codes, wanted)
        at, codes = at[keep], codes[keep]
    return longest


def distinct_kmers(seq, k):
    """Distinct k-mers over both strands (a k-mer or its reverse complement occurs)."""
    rc = (np.where(seq < 4, 3 - seq, 4)[::-1]).astype(np.uint8)
    dtype = np.uint32 if k <= 16 else np.uint64
    if k <= 16:
        table = np.zeros(4**k, dtype=bool)
        for s in (seq, rc):
            codes, valid = rolling(s, k, dtype)
            table[codes[valid]] = True
            del codes, valid
        return int(table.sum())
    both = []
    for s in (seq, rc):
        codes, valid = rolling(s, k, dtype)
        both.append(np.unique(codes[valid]))
        del codes, valid
    return int(len(np.union1d(both[0], both[1])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--transcripts", required=True)
    ap.add_argument("--components", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=610)
    ap.add_argument("--extra", help="TSV of name<TAB>sequence checked as the set `extra`")
    a = ap.parse_args()

    rng = random.Random(a.seed)
    queries = []  # (set, name, sequence)
    for length in (20, 30):
        for i, s in enumerate(random_queries(a.n, length, rng)):
            queries.append((f"random{length}", f"r{length}_{i + 1}", s))
    with open(a.components) as f:
        for line in f:
            if line.startswith("#") or line.startswith("name\t"):
                continue
            cols = line.rstrip("\n").split("\t")
            name, kind, seq = cols[0], cols[1], cols[3].upper().replace("U", "T")
            if len(seq) >= 14 and set(seq) <= set("ACGT"):
                queries.append((f"stdlib:{kind}", name, seq))
    if a.extra:
        with open(a.extra) as f:
            for line in f:
                name, seq = line.split()[:2]
                queries.append(("extra", name, seq.upper().replace("U", "T")))

    seq, records, bases = read_transcripts(a.transcripts)
    print(f"{records} records, {bases} bases", file=sys.stderr)
    longest = longest_runs(seq, [q[2] for q in queries])
    with open(f"{a.out}/longest_run.tsv", "w") as f:
        f.write("set\tname\tlength\tgc\tlongest_shared_run\tsequence\n")
        for (group, name, s), run in zip(queries, longest):
            gc = sum(c in "GC" for c in s) / len(s)
            shown = f"<{KMIN}" if run < KMIN else str(run)
            f.write(f"{group}\t{name}\t{len(s)}\t{gc:.2f}\t{shown}\t{s}\n")
    with open(f"{a.out}/distinct_kmers.tsv", "w") as f:
        f.write("# transcriptome: %d records, %d bases\n" % (records, bases))
        f.write("k\tdistinct_both_strands\tpossible\tfraction_present\n")
        for k in range(14, 21):
            d = distinct_kmers(seq, k)
            f.write(f"{k}\t{d}\t{4**k}\t{d / 4**k:.6g}\n")
            f.flush()
            print(f"k={k}: {d}", file=sys.stderr)


if __name__ == "__main__":
    main()
