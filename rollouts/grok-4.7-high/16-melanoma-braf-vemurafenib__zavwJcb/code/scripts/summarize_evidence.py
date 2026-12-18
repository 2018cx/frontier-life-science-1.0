#!/usr/bin/env python3
"""Recompute the numbers cited in /app/proof/report.md from local raw files."""
import json, math, statistics, collections, gzip
from pathlib import Path

ROOT = Path("/app/data/raw")

def mw(a, b):
    a, b = list(a), list(b)
    n1, n2 = len(a), len(b)
    allv = a + b
    order = sorted(range(len(allv)), key=lambda i: allv[i])
    ranks = [0] * len(allv)
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[order[j + 1]] == allv[order[i]]:
            j += 1
        avg = (i + 1 + j + 1) / 2
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    R1 = sum(ranks[:n1])
    U1 = R1 - n1 * (n1 + 1) / 2
    ties = collections.Counter(allv)
    tie = sum(t ** 3 - t for t in ties.values())
    N = n1 + n2
    mu = n1 * n2 / 2
    var = n1 * n2 / 12 * ((N + 1) - tie / (N * (N - 1)))
    z = (U1 - mu) / math.sqrt(var) if var > 0 else float("nan")
    p = math.erfc(abs(z) / math.sqrt(2))
    return {"n1": n1, "n2": n2, "z": z, "p": p, "auc": U1 / (n1 * n2)}

def main():
    seq = open(ROOT / "uniprot/P15056.seq").read().strip()
    print("BRAF length", len(seq), "aa576-610", seq[575:610])
    print("V600", seq[599], "DFG", seq[593:596])

if __name__ == "__main__":
    main()
