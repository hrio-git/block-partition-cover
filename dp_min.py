#!/usr/bin/env python3
"""dp_min.py -- minimal solver for a fixed row set (standard library only).

Problem:
  Every given row is built. Split columns 0..N into contiguous segments of
  allowed widths, minimising the total number of distinct patterns per segment.
  The segment costs add up, so this is a shortest path on a DAG with vertices 0..N.

Complexity: O(N^2 * M). Polynomial because the row set is fixed.

Usage:
  from dp_min import solve
  rows = ["1100111", "1110101", ...]      # all rows are kept
  res  = solve(rows, widths=(2,3,4))
  # res = {"blocks": minimum total, "comp": (width,...), "cuts": [(a,b),...],
  #        "dict": {(seg,a,b): [pattern,...]}}

CLI:
  python3 dp_min.py rows.txt --widths 2,3,4
    rows.txt: one 0/1 pattern per line (blank lines and # comments allowed).
"""
from __future__ import annotations


def solve(rows, widths=(2, 3, 4)):
    if not rows:
        raise ValueError("rows is empty")
    N = len(rows[0])
    if any(len(r) != N for r in rows):
        raise ValueError("patterns differ in length")
    widths = sorted(set(widths))

    INF = float("inf")
    dp = [INF] * (N + 1)      # dp[j] = minimum total blocks for columns 0..j
    par = [-1] * (N + 1)      # previous cut before j, for backtracking
    dp[0] = 0

    for j in range(1, N + 1):
        for w in widths:
            i = j - w
            if i < 0 or dp[i] == INF:
                continue
            # distinct patterns in [i, j)
            cost = len({r[i:j] for r in rows})
            if dp[i] + cost < dp[j]:
                dp[j] = dp[i] + cost
                par[j] = i

    if dp[N] == INF:
        raise ValueError(f"length {N} cannot be split exactly with widths {widths}")

    # backtrack the partition
    cuts, j = [], N
    while j > 0:
        i = par[j]
        cuts.append((i, j))
        j = i
    cuts.reverse()

    # block dictionary
    d = {}
    for si, (a, b) in enumerate(cuts):
        d[(si, a, b)] = sorted({r[a:b] for r in rows})

    comp = tuple(b - a for a, b in cuts)
    return {"blocks": dp[N], "comp": comp, "cuts": cuts, "dict": d}


def report(rows, res, labels=None):
    print(f"minimum blocks = {res['blocks']}")
    print(f"partition = {'+'.join(map(str, res['comp']))}   ({len(rows)} rows, all kept)")
    for (si, a, b), pats in res["dict"].items():
        cols = labels[a:b] if labels else f"col{a}-{b - 1}"
        print(f"  seg{si + 1} {cols}: " + ", ".join(pats) + f"   [{len(pats)}]")


def _main():
    import argparse
    ap = argparse.ArgumentParser(description="minimal fixed-row-set DP (no dependencies)")
    ap.add_argument("rows", help="file with one 0/1 pattern per line (# comments allowed)")
    ap.add_argument("--widths", default="2,3,4")
    args = ap.parse_args()
    rows = []
    for line in open(args.rows):
        s = line.strip()
        if s and not s.startswith("#"):
            rows.append(s)
    widths = tuple(int(x) for x in args.widths.split(","))
    report(rows, solve(rows, widths))


if __name__ == "__main__":
    _main()
