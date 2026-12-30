#!/usr/bin/env python3
"""block_cover.py -- split binary patterns into contiguous blocks and minimise the
number of distinct blocks needed under a coverage constraint.

Problem:
  Input:     M binary patterns (rows) x N columns, a 0/1 matrix P, and a set W of
             allowed block widths (e.g. {2,3,4}).
  Choice:    cut columns 0..N into segments with boundaries shared by all rows.
             For segment s=[a,b) and row r, the block is (s, P[r][a:b]).
             Rows with the same bits in the same segment share one block.
  Objective: choose a set K of rows to build, minimising the number of distinct
             blocks |{(s, P[r][a:b]) : r in K, s}|.
  Coverage:  |K| >= cover, and every "must" row is in K.

Modes:
  brute : every composition x every C(M, M-cover) drop set. For small checks.
  dp    : all rows kept (cover/must ignored). Segments are independent, so this is
          a shortest path from column 0 to N; edge (i,j) costs the number of
          distinct patterns in [i,j). O(N^2 * M) evaluations, exact.
  ilp   : rows may be dropped. For each composition, solve a 0/1 program with
          x_r (row kept) and y_b (block used) and take the best over compositions.
          Uses PuLP if installed, otherwise a built-in exhaustive search over
          drop sets. Exact.

Note:
  The objective counts distinct items (set cardinality), not GF(2) matrix rank
  ({00,01,11} has 3 distinct values but rank 2), so rank/SVD does not apply.
  When rows may be dropped, one drop affects every segment at once, so the
  problem no longer separates by segment.
"""
from __future__ import annotations
import argparse, itertools, json, sys
from collections import defaultdict


# ---------- compositions ----------
def compositions(n, widths):
    """Yield ordered splits of n into parts taken from widths."""
    widths = sorted(set(widths))
    def rec(rem):
        if rem == 0:
            yield ()
            return
        for w in widths:
            if w <= rem:
                for rest in rec(rem - w):
                    yield (w,) + rest
    yield from rec(n)


def cut_points(comp):
    pts, i = [], 0
    for w in comp:
        pts.append((i, i + w)); i += w
    return pts


# ---------- helpers ----------
def seg_blocks(rows, pts):
    """row index -> [(seg_idx, pattern), ...]"""
    return {r: [(si, rows[r][a:b]) for si, (a, b) in enumerate(pts)] for r in range(len(rows))}


def distinct_for_keep(rows, pts, keep):
    s = set()
    for r in keep:
        for si, (a, b) in enumerate(pts):
            s.add((si, rows[r][a:b]))
    return s


# ---------- mode: brute ----------
def solve_brute(rows, widths, cover, must):
    M = len(rows); N = len(rows[0])
    must = set(must)
    ndrop = M - cover
    droppable = [r for r in range(M) if r not in must]
    if ndrop < 0:
        raise ValueError("cover exceeds the number of rows")
    if ndrop > len(droppable):
        raise ValueError("too many must rows for this cover")
    best = None
    for comp in compositions(N, widths):
        pts = cut_points(comp)
        for drop in itertools.combinations(droppable, ndrop):
            keep = [r for r in range(M) if r not in drop]
            nb = len(distinct_for_keep(rows, pts, keep))
            if best is None or nb < best["blocks"]:
                best = {"blocks": nb, "comp": comp, "pts": pts,
                        "keep": keep, "drop": list(drop)}
    return best


# ---------- mode: dp (fixed row set) ----------
def solve_dp_fixed(rows, widths, keep):
    """Shortest-path DP for the best partition when every row in keep is built."""
    M = len(rows); N = len(rows[0])
    widths = sorted(set(widths))
    INF = float("inf")
    # edge (i,j) costs the distinct patterns of the kept rows in columns [i,j)
    dp = [INF] * (N + 1)
    par = [None] * (N + 1)
    dp[0] = 0
    for i in range(N):
        if dp[i] == INF:
            continue
        for w in widths:
            j = i + w
            if j > N:
                continue
            pats = {rows[r][i:j] for r in keep}
            c = len(pats)
            if dp[i] + c < dp[j]:
                dp[j] = dp[i] + c
                par[j] = (i, w)
    if dp[N] == INF:
        return None  # N cannot be split exactly with these widths
    # backtrack
    comp = []; j = N
    while j > 0:
        i, w = par[j]; comp.append(w); j = i
    comp.reverse()
    pts = cut_points(tuple(comp))
    return {"blocks": dp[N], "comp": tuple(comp), "pts": pts,
            "keep": list(keep), "drop": []}


# ---------- mode: ilp (rows may be dropped) ----------
def _ilp_one_partition_pulp(rows, pts, cover, must):
    import pulp
    M = len(rows)
    blocks = sorted({(si, rows[r][a:b]) for r in range(M)
                     for si, (a, b) in enumerate(pts)})
    bidx = {b: k for k, b in enumerate(blocks)}
    prob = pulp.LpProblem("block_cover", pulp.LpMinimize)
    y = [pulp.LpVariable(f"y{k}", cat="Binary") for k in range(len(blocks))]
    x = [pulp.LpVariable(f"x{r}", cat="Binary") for r in range(M)]
    prob += pulp.lpSum(y)
    for r in range(M):
        for si, (a, b) in enumerate(pts):
            prob += y[bidx[(si, rows[r][a:b])]] >= x[r]
    prob += pulp.lpSum(x) >= cover
    for r in must:
        prob += x[r] == 1
    prob.solve(pulp.PULP_CBC_CMD(msg=0))
    if pulp.LpStatus[prob.status] != "Optimal":
        return None
    keep = [r for r in range(M) if x[r].value() > 0.5]
    nb = int(round(pulp.value(prob.objective)))
    return {"blocks": nb, "pts": pts, "keep": keep,
            "drop": [r for r in range(M) if r not in keep]}


def _ilp_one_partition_bnb(rows, pts, cover, must):
    """Fallback without PuLP: try every set of M-cover dropped rows, stopping
    early if the lower bound is reached. Small inputs only."""
    M = len(rows)
    must = set(must)
    ndrop = M - cover
    droppable = [r for r in range(M) if r not in must]
    sb = seg_blocks(rows, pts)
    best = {"blocks": None}

    def block_count(keep):
        s = set()
        for r in keep:
            s.update(sb[r])
        return len(s)

    # all drop sets; lower bound = blocks of the must rows
    lb = block_count(must) if must else 0
    for drop in itertools.combinations(droppable, ndrop):
        keep = [r for r in range(M) if r not in drop]
        nb = block_count(keep)
        if best["blocks"] is None or nb < best["blocks"]:
            best = {"blocks": nb, "pts": pts, "keep": keep, "drop": list(drop)}
            if nb == lb:
                break
    return best if best["blocks"] is not None else None


def solve_ilp(rows, widths, cover, must):
    N = len(rows[0])
    try:
        import pulp  # noqa
        one = _ilp_one_partition_pulp
        backend = "pulp"
    except Exception:
        one = _ilp_one_partition_bnb
        backend = "bnb"
    best = None
    for comp in compositions(N, widths):
        pts = cut_points(comp)
        try:
            r = one(rows, pts, cover, set(must))
        except Exception as e:  # a broken CBC binary must not kill the run
            if backend != "pulp":
                raise
            print(f"PuLP failed ({e}); falling back to the built-in search",
                  file=sys.stderr)
            one, backend = _ilp_one_partition_bnb, "bnb"
            r = one(rows, pts, cover, set(must))
        if r is None:
            continue
        r["comp"] = comp
        if best is None or r["blocks"] < best["blocks"]:
            best = r
    if best is not None:
        best["backend"] = backend
    return best


# ---------- block dictionary ----------
def block_dict(rows, res):
    by = defaultdict(list)
    for r in res["keep"]:
        for si, (a, b) in enumerate(res["pts"]):
            by[si].append(rows[r][a:b])
    out = {}
    for si, (a, b) in enumerate(res["pts"]):
        out[(si, a, b)] = sorted(set(by[si]))
    return out


def report(rows, res, labels=None):
    print(f"minimum blocks = {res['blocks']}")
    print(f"partition = {'+'.join(map(str, res['comp']))}   keep {len(res['keep'])}/{len(rows)}"
          + (f"  ({res.get('backend')})" if res.get("backend") else ""))
    bd = block_dict(rows, res)
    tot = 0
    for (si, a, b), pats in bd.items():
        cols = labels[a:b] if labels else f"col{a}-{b - 1}"
        print(f"  seg{si + 1} {cols}: " + ", ".join(pats) + f"   [{len(pats)}]")
        tot += len(pats)
    print(f"  total = {tot}")
    if res["drop"]:
        print("dropped rows:", res["drop"])


def to_json(rows, mode, res, labels=None):
    if not res:
        return {"mode": mode, "blocks": None}
    return {"mode": mode, "blocks": res["blocks"], "comp": res["comp"],
            "keep": res["keep"], "drop": res["drop"],
            "segments": [{"columns": list(range(a, b)),
                          "labels": labels[a:b] if labels else None,
                          "patterns": pats}
                         for (_, a, b), pats in block_dict(rows, res).items()]}


# ---------- I/O ----------
def load_json(path):
    """{"labels":[column names], "rows":["0110...", ...] or "groups":{k:[patterns]}}"""
    d = json.load(open(path))
    labels = d.get("labels")
    if "rows" in d:
        rows = d["rows"]; groups = None
    else:
        groups = d["groups"]; rows = [p for lst in groups.values() for p in lst]
    return labels, rows, groups, d


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data", help="JSON: labels + rows (or groups)")
    ap.add_argument("--mode", choices=["brute", "dp", "ilp", "all"], default="ilp")
    ap.add_argument("--widths", default="2,3,4", help="allowed block widths, e.g. 2,3,4")
    ap.add_argument("--cover", type=int, help="minimum number of rows to build (default: all)")
    ap.add_argument("--must", default="", help="comma-separated 0-based indices of rows that must be built")
    ap.add_argument("--json", action="store_true", help="print the result as JSON")
    args = ap.parse_args()

    labels, rows, groups, raw = load_json(args.data)
    widths = [int(x) for x in args.widths.split(",")]
    M = len(rows)
    cover = args.cover if args.cover is not None else M
    must = [int(x) for x in args.must.split(",") if x.strip() != ""]
    if any(r < 0 or r >= M for r in must):
        sys.exit(f"--must: row indices must be in 0..{M - 1}")
    if not len(must) <= cover <= M:
        sys.exit(f"--cover: must be between {len(must)} (the must rows) and {M}")

    if not args.json:
        print(f"rows M={M}, columns N={len(rows[0])}, widths={widths}, cover={cover}, must={must}")
        if labels:
            print("columns:", labels)

    solvers = {
        "dp": ("dp (all rows kept, shortest path)",
               lambda: solve_dp_fixed(rows, widths, list(range(M)))),
        "ilp": ("ilp (rows may be dropped, exact)",
                lambda: solve_ilp(rows, widths, cover, must)),
        "brute": ("brute (exhaustive check)",
                  lambda: solve_brute(rows, widths, cover, must)),
    }
    out = []
    for mode in solvers if args.mode == "all" else [args.mode]:
        title, solve = solvers[mode]
        if mode == "dp" and (cover != M or must not in ([], list(range(M)))):
            print("[dp] cover/must are ignored: every row is kept",
                  file=sys.stderr if args.json else sys.stdout)
        if not args.json:
            print(f"\n=== {title} ===")
        r = solve()
        if args.json:
            out.append(to_json(rows, mode, r, labels))
        else:
            report(rows, r, labels) if r else print("  no solution")
    if args.json:
        # one object for a single mode, a list for --mode all
        print(json.dumps(out if args.mode == "all" else out[0]))


if __name__ == "__main__":
    main()
