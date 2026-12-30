#!/usr/bin/env python3
"""Checks on data/example.json. Exits non-zero on the first failure."""
import json, os, subprocess, sys
import block_cover as bc
import dp_min

os.chdir(os.path.dirname(os.path.abspath(__file__)))
DATA = "data/example.json"
rows = bc.load_json(DATA)[1]
W = [2, 3, 4]
M = len(rows)


def check(name, cond):
    print(("OK    " if cond else "FAIL  ") + name)
    if not cond:
        sys.exit(1)


dp = bc.solve_dp_fixed(rows, W, list(range(M)))
ilp = bc.solve_ilp(rows, W, M, [])
brute = bc.solve_brute(rows, W, M, [])
check("all rows: dp = ilp = brute = 12", dp["blocks"] == ilp["blocks"] == brute["blocks"] == 12)
check("all rows: partition 2+2+2+2", dp["comp"] == (2, 2, 2, 2))

for cover, blocks, comp in [(8, 11, None), (7, 9, (4, 4)), (6, 8, (4, 4))]:
    a = bc.solve_ilp(rows, W, cover, [0, 1])
    b = bc.solve_brute(rows, W, cover, [0, 1])
    check(f"cover {cover}, must 0,1: ilp = brute = {blocks}", a["blocks"] == b["blocks"] == blocks)
    check(f"cover {cover}: must rows built, enough rows",
          {0, 1} <= set(a["keep"]) and len(a["keep"]) >= cover)
    if comp:
        check(f"cover {cover}: partition 4+4", a["comp"] == comp)

for widths in [(2, 3, 4), (2, 3), (2, 4)]:
    check(f"dp_min = solve_dp_fixed, widths {widths}",
          dp_min.solve(rows, widths)["blocks"]
          == bc.solve_dp_fixed(rows, widths, list(range(M)))["blocks"])


def cli(*args):
    cmd = [sys.executable, "block_cover.py", DATA, "--json", *args]
    return json.loads(subprocess.check_output(cmd))


out = cli("--cover", "7", "--must", "0,1")
check("--json blocks matches solver", out["blocks"] == bc.solve_ilp(rows, W, 7, [0, 1])["blocks"])
check("--json segments add up to blocks",
      sum(len(s["patterns"]) for s in out["segments"]) == out["blocks"])
check("--json --mode all is a list of three", [o["blocks"] for o in cli("--mode", "all")] == [12] * 3)
check("--json dp with --cover keeps stdout parseable", cli("--mode", "dp", "--cover", "7")["blocks"] == 12)

print("\nall tests passed")
