# Reads the output of certify_strip.js (a JSON file) and checks: number of cells, adjacency of the cells
# by exact fractions, status and number of tests of every cell; prints the smallest tested margin.
# Usage: python3 check_strip_cells.py strip_cells.json
import json, sys
from fractions import Fraction as F
W = sys.argv[1]
d = json.load(open(W))
cells = d["cells"]
print("entries of player 2 at {0,1,2} and at all four:", d["r2_at_012"], d["r2_at_0123"], "| cells:", len(cells))
ok = all(c["status"] == "PASS" and c["checks"] == 205 for c in cells)
ends = [(F(c["delta"][0]), F(c["delta"][1])) for c in cells]
adj = all(ends[i][1] == ends[i + 1][0] for i in range(len(ends) - 1))
print("all PASS with 205 tests:", ok, "| adjacent:", adj, "| from", ends[0][0], "to", ends[-1][1], "| widths:", set(b - a for a, b in ends))
gm = min(cells, key=lambda c: c["guardMin"])
print("smallest margin:", gm["guardMin"], gm["guardLabel"], gm["delta"])
print("survival range:", min(c["survival"][0] for c in cells), max(c["survival"][1] for c in cells))
print("det range:", min(c["det"][0] for c in cells), max(c["det"][1] for c in cells))
print("Krawczyk max abs:", max(abs(v) for c in cells for row in c["Krawczyk"] for v in row))
