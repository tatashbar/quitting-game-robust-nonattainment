# Compares the payoff table printed in the LaTeX source of the paper (Table 1), entry by entry, with the
# payoff file, and checks the facts about the table that Sections 1 to 3 state in words.
# Usage: python3 check_payoff_table.py ../paper/game9668.tex payoffs_201_9668.json
import json, os, re, sys
from fractions import Fraction as F
J = json.load(open(sys.argv[2] if len(sys.argv) > 2 else "payoffs_201_9668.json"))
tex = open(sys.argv[1], encoding="utf-8").read()
start = tex.index("\\label{tab:game}")
body = tex[start:tex.index("\\end{table}", start)]
rows = {}
never = None
for line in body.splitlines():
    line = line.strip()
    if not line.endswith("\\\\"):
        continue
    cells = [c.strip() for c in line[:-2].split("&")]
    if len(cells) != 9:
        continue
    m = re.fullmatch(r"\$\\\{([0-3,]+)\\\}\$", cells[0])
    nums = []
    for c in cells[1:]:
        mm = re.fullmatch(r"\$(-?\d+)\$", c)
        nums.append(int(mm.group(1)) if mm else None)
    if m:
        mask = sum(1 << int(x) for x in m.group(1).split(","))
        assert mask not in rows, "row twice"
        rows[mask] = nums
    elif cells[0].startswith("nobody"):
        never = nums
ok = True
def chk(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name)
    ok = ok and bool(cond)
chk("fifteen rows, in the order of the indices 1..15", list(rows.keys()) == list(range(1, 16)))
bad = 0
for mask in range(1, 16):
    raw = J["raw_absorbing_payoffs"][mask - 1]
    nor = J["normalized_absorbing_payoffs"][mask - 1]
    if rows.get(mask) != raw + nor:
        bad += 1
        print("   row", mask, "printed", rows.get(mask), "file", raw + nor)
chk("120 printed entries (raw and normalized) equal the file: mismatching rows %d" % bad, bad == 0)
chk("last row equals raw_never and normalized_never", never == J["raw_never"] + J["normalized_never"])
r = [None] + J["normalized_absorbing_payoffs"]
R = [None] + J["raw_absorbing_payoffs"]
chk("normalized = raw - 1 everywhere", all(r[m][i] == R[m][i] - 1 for m in range(1, 16) for i in range(4)))
chk("quitting alone: raw 1, normalized 0", all(R[1 << i][i] == 1 and r[1 << i][i] == 0 for i in range(4)))
chk("raw entries between -3 and 5, both attained", min(min(x) for x in R[1:]) == -3 and max(max(x) for x in R[1:]) == 5)
chk("normalized entries of absolute value at most 4", max(abs(v) for x in r[1:] for v in x) == 4)
chk("largest raw entry per player is 4,5,5,4", [max(R[m][i] for m in range(1, 16)) for i in range(4)] == [4, 5, 5, 4])
chk("player 0: raw 4 with player 1, raw 1 alone", R[3][0] == 4 and R[1][0] == 1)
chk("r_1({0}) < 0 and r_0({1}) < 0 (no orientation of the pair {0,1})", r[1][1] < 0 and r[2][0] < 0)
chk("players 0 and 1 receive more than alone when {0,1,2} quits", r[7][0] > 0 and r[7][1] > 0)
# determinant of the four normalized singleton vectors; the raw ones span an affine space of dimension 3
def det(M):
    M = [[F(x) for x in row] for row in M]
    n = len(M); d = F(1)
    for c in range(n):
        p = next((k for k in range(c, n) if M[k][c] != 0), None)
        if p is None: return F(0)
        if p != c: M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for k in range(c + 1, n):
            f = M[k][c] / M[c][c]
            M[k] = [x - f * y for x, y in zip(M[k], M[c])]
    return d
chk("normalized singleton vectors: determinant %s, not zero" % det([r[1], r[2], r[4], r[8]]), det([r[1], r[2], r[4], r[8]]) != 0)
diffs = [[R[m][i] - R[1][i] for i in range(4)] for m in (2, 4, 8)]
minors = [det([[row[c] for c in range(4) if c != k] for row in diffs]) for k in range(4)]
chk("raw singleton vectors: their differences have rank 3 (affine hull of dimension 3)", any(x != 0 for x in minors))
# sign conditions (5.x) of Section 5 and the base values in brackets
chk("sign conditions of the closing cycle", (r[9][3], r[1][3], r[9][0], r[8][0], r[4][3], r[8][2], r[12][2], r[10][1], r[8][1]) == (1, -1, -4, 2, 3, -3, 3, 2, 4))
chk("r_1({0,1}) = r_1({0}) = -1", r[3][1] == -1 and r[1][1] == -1)
chk("rewards when player 2 quits alone (3,-3,0,3), player 3 alone (2,4,-3,0)", r[4] == [3, -3, 0, 3] and r[8] == [2, 4, -3, 0])
print("ALL OK" if ok else "FAILURES")
sys.exit(0 if ok else 1)
