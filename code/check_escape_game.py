"""Check of the escape condition (3) of Simon (2007) for game 201/9668, in two encodings.

First encoding, raw payoffs.
Claim E: for every continuation vector x with 1 < x_i <= U_i (all i; U_i is the largest raw reward of
player i, printed), the one-shot
game Gamma_x (payoff x if all continue, raw coalition payoffs otherwise) has no
Nash equilibrium other than 'all continue'.
Each support type (p_i = 0, 0<p_i<1, p_i = 1 per player; not all zero) is one
z3 query over reals (p, x).  Payoffs are read from the payoff file.
Usage: python3 check_escape_game.py payoffs_201_9668.json
"""
import json, sys, itertools, time
import z3

path = sys.argv[1]
data = json.load(open(path))
R = [None] + data["raw_absorbing_payoffs"]   # R[s][player], s = sum of 2^i over the players i who quit; raw payoffs; never = 0
n = 4
assert all(v == 0 for v in data["raw_never"])
assert all(R[1 << i][i] == 1 for i in range(n))
U = [max([0] + [R[m][i] for m in range(1, 16)]) for i in range(n)]
print("First encoding (raw payoffs)")
print("U =", U)

def prob_exact(p, others, A):
    """probability that exactly the set A (subset of others) quits"""
    t = z3.RealVal(1)
    for k in others:
        t = t * (p[k] if (A >> k) & 1 else (1 - p[k]))
    return t

counts = {}
t0 = time.time()
for types in itertools.product((0, 1, 2), repeat=n):   # 0: p=0, 1: interior, 2: p=1
    if all(t == 0 for t in types):
        continue
    s = z3.SolverFor("QF_NRA")
    s.set("timeout", 600000)
    p = [z3.Real("p%d" % i) for i in range(n)]
    x = [z3.Real("x%d" % i) for i in range(n)]
    for i in range(n):
        s.add(x[i] > 1, x[i] <= U[i])
        if types[i] == 0:
            s.add(p[i] == 0)
        elif types[i] == 1:
            s.add(p[i] > 0, p[i] < 1)
        else:
            s.add(p[i] == 1)
    for i in range(n):
        others = [k for k in range(n) if k != i]
        quit_pay = z3.RealVal(0)
        cont_pay = z3.RealVal(0)
        for bits in itertools.product((0, 1), repeat=n - 1):
            A = sum(b << k for b, k in zip(bits, others))
            pr = prob_exact(p, others, A)
            quit_pay = quit_pay + pr * R[A | (1 << i)][i]
            cont_pay = cont_pay + pr * (x[i] if A == 0 else R[A][i])
        if types[i] >= 1:
            s.add(quit_pay >= cont_pay)
        if types[i] <= 1:
            s.add(cont_pay >= quit_pay)
    r = s.check()
    counts[str(r)] = counts.get(str(r), 0) + 1
    if str(r) != "unsat":
        print(types, r, s.model() if str(r) == "sat" else "")
print(counts)

"""Second encoding of the escape claim E (Simon 2007, condition (3) with Q = feasible hull),
in NORMALIZED coordinates (solo = 0, never = -1):
for every continuation vector x with 0 < x_i <= U_i - 1 (U_i = max(0, max raw entry of i)),
the one-shot game Gamma_x has no Nash equilibrium other than all-continue.
Per type (p_i = 0, in (0,1), = 1; not all 0): Q_i = expected payoff of quitting, C_i = of continuing
(x_i if all opponents continue); p_i > 0 => Q_i >= C_i; p_i < 1 => C_i >= Q_i.
"""
import json, sys, itertools, time
from fractions import Fraction as F
import z3
d = json.load(open(sys.argv[1]))
n = 4
raw = {m: d["raw_absorbing_payoffs"][m - 1] for m in range(1, 16)}
U = [max([0] + [raw[m][i] for m in range(1, 16)]) for i in range(n)]
Nz = {m: [z3.RealVal(str(F(x))) for x in d["normalized_absorbing_payoffs"][m - 1]] for m in range(1, 16)}
print("Second encoding (normalized payoffs)")
print("U (raw) =", U, " box in normalized coordinates: 0 < x_i <=", [u - 1 for u in U])
res = {}
t0 = time.time()
for types in itertools.product(range(3), repeat=n):
    if not any(types):
        continue
    s = z3.SolverFor("QF_NRA"); s.set("timeout", 600000)
    p = z3.Reals("p0 p1 p2 p3"); x = z3.Reals("x0 x1 x2 x3")
    for i in range(n):
        s.add(x[i] > 0, x[i] <= U[i] - 1)
        s.add([p[i] == 0, z3.And(p[i] > 0, p[i] < 1), p[i] == 1][types[i]])
    for i in range(n):
        opp = [k for k in range(n) if k != i]
        Qi = 0; Ci = 0
        for S in range(16):
            if S >> i & 1:
                continue
            pr = 1
            for k in opp:
                pr = pr * (p[k] if S >> k & 1 else 1 - p[k])
            Qi = Qi + pr * Nz[S | 1 << i][i]
            Ci = Ci + pr * (x[i] if S == 0 else Nz[S][i])
        if types[i] > 0: s.add(Qi >= Ci)
        if types[i] < 2: s.add(Ci >= Qi)
    r = str(s.check())
    res[r] = res.get(r, 0) + 1
    if r != "unsat":
        print(types, r, s.model() if r == "sat" else "")
print(res)
