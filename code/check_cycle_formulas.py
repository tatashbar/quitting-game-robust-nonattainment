# The formulas of the closing cycles (Sections 5, 6 and Appendix B), verified symbolically and exactly
# (SymPy) from the payoff table: Part 1 the backward sequence for a general table and for the base table,
# the dates with support {0,1,3}, the date of player 2, the stretch, the mesh identities and the date with
# support {0,1} of the second cycle; Part 2 the inversion of a date with support {0,1,3} for a general
# table; Part 3 the quadratic equation and the return formulas of the second cycle.
# Usage: python3 check_cycle_formulas.py (reads payoffs_201_9668.json in this folder)
# ---------------- Part 1
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "payoffs_201_9668.json")))
r0 = [None] + [[sp.Integer(x) for x in row] for row in J["normalized_absorbing_payoffs"]]
mask = lambda S: sum(1 << i for i in S)


def Q(r, p, i):
    others = [k for k in range(4) if k != i]
    tot = 0
    for bits in product([0, 1], repeat=3):
        w, m = 1, 1 << i
        for k, bt in zip(others, bits):
            w *= p[k] if bt else 1 - p[k]
            m |= bt << k
        tot += w * r[m][i]
    return sp.expand(tot)


def after(r, p, y):
    surv = sp.prod([1 - q for q in p])
    out = []
    for i in range(4):
        tot = 0
        for m in range(1, 16):
            w = 1
            for k in range(4):
                w *= p[k] if m >> k & 1 else 1 - p[k]
            tot += w * r[m][i]
        out.append(sp.simplify((y[i] - tot) / surv))
    return out


ok = True
def chk(name, expr):
    global ok
    z = sp.simplify(expr)
    print(("OK   " if z == 0 else "FAIL ") + name)
    ok &= (z == 0)


# ---------- 1. backward sequence, general table (all 60 entries symbolic, own-solo zero)
R = [None] + [[sp.Symbol("r%d_%d" % (i, m)) if m != 1 << i else sp.Integer(0) for i in range(4)] for m in range(1, 16)]
a, g, V = sp.symbols("a g V")
for r, lab in [(R, "general table"), (r0, "base table")]:
    u3 = r[9][3] - r[1][3]
    u0 = r[9][0] - r[8][0]
    rho, sig = r[9][3] / u3, r[9][0] / u0
    ap, gp = rho * a / (1 + a), sig * g / (1 + g)       # odds of the next older date
    p = [a / (1 + a), 0, 0, g / (1 + g)]
    G = lambda x, y: (1 + x / (1 - rho)) * (1 + y / (1 - sig))
    # active players: value before = quit payoff; value after by the honest identity = u0*g, u3*a
    yb = [u0 * gp, None, None, u3 * ap]
    chk(lab + ": player 0 value before = quit payoff", Q(r, p, 0) - yb[0])
    chk(lab + ": player 3 value before = quit payoff", Q(r, p, 3) - yb[3])
    for j in (1, 2):
        l = -r[1][j] / (1 - rho)
        m = -r[8][j] / (1 - sig)
        n = (rho * l + sig * m - r[9][j]) / (1 - rho * sig)
        yb[j] = G(ap, gp) * V + l * ap + m * gp + n * ap * gp
    xa = after(r, p, yb)
    chk(lab + ": player 0 value after = u0*g", xa[0] - u0 * g)
    chk(lab + ": player 3 value after = u3*a", xa[3] - u3 * a)
    for j in (1, 2):
        l = -r[1][j] / (1 - rho)
        m = -r[8][j] / (1 - sig)
        n = (rho * l + sig * m - r[9][j]) / (1 - rho * sig)
        chk(lab + ": closed form of the passive value, player %d" % j, xa[j] - (G(a, g) * V + l * a + m * g + n * a * g))
    if r is r0:
        print("     base: rho, sigma =", rho, sig, "; G =", sp.factor(G(a, g)))
        for j in (1, 2):
            l = -r[1][j] / (1 - rho); m = -r[8][j] / (1 - sig); n = (rho * l + sig * m - r[9][j]) / (1 - rho * sig)
            print("     base: player %d coefficients (l,m,n) =" % j, l, m, n)
        # inactive conditions times D
        D = (1 + a) * (1 + g)
        H, C = sp.symbols("H C")
        y1 = (yb[1]).subs(V, H); y2 = (yb[2]).subs(V, C)
        x1 = G(a, g) * H + 2 * a - 12 * g - 6 * a * g
        x2 = G(a, g) * C - 6 * a + 9 * g
        chk("base: D*(value - quit payoff) of player 1 = G H + 2a - 10g - 5ag",
            D * (after(r, p, [0, 0, 0, 0])[1] * 0 + (x1 + r[1][1] * a + r[8][1] * g + r[9][1] * a * g) / D - Q(r, p, 1)) - (G(a, g) * H + 2 * a - 10 * g - 5 * a * g))
        chk("base: D*(value - quit payoff) of player 2 = G C - a + 3g + 6ag",
            D * ((x2 + r[1][2] * a + r[8][2] * g + r[9][2] * a * g) / D - Q(r, p, 2)) - (G(a, g) * C - a + 3 * g + 6 * a * g))

# ---------- 2. dates with support {0,1,3}, base table
s, t, u = sp.symbols("s t u")
p = [s, t, 0, u]
chk("Q_0 = 3t - 4(1-t)u", Q(r0, p, 0) - (3 * t - 4 * (1 - t) * u))
chk("Q_1 = -s + (2-5s)u", Q(r0, p, 1) - (-s + (2 - 5 * s) * u))
chk("Q_3 = s + 2t", Q(r0, p, 3) - (s + 2 * t))
z0, z1, z3 = sp.symbols("z0 z1 z3")
pz = [z0 / (1 + z0), z1 / (1 + z1), 0, z3 / (1 + z3)]
y = [Q(r0, pz, 0), Q(r0, pz, 1), 0, Q(r0, pz, 3)]
xa = after(r0, pz, y)
chk("value after, player 0 = 5 z1 - 6 z3", xa[0] - (5 * z1 - 6 * z3))
chk("value after, player 1 = -(2+z0) z3", xa[1] + (2 + z0) * z3)
chk("value after, player 3 = 2 z0 + z1 + 5 z0 z1", xa[3] - (2 * z0 + z1 + 5 * z0 * z1))
x0, x1, x3 = sp.symbols("x0 x1 x3")
tt = (x3 - s) / 2
uu = (3 * tt - x0) / (4 * (1 - tt))
L = 14 + 11 * x3 + 4 * x1 - 10 * x0
M = 8 * x1 - 4 * x1 * x3 - 6 * x3 + 4 * x0
phi = -s + (2 - 5 * s) * uu - x1
chk("elimination: 4(2-x3+s)*phi = 11 s^2 - L s - M", sp.expand(phi * 4 * (2 - x3 + s)) - sp.expand(11 * s ** 2 - L * s - M))
# player 2 at such a date, general perturbation of the entries at {0,1,2} and {0,1,2,3}
print("     Q_2 at support {0,1,3} (base):", sp.factor(Q(r0, p, 2)))

# ---------- 3. the date of player 2 and the stretch, base table
pp = sp.Symbol("p")
pv = [0, 0, pp, 0]
print("     quit payoffs of players 0,1,3 at the date of player 2:", [Q(r0, pv, i) for i in (0, 1, 3)])
xs = sp.symbols("y0 y1 y3")
xa = after(r0, pv, [xs[0], xs[1], 0, xs[2]])
chk("after the date of player 2: (y0-3p)/(1-p)", xa[0] - (xs[0] - 3 * pp) / (1 - pp))
chk("after the date of player 2: (y1+3p)/(1-p)", xa[1] - (xs[1] + 3 * pp) / (1 - pp))
chk("after the date of player 2: (y3-3p)/(1-p)", xa[3] - (xs[2] - 3 * pp) / (1 - pp))
print("     r({3}) =", r0[8], " r_i({i,3}) for i=0,1,2:", r0[9][0], r0[10][1], r0[12][2])

# ---------- 4. mesh identity (general A, B)
x, yv, A, B, V0 = sp.symbols("x y A B V0")
Vx = (V0 - x * A) / (1 - x)
Vy = (V0 - yv * A) / (1 - yv)
h = (yv - x) / (1 - x)
chk("mesh: V(x) = h A + (1-h) V(y)", Vx - (h * A + (1 - h) * Vy))
chk("mesh: (1-x)(h B - V(x)) = (B-A)(y-x) - (1-y) V(y)", sp.expand((1 - x) * (h * B - Vx)) - sp.expand((B - A) * (yv - x) - (1 - yv) * Vy))
chk("mesh: h B - V(x) = [B(y-x) - V0 + x A]/(1-x)", (h * B - Vx) - (B * (yv - x) - V0 + x * A) / (1 - x))

# ---------- 5. second cycle of Section 6: date with support {0,1}, entry r_1({0,1}) = -1+tau
tau, uo, wo = sp.symbols("tau u w")
rt = [None] + [row[:] for row in r0[1:]]
rt[3] = rt[3][:]
rt[3][1] = -1 + tau
p01 = [uo / (1 + uo), wo / (1 + wo), 0, 0]
chk("{0,1}: value of player 0 = 3w/(1+w)", Q(rt, p01, 0) - 3 * wo / (1 + wo))
chk("{0,1}: value of player 1 = -(1-tau)u/(1+u)", Q(rt, p01, 1) + (1 - tau) * uo / (1 + uo))
y = [Q(rt, p01, 0), Q(rt, p01, 1), 0, 0]
xa = after(rt, p01, y)
chk("{0,1}: value after, player 0 = 5w", xa[0] - 5 * wo)
chk("{0,1}: value after, player 1 = tau*u", xa[1] - tau * uo)
print("     {0,1}: quit payoffs of players 2 and 3:", sp.factor(Q(rt, p01, 2)), sp.factor(Q(rt, p01, 3)))
# train guard of player 1 with tau
p = [a / (1 + a), 0, 0, g / (1 + g)]
print("     D*Q_1 at support {0,3} with tau:", sp.expand(Q(rt, p, 1) * (1 + a) * (1 + g)))

# ---------- 6. facts about the table used in Sections 2 and 3
sol = sp.Matrix([r0[1 << i] for i in range(4)])
print("     determinant of the four normalized singleton reward vectors:", sol.det())
raw = sp.Matrix([[x + 1 for x in r0[1 << i]] for i in range(4)])
aff = sp.Matrix([[raw[i, j] - raw[0, j] for j in range(4)] for i in range(1, 4)])
print("     rank of the differences of the raw singleton vectors (3: the four points span an affine space of dimension 3):", aff.rank())
allv = [x for row in r0[1:] for x in row]
print("     normalized entries in [%s,%s]; raw in [%s,%s]" % (min(allv), max(allv), min(allv) + 1, max(allv) + 1))
print("     largest raw entry per player:", [max(r0[m][i] + 1 for m in range(1, 16)) for i in range(4)])
print("ALL SYMBOLIC CHECKS OK" if ok else "SOME CHECK FAILED")
# ---------------- Part 2
# The general-table inversion of a date with support {0,1,3} used by certify_cube.js
# (quadratic A s^2 + B s + C = 0 and the formulas for t and u), verified symbolically.
import sympy as sp
x0, x1, x3, s = sp.symbols("x0 x1 x3 s")
c01, c03, c013, c10, c13, c103, c30, c31, c301 = sp.symbols("c01 c03 c013 c10 c13 c103 c30 c31 c301")
# Q_0 = c01 t + c03 u + c013 t u ; Q_1 = c10 s + c13 u + c103 s u ; Q_3 = c30 s + c31 t + c301 s t
N0 = x0 * c31 - c01 * x3; N1 = x0 * c301 + c01 * c30
D0 = c03 * c31 + c013 * x3; D1 = c03 * c301 - c013 * c30
A = c10 * D1 + c103 * N1
B = c10 * D0 - x1 * D1 + c13 * N1 + c103 * N0
C = c13 * N0 - x1 * D0
t = (x3 - c30 * s) / (c31 + c301 * s)
u = (N0 + N1 * s) / (D0 + D1 * s)
e3 = sp.simplify(c30 * s + c31 * t + c301 * s * t - x3)
e0 = sp.simplify(c01 * t + c03 * u + c013 * t * u - x0)
e1 = sp.simplify((c10 * s + c13 * u + c103 * s * u - x1) * (D0 + D1 * s) - (A * s**2 + B * s + C))
print("Q_3 equation solved by t:", e3 == 0, "| Q_0 equation solved by u:", e0 == 0, "| Q_1 equation times (D0+D1 s) = A s^2+B s+C:", e1 == 0)
base = {c01: 3, c03: -4, c013: 4, c10: -1, c13: 2, c103: -5, c30: 1, c31: 2, c301: 0}
L = 14 + 11 * x3 + 4 * x1 - 10 * x0
M = 8 * x1 - 4 * x1 * x3 - 6 * x3 + 4 * x0
print("base table: (A,B,C) =", [sp.factor(v.subs(base)) for v in (A, B, C)], " compare (-11, L, M) up to a factor:",
      sp.simplify(A.subs(base) / -11), sp.simplify(B.subs(base) / L), sp.simplify(C.subs(base) / M))
# ---------------- Part 3
# The quadratic of the second cycle (dates with support {0,1,3}, entry r_1({0,1}) = -1+tau) derived
# symbolically from the table, and the return formulas at the end of the second cycle.
import json, os, sympy as sp
from fractions import Fraction as F
from itertools import product
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "payoffs_201_9668.json")))
tau = sp.Symbol("tau")
r = [None] + [[sp.Integer(x) for x in row] for row in J["normalized_absorbing_payoffs"]]
r[3][1] = -1 + tau
z0, z1, z3, x0, x1, x3 = sp.symbols("z0 z1 z3 x0 x1 x3")
def thr(i, zs):
    others = [k for k in range(4) if k != i]
    tot = 0
    for bits in product([0, 1], repeat=3):
        if not any(bits): continue
        m = 0; w = 1
        for k, b in zip(others, bits):
            if b: m |= 1 << k; w *= zs[k]
        tot += (r[m | 1 << i][i] - r[m][i]) * w
    return sp.expand(tot)
zs = [z0, z1, 0, z3]
e0, e1, e3 = thr(0, zs), thr(1, zs), thr(3, zs)
print("values after a date with support {0,1,3}:", e0, "|", e1, "|", e3)
Z3 = (tau * z0 - x1) / (2 + z0)
Z1 = (x0 + 6 * Z3) / 5
print("x1 equation solved by z3:", sp.simplify(e1.subs(z3, Z3) - x1) == 0, "| x0 equation solved by z1:", sp.simplify(e0.subs({z1: Z1, z3: Z3}) - x0) == 0)
K = 10 + 5 * x0 + 30 * tau; B = 20 + 11 * x0 - 5 * x3 - 30 * x1 + 6 * tau; E = 2 * x0 - 10 * x3 - 6 * x1
res = sp.simplify((e3.subs({z1: Z1, z3: Z3}) - x3) * 5 * (2 + z0) - (K * z0**2 + B * z0 + E))
print("x3 equation times 5(2+z0) = K z0^2 + B z0 + E:", res == 0)
# return formulas of the end of the second cycle
x, y, z = sp.symbols("x y z")
p = z / 3
u0 = (x - 3 * p) / (1 - p); u1 = (y + 3 * p) / (1 - p); U = u0 / 2
A = 1 - z / 3 + (z - x) / 2
print("H' and C' of the second cycle:", sp.simplify((u1 - 4 * U) / (1 - U) - (y + 3 * z - 2 * x) / A) == 0, sp.simplify(3 * U / (1 - U) - sp.Rational(3, 2) * (x - z) / A) == 0)
