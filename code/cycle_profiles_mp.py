# Multiprecision evaluation (mpmath), illustration only: Part 1 the closing cycle of the base table, all
# one-date conditions, the constants; Part 2 the periodic profiles sigma_{N,eta} at the base table and at
# perturbed tables, regret at every date against the bound eta + 2 mu_N/(1-q), period against
# 23 + 9 log(1/eps). Usage: python3 cycle_profiles_mp.py (uses cycle_mp.py and payoffs_201_9668.json)
# ---------------- Part 1
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cycle_mp import *
from mpmath import nstr

r = base_table()
b, d = solve_cycle(r, base_branch=True)
print("root b =", nstr(b, 45))
print("root d =", nstr(d, 45))
print("distance from the centres of the program:", nstr(abs(b - CENTRES[0]), 5), nstr(abs(d - CENTRES[1]), 5))
cy = cycle(r, b, d, base_branch=True)
print("residual F:", nstr(cy["F"][0], 5), nstr(cy["F"][1], 5))
print("H =", nstr(cy["H"], 30), " C =", nstr(cy["C"], 30))
print("alpha (odds of player 0, latest date of the backward sequence) =", nstr(cy["alpha"], 20))
print("gamma (odds of player 3, latest date) =", nstr(cy["gamma"], 20))
print("p (player 2 alone) =", nstr(cy["p2"], 20), " U (mass of the stretch) =", nstr(cy["q"], 20))
print("values after the 14th date:", [nstr(v, 15) for v in cy["xlast"]])
print("values at the start of the stretch:", [nstr(v, 15) for v in cy["u"]])
tr = cy["tr"]
print("rho, sigma:", tr.rho, tr.sig, " coefficients:", tr.co)

# generic branch agrees with the base branch
cy2 = cycle(r, b, d, base_branch=False, guess=[row["p"] for row in cy["rows"]])
print("max difference generic solver / formula of Appendix B:",
      nstr(max(abs(x - y) for r1, r2 in zip(cy["rows"], cy2["rows"]) for x, y in zip(r1["p"], r2["p"])), 5))

# one-date conditions at the 14 dates
print("\n14 dates with support {0,1,3}: probabilities (s,t,u), value of player 2 minus its quit payoff, L, M, radicand")
ok = True
y = None
for k, row in enumerate(cy["rows"]):
    p, yv = row["p"], row["y"]
    for i in (0, 1, 3):
        ok &= abs(Qval(r, p, i) - yv[i]) < mpf(10) ** -50        # active players indifferent (quit side)
        ok &= 0 < p[i] < 1
    g2 = yv[2] - Qval(r, p, 2)
    ok &= g2 > 0
    xa = after(r, p, yv)
    # continue side for the active players: N_i = b_i + S_i x_i = y_i
    for i in (0, 1, 3):
        bb, ss = absorb(r, p, i)
        ok &= abs(bb + ss * xa[i] - yv[i]) < mpf(10) ** -50
    # exits by the formulas of the text
    z = [odds(q) for q in p]
    ex = [5 * z[1] - 6 * z[3], -(2 + z[0]) * z[3], None, 2 * z[0] + z[1] + 5 * z[0] * z[1]]
    for i in (0, 1, 3):
        ok &= abs(ex[i] - xa[i]) < mpf(10) ** -50
    extra = ""
    if k > 0:
        pp, (L, M) = solve11_base(yv)
        extra = " L=%s M=%s L^2+44M=%s" % (nstr(L, 8), nstr(M, 8), nstr(L * L + 44 * M, 8))
        # the other root of the quadratic
        s_other = (L - sqrt(L * L + 44 * M)) / 22 if False else None
    print("%2d  s=%s t=%s u=%s  guard2=%s%s" % (k + 1, nstr(p[0], 10), nstr(p[1], 10), nstr(p[3], 10), nstr(g2, 8), extra))
print("all indifference identities and bounds at the 14 dates:", ok)
print("smallest probability at the 14 dates:", nstr(min(row["p"][i] for row in cy["rows"] for i in (0, 1, 3)), 10))

# the date of player 2
x = cy["xlast"]
p2 = cy["p2"]
pv = [mpf(0), mpf(0), p2, mpf(0)]
print("\ndate of player 2: value minus quit payoff for players 0,1,3:",
      [nstr(x[i] - Qval(r, pv, i), 10) for i in (0, 1, 3)], " (text: x0-2p, x1+2p, x3+4p):",
      nstr(x[0] - 2 * p2, 10), nstr(x[1] + 2 * p2, 10), nstr(x[3] + 4 * p2, 10))
xa = after(r, pv, x)
print("values after it:", [nstr(v, 12) for v in xa], " formula:", [nstr(v, 12) for v in cy["u"]])

# the backward sequence: guards, closed forms against direct iteration
print("\nbackward sequence, dates k=0 (latest) ...: odds (a,g), value-minus-quit of players 1 and 2")
a, g = cy["alpha"], cy["gamma"]
H, C = cy["H"], cy["C"]
mins = [mpf(10), mpf(10)]
for k in range(60):
    ao, go = tr.back(a, g)
    p = [prob(a), mpf(0), mpf(0), prob(g)]
    ybefore = [tr.u0 * go, tr.G(ao, go) * H + tr.aff(1, ao, go), tr.G(ao, go) * C + tr.aff(2, ao, go), tr.u3 * ao]
    yafter = [tr.u0 * g, tr.G(a, g) * H + tr.aff(1, a, g), tr.G(a, g) * C + tr.aff(2, a, g), tr.u3 * a]
    xa = after(r, p, ybefore)
    assert max(abs(xa[i] - yafter[i]) for i in range(4)) < mpf(10) ** -50, "closed form of the backward sequence"
    for i in (0, 3):
        assert abs(Qval(r, p, i) - ybefore[i]) < mpf(10) ** -50
    g1 = ybefore[1] - Qval(r, p, 1)
    g2 = ybefore[2] - Qval(r, p, 2)
    mins = [min(mins[0], g1), min(mins[1], g2)]
    if k < 4 or k in (23, 24):
        print("k=%2d a=%s g=%s guard1=%s guard2=%s" % (k, nstr(a, 8), nstr(g, 8), nstr(g1, 8), nstr(g2, 8)))
    a, g = ao, go
print("closed forms agree with the honest identity on 60 dates; smallest guards:", nstr(mins[0], 8), nstr(mins[1], 8))
print("value before date k tends to (0,H,C,0): difference at k=59:", nstr(abs(ybefore[1] - H), 5), nstr(abs(ybefore[2] - C), 5))

# survival
Pfull, W, cut, steps = profile(r, cy, 60, mpf(10) ** -12, mpf(1) / 5)
hs = mpf(1)
for p in Pfull:
    for k in range(4):
        hs *= 1 - p[k]
print("\nsurvival of one period (N=60, fine mesh):", nstr(hs, 12))
print("opponents' survival per period, players 0..3:", [nstr(v, 8) for v in opp_survival(Pfull)])
print("(1-p)(1-U) =", nstr((1 - p2) * (1 - cy["q"]), 8), " 1-U =", nstr(1 - cy["q"], 8), " 1-p =", nstr(1 - p2, 8))

# stretch: values at the two ends
A3 = [R(r, i, (3,)) for i in range(4)]
U = cy["q"]
print("stretch: start", [nstr(v, 10) for v in cy["u"]], " end", [nstr((cy["u"][i] - U * A3[i]) / (1 - U), 10) for i in range(4)])

# ---------------- Part 2
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cycle_mp import *
from mpmath import nstr, log, ceil, floor

mp.dps = 60


def recipe(eps):
    """the choice of Proposition (explicit constants): eta = eps/2, c = 1/5, N smallest with (23/10)(7/10)^N <= eps/2"""
    eta = eps / 2
    N = 1
    while mpf(23) / 10 * (mpf(7) / 10) ** N > eps / 2:
        N += 1
    return eta, mpf(1) / 5, N


def run(r, cy, eps, label):
    eta, c, N = recipe(eps)
    P, W, cut, steps = profile(r, cy, N, eta, c)
    n = len(P)
    assert n == N + 15 + steps
    # reference identities: (a) continue identity with the next reference value, (b) quit payoff <= value + eta_t
    mism = [W[0][i] - cut[i] for i in range(4)]
    worst_a, worst_b = mpf(0), mpf(-10)
    for t in range(n):
        nxt = W[t + 1] if t + 1 < n else cut
        for i in range(4):
            bb, ss = absorb(r, P[t], i)
            worst_a = max(worst_a, abs(bb + ss * nxt[i] - W[t][i]))
            sur = Qval(r, P[t], i) - W[t][i]
            if P[t][i] > 0:
                assert abs(sur) < mpf(10) ** -45, (t, i, sur)
            worst_b = max(worst_b, sur)
    q = max(opp_survival(P))
    mu = max(abs(v) for v in mism)
    (reg, tw, iw), first = regrets(r, P)
    bound = eta + 2 * mu / (1 - q)
    perbound = 23 + 9 * log(1 / eps)
    print("%s eps=%s N=%d mesh=%d period=%d (23+9log=%s) | identity (a) residual %s, largest quit surplus %s (eta=%s)"
          % (label, nstr(eps, 3), N, steps, n, nstr(perbound, 6), nstr(worst_a, 3), nstr(worst_b, 6), nstr(eta, 3)))
    print("     mismatch mu_N=%s (0.41*0.7^N=%s) q=%s | regret all dates %s (date %d, player %d), date 1 %s | bound %s | <= eps: %s, period ok: %s"
          % (nstr(mu, 6), nstr(mpf("0.41") * mpf("0.7") ** N, 6), nstr(q, 6), nstr(reg, 8), tw, iw, nstr(first, 8), nstr(bound, 8),
             reg <= bound <= eps, n <= perbound))
    assert worst_a < mpf(10) ** -45 and worst_b <= eta * (1 + mpf(10) ** -40) and reg <= bound <= eps and n <= perbound
    assert mu <= mpf("0.41") * mpf("0.7") ** N and q <= mpf("0.64")
    return n, reg


r = base_table()
b, d = solve_cycle(r, base_branch=True)
cy = cycle(r, b, d, base_branch=True)
for e in ["0.5", "0.1", "0.01", "0.001", "1e-6", "1e-9", "1e-12"]:
    run(r, cy, mpf(e), "base")

# the same with c at the limit min{1,(1-U)/3} and with a few values of N and eta: bound eta + 2 mu/(1-q)
print()
for N, eta in [(1, mpf("1e-3")), (5, mpf("1e-9")), (12, mpf("1e-9")), (30, mpf("1e-6"))]:
    c = (1 - cy["q"]) / 3
    P, W, cut, steps = profile(r, cy, N, eta, c)
    q = max(opp_survival(P))
    mu = max(abs(W[0][i] - cut[i]) for i in range(4))
    (reg, tw, iw), first = regrets(r, P)
    print("N=%d eta=%s c=(1-U)/3: period %d regret %s (date %d player %d) bound %s ok %s"
          % (N, nstr(eta, 3), len(P), nstr(reg, 8), tw, iw, nstr(eta + 2 * mu / (1 - q), 8), reg <= eta + 2 * mu / (1 - q)))
    assert reg <= eta + 2 * mu / (1 - q)

# perturbed tables: all 56 free entries moved at random
print()
random.seed(9668)
base_guess = [row["p"] for row in cy["rows"]]
for rad in ["1e-9", "1e-6", "1e-4"]:
    for trial in range(2):
        rp = [None]
        for m in range(1, 16):
            row = []
            for i in range(4):
                v = r[m][i]
                if m != 1 << i:
                    v = v + mpf(rad) * mpf(random.uniform(-1, 1))
                row.append(v)
            rp.append(row)
        bb, dd = solve_cycle(rp, start=(b, d), guess=base_guess)
        cyp = cycle(rp, bb, dd, guess=base_guess)
        assert max(abs(v) for v in cyp["F"]) < mpf(10) ** -40
        g2 = min(row["y"][2] - Qval(rp, row["p"], 2) for row in cyp["rows"])
        print("radius %s trial %d: H=%s C=%s p=%s U=%s smallest guard of player 2 at the 14 dates %s"
              % (rad, trial, nstr(cyp["H"], 12), nstr(cyp["C"], 12), nstr(cyp["p2"], 10), nstr(cyp["q"], 10), nstr(g2, 6)))
        for e in ["0.01", "1e-6"]:
            run(rp, cyp, mpf(e), "   perturbed")
print("ALL OK")
