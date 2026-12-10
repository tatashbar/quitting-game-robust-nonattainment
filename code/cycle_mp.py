# Module: construction of the closing cycle of Section 5 from the payoff table alone (generic one-date
# identities), in multiprecision arithmetic (mpmath), for the base table and for perturbed tables; the
# periodic profiles and their regret. Used by cycle_profiles_mp.py.  Usage as a module: from cycle_mp import *
import json, os, sys
from mpmath import mp, mpf, sqrt, findroot, matrix, log, ceil

mp.dps = 70
HERE = os.path.dirname(os.path.abspath(__file__))
JS = os.path.join(HERE, "payoffs_201_9668.json")


def base_table():
    j = json.load(open(JS, encoding="utf-8"))
    r = [None] + [[mpf(x) for x in row] for row in j["normalized_absorbing_payoffs"]]
    return r


def mask(S):
    return sum(1 << i for i in S)


def R(r, i, S):
    return r[mask(S)][i]


def Qval(r, p, i):
    """payoff of player i from quitting at a date with quit probabilities p (own solo = 0)"""
    others = [k for k in range(4) if k != i]
    tot = mpf(0)
    for bits in range(8):
        w = mpf(1)
        m = 1 << i
        for n, k in enumerate(others):
            if bits >> n & 1:
                w *= p[k]
                m |= 1 << k
            else:
                w *= 1 - p[k]
        tot += w * r[m][i]
    return tot


def absorb(r, p, i):
    """(b, S): expected reward of i from the opponents' quitting when i continues, and the opponents' survival"""
    others = [k for k in range(4) if k != i]
    b = mpf(0)
    S = mpf(1)
    for k in others:
        S *= 1 - p[k]
    for bits in range(1, 8):
        w = mpf(1)
        m = 0
        for n, k in enumerate(others):
            if bits >> n & 1:
                w *= p[k]
                m |= 1 << k
            else:
                w *= 1 - p[k]
        b += w * r[m][i]
    return b, S


def after(r, p, y):
    """values after a date (if nobody quits) from the values y before it: honest identity for every player"""
    surv = mpf(1)
    for k in range(4):
        surv *= 1 - p[k]
    x = []
    for i in range(4):
        tot = mpf(0)
        for m in range(1, 16):
            w = mpf(1)
            for k in range(4):
                w *= p[k] if m >> k & 1 else 1 - p[k]
            tot += w * r[m][i]
        x.append((y[i] - tot) / surv)
    return x


def odds(p):
    return p / (1 - p)


def prob(z):
    return z / (1 + z)


class Train:
    """closed forms of the backward sequence of dates with support {0,3}, for a general table"""

    def __init__(self, r):
        self.r = r
        self.u3 = R(r, 3, (0, 3)) - R(r, 3, (0,))
        self.u0 = R(r, 0, (0, 3)) - R(r, 0, (3,))
        self.rho = R(r, 3, (0, 3)) / self.u3      # ratio for the odds of player 0
        self.sig = R(r, 0, (0, 3)) / self.u0      # ratio for the odds of player 3
        self.co = {}
        for j in (1, 2):
            l = -R(r, j, (0,)) / (1 - self.rho)
            m = -R(r, j, (3,)) / (1 - self.sig)
            n = (self.rho * l + self.sig * m - R(r, j, (0, 3))) / (1 - self.rho * self.sig)
            self.co[j] = (l, m, n)

    def G(self, a, g):
        return (1 + a / (1 - self.rho)) * (1 + g / (1 - self.sig))

    def aff(self, j, a, g):
        l, m, n = self.co[j]
        return l * a + m * g + n * a * g

    def back(self, a, g):
        return self.rho * a / (1 + a), self.sig * g / (1 + g)


def solve11(r, x, p0):
    """probabilities (s,t,u) of players 0,1,3 at a date with support {0,1,3} whose values before the date are x"""
    def f(s, t, u):
        p = [s, t, mpf(0), u]
        return [Qval(r, p, 0) - x[0], Qval(r, p, 1) - x[1], Qval(r, p, 3) - x[3]]
    sol = findroot(f, (p0[0], p0[1], p0[3]), tol=mpf(10) ** (-(mp.dps - 8)), maxsteps=60)
    return [sol[0], sol[1], mpf(0), sol[2]]


def solve11_base(x):
    """the branch of Appendix B, base table only"""
    x0, x1, x3 = x[0], x[1], x[3]
    L = 14 + 11 * x3 + 4 * x1 - 10 * x0
    M = 8 * x1 - 4 * x1 * x3 - 6 * x3 + 4 * x0
    s = -2 * M / (L + sqrt(L * L + 44 * M))
    t = (x3 - s) / 2
    u = (3 * t - x0) / (4 * (1 - t))
    return [s, t, mpf(0), u], (L, M)


A_FIXED = mpf("0.0019830864450165807")
CENTRES = (mpf("0.00322337295643428846997647576943424720928127537188910139"),
           mpf("0.00305540586879786015527995453169184234722817669576676080"))


def cycle(r, b, d, a=A_FIXED, base_branch=False, guess=None):
    """one pass of the construction; returns a dict with everything"""
    tr = Train(r)
    out = {}
    p = [prob(a), prob(b), mpf(0), prob(d)]
    y = [Qval(r, p, 0), Qval(r, p, 1), None, Qval(r, p, 3)]
    alpha = y[3] / tr.u3
    gamma = y[0] / tr.u0
    G0 = tr.G(alpha, gamma)
    H = (y[1] - tr.aff(1, alpha, gamma)) / G0
    # coordinate 2 is affine in C: value = base + scale*C
    base, scale = tr.aff(2, alpha, gamma), G0
    rows = []
    for k in range(14):
        rows.append(dict(p=p[:], y=[y[0], y[1], (base, scale), y[3]]))
        # honest identity for all coordinates; coordinate 2 with y2 = base + scale*C
        xa = after(r, p, [y[0], y[1], base, y[3]])
        surv = (1 - p[0]) * (1 - p[1]) * (1 - p[3])
        base, scale = xa[2], scale / surv
        x = [xa[0], xa[1], None, xa[3]]
        if k < 13:
            if base_branch:
                p, _ = solve11_base(x)
            else:
                p = solve11(r, x, guess[k + 1] if guess else p)
            y = x
    C = -base / scale
    for row in rows:
        bb, ss = row["y"][2]
        row["y"][2] = bb + ss * C
    x[2] = mpf(0)
    p2 = x[3] / R(r, 3, (2,))
    u0 = (x[0] - p2 * R(r, 0, (2,))) / (1 - p2)
    u1 = (x[1] - p2 * R(r, 1, (2,))) / (1 - p2)
    q = u0 / R(r, 0, (3,))
    Hout = (u1 - q * R(r, 1, (3,))) / (1 - q)
    Cout = -q * R(r, 2, (3,)) / (1 - q)
    out.update(tr=tr, alpha=alpha, gamma=gamma, H=H, C=C, rows=rows, xlast=x, p2=p2, u=[u0, u1, mpf(0), mpf(0)],
               q=q, Hout=Hout, Cout=Cout, F=(Hout - H, Cout - C))
    return out


def solve_cycle(r, start=CENTRES, base_branch=False, guess=None):
    def f(b, d):
        return cycle(r, b, d, base_branch=base_branch, guess=guess)["F"]
    sol = findroot(f, start, tol=mpf(10) ** (-(mp.dps - 12)), maxsteps=40)
    return sol[0], sol[1]


def profile(r, cy, N, eta, c):
    """the periodic profile: the N latest dates of the backward sequence, the 14 dates, the date of player 2,
    and the mesh on the stretch of player 3. Returns (list of quit probability vectors, list of reference
    values before each date, the value at the cut)."""
    tr = cy["tr"]
    # odds of the backward sequence, k = 0 latest
    od = [(cy["alpha"], cy["gamma"])]
    for k in range(N):
        od.append(tr.back(*od[-1]))
    H, C = cy["H"], cy["C"]
    P, W = [], []
    for k in range(N - 1, -1, -1):
        a, g = od[k]
        P.append([prob(a), mpf(0), mpf(0), prob(g)])
        # value before this date = value after the next older date (odds od[k+1])
        ao, go = od[k + 1]
        W.append([tr.u0 * go, tr.G(ao, go) * H + tr.aff(1, ao, go), tr.G(ao, go) * C + tr.aff(2, ao, go), tr.u3 * ao])
    for row in cy["rows"]:
        P.append(row["p"][:])
        W.append(row["y"][:])
    P.append([mpf(0), mpf(0), cy["p2"], mpf(0)])
    W.append(cy["xlast"][:])
    U = cy["q"]
    A3 = [R(r, i, (3,)) for i in range(4)]
    xs = [mpf(0)]
    while xs[-1] < U:
        xs.append(min(U, (1 + c) * xs[-1] + c * eta))
    for k in range(len(xs) - 1):
        x, yv = xs[k], xs[k + 1]
        P.append([mpf(0), mpf(0), mpf(0), (yv - x) / (1 - x)])
        W.append([(cy["u"][i] - x * A3[i]) / (1 - x) for i in range(4)])
    cut = [mpf(0), H, C, mpf(0)]
    return P, W, cut, len(xs) - 1


def regrets(r, P):
    """largest regret over all dates and players of the periodic profile P (never-payoff has weight zero),
    by the direct recursion; also the regret at date 1. Multiprecision, no rounding of the profile."""
    n = len(P)
    worst = (mpf(0), None, None)
    first = mpf(0)
    for i in range(4):
        b, S, Q = [], [], []
        for p in P:
            bb, ss = absorb(r, p, i)
            b.append(bb)
            S.append(ss)
            Q.append(Qval(r, p, i))
        # honest value at date 1
        tot, reach = mpf(0), mpf(1)
        for t in range(n):
            tot += reach * (P[t][i] * Q[t] + (1 - P[t][i]) * b[t])
            reach *= (1 - P[t][i]) * S[t]
        Y1 = tot / (1 - reach)
        # never quitting, from date 1
        tot, reach = mpf(0), mpf(1)
        for t in range(n):
            tot += reach * b[t]
            reach *= S[t]
        E = tot / (1 - reach)
        # best plan from date 1: never, or stop in the first period
        best = E
        tot, reach = mpf(0), mpf(1)
        for t in range(n):
            best = max(best, tot + reach * Q[t])
            tot += reach * b[t]
            reach *= S[t]
        first = max(first, best - Y1)
        Z, Y = best, Y1
        for t in range(n - 1, -1, -1):
            Z = max(Q[t], b[t] + S[t] * Z)
            Y = P[t][i] * Q[t] + (1 - P[t][i]) * (b[t] + S[t] * Y)
            if Z - Y > worst[0]:
                worst = (Z - Y, t, i)
        assert abs(Z - best) < mpf(10) ** (-40) and abs(Y - Y1) < mpf(10) ** (-40)
    return worst, first


def opp_survival(P):
    """for each player the probability that no opponent quits during one period"""
    out = []
    for i in range(4):
        s = mpf(1)
        for p in P:
            for k in range(4):
                if k != i:
                    s *= 1 - p[k]
        out.append(s)
    return out
