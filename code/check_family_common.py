# check_family_common.py -- module used by the check_family programs (Appendix D, nine-coordinate family).
# Players 0,1,2,3 with odds a,b,c,d in player order (notation of Appendix A).
# Table r^{tau,e}: r_1({0,1}) = -1 + tau, r_i({0,1,2}) = base + e_i, r_i(J) = base + f_i.
import json
from fractions import Fraction as Fr
import sympy as sp

a, b, c, d = sp.symbols('a b c d', nonnegative=True)
Z = (a, b, c, d)
tau = sp.Symbol('tau', real=True)
E = sp.symbols('e0 e1 e2 e3', real=True)   # entries at {0,1,2}
F = sp.symbols('f0 f1 f2 f3', real=True)   # entries at {0,1,2,3}

BASE = {
 1: (0, -1, 3, -1), 2: (-2, 0, 3, 1), 3: (3, -1, 4, -2), 4: (3, -3, 0, 3),
 5: (2, 1, -2, -1), 6: (2, -2, -1, 0), 7: (2, 3, -3, 2), 8: (2, 4, -3, 0),
 9: (-4, -3, 3, 1), 10: (3, 2, 4, 2), 11: (3, -4, -4, 3), 12: (0, 1, 3, -4),
 13: (-3, 2, -3, -3), 14: (3, 3, 1, -4), 15: (-2, -4, -2, 0)}


def check_fixture(path):
    doc = json.load(open(path))
    tab = doc['normalized_absorbing_payoffs']
    for m in range(1, 16):
        assert tuple(tab[m - 1]) == BASE[m], m
    return True


def table(tau_=tau, e_=E, f_=F):
    T = {m: [sp.Integer(x) for x in BASE[m]] for m in BASE}
    T[3][1] = T[3][1] + tau_
    for i in range(4):
        T[7][i] = T[7][i] + e_[i]
        T[15][i] = T[15][i] + f_[i]
    return {m: tuple(T[m]) for m in T}


def base_table():
    return table(0, (0, 0, 0, 0), (0, 0, 0, 0))


def zmon(m, z=Z):
    r = sp.Integer(1)
    for j in range(4):
        if (m >> j) & 1:
            r = r * z[j]
    return r


def submasks(mask):
    s = mask
    out = []
    while s:
        out.append(s)
        s = (s - 1) & mask
    return out


def Bp(T, i, supp, z=Z):
    return sp.expand(sum(T[m][i] * zmon(m, z) for m in submasks(supp)))


def Ap(T, i, supp, z=Z):
    oth = supp & ~(1 << i)
    return sp.expand(sum(T[m | (1 << i)][i] * zmon(m, z) for m in submasks(oth)))


def Cp(T, i, supp, z=Z):
    oth = supp & ~(1 << i)
    return sp.expand(sum(T[m][i] * zmon(m, z) for m in submasks(oth)))


def Hp(T, i, supp, z=Z):
    return sp.expand(Ap(T, i, supp, z) - Cp(T, i, supp, z))


def Dm(i, supp, z=Z):
    r = sp.Integer(1)
    for j in range(4):
        if j != i and (supp >> j) & 1:
            r = r * (1 + z[j])
    return r


def Dall(supp, z=Z):
    r = sp.Integer(1)
    for j in range(4):
        if (supp >> j) & 1:
            r = r * (1 + z[j])
    return r


def mask(*players):
    m = 0
    for p in players:
        m |= 1 << p
    return m


def lin(w, V):
    return sp.expand(sum(wi * vi for wi, vi in zip(w, V)))


def Hvec(T, supp):
    return [Hp(T, i, supp) for i in range(4)]


def Avec(T, supp):
    return [Ap(T, i, supp) for i in range(4)]


def Bvec(T, supp):
    return [Bp(T, i, supp) for i in range(4)]


OK = [0]
BAD = [0]


def chk(name, cond):
    if cond:
        OK[0] += 1
    else:
        BAD[0] += 1
        print('FAIL', name)


def iszero(name, expr):
    chk(name, sp.simplify(sp.expand(expr)) == 0)


def summary(tag):
    print('%s: %d ok, %d failed' % (tag, OK[0], BAD[0]))
