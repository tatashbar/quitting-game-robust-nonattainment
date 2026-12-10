# check_family_successors.py -- numerical chains of Lemma D.9, the final constants of Section D.5,
# identities and constants of Sections D.7 (successors of {0,1,3}) and D.8 (the form F).  Exact arithmetic,
# followed by random controls in floating point (controls, not proofs).
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from check_family_common import *

T = table(); T0 = base_table()
e0, e1, e2, e3 = E; f0, f1, f2, f3 = F
R = sp.Rational
dl, rho, om = R(1, 100), R(1, 1000), R(1, 200)

# ---------------- Lemma D.9: the chain of constants
E2a = rho*2*R(10, 3)                      # E2 <= a/150
chk('E2', E2a == R(1, 150))
e1ac = rho*R(2, 3)*R(10, 3)               # rho*a*c*(1+d) <= a/450
chk('e1ac', e1ac == R(1, 450))
chk('(1-a)(1+5a) <= 9/5', sp.Poly(R(9, 5) - (1 - a)*(1 + 5*a), a).discriminant() <= 0)
ca = dl + e1ac + om*(2 + R(5, 4)*E2a)     # coefficient of a in E1 (before d)
cd = om*R(27, 10)                         # coefficient of d
k = cd*R(2, 3)                            # E1 <= ca*a + k*(2.6 c + T + E1)
ea, ec, eT = ca/(1 - k), k*R(13, 5)/(1 - k), k/(1 - k)
print('E1+ <= %s a + %s c + %s T' % (sp.N(ea, 5), sp.N(ec, 5), sp.N(eT, 5)))
chk('E1 consts', ea <= R(9, 400) and ec <= R(1, 40) and eT <= R(1, 100))
ea, ec, eT = R(9, 400), R(1, 40), R(1, 100)
# case c >= a/6
ra, rc, rT = R(36, 5)*ea + 5*E2a, R(36, 5)*ec, R(36, 5)*eT
chk('case1', 6*ra + rc < 4 and rT < R(7, 32))
print('case 1: rhs <= %s c + %s T  (lhs >= 4c + 7/32 T)' % (sp.N(6*ra + rc, 5), sp.N(rT, 5)))
# case c < a/6
x0 = ea + ec/6                            # E1 <= x0 a + eT T
tcoef = 2 + R(10, 3)*E2a                  # T <= tcoef*a + 3.6 E1
E1b = (x0 + eT*tcoef)/(1 - eT*R(18, 5))
fin = R(42, 5)*E1b + 6*E2a
print('case 2: E1 <= %s a, a < %s a' % (sp.N(E1b, 5), sp.N(fin, 5)))
chk('case2', fin < 1)
# minors with the entries
chk('minor1', (R(2) - R(9, 28)) - 2*rho*R(1, 4) > 0)
chk('minor2', 1 - 2*rho*(R(4, 5) + R(1, 2)) > 0)
chk('J>0', 7 - 4*rho > 0)

# ---------------- full support: Lambda0 bound and final constants of the amplification
Lam_ab = 55 - 81*R(4, 6) - 14*R(5, 6)
chk('Lam ab', Lam_ab == -R(32, 3))
chk('Lam a2,b2', 81*R(5, 6) == R(135, 2) and 14*R(4, 6) == R(28, 3))
chk('full support <0', 80 - R(21, 2)*dl*20 - 156*rho > 0 and R(32, 3) - R(100, 3)*rho > 0)
# J amplification
dc = R(2, 3)*2*rho*R(16, 102)             # c' - c_*
P1b = -20 - R(108, 120) + R(1593, 5)*dc
print('P1 <=', sp.N(P1b, 6))
chk('P1 <= -20.8', P1b <= -R(104, 5))
eterm_c = 59*rho*R(8, 5); eterm_d = 59*rho*R(8, 5)*R(2, 3)
lam = R(21, 2)*dl
B3b, B3c, B3d = 1, 3 + (2 + rho)*R(8, 5), R(4, 5) + 4 + R(24, 5) + rho*R(8, 5)*R(2, 3)
bcoef = -R(11, 15)
pos = (16, bcoef + lam*B3b, -R(33, 5) + eterm_c + lam*B3c, -R(104, 5) + eterm_d + lam*B3d)
neg = (16, bcoef + 21*dl*R(4, 5), -R(33, 5) + eterm_c, -R(104, 5) + eterm_d)
print('tau>0: P <=', [sp.N(v, 5) for v in pos], ' tau<0:', [sp.N(v, 5) for v in neg])
for nm, v in (('pos', pos), ('neg', neg)):
    chk('J ' + nm, v[1] < 0 and v[2] < 0 and v[0] + R(5, 6)*v[3] < 0)
# {2,3}, {0,2,3}, {1,2,3}
chk('{2,3}', -21 + 3*lam < -20 and -60 + 49*R(1, 42) < -58)
d023 = -60 + 20*R(4, 9) + 49*R(19, 142) + 72*R(4, 9)*R(19, 142) + lam*R(4, 9)
c023 = -21 + 18*R(4, 9) + 3*lam
print('{0,2,3}: d coefficient', sp.N(d023, 5), 'c coefficient', sp.N(c023, 5))
chk('{0,2,3}', d023 < -40 and c023 < -12 and 16 - 40*R(5, 6) < 0)
b123 = -49 + 46*R(13, 90) + lam
d123 = -60 + 49*R(13, 90) + 18*2*R(13, 90) + lam*4
chk('{1,2,3}', b123 < -42 and d123 < -47 and -21 + 3*lam < -20)
# receivers
chk('rec {0,3}', 4 - 21*dl - lam > 0)
chk('rec {0,1,3}', 4 - 21*dl - lam > 0 and R(957, 40) - 2*lam > 0 and 34 - 21*dl - lam > 0 and 69 - 2*lam > 0)

# ---------------- Section D.7
s, w, v = sp.symbols('s w v', nonnegative=True)   # p0, p2, p3 at {0,2,3}
def prob_of(m, probs):
    r = sp.Integer(1)
    for j, pj in probs.items():
        r *= pj if (m >> j) & 1 else (1 - pj)
    return r
def Qi(Tt, i, probs):
    oth = {j: pj for j, pj in probs.items() if j != i}
    omk = sum(1 << j for j in oth)
    return sp.expand(sum(Tt[m | (1 << i)][i]*prob_of(m, oth) for m in submasks(omk)))
pr = {0: s, 2: w, 3: v}
Q0 = Qi(T, 0, pr); Q1 = Qi(T, 1, pr); Q2 = Qi(T, 2, pr); Q3 = Qi(T, 3, pr)
iszero('Q0 {0,2,3}', Q0 - (2*w - 4*v - w*v)); iszero('Q2 {0,2,3}', Q2 - (-2*s + 3*v - 4*s*v))
iszero('Q3 {0,2,3}', Q3 - (s - 4*w))
Q1b = Qi(T0, 1, pr)
iszero('Q1 {0,2,3}', Q1 - (Q1b + tau*s*(1 - w)*(1 - v) + e1*s*w*(1 - v) + f1*s*w*v))
Gam = sp.expand(Q0 - 3*Q1b)
iszero('Gamma', Gam - (3*s + 8*w - 18*s*w + v*(-10 + 15*s - 10*w + 21*s*w)))
v0 = 5*s/(6 - 7*s)
iszero('Gamma(s,0,v0)', sp.together(Gam.subs({w: 0, v: v0}) - s*(54*s - 32)/(6 - 7*s)))
iszero('Gamma(s,s/4,v0)', sp.together(Gam.subs({w: s/4, v: v0}) - s*(-20 + s/2 + R(231, 4)*s**2)/(6 - 7*s)))
chk('gate numbers', 54*R(1, 2) - 32 == -5 and (-20 + R(1, 4) + R(231, 16)) < -5
    and -10 + R(15, 2) <= -R(12, 5) and -10 + R(25, 4) + R(21, 16) <= -R(12, 5))
chk('gate family', R(5, 6) - 3*dl - 3*rho*R(1, 8) > R(4, 5))
iszero('H2 {0,2,3} in probs', sp.together(Hp(T, 2, 13).subs({a: s/(1 - s), d: v/(1 - v)})*(1 - s)*(1 - v) - (v*(6 - 7*s) - 5*s)))
# {1,2,3}
t, w_, u = sp.symbols('t w_ u', nonnegative=True)
pr1 = {1: t, 2: w_, 3: u}
iszero('Q1 {1,2,3}', Qi(T, 1, pr1) - (-2*w_ + 2*u + 3*w_*u)); iszero('Q3 {1,2,3}', Qi(T, 3, pr1) - (2*t - 4*w_ - 2*t*w_))
iszero('gate12', sp.together(4*b/(3 + 2*b) - b/(1 + b) - b*(1 + 2*b)/((3 + 2*b)*(1 + b))))
# {0,1,3}: X0 - 3 X1
iszero('X0-3X1 {0,1,3}', Hp(T, 0, 11) - 3*Hp(T, 1, 11) - (5*b + 3*a*d - 3*tau*a))
iszero('H0-3H1 {1,2,3}', Hp(T, 0, 14) - 3*Hp(T, 1, 14) - (5*b - 4*c - 9*c*d - 5*b*c*d + b*c*(e0 + f0*d)))
# neg13 quadratics
iszero('q1', sp.together(R(4, 5) - 3*s + 6*s/(4 - 3*s) - (9*s**2 - R(42, 5)*s + R(16, 5))/(4 - 3*s)))
iszero('q2', sp.together(R(4, 3) - R(13, 3)*s + 6*s/(4 - 3*s) - (39*s**2 - 46*s + 16)/(3*(4 - 3*s))))
m1 = (9*s**2 - R(42, 5)*s + R(16, 5)).subs(s, R(7, 15)); m2 = (39*s**2 - 46*s + 16).subs(s, R(23, 39))
print('minima of the quadratics:', m1, m2)
chk('neg13', m1/4 - dl*R(3, 5) > 0 and m2/12 - dl*R(3, 5) - rho > 0)
# no02
x = sp.expand(Q2 + Q0 + 2*s*v + R(5, 2)*Q3)
iszero('no02', x - (s/2 - v - 2*s*v - 8*w - w*v))
# no12: -3 B0 + 21 H1 + 10 H2 + (25 - lam) H3 at {1,2,3}
lamS = sp.Symbol('lam', nonnegative=True)
pol = sp.expand(-3*Bp(T, 0, 14) + 21*Hp(T, 1, 14) + 10*Hp(T, 2, 14) + (25 - lamS)*Hp(T, 3, 14))
iszero('no12 poly', pol - (-9*b + 12*d - 39*b*d + c*(-163 + 42*d - 106*b - 9*b*d) - lamS*(b - 7*c - 4*b*c)))
kap = 1 + R(1, 50)
rhob = kap/(1 - (kap - 1)*2)
print('d/b <=', sp.N(rhob, 6), ' b <=', sp.N((12*rhob - 9)/26, 5), ' c/b <=', sp.N((12*rhob - 9)/161, 5))
chk('no12 consts', rhob <= R(107, 100) and (12*R(107, 100) - 9)/26 < R(3, 20) and (12*R(107, 100) - 9)/161 < R(1, 40)
    and -163 + lam*15 < -161 and 42*R(107, 100) - 106 < 0)
chk('no12 E1', 2 + R(5, 3)*dl <= 2*kap)
chk('no12 step4', (1 + dl) - R(4, 3)*(1 - R(1, 40)*R(3, 20)) < -R(1, 4) and 5 - R(1, 40)*(4 + 9*R(321, 2000) + 5*R(3, 20)*R(321, 2000) + 2*rho) > R(24, 5)
    and R(107, 100)*R(3, 20) == R(321, 2000))
# run constants
chk('W0a1', R(5, 2)*R(5, 3) == R(25, 6) and R(1, 2)*(1 + R(3, 4)/R(5, 2))*3 <= R(25, 6))

# ---------------- Section D.8: F
Fv = lambda V: (3*V[0] - 4*V[1] + 5*V[3])/4
H = Hvec(T, 11); A = Avec(T, 11)
Q = [A[0]/((1 + b)*(1 + d)), A[1]/((1 + a)*(1 + d)), None, A[3]/((1 + a)*(1 + b))]
u0, u1, u3 = a/(1 + a), b/(1 + b), d/(1 + d)
Delta0 = a + 9*a*u0 + b + 19*b*u1 + 10*d*(1 - d)/(1 + d) - 12*u1*u3 - 20*u0*u3 + 4*a*d + 25*a*b
iszero('F gain', sp.simplify(4*(Fv(H) - Fv(Q)) - (Delta0 - 4*tau*a*(1 - 1/((1 + a)*(1 + d))))))
iszero('Q3 cap', sp.together(R(3, 2) - a/(1 + a) - 2*(3 - 2*a)/(4 + 3*a) - (9*a + 11*a**2)/(2*(1 + a)*(4 + 3*a))))
Sg = lambda q, n: sum(q**j for j in range(n))
CN = lambda n: -12*Sg(R(1, 2), n) + 32*Sg(R(2, 3), n) - 32*Sg(R(1, 3), n)
chk('C1,C2,C3', CN(1) == -12 and CN(2) == -R(22, 3) and CN(3) == R(1, 3))
chk('increments', all(-12*R(1, 2)**k + 32*R(2, 3)**k - 32*R(1, 3)**k > 0 for k in range(3, 60)))
chk('N=1', 12/(1 + R(2, 3)) - 2 - R(20, 3)*R(3, 4) == R(1, 5))
chk('N=2', 10 - 6 - R(5, 2) == R(3, 2) and R(80, 3) - 18 - R(22, 3)*R(3, 4) == R(19, 6))
chk('N>=3', 10 - 8 - R(5, 4) == R(3, 4) and 16*R(19, 9) - 18 == R(142, 9))
chk('run total', R(3, 4) - R(25, 3)*dl >= R(2, 3))
chk('F {0,1,3}', R(1, 10) - 4*dl == R(3, 50) and R(1, 5) - 4*dl >= R(3, 50))
summary('check_family_successors, exact part')

# ---------------- random controls (floating point)
rng = random.Random(9668)
def fl(expr, sub):
    return float(expr.subs(sub))
# (1) F gain on the admissible set with d >= 1/20: 4[F(X)-F(Y)] >= 0.06 sigma (uses the cover; control only)
gainf = sp.lambdify((a, b, d, tau), 4*(Fv(H) - Fv(Q)), 'math')
worst = 1e9; n = 0
for it in range(400000):
    av, bv, dv = rng.random()*1.5, rng.random()*3, rng.random()*2
    tv = rng.choice([-0.01, 0.01, rng.uniform(-0.01, 0.01)])
    if not (-4 <= 5*bv - 6*dv <= 3 and (2 + av)*dv - tv*av <= 4 and 2*av + bv + 5*av*bv <= 3):
        continue
    n += 1
    worst = min(worst, gainf(av, bv, dv, tv)/(av + bv + dv))
print('control F gain: %d admissible samples, smallest gain/sigma %.4f (claimed >= 0.06)' % (n, worst))
# (2) full support: L(X) < 0 and P < 0 on the set of Lemma D.8(d)
Wn = lambda lamv: (3, 21, 10, 25 - lamv)
syms = (a, b, c, d, tau) + E + F
LXf = sp.lambdify(syms + (lamS,), lin((3, 21, 10, 25 - lamS), Hvec(T, 15)), 'math')
PJf = sp.lambdify(syms + (lamS,), -lin((3, 21, 10, 25 - lamS), Bvec(T, 15)), 'math')
H2f = sp.lambdify(syms, Hp(T, 2, 15), 'math'); H3f = sp.lambdify(syms, Hp(T, 3, 15), 'math')
H0f = sp.lambdify(syms, Hp(T, 0, 15), 'math'); H1f = sp.lambdify(syms, Hp(T, 1, 15), 'math')
mx1 = mx2 = -1e9; n = 0
for it in range(600000):
    av, bv, cv, dv = rng.random()*0.8, rng.random()*2, rng.random()*0.67, rng.random()*2.34
    if rng.random() < 0.5:
        sc = 10**rng.uniform(-4, 0)
        av, bv, cv, dv = av*sc, bv*sc, cv*sc, dv*sc
    tv = rng.choice([-0.01, 0.01, rng.uniform(-0.01, 0.01)])
    ev = [rng.choice([-0.001, 0.001]) for _ in range(8)]
    args = (av, bv, cv, dv, tv) + tuple(ev)
    if not (H2f(*args) > 0 and H3f(*args) > -1/6 and H0f(*args) >= -4 and H1f(*args) >= -4.001):
        continue
    n += 1
    lamv = 10.5*max(tv, 0)
    sg = av + bv + cv + dv
    mx1 = max(mx1, LXf(*args, lamv)/sg); mx2 = max(mx2, PJf(*args, lamv)/sg)
print('control full support: %d samples, max L(X)/sigma %.4f, max P/sigma %.4f (both must be < 0)' % (n, mx1, mx2))
