# check_family_activity.py -- identities and constants for the cone step on the family (Section D.4), exact arithmetic,
# and a random search for solutions of the two systems of Lemma D.9 (control, not a proof).
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from check_family_common import *

T = table(); T0 = base_table()
e0, e1, e2, e3 = E; f0, f1, f2, f3 = F
R = sp.Rational
s01, s03, s013, s0, s1 = mask(0, 1), mask(0, 3), mask(0, 1, 3), mask(0), mask(1)

# --- support {0}, {0,1}: values
iszero('A1 at {0}', Ap(T, 1, s0) - (-(1 - tau)*a))
iszero('A3 at {0}', Ap(T, 3, s0) - a)
iszero('B2 at {0}', Bp(T, 2, s0) - 3*a)
iszero('H1 at {0}', Hp(T, 1, s0) - tau*a)
iszero('H3 at {0}', Hp(T, 3, s0) - 2*a)
iszero('A0 at {0,1}', Ap(T, 0, s01) - 3*b)
iszero('A1 at {0,1}', Ap(T, 1, s01) - (-(1 - tau)*a))
iszero('H1 at {0,1}', Hp(T, 1, s01) - tau*a)
iszero('H0 at {0,1}', Hp(T, 0, s01) - 5*b)
iszero('H3 at {0,1}', Hp(T, 3, s01) - (2*a + b + 5*a*b))
iszero('A3 at {0,1}', Ap(T, 3, s01) - (a + 2*b + 3*a*b))
iszero('B2 at {0,1}', Bp(T, 2, s01) - (3*a + 3*b + 4*a*b))
# Y2 + (3/2) Y1 at {0,1}: D(Y2 + 3/2 Y1) >= B2 + (3/2)(1+b) A1
iszero('{0,1} comb', Bp(T, 2, s01) + R(3, 2)*(1 + b)*Ap(T, 1, s01) - (R(3, 2)*(1 + tau)*a*(1 + b) + 3*b + a*b))

# --- support {0,3}
iszero('A1 {0,3}', Ap(T, 1, s03) - (-(1 - tau)*a + 2*d - 4*a*d))
iszero('B2+3/2A1 {0,3}', Bp(T, 2, s03) + R(3, 2)*Ap(T, 1, s03) - a*(R(3, 2) - 3*d + R(3, 2)*tau))
iszero('4A3(..)+3A1 {0,3}', 4*a*(1 + d) + 3*Ap(T, 1, s03) - (a*(1 + 3*tau - 8*d) + 6*d))
iszero('H0 {0,3}', Hp(T, 0, s03) + 6*d); iszero('H3 {0,3}', Hp(T, 3, s03) - 2*a)
iszero('A0 {0,3}', Ap(T, 0, s03) + 4*d); iszero('A3 {0,3}', Ap(T, 3, s03) - a)

# --- support {0,1,3}
H = Hvec(T, s013); A = Avec(T, s013); B = Bvec(T, s013)
iszero('H0', H[0] - (5*b - 6*d)); iszero('H1', H[1] - (tau*a - (2 + a)*d)); iszero('H3', H[3] - (2*a + b + 5*a*b))
iszero('A0', A[0] - (3*b - 4*d + 3*b*d)); iszero('A1', A[1] - (-(1 - tau)*a + 2*d - 4*a*d))
iszero('A3', A[3] - (a + 2*b + 3*a*b))
iszero('A2 {0,1,3}', A[2] - (Ap(T0, 2, s013) + a*b*(e2 + f2*d)))
# Y1 + 19/10
iszero('Y1+19/10', A[1] + R(19, 10)*(1 + a)*(1 + d) - (R(19, 10) + (R(9, 10) + tau)*a + R(39, 10)*d - R(21, 10)*a*d))
# Pi: -alpha H1 + B2 + alpha (1+b) A1
Pi0 = 3*d - R(3, 2)*a*d + R(3, 2)*a + b*(3 + R(5, 2)*a + (7 - 10*a)*d)
iszero('Pi', -R(3, 2)*H[1] + B[2] + R(3, 2)*(1 + b)*A[1] - (Pi0 + R(3, 2)*tau*a*b))
# Y3 + 3/4 Y1 (active): Q3 + 3/4 Q1
Q3 = A[3]/((1 + a)*(1 + b)); Q1 = A[1]/((1 + a)*(1 + d))
iszero('Q3+3/4Q1', sp.together(Q3 + R(3, 4)*Q1 - ((a + 6*d - 8*a*d + 3*tau*a)/(4*(1 + a)*(1 + d)) + 2*b/(1 + b))))
# Phi drift at {0,1,3}
Phi = lambda V: V[3] - V[1] + V[0]/2
Q = [A[0]/((1 + b)*(1 + d)), Q1, None, Q3]
NPhi = (4*a**2 + 7*b**2 + 6*d + 2*b*d - 2*a*d - 2*b*d**2 - 2*d**2 + 10*a*b + 14*a**2*b + 17*a*b**2 + 10*a**2*b**2
        + 6*a**2*d + 7*b**2*d + 4*a*b*d + 16*a**2*b*d + 17*a*b**2*d + 10*a**2*b**2*d + 2*a**2*d**2 + 2*a**2*b*d**2)
drift = Phi(H) - Phi(Q)
iszero('Phi drift', sp.together(drift - (NPhi/(2*(1 + a)*(1 + b)*(1 + d)) - tau*a*(1 - 1/((1 + a)*(1 + d))))))
iszero('Phi(H)', Phi(H) - (2*a + R(7, 2)*b + 5*a*b + (a - 1)*d - tau*a))
# Phi(Q) in probabilities at {0,1,3}
p0, p1, p3 = sp.symbols('p0 p1 p3', nonnegative=True)
subp = {a: p0/(1 - p0), b: p1/(1 - p1), d: p3/(1 - p3)}
iszero('Phi(Q) prob', sp.simplify(Phi(Q).subs(subp) - (2*p0 + R(7, 2)*p1 - 4*p3 + 5*p0*p3 + 2*p1*p3 - tau*p0*(1 - p3))))
# D(Y2 + alpha Y1) > B2 + alpha (1+b) A1 at {0,1,3} when X2 > 0
iszero('exitO comb', B[2] + R(3, 2)*(1 + b)*A[1]
       - (R(3, 2)*a + 3*b + R(5, 2)*a*b - 3*a*d + 7*b*d - 10*a*b*d + R(3, 2)*tau*a*(1 + b)))
# scores of Phi
def score(Tt, m):
    r = Tt[m]
    return r[3] - r[1] + r[0]/2
chk('scores', [score(T0, m) for m in (1, 2, 3, 8, 9, 10, 11)] == [0, 0, R(1, 2), -3, 2, R(3, 2), R(17, 2)])
iszero('score {0,1}', score(T, 3) - (R(1, 2) - tau))

# --- the system of Lemma D.9: identities
D1 = (6*a - 2)*c + a + 2
J0 = 5*a + 1 - (2*a + 4)*c
H1f, H2f, H3f = Hp(T, 1, 15), Hp(T, 2, 15), Hp(T, 3, 15)
iszero('g1', H1f - ((2*a + 1)*c - D1*d + tau*a + a*c*(e1 + f1*d)))
iszero('g2', H2f - (6*(1 - a)*d - 5*a - b*((3 - 2*a)*d + 7*a + 4) + a*b*(e2 + f2*d)))
iszero('g3', H3f - (b*(J0 + (f3 - e3)*a*c) + 2*a - (2*a + 7)*c))
Tt = sp.Symbol('T', nonnegative=True)
# (g4): (7a+4)[(2a+7)c - 2a + 3T/4] - (5a+1)[6(1-a)c - 5a + (5/2 - 4a)T]
g4 = sp.expand((7*a + 4)*((2*a + 7)*c - 2*a + R(3, 4)*Tt) - (5*a + 1)*(6*(1 - a)*c - 5*a + (R(5, 2) - 4*a)*Tt))
iszero('g4', g4 - ((44*a**2 + 33*a + 22)*c + (11*a - 3)*a + (20*a**2 - R(13, 4)*a + R(1, 2))*Tt))
g4b = sp.expand((7*a + 4)*((2*a + 7)*c - 2*a + R(3, 4)*Tt) - (5*a + 1)*(6*(1 - a)*c - 5*a + (R(3, 2) - 3*a)*Tt))
iszero('g4b', g4b - ((44*a**2 + 33*a + 22)*c + (11*a - 3)*a + (15*a**2 + R(3, 4)*a + R(3, 2))*Tt))
# coefficient of T in g4 is at least 7/32 for all a
q = 20*a**2 - R(13, 4)*a + R(1, 2)
amin = sp.solve(sp.diff(q, a), a)[0]
chk('T coeff >= 7/32', q.subs(a, amin) > R(7, 32))
# minors
om3 = sp.Symbol('om3', real=True)
num1 = sp.expand((6*a - 2)*(5*a + 1) + (1 - a)*(2*a + 4 + om3*a))
iszero('minor1', num1 - (28*a**2 - 6*a + 2 + om3*a*(1 - a)))
num2 = sp.expand((6*a - 2)*(5*a + 1) + (a + R(1, 2))*(2*a + 4 + om3*a))
iszero('minor2', num2 - (32*a**2 + a + om3*a*(a + R(1, 2))))
chk('28a^2-6a+2 min', sp.Rational(2) - R(9, 28) > R(3, 2))
iszero('J>0 test', sp.expand((5*a + 1)*(2*a + 7) - 2*a*(2*a + 4 + om3*a)) - (6*a**2 + 29*a + 7 - 2*om3*a**2))
print('max of (1-a)(1+5a):', sp.Rational(9, 5))
summary('check_family_activity, exact part')

# --- random search for solutions of the systems (floating point; control only)
def Hnum(av, bv, cv, dv, t, ee, ff):
    h1 = (2*av + 1 + ee[1]*av)*cv - ((6*av - 2 - ff[1]*av)*cv + av + 2)*dv + t*av
    h2 = 6*(1 - av)*dv - 5*av - bv*((3 - 2*av - ff[2]*av)*dv + (7 - ee[2])*av + 4)
    h3 = bv*(5*av + 1 - (2*av + 4 + (ee[3] - ff[3])*av)*cv) + 2*av - (2*av + 7)*cv
    return h1, h2, h3

rng = random.Random(20261210)
best = -1e9; viol = 0; n = 0
for it in range(600000):
    sc = 10**rng.uniform(-6, 0.5)
    av = rng.choice([0.0, sc*rng.random()*2]); bv = sc*rng.random()*4; cv = sc*rng.random(); dv = sc*rng.random()*3
    if rng.random() < 0.3:
        av = rng.random()*1.2; bv = rng.random()*4; cv = rng.random()*1.2; dv = rng.random()*3
    Tv = rng.choice([0.0, rng.random()*1.9, sc*rng.random()])
    om = rng.choice([0.0, 0.005, 0.005*rng.random()])
    t = rng.choice([-0.01, 0.01, rng.uniform(-0.01, 0.01)])
    rr = rng.choice([0.0, 0.001])
    ee = [rng.choice([-rr, rr]) for _ in range(4)]; ff = [rng.choice([-rr, rr]) for _ in range(4)]
    if bv <= 0 or cv <= 0 or dv <= 0:
        continue
    h1, h2, h3 = Hnum(av, bv, cv, dv, t, ee, ff)
    if h3 > 3:
        continue
    n += 1
    S = av + bv + cv + dv + Tv
    m = min(h1 + om*h3 + Tv, h2 - 1.5*Tv, h3 - 0.75*Tv)/S
    best = max(best, m)
    if m >= 0:
        viol += 1
print('guard systems: %d samples, %d solutions found, largest min-slack per unit %.5f' % (n, viol, best))
