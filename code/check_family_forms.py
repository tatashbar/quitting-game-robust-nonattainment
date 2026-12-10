# check_family_forms.py -- identities and constants for Sections D.5 (linear form L^tau, no late full support)
# and D.6 (the support {0,1,3} occurs late).  Exact arithmetic.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from check_family_common import *

T = table(); T0 = base_table()
e0, e1, e2, e3 = E; f0, f1, f2, f3 = F
R = sp.Rational
lam = sp.Symbol('lam', nonnegative=True)
W0 = (3, 21, 10, 25)
W = (3, 21, 10, 25 - lam)
J = 15

# ---------- full support: L(X) = sum w_i H_i
Hb = Hvec(T0, J); Hf = Hvec(T, J)
Lam0 = -157*c + 55*a*b - 81*a*d - (30 - 20*a)*b*d + 33*c*d - 126*a*c*d - 15*b*c*d - 8*a*c - 100*b*c - 50*a*b*c
iszero('Lambda0', lin(W0, Hb) - Lam0)
S3 = 7 + 2*a + 4*b + 2*a*b; Rr = 2*a + b + 5*a*b
extra = lin(W, Hf) - Lam0
iszero('L(X) family', extra - (21*tau*a - lam*Hf[3] + 3*b*c*(e0 + f0*d) + 21*a*c*(e1 + f1*d) + 10*a*b*(e2 + f2*d)
                              + 25*(f3 - e3)*a*b*c))
iszero('H3 family', Hf[3] - (Rr - (S3 + (e3 - f3)*a*b)*c))
# with lam = 21 tau/2: 21 tau a - lam H3 = -lam (b + 5ab) + lam (S3 + (e3-f3)ab) c
iszero('cancel', (21*tau*a - lam*Hf[3]).subs(lam, R(21, 2)*tau) - R(21, 2)*tau*(-(b + 5*a*b) + (S3 + (e3 - f3)*a*b)*c))
# bounds of the base polynomial: c-terms, and the rest
cterm = sp.expand(Lam0.coeff(c))
iszero('c terms', cterm - (-157 + 33*d - 126*a*d - 15*b*d - 8*a - 100*b - 50*a*b))
iszero('55ab-81ad', sp.expand(55*a*b - 81*a*(5*a + 4*b)/6 - (a*b - R(135, 2)*a**2)))
chk('157-77=80', 157 - 33*R(7, 3) == 80)
chk('S3<20', (S3.subs({a: R(4, 5), b: 2}) + 2*R(1, 1000)*R(8, 5)) < 20)
# e-terms bound: rho*(10bc + 70ac + (100/3)ab + 50abc) with 1+d <= 10/3, a<4/5, b<2
chk('e-terms', 10*2 + 70*R(4, 5) + 50*R(8, 5) == 156)
# c < 2/3 : (2/3) S3 - R - 1/6
iszero('2/3 S3', sp.expand(R(2, 3)*S3 - Rr - R(1, 6)) - (R(9, 2) - R(2, 3)*a + R(5, 3)*b - R(11, 3)*a*b))
chk('c<2/3 margin', (R(9, 2) - R(2, 3)*a + R(5, 3)*b - R(11, 3)*a*b).subs({a: R(4, 5), b: 2}) - R(2, 3)*2*R(1, 1000)*R(8, 5) > 0)
print('margin (2/3)S3 - R - 1/6 at a=4/5,b=2:', (R(9, 2) - R(2, 3)*a + R(5, 3)*b - R(11, 3)*a*b).subs({a: R(4, 5), b: 2}))

# ---------- receivers {0,3}, {1,3}, {0,1,3}: f = sum w_i (lower bound)
s, t, u = sp.symbols('s t u', nonnegative=True)   # p0, p1, p3
def prob_of(m, probs):
    r = sp.Integer(1)
    for j, pj in probs.items():
        r *= pj if (m >> j) & 1 else (1 - pj)
    return r
probs = {0: s, 1: t, 3: u}
supp = mask(0, 1, 3)
def Qi(Tt, i):
    oth = {j: pj for j, pj in probs.items() if j != i}
    om = sum(1 << j for j in oth)
    return sp.expand(sum(Tt[m | (1 << i)][i]*prob_of(m, oth) for m in submasks(om)))
Sig2 = sp.expand(sum(T[m][2]*prob_of(m, probs) for m in submasks(supp)))
iszero('Q0', Qi(T, 0) - (3*t - 4*(1 - t)*u)); iszero('Q1', Qi(T, 1) - (-s + (2 - 5*s)*u + tau*s*(1 - u)))
iszero('Q3', Qi(T, 3) - (s + 2*t))
iszero('Sig2', Sig2 - (3*s + 3*t - 2*s*t - 3*u + 3*s*u + 4*t*u - 12*s*t*u))
fb = 34*s + 89*t - 20*s*t + u*(-75*s + 52*t - 120*s*t)
ff_ = sp.expand(W[0]*Qi(T, 0) + W[1]*Qi(T, 1) + W[2]*Sig2 + W[3]*Qi(T, 3))
iszero('f', ff_ - (fb + 21*tau*s*(1 - u) - lam*(s + 2*t)))
ubar = (4 + t)/(10 - 5*t)
iszero('f at ubar', sp.together(fb.subs(u, ubar)*(10 - 5*t)) - (40*s + t*(1098 - 925*s - 393*t - 20*s*t)))
chk('957/4', 1098 - 925*R(3, 5) - 393*R(3, 4) - 20*R(3, 5)*R(3, 4) == R(957, 4))
iszero('ubar', sp.together(((4 + 5*b)/6/(1 + (4 + 5*b)/6)).subs(b, t/(1 - t)) - ubar))

# ---------- amplification polynomials P = -L(B)
def Ppoly(Tt, Wt, sm):
    return sp.expand(-lin(Wt, Bvec(Tt, sm)))
iszero('P {3}', Ppoly(T, W, 8) + 60*d)
B3_23 = Bp(T, 3, 12)
iszero('P {2,3}', Ppoly(T, W, 12) - (-21*c - 60*d + 49*c*d + lam*(3*c - 4*c*d)))
iszero('P {0,2,3}', Ppoly(T, W, 13) - (16*a - 21*c + 18*a*c + d*(-60 + 20*a + 49*c + 72*a*c) + lam*Bp(T0, 3, 13)))
iszero('B3 {0,2,3}', Bp(T0, 3, 13) - (-a + 3*c - a*c + a*d - 4*c*d - 3*a*c*d))
iszero('P {1,2,3}', Ppoly(T, W, 14) - (-49*b - 21*c + 46*b*c + d*(-60 - 141*b + 49*c + 18*b*c) + lam*Bp(T0, 3, 14)))
iszero('B3 {1,2,3}', Bp(T0, 3, 14) - (b + 3*c + 2*b*d - 4*c*d - 4*b*c*d))
P0 = 16*a - 49*b - 21*c + 22*a*b + 18*a*c + 46*b*c - 89*a*b*c
P1 = -60 + 20*a + 49*c + 72*a*c + b*(-141 + 40*a + 18*c + 110*a*c)
iszero('P full base', Ppoly(T0, W0, J) - (P0 + d*P1))
B3J = Bp(T, 3, J)
iszero('B3 full', B3J - (-a + b - 2*a*b + 3*c - a*c + 2*a*b*c + e3*a*b*c + d*(a + 2*b + 3*a*b - 4*c - 3*a*c - 4*b*c + f3*a*b*c)))
iszero('P full family', Ppoly(T, W, J) - (P0 + d*P1 - 21*tau*a*b
        - a*b*c*(3*(e0 + f0*d) + 21*(e1 + f1*d) + 10*(e2 + f2*d) + 25*(e3 + f3*d)) + lam*B3J))
cst = (Rr + R(1, 6))/S3
cl = sp.expand(sp.together((P1.subs(c, cst) + 20)*6*S3))
target = (-1631 + 1020*a + 1104*a**2) + b*(-6570 + 2216*a + 4200*a**2) + b**2*(-3276 + 468*a + 3780*a**2)
iszero('P1 cleared', sp.simplify(cl - target))
for nm, br in (('b0', -1631 + 1020*a + 1104*a**2), ('b1', -6570 + 2216*a + 4200*a**2), ('b2', -3276 + 468*a + 3780*a**2)):
    print(nm, 'at a=4/5:', br.subs(a, R(4, 5)))
    chk(nm + ' neg', br.subs(a, R(4, 5)) < 0)
# P1 at c = c_* is at most -20 - 108/(6 S3) <= -20 - 108/120
chk('-108', (-1631 + 1020*a + 1104*a**2).subs(a, R(4, 5)) <= -108)
dP1dc = sp.diff(P1, c)
print('dP1/dc at a=4/5,b=2:', dP1dc.subs({a: R(4, 5), b: 2}))
chk('b coeff of P0', (-49 + 22*a + 46*c).subs({a: R(4, 5), c: R(2, 3)}) < 0)
print('b coefficient of P0 at a=4/5, c=2/3:', (-49 + 22*a + 46*c).subs({a: R(4, 5), c: R(2, 3)}))
# final margins: P <= (16 + 42 dminus) a - kd d with d >= (5a+4b)/6
for nm, dl, rho in (('line', R(1, 100), 0), ('box', R(1, 1000), R(1, 1000))):
    lamv = R(21, 2)*dl
    # tau < 0 : lam = 0
    kd = 20 + R(108, 120) - R(318, 1)*R(31, 100)*rho - 59*rho*R(16, 15)
    chk(nm + ' tau<0', kd*R(5, 6) > 16 + 42*dl)
    print(nm, 'tau<0: (5/6)*k_d - 16 - 42 delta =', sp.N(kd*R(5, 6) - 16 - 42*dl))
    # tau > 0
    kd2 = kd - 10*lamv
    bco = (-49 + 22*R(4, 5) + 46*R(2, 3)) + lamv
    chk(nm + ' tau>0', kd2*R(5, 6) > 16 and bco < 0)
    print(nm, 'tau>0: (5/6)*k_d - 16 =', sp.N(kd2*R(5, 6) - 16), ' b-coefficient', sp.N(bco))

# ---------- Section D.6: Psi = V1 + theta V3, theta = 1 + thp
thp = sp.Symbol('thp', nonnegative=True)
th = 1 + thp
def psi_score(m):
    return T[m][1] + th*T[m][3]
S23 = sp.expand(sum(psi_score(m)*zmon(m) for m in submasks(12)))
iszero('S {2,3}', S23 - (3*thp*c + 4*d - (3 + 4*thp)*c*d))
S023 = sp.expand(sum(psi_score(m)*zmon(m) for m in submasks(13)))
iszero('S {0,2,3}', S023 - (-2*a + 4*d - 2*a*d - 3*c*d - a*c*d + thp*(-a + 3*c - a*c + a*d - 4*c*d - 3*a*c*d)))
# Psi at {0,3}, {0,1,3}
Q1 = Qi(T, 1); Q3 = Qi(T, 3)
iszero('Psi lower', sp.expand(Q1 + th*Q3 - (s*(1 - u)*(thp + tau) + u*(2 - (5 - thp)*s) + 2*th*t)))
# {1,3}
s13 = mask(1, 3)
iszero('Psi {1,3}', sp.expand(Hp(T, 1, s13) + th*Hp(T, 3, s13)) - (-2*d + th*b))
iszero('A0 {1,3}', Ap(T, 0, s13) - (3*b - 4*d + 3*b*d)); iszero('H0 {1,3}', Hp(T, 0, s13) - (5*b - 6*d))
# {1,2,3}
s123 = mask(1, 2, 3)
iszero('H1 {1,2,3}', Hp(T, 1, s123) - (c - 2*d + 2*c*d)); iszero('H2 {1,2,3}', Hp(T, 2, s123) - (-4*b + 6*d - 3*b*d))
iszero('H3 {1,2,3}', Hp(T, 3, s123) - (b - 7*c - 4*b*c)); iszero('A3 {1,2,3}', Ap(T, 3, s123) - (2*b - 4*c - 4*b*c))
iszero('A1 {1,2,3}', Ap(T, 1, s123) - (-2*c + 2*d + 3*c*d))
iszero('A0 {1,2,3}', Ap(T, 0, s123) - (3*b + 2*c + 2*b*c + 3*b*d - d*(4 + 3*c + 2*b*c) + b*c*(e0 + f0*d)))
iszero('H0 {1,2,3}', Hp(T, 0, s123) - (5*b - c - 6*d - 3*c*d - 5*b*c*d + b*c*(e0 + f0*d)))
iszero('B0 {1,2,3}', Bp(T, 0, s123) - (-2*b + 3*c + 2*b*c + 2*d + 3*b*d + 3*b*c*d))
iszero('H1+H3', Hp(T, 1, s123) + Hp(T, 3, s123) - (b - 6*c - 2*d - 4*b*c + 2*c*d))
# c bound at {1,2,3}: (b + 1/6)/(7 + 4b) at b = 2 and b = 1.64
cb = (b + R(1, 6))/(7 + 4*b)
chk('13/90', cb.subs(b, 2) == R(13, 90))
print('c bound at b=1.64:', sp.N(cb.subs(b, R(164, 100))))
# (ii) at {1,2,3}: Psi(X) <= d [ (1+thp)(4 + (7+2rho)c)/3 - 2 + 2c ]
for nm, dl, rho in (('line', R(1, 100), 0), ('box', R(1, 1000), R(1, 1000))):
    cmax = cb.subs(b, R(164, 100))
    val = (1 + dl)*(4 + (7 + 2*rho)*cmax)/3 - 2 + 2*cmax
    chk(nm + ' psiout(ii)', val < -R(1, 40))
    print(nm, 'coefficient in (ii) at {1,2,3}', sp.N(val))
    bmax = (4 + 3*R(13, 90))/(3 - (2 + rho)*R(13, 90))
    chk(nm + ' b<1.64', bmax < R(164, 100)); print(nm, 'b bound', sp.N(bmax))
# {0,2,3} bounds
s023 = mask(0, 2, 3)
iszero('H0 {0,2,3}', Hp(T, 0, s023) - (-c - 6*d - 3*c*d)); iszero('H2 {0,2,3}', Hp(T, 2, s023) - (6*(1 - a)*d - 5*a))
iszero('H3 {0,2,3}', Hp(T, 3, s023) - (2*a - 7*c - 2*a*c))
iszero('H1 {0,2,3}', Hp(T, 1, s023) - (Hp(T0, 1, s023) + tau*a + a*c*(e1 + f1*d)))
chk('19/142', ((2*a + R(1, 6))/(7 + 2*a)).subs(a, R(4, 9)) == R(19, 142))
print('S{0,2,3} base bracket:', sp.N(R(8, 5) - (3 + R(4, 9))*R(19, 142)), ' theta-part factor:',
      sp.N(R(6, 5)*(1 + R(19, 142)) + R(19, 142)*(4 + R(4, 3))))
chk('S023>=d', R(8, 5) - (3 + R(4, 9))*R(19, 142) - R(1, 100)*(R(6, 5)*(1 + R(19, 142)) + R(19, 142)*(4 + R(4, 3))) > 1)
summary('check_family_forms')
