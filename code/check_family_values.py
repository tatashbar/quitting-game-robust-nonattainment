# check_family_values.py -- change formulas of the nine-coordinate family, and the identities used for the
# two bounds on values (Y_2 > 0, Y_3 > -1/6).  Exact symbolic arithmetic (sympy), tau, e_i, f_i free symbols.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from check_family_common import *

# optional argument: the payoff file of the game, to compare the table typed in check_family_common.py with it
if len(sys.argv) > 1:
    check_fixture(sys.argv[1])
T = table()
T0 = base_table()
e0, e1, e2, e3 = E
f0, f1, f2, f3 = F
FULL = 15

# 1. change formulas at every support, every player
for supp in range(1, 16):
    za = {Z[j]: 0 for j in range(4) if not (supp >> j) & 1}
    dH = [sp.expand((Hp(T, i, FULL) - Hp(T0, i, FULL)).subs(za)) for i in range(4)]
    dA = [sp.expand((Ap(T, i, FULL) - Ap(T0, i, FULL)).subs(za)) for i in range(4)]
    dB = [sp.expand((Bp(T, i, FULL) - Bp(T0, i, FULL)).subs(za)) for i in range(4)]
    dC = [sp.expand((Cp(T, i, FULL) - Cp(T0, i, FULL)).subs(za)) for i in range(4)]
    exp_dA = [b*c*(e0 + f0*d), tau*a + a*c*(e1 + f1*d), a*b*(e2 + f2*d), f3*a*b*c]
    exp_dC = [0, 0, 0, e3*a*b*c]
    exp_dB = [a*b*c*(E[i] + F[i]*d) + (tau*a*b if i == 1 else 0) for i in range(4)]
    for i in range(4):
        iszero('dA %d %d' % (supp, i), dA[i] - sp.expand(exp_dA[i]).subs(za))
        iszero('dC %d %d' % (supp, i), dC[i] - sp.expand(sp.sympify(exp_dC[i])).subs(za))
        iszero('dH %d %d' % (supp, i), dH[i] - sp.expand(exp_dA[i] - exp_dC[i]).subs(za))
        iszero('dB %d %d' % (supp, i), dB[i] - sp.expand(exp_dB[i]).subs(za))
        # restricted polynomial equals polynomial of the smaller support
        iszero('restr H', Hp(T, i, FULL).subs(za) - Hp(T, i, supp))
        iszero('restr A', Ap(T, i, FULL).subs(za) - Ap(T, i, supp))
        iszero('restr B', Bp(T, i, FULL).subs(za) - Bp(T, i, supp))

# 2. base polynomials as printed in Appendix A
H0 = [Hp(T0, i, FULL) for i in range(4)]
A0 = [Ap(T0, i, FULL) for i in range(4)]
iszero('H0', H0[0] - (5*b - c - 6*d - 3*c*d - 5*b*c*d))
iszero('H1', H0[1] - (c - 2*d + 2*a*c - a*d + 2*c*d - 6*a*c*d))
iszero('H2', H0[2] - (-5*a - 4*b + 6*d - 7*a*b - 6*a*d - 3*b*d + 2*a*b*d))
iszero('H3', H0[3] - (2*a + b - 7*c + 5*a*b - 2*a*c - 4*b*c - 2*a*b*c))
iszero('A0', A0[0] - (3*b + 2*c - 4*d + 2*b*c + 3*b*d - 3*c*d - 2*b*c*d))
iszero('A1', A0[1] - (-a - 2*c + 2*d + 3*a*c - 4*a*d + 3*c*d - 4*a*c*d))
iszero('A2', A0[2] - (-2*a - b + 3*d - 3*a*b - 3*a*d + b*d - 2*a*b*d))
iszero('A3', A0[3] - (a + 2*b - 4*c + 3*a*b - 3*a*c - 4*b*c))

# 3. wall Y_2 > 0
A2 = Ap(T, 2, FULL); C2 = Cp(T, 2, FULL); H2 = Hp(T, 2, FULL)
K0 = a + (2 + a)*b + (5 - 6*a)*b*d
iszero('K', A2 + C2 - (K0 + a*b*(e2 + f2*d)))
iszero('H2=2A2-K', H2 - (2*A2 - (A2 + C2)))
iszero('C2', C2 - (3*a + 3*b + 4*a*b - (1 - a)*(3 - 4*b)*d))
H1 = Hp(T, 1, FULL)
iszero('H1 full', H1 - ((2*a + 1 + e1*a)*c - ((6*a - 2 - f1*a)*c + a + 2)*d + tau*a))
iszero('H2 full', H2 - (6*(1 - a)*d - 5*a - b*((3 - 2*a - f2*a)*d + (7 - e2)*a + 4)))
H3 = Hp(T, 3, FULL)
Jp = 5*a + 1 - (2*a + 4 + (e3 - f3)*a)*c
iszero('H3 full', H3 - (b*Jp + 2*a - (2*a + 7)*c))
H0f = Hp(T, 0, FULL)
iszero('H0 full', H0f - (5*b - c - 6*d - 3*c*d - 5*b*c*d + b*c*(e0 + f0*d)))
# bounds on d for a >= 4/5 (|tau| <= 1/100, |e|,|f| <= 1/1000): the two ratios at a = 4/5 and monotonicity
rho = sp.Rational(1, 1000); dl = sp.Rational(1, 100)
r1 = (2*a + 1 + rho*a)/(6*a - 2 - rho*a); r2 = (4 + rho + dl*a)/(a + 2)
chk('r1 dec', sp.simplify(sp.diff(r1, a)*(6*a - 2 - rho*a)**2) < 0)
chk('r2 dec', sp.simplify(sp.diff(r2, a)*(a + 2)**2) < 0)
chk('r1(4/5)<3/2', r1.subs(a, sp.Rational(4, 5)) < sp.Rational(3, 2))
chk('r2(4/5)<3/2', r2.subs(a, sp.Rational(4, 5)) < sp.Rational(3, 2))
print('ratios at 4/5:', sp.N(r1.subs(a, sp.Rational(4, 5))), sp.N(r2.subs(a, sp.Rational(4, 5))))

# 4. wall Y_3 > -1/6 : numerator identity with the perturbation
M = sp.Symbol('M', positive=True)
P = a + 2*b + 3*a*b; Q = 4 + 3*a + 4*b; R = 2*a + b + 5*a*b; S3 = 7 + 2*a + 4*b + 2*a*b
A3 = Ap(T, 3, FULL)
iszero('A3 form', A3 - (P - (Q - f3*a*b)*c))
iszero('H3 form', H3 - (R - (S3 + (e3 - f3)*a*b)*c))
om = e3 - f3
Sp_ = S3 + om*a*b; Qp = Q - f3*a*b
N = M*(1 + a)*(1 + b)*(Sp_ + M + R) + P*Sp_ - Qp*(M + R)
N0 = N.subs({e3: 0, f3: 0})
# identity: (Q_3 at c = c_*) + M = N / ((1+a)(1+b)(S'+M+R))
cst = (M + R)/Sp_
lhs = (P - Qp*cst)/((1 + a)*(1 + b)*(1 + cst)) + M
iszero('wall3 id', sp.together(lhs - N/((1 + a)*(1 + b)*(Sp_ + M + R))))
# base coefficient table of Appendix A
tabl = {(2, 2): 7*M + 6, (2, 1): 11*M - 7, (2, 0): 4*M - 4, (1, 2): 12*M - 4, (1, 1): M**2 + 23*M - 2,
        (1, 0): M**2 + 8*M - 1, (0, 2): 5*M + 4, (0, 1): M**2 + 8*M + 10, (0, 0): M**2 + 3*M}
pN0 = sp.Poly(sp.expand(N0), a, b)
for (i, j), cf in tabl.items():
    iszero('N0 coeff %d%d' % (i, j), pN0.coeff_monomial(a**i*b**j) - cf)
chk('N0 nterms', len(pN0.terms()) == 9)
# perturbation of N
dN = sp.expand(N - N0)
iszero('dN', dN - sp.expand(om*a*b*(M*(1 + a)*(1 + b) + P) + f3*a*b*(M + R)))
pdN = sp.Poly(dN, a, b)
print('dN coefficients:', {m: sp.factor(cf) for m, cf in zip(pdN.monoms(), pdN.coeffs())})
# every coefficient of N is nondecreasing in M for |om| <= 2/1000, |f3| <= 1/1000
pN = sp.Poly(sp.expand(N), a, b)
for mon, cf in zip(pN.monoms(), pN.coeffs()):
    dcf = sp.expand(sp.diff(cf, M))
    # dcf is affine in M, e3, f3 with M >= 0: check its minimum over the box at M = 0
    worst = dcf.subs(M, 0)
    lo = worst.subs({e3: 0, f3: 0}) - sum(abs(worst.coeff(s))*rho for s in (e3, f3))
    chk('monotone %s' % (mon,), lo >= 0 and sp.diff(dcf, M) >= 0)
# values at M = 1/6
N16 = sp.expand(N0.subs(M, sp.Rational(1, 6)))
p16 = sp.Poly(N16, b)
c2, c1, c0 = p16.coeff_monomial(b**2), p16.coeff_monomial(b), p16.coeff_monomial(1)
print('b^2:', sp.factor(c2), ' b:', sp.expand(c1), ' 1:', sp.expand(c0))
amax = sp.Rational(4, 9)
chk('c2>=29/6-2a', sp.expand(c2 - (sp.Rational(29, 6) - 2*a)).as_poly(a).all_coeffs()[0] >= 0 if sp.expand(c2 - (sp.Rational(29, 6) - 2*a)) != 0 else True)
print('c2 - (29/6 - 2a) =', sp.expand(c2 - (sp.Rational(29, 6) - 2*a)))
print('c1 - (409/36 - 31/6 a^2) =', sp.expand(c1 - (sp.Rational(409, 36) - sp.Rational(31, 6)*a**2)))
chk('c0 at 0', c0.subs(a, 0) > sp.Rational(1, 40))
chk('c0 at 4/9', c0.subs(a, amax) > sp.Rational(1, 40))
print('c0:', sp.expand(c0), ' c0(4/9) =', c0.subs(a, amax))
chk('c0 concave', sp.diff(c0, a, 2) < 0)
# size of the perturbation at M = 1/6, a <= 4/9, b <= 2
bound = (2*rho*(sp.Rational(1, 6)*(1 + a)*(1 + b) + P) + rho*(sp.Rational(1, 6) + R)).subs({a: amax, b: 2})
print('perturbation of N at M=1/6 is at most a*b times', bound, '=', sp.N(bound))
chk('pert small', bound*amax < sp.Rational(409, 36) - sp.Rational(31, 6)*amax**2)
den = ((1 + a)*(1 + b)*(S3 + 2*rho*a*b + 4 + R)).subs({a: amax, b: 2})
print('denominator bound', sp.N(den))
chk('den<150', den < 150)
summary('check_family_values')
