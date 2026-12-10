"""Arithmetic part of the lower bound Y_3 > -1/6 on the value of player 3 (base table): the polynomial
identity and the signs of the coefficients used in the proof; the rest of the argument is in the text,
and the program is not a proof by itself. Usage: python3 check_value3_bound.py"""
from fractions import Fraction as F
from itertools import product
def poly(M,a,c):
    return ((7*M+6)*a*a*c*c+(11*M-7)*a*a*c+(4*M-4)*a*a+
           (12*M-4)*a*c*c+(M*M+23*M-2)*a*c+(M*M+8*M-1)*a+
           (5*M+4)*c*c+(M*M+8*M+10)*c+M*M+3*M)
for M,a,c in product(map(F,(0,1,2)),repeat=3):
    P=a+2*c+3*a*c;Q=4+3*a+4*c;R=2*a+c+5*a*c;S=7+2*a+4*c+2*a*c
    assert poly(M,a,c)==M*(1+a)*(1+c)*(S+M+R)+P*S-Q*(M+R)
M=F(1,6); a=F(4,9)
assert min(poly(M,F(0),F(0)),poly(M,a,F(0)))==F(29,972)
assert 4*M-4<0
assert 5*M+4+(12*M-4)*a>0
assert M*M+8*M+10+(11*M-7)*a*a>0
assert all(y>=0 and z>=0 for x,y,z in
          [(6,7,0),(-7,11,0),(-4,4,0),(-4,12,0),(-2,23,1),
           (-1,8,1),(4,5,0),(10,8,1),(0,3,1)])
print('PASS: 32 exact checks for the bound Y_3 > -1/6: polynomial identity on a grid of 27 points, values at M = 1/6, signs of coefficients')
