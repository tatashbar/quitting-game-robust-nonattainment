# Exact cover by boxes, game 201/9668: at a date with support {0,1,3}, with odds a, b, c of players 0, 1, 3
# in [0,3/2] x [0,3] x [1/20,2], four times the increase of F = (3Y_0 - 4Y_1 + 5Y_3)/4 is at least
# (a+b+c)/10 on every box on which the bounds on the values after the date do not fail.
# (The paper writes a, b, d for these odds.) The margin of an excluded box is the largest of the four
# differences between the two sides of the tests in outside(), each taken at the worst corner of the box;
# the program prints the smallest margin over the excluded boxes.
# Usage: python3 cover_increase_F.py
from fractions import Fraction as F
from itertools import product
target=F(1,10)
todds=lambda u:u/(1+u)
def term(c): return 10*c*(1-c)/(1+c)
def drift_formula(a,b,c):
 u,v,w=map(todds,(a,b,c))
 return a+9*a*u+b+19*b*v+term(c)-12*v*w-20*u*w+4*a*c+25*a*b
def row_drift(a,b,c):
 X=(5*b-6*c,-(2+a)*c,2*a+b+5*a*b)
 Y=((3*b-4*c+3*b*c)/((1+b)*(1+c)),
    (-a+2*c-4*a*c)/((1+a)*(1+c)),
    (a+2*b+3*a*b)/((1+a)*(1+b)))
 return sum(k*(x-y) for k,x,y in zip((3,-4,5),X,Y))
# Multiplying both sides by (1+a)(1+b)(1+c) gives individual degree <=2.
for a,b,c in product(map(F,range(3)),repeat=3):
 assert row_drift(a,b,c)==drift_formula(a,b,c)
def lower_bound(L,U):
 a,b,c=L; A,B,C=U
 # Exact lower bound on polynomial-rational multiple of the desired drift.
 return (a+9*a*todds(a)+b+19*b*todds(b)+min(term(c),term(C))
      -12*todds(B)*todds(C)-20*todds(A)*todds(C)+4*a*c+25*a*b
      -target*(A+B+C))
def margin(L,U):
 a,b,c=L; A,B,C=U
 return max(-4-(5*B-6*c),(5*b-6*C)-3,(2+a)*c-4,2*a+b+5*a*b-3)
def outside(L,U):
 a,b,c=L; A,B,C=U
 return 5*B-6*c < -4 or 5*b-6*C > 3 or (2+a)*c>4 or 2*a+b+5*a*b>3
initial=((F(0),F(0),F(1,20)),(F(3,2),F(3),F(2)))
stack=[(*initial,0)]
positive=pruned=0; depth=0; margins=[]
while stack:
 L,U,d=stack.pop();depth=max(depth,d)
 if outside(L,U):pruned+=1;margins.append(margin(L,U));continue
 if lower_bound(L,U)>0:positive+=1;continue
 assert d<40,(L,U,d)
 k=max(range(3),key=lambda i:U[i]-L[i]);mid=(L[k]+U[k])/2
 LO=list(L);LO[k]=mid
 UP=list(U);UP[k]=mid
 stack.extend([(tuple(LO),U,d+1),(L,tuple(UP),d+1)])
assert (positive,pruned,depth)==(329,94,19)
# Values at odds 1/20 of player 3 used in the proof of the lemma on dates with support {0,1,3}
# (small odds of player 3), and four further arithmetic checks that no statement of the paper uses.
assert 1-16*F(1,20)==F(1,5)
assert 1-12*F(1,20)==F(2,5)
assert 10*(1-F(1,20))/(1+F(1,20))>=9
assert F(3,5)+F(2,3)==F(19,15)
assert F(19,30)<F(2,3)
assert 4*F(2,3)/(3*(1+F(2,3)))==F(8,15)
assert 2+8/(1+F(2,3))-9*F(8,15)==2
print('smallest exclusion margin over the',pruned,'excluded boxes:',min(margins))
print('PASS positive leaves',positive,'pruned',pruned,'depth',depth)
