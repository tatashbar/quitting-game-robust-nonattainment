#!/usr/bin/env python3
"""Exact directed fixed-point enclosures and a 2-D contraction/IFT check.
Closing cycle: a stretch of dates with support {0,3}, fourteen dates with support {0,1,3}, a date
with support {2}, then a date with support {3}. This checks the root for the base table and the strict guards;
the parameter-dependent IFT continuation is a mathematical argument.
Interval endpoints in 10^-80 Z, outward rounding; square of half-width 1e-30.
Usage: python3 certify_base_cycle.py (reads payoffs_201_9668.json in this folder)
"""
from pathlib import Path
from decimal import Decimal
from math import isqrt
import itertools,json
S=10**80
def ceil(x,y): return -((-x)//y)
def flt(x):return [float(Decimal(z)/Decimal(S)) for z in x.v]
def val(x):
    n,d=Decimal(str(x)).as_integer_ratio()
    return (n*S//d,ceil(n*S,d))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    x=[i*j for i in a for j in b]
    return min(x)//S,ceil(max(x),S)
def div(a,b):
    assert not b[0]<=0<=b[1],b
    return min(i*S//j for i in a for j in b),max(ceil(i*S,j) for i in a for j in b)
class D:
    def __init__(self,x,g=None):
        self.v=x if isinstance(x,tuple) else val(x)
        self.g=g if g is not None else ((0,0),(0,0))
    def __neg__(a):return D(neg(a.v),tuple(neg(x) for x in a.g))
    def __add__(a,b):
        if not isinstance(b,D): b=D(b)
        return D(add(a.v,b.v),tuple(add(x,y) for x,y in zip(a.g,b.g)))
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,D): b=D(b)
        return D(mul(a.v,b.v),tuple(add(mul(x,b.v),mul(y,a.v)) for x,y in zip(a.g,b.g)))
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,D): b=D(b)
        w=div(a.v,b.v)
        return D(w,tuple(div(sub(x,mul(w,y)),b.v) for x,y in zip(a.g,b.g)))
    def __rtruediv__(a,b):return D(b)/a
    def root(a):
        assert a.v[0]>0
        lo,hi=[isqrt(z*S) for z in a.v]
        v=lo,hi+(hi*hi!=a.v[1]*S)
        return D(v,tuple(div(x,mul(val(2),v)) for x in a.g))
def prod(q):
    a=D(1)
    for x in q:a=a*x
    return a
def positive(x,what):
    assert x.v[0]>0,(what,flt(x))
    return x
def prob(z): return z/(1+z)
def odds(p): return p/(1-p)
P=json.loads(Path(__file__).with_name('payoffs_201_9668.json').read_text())
assert P['game']=={'seed':201,'id':9668}
r=[None]+P['normalized_absorbing_payoffs']
assert r[1:]==[[x-1 for x in row] for row in P['raw_absorbing_payoffs']]
def expected(p,coordinate,quit_i=None):
    players=[k for k in range(4) if k!=quit_i]
    o=0
    for k in range(16):
        if quit_i is not None and (k & (1<<quit_i)): continue
        out=k if quit_i is None else k | (1<<quit_i)
        if out:o+=r[out][coordinate]*prod(p[j] if k&(1<<j) else 1-p[j] for j in players)
    return o
def gain(b,d):
    a=D(".0019830864450165807")
    p=[prob(a),prob(b),D(0),prob(d)]
    y=[expected(p,i,i) for i in [0,1,3]]
    alpha=positive(y[2]/2,"reverse last 0 odds")
    delta=positive(-y[0]/6,"reverse last 3 odds")
    pref=(1+2*alpha)*(1+3*delta)
    H=positive((y[1]-2*alpha+12*delta+6*alpha*delta)/pref,"H")
    base=9*delta-6*alpha
    scale=pref
    rows=[]
    for k in range(14):
        for idx in [0,1,3]:
            positive(p[idx],("probability",k,idx));positive(1-p[idx],("subcertainty",k,idx))
        rows.append((base,scale,expected(p,2,2)))
        surv=prod([1-x for x in p])
        positive(surv,"{0,1,3} survival")
        base=(base-expected(p,2))/surv
        scale=scale/surv
        a,b,d=map(odds,[p[0],p[1],p[3]])
        x0=5*b-6*d; x1=-(2+a)*d; x3=2*a+b+5*a*b
        if k+1<14:
            L=14+11*x3+4*x1-10*x0
            M=8*x1-4*x1*x3-6*x3+4*x0
            s=-2*M/positive(L+(L*L+44*M).root(),"{0,1,3} inverse denominator")
            t=(x3-s)/2
            u=(3*t-x0)/(4*(1-t))
            p=[s,t,D(0),u]
    C=positive(-base/scale,"C from outgoing2=0")
    for k,(b0,g,q2) in enumerate(rows):positive(b0+g*C-q2,("inactive2",k))
    aa,dd=alpha,delta
    for k in range(24):
        G=(1+2*aa)*(1+3*dd)
        positive(G*H+2*aa-10*dd-5*aa*dd,("{0,3} stretch inactive1",k))
        positive(G*C+3*dd-aa+6*aa*dd,("{0,3} stretch inactive2",k))
        aa=aa/(2*(1+aa)); dd=2*dd/(3*(1+dd))
    positive(H-10*dd-5*aa*dd,"{0,3} stretch tail1");positive(C-aa,"{0,3} stretch tail2")
    p=positive(x3/3,"{2} p")
    s=positive(1-p,"{2} survival")
    positive(x0-2*p,"{2} inactive0")
    positive(x1+2*p,"{2} inactive1")
    positive(x3+4*p,"{2} inactive3")
    u0=positive((x0-3*p)/s,"{3} entry0")
    u1=positive((x1+3*p)/s,"{3} entry1")
    q=positive(u0/2,"{3} total conditional mass")
    e=positive(1-q,"{3} survival")
    Hout=positive((u1-4*q)/e,"{3} exit1")
    Cout=positive(3*q/e,"{3} exit2")
    survival=s*e/scale
    positive(survival,"cycle survival");positive(1-survival,"cycle absorption")
    return [Hout-H,Cout-C],dict(H=H,C=C,cycle_survival=survival,p_2=p,q_3=q)
centers=[
  ".00322337295643428846997647576943424720928127537188910139",
  ".00305540586879786015527995453169184234722817669576676080"]
center=[D(q) for q in centers]
rad=S//10**30
box=[D((x.v[0]-rad,x.v[1]+rad),tuple(val(int(i==j)) for i in range(2))) for j,x in enumerate(center)]
F,values=gain(*box)
F0,_=gain(*center)
J=[g.g for g in F]
def tmul(A,B): return [[add(mul(A[i][0],B[0][j]),mul(A[i][1],B[1][j])) for j in range(2)] for i in range(2)]
def det(A):return sub(mul(A[0][0],A[1][1]),mul(A[0][1],A[1][0]))
assert not det(J)[0]<=0<=det(J)[1]
J0=[[((q[0]+q[1])//2,)*2 for q in p] for p in J]
d0=det(J0)
U=[[div(J0[1][1],d0),div(neg(J0[0][1]),d0)],[div(neg(J0[1][0]),d0),div(J0[0][0],d0)]]
# Pick a single fixed preconditioner, not an interval family of maps.
U=[[((q[0]+q[1])//2,)*2 for q in p] for p in U]
assert not det(U)[0]<=0<=det(U)[1]
G=tmul(U,J)
G=[[sub(val(int(i==j)),G[i][j]) for j in range(2)] for i in range(2)]
T=[]
for i in range(2):
    assert sum(max(abs(q[0]),abs(q[1])) for q in G[i])<S
    f0=neg(add(mul(U[i][0],F0[0].v),mul(U[i][1],F0[1].v)))
    out=add(f0,add(mul(G[i][0],(-rad,rad)),mul(G[i][1],(-rad,rad))))
    assert -rad<out[0]<=out[1]<rad,(i,flt(D(out)))
    T.append(flt(D(out)))
print(json.dumps(dict(status="PASS",radius="1e-30",mapped_deviations=T,determinant=flt(D(det(J))),**{k:flt(v) for k,v in values.items()}),indent=2))
