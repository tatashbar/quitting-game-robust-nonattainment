#!/usr/bin/env python3
"""Exact cover by boxes, game 201/9668: at a reached date no player quits with probability one.
For each player assumed to quit with probability one, the cube [0,1]^3 of the quit probabilities of the
other three players is covered by boxes; on each box some player gains more than 1/5 by changing its
action at that date. Usage: python3 cover_no_certain_quitter.py payoffs_201_9668.json"""
import argparse
import hashlib
import pathlib
import json
from fractions import Fraction as F
from itertools import product
from math import prod
parser=argparse.ArgumentParser()
parser.add_argument('fixture',nargs='?',default='payoffs_201_9668.json')
args=parser.parse_args()
doc=json.loads(pathlib.Path(args.fixture).read_text())
raw=doc['raw_absorbing_payoffs']
assert hashlib.sha256(json.dumps(raw,separators=(',',':')).encode()).hexdigest()=='8a0fd19fbede51ca1d36d228c244f0b42a2721cef94d04f6a7d4279f8ceb630c'
assert doc['game']=={'seed':201,'id':9668} and len(raw)==15
r=dict(enumerate([tuple(k-raw[(1<<i)-1][i] for i,k in enumerate(v)) for v in raw],1))
def calc(i,eps):
 I=[j for j in range(4) if i!=j]; bit=1<<i
 qs={j:{m:r[m|bit|1<<j][j]-r[m|bit][j] for m in range(16) if not m&(bit|1<<j)} for j in I}
 floor=min(r[m][i] for m in r if m&bit)
 g={m:(r[m][i] if m else floor)-r[m|bit][i] for m in range(16) if not m&bit}
 # All expectations are multi-affine, so the corners bound them exactly.
 def at(theta,c,included):
  return sum(v*prod(theta[j] if (m>>j)&1 else 1-theta[j] for j in included) for m,v in c.items())
 todo=[((F(0),)*3,(F(1),)*3,0)]
 count={j:0 for j in I};count['G']=0; depth=0
 while todo:
  L,U,d=todo.pop();depth=max(depth,d)
  V=[dict(zip(I, P)) for P in product(*zip(L,U))]
  if min(at(th,g,I) for th in V)>eps:
   count['G']+=1
   continue
  denied=False
  for k,j in enumerate(I):
   z=[at(th,qs[j],[t for t in I if t!=j]) for th in V]
   if (1-U[k])*min(z)>eps or L[k]*(-max(z))>eps:
    count[j]+=1
    denied=True
    break
  if denied:continue
  if d>=30:
   return None,L,U,d,count
  k=max(range(3),key=lambda k:U[k]-L[k]);m=(L[k]+U[k])/2
  P=list(U);P[k]=m;Q=list(L);Q[k]=m
  todo.extend([(L,tuple(P),d+1),(tuple(Q),U,d+1)])
 return count,depth
eps=F(1,5)
expected=[({1:3,2:4,3:5,'G':3},6),
          ({0:7,2:15,3:4,'G':10},8),
          ({0:4,1:4,3:3,'G':3},6),
          ({0:4,1:8,2:2,'G':5},9)]
out=[calc(i,eps) for i in range(4)]
assert out==expected
assert sum(sum(count.values()) for count,_ in out)==84
for i,(counts,depth) in enumerate(out):
 print(f"certain={i} leaves={sum(counts.values())} depth={depth} boxes_by_gaining_player={counts}")
print("PASS: for each player quitting with probability one, on every box some player (G: that player) gains more than 1/5 by changing its action, whatever the values after the date")
