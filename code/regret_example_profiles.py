#!/usr/bin/env python3
"""Exact rational best responses against a finite repeating profile of quit probabilities, game
201/9668: regret at the first date of the period and at every date, for each player.
Usage: python3 regret_example_profiles.py example_period52.json example_period79.json example_period107.json
(reads payoffs_201_9668.json in this folder)"""
import itertools,json,sys
from pathlib import Path
from fractions import Fraction as F

def terminal_table():
    j=json.loads(Path(__file__).with_name('payoffs_201_9668.json').read_text())
    assert j['game']=={'seed':201,'id':9668}
    r=j['normalized_absorbing_payoffs']
    assert r==[[x-1 for x in row] for row in j['raw_absorbing_payoffs']]
    return [None]+r

def forward(w,b,s):
    """Terminal absorption rewards and surviving mass from phase zero."""
    total, reach=F(0),F(1)
    for x,y in zip(b,s):
        total+=reach*x
        reach*=y
    assert 0 <= reach < 1
    return total+w*reach,reach

def verify(j):
    den=int(j['denominator'])
    assert den>0 and j['repeat'] is True and j['game']=='201/9668'
    r=terminal_table()
    p=[tuple(F(int(x),den) for x in row['numerators']) for row in j['rows']]
    N=len(p)
    assert N==j['period']>0 and all(len(z)==4 and all(0<=x<1 for x in z) for z in p)
    regret=F(0); worst=(0,0)
    start_regret=F(0)
    for i in range(4):
        U,H=[],[]; B,S,Q=[],[],[]
        for z in p:
            b=q=F(0); s=F(1); o=[k for k in range(4) if k!=i]
            for k in o:s*=1-z[k]
            for bits in itertools.product([0,1],repeat=3):
                m=0; weight=F(1)
                for k,a in zip(o,bits):
                    if a: m|=1<<k
                    weight*=z[k] if a else 1-z[k]
                if m: b+=r[m][i]*weight
                q+=r[m|(1<<i)][i]*weight
            B.append(b); S.append(s); Q.append(q)
            U.append(z[i]*q+(1-z[i])*b)
            H.append((1-z[i])*s)
        # Honest value and Never-deviation value at phase zero, respectively.
        hu,hs=forward(0,U,H); eu,es=forward(0,B,S)
        V0=hu/(1-hs); E=eu/(1-es)
        # A fixed first departure date beyond the first period interpolates
        # between the corresponding first-period deviation and Never.
        # Thus enumerating the first period and Never gives the exact B0.
        b0=E; reach=F(1); rewards=F(0)
        for t in range(N):
            b0=max(b0,rewards+reach*Q[t])
            rewards+=reach*B[t];reach*=S[t]
        start_regret=max(start_regret,b0-V0)
        # Backward induction over one period from the verified boundary.
        bt,vt=b0,V0
        for t in range(N-1,-1,-1):
            bt=max(Q[t],B[t]+S[t]*bt)
            vt=U[t]+H[t]*vt
            if bt-vt>regret: regret=bt-vt; worst=(t,i)
        assert (bt,vt)==(b0,V0)
    eps=F(j['requested_epsilon'])
    assert 0 <= regret < eps
    def outward(x,places=18):
        c=10**places
        y=-((-x.numerator*c)//x.denominator)
        return f"{y//c}.{y%c:0{places}}"
    return dict(epsilon=str(eps),period=N, all_phase_regret_upper=outward(regret),
                start_regret_upper=outward(start_regret),worst_phase=worst[0],worst_player=worst[1],
                verified="strictly below requested epsilon by exact rational comparison")

for f in sys.argv[1:]:
    print(json.dumps(verify(json.loads(Path(f).read_text()))))
