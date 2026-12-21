"""Finite gap words and the obstruction to smoothing a trit impulse."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
from math import comb
from aligned_network import require


def gap_words(r,cut):
    # The odd inverse positions are 1-based. The final one fixes the clock.
    for pos in combinations(range(1,cut+1),r):
        p=pos[-1]
        P=sum(3**i << (p-t) for i,t in enumerate(pos))
        yield p,P


def row(r,n,a,cut):
    q=3**n
    d=3**r
    mod=q*d
    clocks=defaultdict(lambda:defaultdict(int))
    rho=defaultdict(int)
    atom=defaultdict(int)
    chosen=defaultdict(int)
    total=0
    for p,P in gap_words(r,cut):
        y=((P+d*a)*pow(2,-p,mod))%mod
        b=y%d
        require(((y<<p)-P)%(d*q)==(d*a)%(d*q))
        v=1<<(cut-p)
        clocks[b][p]+=v
        rho[b]+=v
        atom[y]+=v
        total+=v
        if p%2:
            chosen[y]+=v
    require(total==sum(comb(t-1,r-1)<<(cut-t) for t in range(r,cut+1)))
    require(all(y%3 for y in atom))
    # For each b, translating the starting point by one trit period q/3
    # changes the final trit but preserves all preceding trits.
    for p,P in gap_words(r,cut):
        y=((P+d*a)*pow(2,-p,mod))%mod
        z=((P+d*(a+q//3))*pow(2,-p,mod))%mod
        require(y!=z and (y-z)%(mod//3)==0)
    # Total variation between the two subprobabilities of equal mass.
    overlap=sum(min(q*t,rho[y%d]) for y,t in atom.items())
    gap=F(total*q-overlap,q<<cut)
    require(gap>=F(total,1<<cut)-F(len(atom),q))
    success=F(sum(max(v.values()) for v in clocks.values()),1<<cut)
    require(success<=F(total,1<<cut))
    require(sum(chosen.values())==sum(sum(t for p,t in v.items() if p%2)
                                        for v in clocks.values()))
    return {"trits":n,"odd_steps":r,"clock_limit":cut,
            "impulse_representative":a,"retained_probability":str(F(total,1<<cut)),
            "clock_guess_retained_mass":str(success),
            "impulse_support":len(atom),"twice_tv_on_retained":str(2*gap),
            "twice_tv_floor_millionths":(2*gap*10**6)//1}


if __name__=="__main__":
    print(json.dumps([row(r,9,a,4*r) for r in range(1,6) for a in (-1,1)],
                     indent=2))
