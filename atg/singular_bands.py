"""Exact cylinder checks on signed last-trit tests and dyadic lifts."""
from collections import defaultdict
from fractions import Fraction as F
import json
from aligned_network import require
from spectral_penalty import gap_words


def trit(x,mod):
    return (x.numerator*pow(x.denominator,-1,mod))%mod


def agreeing(a,r,p,P):
    gaps=[]
    remain=p
    for i in range(r,1,-1):
        rem=P-3**(i-1)
        require(rem>0)
        e=(rem & -rem).bit_length()-1
        gaps.append(e)
        P=rem>>e
        remain-=e
    require(P==1 and remain>=1)
    gaps.append(remain)
    j=0
    for e in gaps:
        for b in range(e):
            if a%2!=int(b==0):
                return j
            a=(3*a+1)//2 if b==0 else a//2
            j+=1
    return j


def check(a,n=18,l=2,u=5,cut=15):
    Q=3**n
    mod=3**(n+u)
    bottom=3**(n+l-1)
    amp=F(1,u-l+1)
    ids={}
    dates=defaultdict(set)
    signed=defaultdict(F)
    kept=expected=F()
    for r in range(l,u+1):
        sign=(-1)**r
        scale=3**(n+r)
        for p,P in gap_words(r,cut):
            z=(a*3**r+P)/(1<<p)
            c=trit(z,bottom)
            require(c not in ids or ids[c]==z)
            ids[c]=z
            dates[c].add(r)
            mass=amp/(1<<p)
            kept+=mass
            d=z.denominator.bit_length()-1
            require(z.denominator==1<<d)
            if a.denominator==1:
                # Decode the original gaps, then replay the legal prefix.
                require(agreeing(a.numerator,r,p,P)==p-d)
                require(0<=d<=p)
                if a.numerator%2==0:
                    require(d==p)
            expected-=mass*((-1)**(p-d))
            first=trit(z,scale)
            second=(first+3**(n+r-1)*pow(2,-p,scale))%scale
            require(first!=second and (first-second)%(scale//3)==0)
            for t in range(3**(u-r)):
                signed[first+t*scale]+=mass*sign/3**(u-r)
                signed[second+t*scale]-=mass*sign/3**(u-r)
    def test(y):
        z=ids[y%bottom]
        d=z.denominator.bit_length()-1
        diff=(y-trit(z,mod))%mod
        for r in range(l,u+1):
            j=diff//3**(n+r-1)%3
            if j:
                return (-1)**(d+r)*(1 if j==1 else -1)
        return 0
    norm=sum(map(abs,signed.values()),F())
    witness=sum((test(y)*b for y,b in signed.items()),F())
    require(witness==expected and abs(witness)<=norm<=2*kept)
    if a.denominator!=1:
        require(norm==2*kept and all(len(s)==1 for s in dates.values()))
    return {"n":n,"dates":[l,u],"maximum_clock":cut,"center":str(a),
            "signed_rule":"(-1)^r/(u-l+1)",
            "retained_mass":str(kept),"retained_norm":str(norm),
            "witness":str(witness),"full_norm_lower":str(norm-2*(1-kept)),
            "centers_at_multiple_dates":sum(len(s)>1 for s in dates.values())}


if __name__=="__main__":
    Q=3**18
    a=-F(Q%64,32)
    require(trit(a,Q)%2==0)
    print(json.dumps([check(x) for x in (F(-1),F(1),F(0),a)],indent=2))
