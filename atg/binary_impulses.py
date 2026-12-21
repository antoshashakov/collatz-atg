"""Exact grouped positive costs and a fixed branch excluding high valuations."""
from fractions import Fraction as F
import json
from aligned_network import require


def v2(x):
    require(x>0)
    return (x & -x).bit_length()-1


def price(x,q):
    z=(3*x+1)//2
    if x<q and z%2:
        z+=3*q
    return v2(z)


def check(n):
    Q=3**n
    q=Q//3
    den=(1<<(2*q))-1
    t=0
    while 4**(t+1)<=Q:
        t+=1
    star=(4**t-1)//3
    count=0
    best=None
    peak=None
    for x in range(1,2*q,2):
        z=(3*x+1)//2
        J=price(x,q)
        if J>=6:
            count+=1
            y=(z*pow(8,-1,q))%q
            if y%2==0:
                y+=q
            require(q<y<2*q and price(y,q)<=1)

        # At a fixed exponent each pulse goes to one residue mod Q.
        # Sum a complete exponent period and include all its repeats.
        b=0
        m=0
        result=F()
        y=3*x+1
        for e in range(1,2*q+1):
            y=(y*pow(2,-1,Q))%Q
            if y%2==0:
                continue
            idx=((y<<e)-(3*x+1))//(2*Q)
            require(idx==m and 0<=m<1<<(e-1))
            require(((3*x+1)+2*Q*m)==y<<e)
            require(e==1+v2(z+Q*m))
            term=F(Q,y*(1<<e))
            result+=term*F(den+1,den)
            if m==0 or (x<q and m==1):
                require(3*(x+2*q*m)+1<=4*Q)
                result-=term
            m+=1<<(e-1)
            b+=1
        require(b>0 and F(1,8<<J)<=result<=F(1,1<<J))
        if x==star:
            chosen=result
            require(result<F(8,Q))
        best=result if best is None else min(best,result)
        peak=result if peak is None else max(peak,result)
    return {"n":n,"Q":Q,"odd_representatives":q,"J_at_least_six":count,
            "star":star,"star_positive_floor_millionths":(10**6*chosen)//1,
            "minimum_floor_millionths":(10**6*best)//1,
            "maximum_floor_millionths":(10**6*peak)//1}


if __name__=="__main__":
    print(json.dumps([check(n) for n in range(2,7)],indent=2))
