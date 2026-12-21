"""Replay the phase split and the negative-progression sharp boundary."""

from fractions import Fraction as F
import json

from aligned_network import require
from finite_flux import orbit, shortcut


def signed(c,d):
    return (c+d//2)%d-d//2


def phase_checks(d):
    tests=0
    small=0
    for c in range(-d//2+1,d//2+1):
        if not c:
            continue
        for b in range(3):
            c1=signed(c*3**b*pow(4,-1,d),d)
            if max(abs(c),abs(c1))*32<=d:
                require(4*c1==c*3**b)
                small+=1
        ell=(((abs(c)&-abs(c)).bit_length()-1)//2)
        z=c//4**ell
        require(z%4!=0)
        for w in range(2*ell+1):
            for t in range(1,5):
                for u in range(2*t+1):
                    n=3**(w+u)
                    a=F(signed(c*n*pow(4,-ell-t,d),d),d)
                    b=F(c*n,d*4**(ell+t))-F(z*n*pow(d,-1,4**t)%4**t,4**t)
                    require((a-b).denominator==1)
                    tests+=1
    return {"d":d,"exact_small_pairs":small,"split_checks":tests}


def transport(g):
    q=len(g)
    def old(i):
        return g[i%q]
    out=[F(old(2*i)+(3*old((2*i-1)//3) if i%3==2 else 0),2)
         for i in range(3*q)]
    require(sum(out)==3*sum(g))
    return out


def boundary_test(D,R,L,H):
    d=2**D-1
    q=d*3**(D-1)
    require(2*R<=L and H*d<=R)
    md=D*(D+1)//2
    G=[F() for _ in range(q)]
    a=[0]*(d-1)+[d]
    for r in range(D):
        for i in range(q):
            G[i]+=F((D-r)*a[i%len(a)],md)
        a=transport(a)
    require(sum(G)==q and min(G)>=0)
    out=transport(G)
    h=[x-G[i%q] for i,x in enumerate(out)]
    require(sum(h)==0)
    def charge(i):
        return h[i%(3*q)]/i

    step,W=orbit(L)
    total,boundary=shortcut(W,G,R)
    require(total==boundary)
    first=sum((max(charge(i),F()) for i in range(1,H*d)),F())
    early=sum((charge(i)*W(i) for i in range(1,H*d)),F())
    rest=sum((charge(i)*W(i) for i in range(H*d,R+1)),F())
    require(early<=first and early+rest==total)
    modified=[]
    for add,ray in [(1,True),(-1,False),(5,False)]:
        _,weight=orbit(L,add,ray)
        a,b=shortcut(weight,G,R)
        modified.append({"add":add,"ray":ray,"boundary_changed":a!=b})
    def floor6(x):
        return (x*10**6)//1
    return {"D":D,"H":H,"input_modulus":d,"G_modulus":q,
            "R":R,"cap":L,"boundary_exact":total==boundary,
            "first_positive_floor_millionths":floor6(first),
            "actual_first_floor_millionths":floor6(early),
            "actual_rest_floor_millionths":floor6(rest),
            "actual_full_floor_millionths":floor6(total),
            "altered_rules":modified}


def main():
    return {"phase":[phase_checks(d) for d in (31,127,511,2047)],
            "sharp_cutoffs":[boundary_test(3,96,512,2),
                             boundary_test(5,384,1536,3),
                             boundary_test(5,1536,6144,4)]}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
