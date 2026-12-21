"""Exact small cutoffs, signs and compact transfers. No logarithms needed."""

from fractions import Fraction as F
from math import isqrt
import json

from aligned_network import require
from finite_flux import orbit


def floors(z):
    return (z*10**6)//1


def check(D,H,ell):
    q=2**D
    M=D*(D+1)//2
    A=H*q
    cut=[isqrt(A*A*4**j//3**j) for j in range(D+1)]
    Z=cut[-1]
    rho=[1] if ell==0 else [0,1,2]
    require(ell in (0,1) and sum(rho)==len(rho))
    L=(Z+1)*3**D//2**D+1
    step,W=orbit(L)
    u=[F()]*(Z+1)
    for m in range(1,Z//(q-1)+1):
        for b in range(1,m+1):
            x=m*q-b
            if 1<=x<=Z:
                u[x]+=F(q,m)

    # Each inverse shortcut is positive, and no ancestor of y at date j
    # exceeds 2^j y. The scalar normalization includes 2^D.
    fixed=[0]*(Z+1)
    moving=[0]*(Z+1)
    delta=[[F()]*(Z+1) for _ in range(2)]
    counts=[0,0]
    for x in range(1,(Z<<D)+1):
        y=x
        amp=1
        rx=rho[x%len(rho)]
        if x<=Z:
            moving[x]-=rx*q*sum(x>cut[j] for j in range(1,D+1))
        if not rx and x>Z:
            continue
        for j in range(1,D+1):
            if y%2:
                amp*=3
                y=(3*y+1)//2
            else:
                y//=2
            if y>(Z<<(D-j)):
                break
            if y<=Z and x>Z:
                fixed[y]+=rx*amp*(1<<(D-j))
            if x>cut[j]:
                if y<=Z:
                    moving[y]+=rx*amp*(1<<(D-j))


            if x<=Z and u[x] and y<=Z:
                for i,z in enumerate((Z,cut[j])):
                    if x<=z and y<=z:
                        delta[i][x]-=u[x]
                        delta[i][y]+=u[x]*F(amp,1<<j)
                        counts[i]+=1

    if D==6:
        def inv(y,j,z):
            if not j:
                return rho[y%len(rho)]*int(y>z)
            pos=inv(2*y,j-1,z)
            if y%3==2:
                pos+=3*inv((2*y-1)//3,j-1,z)
            return pos
        for y in range(1,Z+1):
            require(fixed[y]==sum(inv(y,j,Z)*(1<<(D-j))
                                  for j in range(1,D+1)))
            require(moving[y]==sum(inv(y,j,cut[j])*(1<<(D-j))
                                   -q*rho[y%len(rho)]*int(y>cut[j])
                                   for j in range(1,D+1)))

    cases=[]
    for i,h in enumerate((fixed,moving)):
        change=delta[i]
        # Upper and lower coefficients from compact changes must cancel
        # once all their actual internal transitions have been charged.
        pos=neg=F()
        for y in range(1,Z+1):
            value=change[y]*W(y)/(M*y)
            pos+=max(value,0)
            neg+=min(value,0)
        require(pos==-neg)
        below=full=err=model=F()
        for y in range(1,Z+1):
            terms=(sum(y<=cut[j] for j in range(1,D+1)) if i
                   else sum(y>cut[D-j] for j in range(1,D+1)))
            z=F(terms*rho[y%len(rho)],M*y) if y>=A else F()
            cost=F(h[y],q*M*y)
            if y<A:
                below+=abs(cost)
            else:
                full+=cost
                model+=z
                err+=abs(cost-z)
        cases.append({"cutoff":"moving" if i else "fixed",
                      "compact_transfers":counts[i],
                      "compact_W_balance_exact":pos==-neg,
                      "compact_W_positive_floor6":floors(pos),
                      "below_absolute_floor6":floors(below),
                      "inside_signed_floor6":floors(full),
                      "integer_profile_floor6":floors(model),
                      "inside_profile_error_floor6":floors(err)})
    return {"D":D,"H":H,"rho_depth":ell,"A":A,"Z_floor":Z,
            "cut_floors":cut,"compact_check_cap":L,"cases":cases}


if __name__=="__main__":
    print(json.dumps([check(6,2,0),check(7,2,1),check(8,2,0)],indent=2))
