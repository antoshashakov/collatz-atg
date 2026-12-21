"""Integer upper checks for the doubling correlations of a trit block."""
import json
from aligned_network import require

SCALE=10**8


def correlation(n,M,j,step):
    Q=3**n
    q=3**j
    require(Q>=M>=1 and q*q>=M and 0<j<=n and step%3!=0)
    P=(M.bit_length()-1)//4
    require(2**(4*P)<=M<2**(4*(P+1)))
    def bound(u):
        u=u%q
        u=min(u,q-u)
        require(u>0)
        return min(SCALE,(q*SCALE+M*u-1)//(M*u))
    # All primitive frequencies after the step permutation.
    ks=[u for u in range(q) if u%3]
    w=[bound(step*u) for u in ks]
    require(sorted(w)==sorted(bound(u) for u in ks))
    c=[]
    for p in range(P+1):
        v=sum(a*bound((step*u)<<p) for u,a in zip(ks,w))
        require(v==sum(bound(u)*bound(u<<p) for u in ks))
        c.append(v)
    D=q*SCALE**2
    def price(v):
        return (10**6*M*v+D-1)//D
    total=2*sum(c)-c[0]
    require(total*M<=100*D)
    return {"n":n,"block":M,"level":j,"step":step,
            "absolute_shift_limit":P,
            "nonnegative_shift_bound_over_H_ceil_millionths":list(map(price,c)),
            "both_signs_bound_over_H_ceil_millionths":price(total)}


if __name__=="__main__":
    print(json.dumps([correlation(*row) for row in [
         (8,729,4,-1),(8,729,8,11),(10,8192,10,37),
         (10,8192,9,5),(10,16384,10,2)]],indent=2))
