"""Exact signed boundary identities. No floating-point or external dependencies."""
from fractions import Fraction as F
import json

from aligned_network import require
from trit_flux import defect, dot


def orbit(L,add=1,ray=False):
    changes = {}
    v=5
    while ray and v<=L:
        t=(3*v+1)//2
        z=t-(t%2==0)
        if t!=z:
            changes[v]=z
        v=z
    def step(x):
        if x in changes:
            return changes[x]
        return (3*x+add)//2 if x%2 else x//2

    cache={}
    def weight(x):
        z=x
        path={}
        while z<=L and z not in path and z not in cache:
            path[z]=True
            z=step(z)
        r=cache.get(z,F(int(z>L)))
        for y in reversed(path):
            if y%2:
                r *= F(3*y,2*step(y))
            cache[y]=r
        return r
    return step,weight


def weighted_sum(W,B,f=lambda x:1):
    return sum((f(x)*W(x)/x for x in range(1,B+1)),F())


def shortcut(W,g,R):
    """Whole-integer identity on all trit classes including zero."""
    G=lambda x:g[x%len(g)]
    G2=lambda x:G(2*x)
    def h(x):
        q=G2(x)
        if x%3==2:
            q+=3*G((2*x-1)//3)
        return F(q,2)-G(x)
    s=weighted_sum(W,R,h)
    B=(2*R-1)//3
    boundary=(weighted_sum(W,R,G2)/2-weighted_sum(W,R,G)
              +weighted_sum(W,B,G)-weighted_sum(W,B//2,G2)/2)
    return s,boundary


def odd_check(n,L,R,b0):
    """Equation (5) before replacing the multiplier by its average."""
    q,m=3**n,3**(n-1)
    D,den=defect(n)
    require((R<<b0)<=L)
    step,W=orbit(L)
    def run(g):
        G=lambda x:g[x%m]
        h=[F(dot(row,g),den) for row in D]
        S=sum((h[x%q]*W(x)/x for x in range(1,R+1,2)),F())
        direct=bound=F()
        for b in range(1,b0+1):
            for y in range(1,R+1,2):
                if ((y<<b)-1)%3:
                    continue
                x=((y<<b)-1)//3
                require(step(x)==y<<(b-1))
                v=F(3,1<<b)*G(x)*W(y)/y
                direct+=v
                if x<=R:
                    direct-=G(x)*W(x)/x
                if x>R:
                    bound+=v
            for y in range(R+1,((3*R+1)>>b)+1):
                if y%2==0 or ((y<<b)-1)%3:
                    continue
                x=((y<<b)-1)//3
                direct-=G(x)*W(x)/x
                bound-=F(3,1<<b)*G(x)*W(y)/y
        require(direct==bound)
        return S,bound
    values=[]
    for j in range(m):
        g=[0]*m
        g[j]=m
        values.append(run(g))
    v=run([1]*m)
    require(tuple(sum(a,F())/m for a in zip(*values))==v)
    def floor6(z):
        return (10**6*z)//1
    return {"n":n,"cap":L,"R":R,"gaps_through":b0,"impulses":m,
            "S_min_floor_millionths":floor6(min(a for a,b in values)),
            "S_max_floor_millionths":floor6(max(a for a,b in values)),
            "S_mean_floor_millionths":floor6(v[0]),
            "short_mean_floor_millionths":floor6(v[1])}


def control(L,add,ray):
    step,W=orbit(L,add,ray)
    errors=0
    samples=[]
    m=9
    for B in (32,64,128,256):
        R=3*B//2
        values=[]
        for j in range(m):
            g=[0]*m
            g[j]=m
            a,b=shortcut(W,g,R)
            errors+=int(a!=b)
            values.append(a)
        a,b=shortcut(W,[1]*m,R)
        require(sum(values,F())==m*a)
        require(b==weighted_sum(W,B)-(weighted_sum(W,R)+weighted_sum(W,B//2))/2)
        samples.append([B,(a*10**6)//1])
    if add==1 and not ray:
        require(errors==0)
    else:
        require(errors>0)
    return {"odd_add":add,"planted_ray":ray,"cap":L,
            "mismatches":errors,"shortcut_B_floor_millionths":samples}


def main():
    return {"odd_boundaries":[odd_check(3,3072,128,4),
                              odd_check(3,3072,256,3)],
            "shortcut_controls":[control(1536,d,r) for d,r in
                       [(1,False),(1,True),(-1,False),(5,False)]]}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
