"""Exact primal and dual certificates for the first trit flux programs."""
from fractions import Fraction as F
import json

from aligned_network import require

# The lists specify free coordinates of the dual vector and its upper endpoints.
# Other coordinates are at the lower endpoint. The n=2 basis is degenerate.
BASIS = {
    2: ([0,1],[2,4,8]),
    3: ([2,5,8,10,11,13,18,24],[17,20,22,26]),
    4: ([2,3,5,11,12,14,17,22,24,28,29,32,33,35,36,38,40,42,47,49,53,54,64,65,68,75],
        [8,10,13,20,26,37,44,56,59,66,71,74,76,80]),
    5: ([2,4,11,13,17,22,24,26,28,29,35,38,40,41,42,47,48,53,56,65,67,68,71,74,75,
         80,81,82,83,84,89,90,92,95,96,98,101,110,116,119,120,125,128,138,140,143,
         144,146,149,150,155,157,167,168,172,173,176,179,183,184,188,189,191,194,
         195,197,199,200,207,209,212,213,215,216,218,221,227,229,230,240],
        [3,5,8,10,20,59,76,91,94,103,107,118,121,134,137,152,161,164,175,182,190,
         201,202,206,225,233,236,238,242])
}


def solve(rows,values):
    d=len(rows)
    M=[list(map(F,row))+[F(b)] for row,b in zip(rows,values)]
    require(len(M)==d)
    for j in range(d):
        p=next(i for i in range(j,d) if M[i][j])
        M[j],M[p]=M[p],M[j]
        a=M[j][j]
        M[j][j:]=[x/a for x in M[j][j:]]
        for i in range(j+1,d):
            if M[i][j]:
                a=M[i][j]
                M[i][j:]=[x-a*y for x,y in zip(M[i][j:],M[j][j:])]
    res=[F(0)]*d
    for j in reversed(range(d)):
        res[j]=M[j][-1]-sum(M[j][i]*res[i] for i in range(j+1,d))
    return res


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def defect(n):
    q,m=3**n,3**(n-1)
    B=[[0]*m for _ in range(q)]
    den=2**(2*m)-1
    for e in range(1,2*m+1):
        v=pow(2,-e,q)
        for x in range(m):
            B[(3*x+1)*v%q][x]+=3*(1<<(2*m-e))
    for x in range(m):
        require(sum(B[y][x] for y in range(q))==3*den)
        for y in range(q):
            direct=3*den*int(y%3==2 and ((2*y-1)//3)%m==x)
            require(2*B[y][x]-B[(2*y)%q][x]==direct)
    for y in range(q):
        B[y][y%m]-=den
    return B,den


def test(n):
    q,m=3**n,3**(n-1)
    B,den=defect(n)
    free,upper=BASIS[n]
    require(len(free)==m-1 and not set(free)&set(upper))
    lo=-2*n*n
    hi=[-lo+(F(q,x) if x%2 else 0) for x in range(q)]
    z=[hi[i] if i in upper else F(lo) for i in range(q)]
    for i in free:
        z[i]=F(0)
    rhs=[-sum(z[i]*B[i][x] for i in range(q)) for x in range(m)]
    eq=[[B[i][x] for i in free]+[-3*den] for x in range(m)]
    a=solve(eq,rhs)
    for i,v in zip(free,a):
        z[i]=v
    lam=a[-1]
    require(all(lo<=v<=u for v,u in zip(z,hi)))
    require(all(sum(z[i]*B[i][x] for i in range(q))==3*den*lam for x in range(m)))
    g=solve([B[i] for i in free]+[[1]*m],[0]*(m-1)+[m])
    def cost(f):
        h=[dot(row,f)/den for row in B]
        return sum(max(lo*v,u*v) for v,u in zip(h,hi))/q
    require(sum(g)==m and cost(g)==lam)
    raw=cost([F(1)]*m)
    require(raw>=lam)
    return {"n":n,"optimum":str(lam),"floor_millionths":int(lam*10**6),
            "trial_one_floor_millionths":int(raw*10**6),"free":len(free),
            "upper":len(upper),"nonnegative_primal":min(g)>=0}


if __name__=="__main__":
    print(json.dumps([test(n) for n in BASIS],indent=2))
