"""Two-place clock-volume tests. Uses only exact integers, Python 3.10+."""
from collections import Counter
from itertools import combinations
from math import gcd
import json

from aligned_network import require


def determinant(A):
    """Bareiss elimination with row exchanges."""
    B = [list(r) for r in A]
    d = len(B)
    if d==0:
        return 1
    sign, piv = 1, 1
    for i in range(d-1):
        p = next((j for j in range(i,d) if B[j][i]), None)
        if p is None:
            return 0
        if p!=i:
            B[i],B[p]=B[p],B[i]
            sign=-sign
        for j in range(i+1,d):
            for k in range(i+1,d):
                z = B[j][k]*B[i][i]-B[j][i]*B[i][k]
                q,r = divmod(z,piv)
                require(r==0)
                B[j][k]=q
        piv=B[i][i]
    return sign*B[-1][-1]


def minors(A):
    if not A:
        yield 1
        return
    for cols in combinations(range(len(A[0])),len(A)):
        yield determinant([[r[i] for i in cols] for r in A])


def ray(x,n,d=1):
    y,t = [x],[0]
    for _ in range(n):
        u=3*y[-1]+d
        e=(u & -u).bit_length()-1
        require(e>=1)
        y.append(u>>e)
        t.append(t[-1]+e)
    return y,t


def growth_ray(x,n):
    y,t = [x],[0]
    for _ in range(n):
        u=(3*y[-1]+1)//2
        y.append(u-(u%2==0))
        t.append(t[-1]+1)
    return y,t


def clock_rows(J,t,h,g):
    def displacement(s):
        return [t[j+s]-t[j] for j in J]

    def row(s):
        z = displacement(s)
        return [1<<(x-min(z)) for x in z]

    m = min(displacement(g))
    lo = [int(v==m) for v in displacement(g)]
    signs = [(-1 if v&1 else 1) for v in displacement(-h-1)]
    rows = [row(s) for s in range(-h,g)]
    return rows,lo,signs,m,row(-h-1)


def characterize(Y,J,t,h,g):
    rows,lo,signs,m,extra=clock_rows(J,t,h,g)
    hankel = [r[1:] for r in [extra]+rows]
    full = any(minors(hankel))
    basis = []
    for r in rows:
        if any(minors(basis+[r])):
            basis.append(r)
    z = list(minors(basis))
    G = gcd(*z)
    require(G>0)
    H2 = sum((u//G)**2 for u in z)

    def wedge(row):
        v = list(minors(basis+[row]))
        require(all(a%G==0 for a in v))
        return [a//G for a in v]

    A,E,F = wedge(Y),wedge(lo),wedge(signs)
    M = (1<<m)*3**h
    places = (all((a-(b<<m))%(2<<m)==0 for a,b in zip(A,E))
              and all((a-b*3**h)%(3**(h+1))==0 for a,b in zip(A,F)))
    at2,at3 = any(b%2 for b in E),any(b%3 for b in F)
    Q = M*(1 if at2 else 2)*(1 if at3 else 3)
    W2 = sum(u*u for u in A)
    variance = len(Y)*sum(y*y for y in Y)-sum(Y)**2
    require(W2*len(Y)<=H2*variance)
    return {"rows":len(rows),"basis":len(basis),"hankel_full":full,
            "primitive_gcd":G,"height_squared":H2,"modulus":M,
            "wedge_squared":W2,"wedge_nonzero":bool(W2),"exact_at_2":at2,
            "exact_at_3":at3,"improved_modulus":Q,"local_identities":places,
            "lower_ok":W2>=Q*Q or not (full or at2 or at3)}


def replay(d):
    hist=Counter()
    first=None
    for x in range(1,258,2):
        Y,t = ray(x,19,d)
        for h,g in ((0,3),(1,2),(2,2),(3,1),(3,3)):
            u = h+1
            J = list(range(u,u+h+g+2))
            r=characterize([Y[j] for j in J],J,t,h,g)
            hist["tests"]+=1
            for key in ("hankel_full","wedge_nonzero","exact_at_2","exact_at_3"):
                hist[key]+=int(r[key])
            hist["nontrivial_gcd"]+=int(r["primitive_gcd"]>1)
            hist["extra_valuation_with_nonzero"]+=int(
                r["wedge_nonzero"] and r["improved_modulus"]>r["modulus"])
            hist["local_mismatches"]+=int(not r["local_identities"])
            if d==1:
                require(r["local_identities"] and r["lower_ok"])
                if (first is None and r["hankel_full"] and h==2 and g==2
                    and r["exact_at_2"] and r["exact_at_3"]):
                    first=dict(x=x,h=h,g=g,**r)
    return {"add":d,"counts":dict(hist),"first_double_witness":first}


def paired():
    # Find four distinct clock histories giving an equality of pair sums.
    h,g=1,2
    Y,t=ray(27,43)
    J=list(range(h+1,len(t)-g))
    A,I,L,m,_=clock_rows(J,t,h,g)
    cols=list(zip(*A))
    seen={}
    for a,b in combinations(range(len(J)),2):
        p=tuple(x+y for x,y in zip(cols[a],cols[b]))
        for c,d in seen.get(p,()):
            if len({cols[j] for j in (a,b,c,d)})!=4:
                continue
            def diff(row):
                return row[a]+row[b]-row[c]-row[d]
            if not (diff(I)%2 or diff(L)%3):
                continue
            dates=[J[j] for j in (a,b,c,d)]
            A0,I0,L0,m0,_=clock_rows(dates,t,h,g)
            def D(row):
                return row[0]+row[1]-row[2]-row[3]
            M=3**h*(1<<m0)
            y=[Y[j] for j in dates]
            if not (D(I0)%2 or D(L0)%3):
                continue
            require(all(D(r)==0 for r in A0))
            require(D(y)!=0 and D(y)%M==0 and 2*(max(y)-min(y))>=M)
            return dict(start=27,h=h,g=g,dates=dates,values=y,rows=A0,modulus=M,
                        min_bit=D(I0)%2,sign_trit=D(L0)%3,quotient=D(y)//M)
        seen.setdefault(p,[]).append((a,b))
    raise ValueError("pair test not found")


def main():
    Y,t=growth_ray(5,20)
    J=list(range(3,9))
    planted=characterize([Y[j] for j in J],J,t,2,2)
    require(not planted["local_identities"])
    return {"signed":[replay(d) for d in (1,-1,5)],"plant":planted,"paired":paired()}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
