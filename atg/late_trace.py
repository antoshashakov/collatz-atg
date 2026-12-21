"""Exact checks of the word and column identities. Standard library, Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from math import comb
import json

from aligned_network import require
from cap_growth import advance
from linear_anchors import compositions, label_oracle, offset


def column(depth):
    """The full tilted row by summing each periodic first-gap tail."""
    prev = [Q(1)]
    for n in range(1, depth+1):
        mod = 3**n
        period = 2*3**(n-1)
        require(pow(2,period,mod)==1)
        row = [Q(0)]*mod
        for y in range(mod):
            if y%3:
                v, total = y, Q(0)
                for j in range(1,period+1):
                    v = 2*v%mod
                    if v%3==1:
                        total += 4**(period-j)*prev[v//3]
                row[y] = 9*total/(4**period-1)
        require(sum(row)==mod)
        require(all(sum(row[j::mod//3])==3*prev[j] for j in range(mod//3)))
        prev = row
    return prev


def smooth(x,primes):
    require(x>0)
    z = x
    for p in primes:
        while z%p==0:
            z //= p
    return x//z


def endpoints(x,n,d=1,plant=0):
    """Forward odd steps and exact shifted intercepts for genuine branches."""
    z, t, u0, u1, gaps = x,0,0,0,[]
    weight = Q(1)
    for j in range(n):
        require(z>0 and z%2==1)
        if z==plant:
            return None
        next0 = advance(z,d,plant)
        weight *= Q(3*z,3*z+d)**2
        u0 = 3*u0+(1<<t)
        u1 *= 3
        t += 1
        z, e = next0,1
        while z%2==0:
            require(z>0)
            u1 += 1<<t
            z //= 2
            t += 1
            e += 1
        gaps.append(e)
    require((z<<t)==3**n*x+d*u0)
    require(((z+d)<<t)==3**n*(x+d)+d*u1)
    require(weight/(x*x)==Q(9**n,4**t*z*z))
    require((z-d*offset(gaps[::-1],3**n))%3**n==0)
    return z,t,u0,u1,gaps


def screen(x,y,n,t,u0,u1):
    """One-summand version of (9) with binary and rational shifts."""
    passed = []
    for q in range(1,5):
        for r in range(q+1):
            v = (q-r)*u0+r*u1
            require(((q*y+r)<<t)==3**n*(q*x+r)+v)
            outside = (v//smooth(v,(2,3,5)) if v else 1)
            inside = smooth(q*y+r,(5,))
            # epsilon=1/10 in the one-summand test.
            passed.append((q*outside)**10 >= (1<<(9*t))*inside**10)
    return int(passed[0]),int(all(passed[:2])),int(all(passed))


def test_column(n=5,upper=15):
    mod = 3**n
    full = column(n)
    totals = [Counter() for _ in range(4)]
    for t in range(n,upper+1):
        for reverse in compositions(t,n):
            y = offset(reverse,mod)
            y += mod*(1-y%2)
            require(y>0 and y%2==1)
            x = y
            for e in reverse:
                require(((x<<e)-1)%3==0)
                x = ((x<<e)-1)//3
            z,L,u,v,actual = endpoints(x,n)
            require(z==y and L==t and tuple(actual[::-1])==reverse)
            for counts,mark in zip(totals,(1,)+screen(x,y,n,t,u,v)):
                if mark:
                    counts[y] += 4**(upper-t)
    scale = Q(9**n,4**upper)
    require(all(scale*cnt<=full[y%mod] for y,cnt in totals[0].items()))
    require(scale*sum(totals[0].values())==sum(
        Q(comb(t-1,n-1)*9**n,4**t) for t in range(n,upper+1)))
    summary = []
    for bucket in totals:
        maximum, y = max((scale*v/(k*k),k) for k,v in bucket.items())
        summary.append({"columns":len(bucket),"scaled_mass":str(sum(bucket.values())*scale),
                        "z_max":str(maximum),"at":y})
    return {"n":n,"t_max":upper,"words":comb(upper,n),
            "full_rho_mass":str(sum(full)),"partial_rho":summary}


def test_starts(k,d,plant):
    X = 1<<k
    cap = 3*X
    q = label_oracle(cap,d,bool(plant))
    origins = list(range(1,257,2))
    hits = sum(q(x)[1] for x in origins)
    counts = {"C0":0,"C01":0,"Q4":0}
    valid = changed = 0
    data = Counter()
    for x in origins:
        for n in (4,8,12):
            row = endpoints(x,n,d,plant)
            if row is None:
                changed += 1
                continue
            valid += 1
            y,t,h,g,gaps = row
            if d==1:
                for key,val in zip(counts,screen(x,y,n,t,h,g)):
                    counts[key] += val
            if n==12:
                data["over_poly_example"] += int(y*12>Q(3,2)**12)
                data["all_rises"] += int(t==n)
    late = 0
    for x in range(X,2*X+X//32-1):
        if q(x)[1]:
            z = x
            for _ in range(k):
                z = advance(z,d,plant)
                if z>cap:
                    break
            if z<=cap:
                late += min(x,2*X-1)-max(X,x-X//32+1)+1
    return {"k":k,"add":d,"plant":plant,"odd_origins":len(origins),
            "traversals":valid,"interrupted_by_plant":changed,
            "exiting_origins":hits,"late_addresses":late,
            "passed_on_positive_rule":counts if d==1 else None,"depth_12":dict(data)}


def test_ray(k,expected):
    """Independent replay of the planted increasing ray in research/exit-block.md."""
    X = 1<<k
    L = 3*X
    target = 5
    ray = {}
    edits = []
    while target<=L:
        v = (3*target+1)//2
        z = v - (v%2==0)
        require(2*z in (3*target-1,3*target+1) and z%2 and z>target)
        if z!=v:
            edits.append(target)
        ray[target] = z
        target = z
    require(edits[0]==5 and (target-1)*(2**len(ray))>=4*3**len(ray))
    dates = {}
    late = 0
    for x in range(X,2*X+X//32-1):
        y = x
        chain = {}
        while y<=L and y not in chain and y not in dates:
            chain[y] = None
            y = ray[y] if y in ray else advance(y,1,0)
        dt = 0 if y>L else dates.get(y,-1)
        for v in reversed(chain):
            dt += (dt>=0)
            dates[v] = dt
        if dt>k:
            late += min(x,2*X-1)-max(X,x-X//32+1)+1
    require(late==expected)
    return {"k":k,"first_edited":edits[0],"changes":len(edits),
            "ray_steps":len(ray),"ray_exit":target,"late_addresses":late}


def run():
    return {"column":test_column(),
            "planted_escape":[test_ray(12,313723),test_ray(16,78494057)],
            "starts":[test_starts(12,d,plant)
                      for d,plant in ((1,0),(1,5),(-1,0),(5,0))]}


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
