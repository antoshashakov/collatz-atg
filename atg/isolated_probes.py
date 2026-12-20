"""Verify signs at prescribed leaf activations and count actual matrix errors."""
from collections import Counter
import json

from aligned_network import require
from cap_growth import advance, sweep
from linear_anchors import label_oracle


def probes(k,m,ell,add,plant):
    X, M = 1<<k, 1<<m
    h = k-m-ell
    require(h>=1)
    result = {}
    for a in range(M+1,2*M+1):
        if (a-add*(-1)**ell)%3:
            continue
        p,v = (a<<ell)-add, (3**ell)*a-add
        y = p<<h
        if add<0 and y>2*X:    # Endpoint outside the control octave.
            continue
        require(X<y<2*X and y%6==p%3==0 and p%2==1)
        z = y//2
        for i in range(h-1):
            require(z%2==0 and 1<=z<y)
            z = advance(z,add,plant)
        require(z==p)
        for i in range(ell):
            require(z%2==1 and 1<=z<y)
            z = advance(z,add,plant)
        require(z==v and 1<=v<y and y not in result)
        result[y] = p
    return result


def test(k,m,ell,add,plant):
    X = 1<<k
    N,L = X//32, 3*X
    starts = probes(k,m,ell,add,plant)
    common = label_oracle(L,add,bool(plant))
    checks = Counter()
    seen = set()

    def at_cap(y,a,b,typ,absorbed,delta):
        if y not in starts:
            return
        require(a==0 and b>0 and typ in (0,1,2))
        p = starts[y]
        c,d = label_oracle(y-1,add,bool(plant))(p)
        require(delta==[d*(2*b+1),c*(2*b+1)])
        require([d,c]==[int(typ==0),int(typ==1)])
        C,D = common(p)
        require(C>=c and D<=d)
        checks.update({"C_signs":c,"D_signs":d,"C_common":C,"D_common":D})
        seen.add(y)

    sweep(k,add,plant,check=0,observer=at_cap)
    require(seen==set(starts))
    total = Counter()
    for x in range(X,2*X+N-1):
        c,d = common(x)
        z = x
        for i in range(k):
            z = advance(z,add,plant)
            if z>L:
                break
        early = int(z>L)
        require(early<=d)
        size = min(x,2*X-1)-max(X,x-N+1)+1
        total.update({"weight":size,"C_error":c*size,"D_error":d*size,
                      "early":early*size,"late":(d-early)*size})
    require(total["weight"]==X*N and total["D_error"]==total["early"]+total["late"])
    return {"k":k,"m":m,"ell":ell,"h":k-m-ell,"add":add,"plant":plant,
            "probes":len(starts),"failures":dict(checks),"matrix_counts":dict(total)}


def run():
    return [test(k,m,ell,add,plant)
            for k,m,ell in ((14,7,3),(16,8,4))
            for add,plant in ((1,0),(1,5),(-1,0),(5,0))]


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
