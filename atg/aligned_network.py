"""Cap-aware digit networks. Python 3.10 or later, standard library only."""
from collections import Counter
from hashlib import sha256
from math import comb
import json


def require(ok):
    if not ok:
        raise ArithmeticError("identity failed")


def step(x, add):
    return (3*x+add)//2 if x%2 else x//2


def labels(cap, add, mode):
    """c means exit or reach 1. b means stay. p stops at 5."""
    exit_bit = int(mode != "b")
    seen = {1:1}
    if mode == "p":
        seen[5] = 0
    for start in range(1,cap+1):
        x = start
        todo = {}
        while x <= cap and x not in seen and x not in todo:
            todo[x] = 1
            x = step(x,add)
        value = (exit_bit if x>cap else
                 seen[x] if x in seen else int(mode=="b"))
        for y in todo:
            seen[y]=value
    return [0] + [seen[x] for x in range(1,cap+1)]


def prefix(u,r,cap,add):
    """State through r transitions. The high digit variable a is positive."""
    s, z = 0,u
    threshold = cap
    for i in range(r+1):
        scale = (3**s) << (r-i)
        threshold = min(threshold,(cap-z)//scale)
        if i<r:
            s += z%2
            z = step(z,add)
    return s,z,threshold


def extend(key,digit,cap,add):
    s,z,m=key
    y=z+3**s*digit
    t=s+y%2
    w=step(y,add)
    return t,w,min((m-digit)//2,(cap-w)//3**t)


def summed_prefix(inputs,r,cap,add):
    key=(0,0,cap)
    carry=0
    for k in range(r):
        b=carry+sum((x>>k)&1 for x in inputs)
        carry=b//2
        key=extend(key,b%2,cap,add)
    return key,carry


def decoded(key,a,values,exit_bit):
    s,z,threshold=key
    return values[3**s*a+z] if a<=threshold else exit_bit


def gf2_rank(rows):
    pivots = {}
    for bitrow in rows:
        while bitrow:
            k = bitrow.bit_length()
            if k not in pivots:
                pivots[k]=bitrow
                break
            bitrow ^= pivots[k]
    return len(pivots)


def bitrow(bits):
    return sum(bit << j for j,bit in enumerate(bits))


def audit(cap,X,r,add,mode):
    q = 1 << r
    require(X%q==0 and X>=q)
    vals = labels(cap,add,mode)
    rows = range(X//q,2*X//q)
    keys = [prefix(u,r,cap,add) for u in range(3*q)]
    misses = 0
    exit_bit=int(mode!="b")
    for a in rows:
        for u,key in enumerate(keys):
            x=q*a+u
            bit=vals[x] if x<=cap else exit_bit
            misses += int(decoded(key,a,vals,exit_bit)!=bit)
            parts = (min(q-1,u), min(q-1,max(0,u-q+1)), max(0,u-2*q+2))
            if u<=3*q-3 and a==X//q:
                require(sum(parts)==u and max(parts)<q)
                key0,carry=summed_prefix(parts,r,cap,add)
                require(carry==u//q)
                require(key0==keys[u%q])
                for high in rows:
                    require(decoded(key0,high+carry,vals,exit_bit)==
                            decoded(key,high,vals,exit_bit))
    require(misses==0)
    mat = [bitrow(vals[q*a:q*a+q]) for a in rows]
    hankel = [bitrow(vals[x:x+q]) for x in range(X,2*X)]
    return {
        "mode":mode,"add":add,"cap":cap,"X":X,"q":q,
        "distinct_prefix_profiles":len(set(keys[:q])),
        "rank_aligned":gf2_rank(mat),
        "rank_hankel":gf2_rank(hankel),
        "largest_residue_rank":max(gf2_rank(hankel[b::q]) for b in range(q)),
        "incorrect_compressed_bits":misses,
        "labels_sha256":sha256(bytes(vals)).hexdigest()
    }


def alphabet(r):
    q = 1 << r
    cap = 3*q*q
    keys = [prefix(u,r,cap,1) for u in range(q)]
    counts = Counter(s for s,z,m in keys)
    require(counts=={s:comb(r,s) for s in range(r+1)})
    thresholds={cap//(3**d << (r-i))-k for i in range(r+1)
                for d in range(i+1) for k in range(3)}
    for u,(s,z,m) in enumerate(keys):
        require(z<2*3**s and m in thresholds)
        if r<=12:
            require(summed_prefix((u,),r,cap,1)==((s,z,m),0))
    return {
        "depth":r, "words":q, "endpoint_keys":len({(s,z) for s,z,m in keys}),
        "with_threshold":len(set(keys)),
        "endpoint_bound":sum(min(comb(r,s),2*3**s) for s in range(r+1)),
        "largest_key_multiplicity":max(Counter(keys).values())
    }


def planted_three(r):
    q=2**r
    def label(x):
        return int(x//(x&-x)!=3)
    rows=[]
    ranks=[]
    for offset in range(q):
        block=[bitrow(label(q*a+offset+j) for j in range(q))
               for a in range(64,128)]
        require(gf2_rank(block)==2)
        require(set(block)=={2**q-1,2**q-1-2**((-offset)%q)})
        rows.extend(block)
        ranks.append(gf2_rank(rows))
    require(ranks==[min(q,k+2) for k in range(q)])
    return {"q":q,"phase_rank":2,"joint_ranks":ranks}


def run():
    X=4096
    cases=[audit(3*X,X,r,add,mode) for add,mode in
           [(1,"c"),(1,"b"),(-1,"c"),(5,"c"),(1,"p")] for r in (6,7)]
    return {"ranks":cases,"prefix_counts":[alphabet(r) for r in (4,8,12,15)],
            "planted_three":planted_three(4)}


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
