"""Integer replay of the stopped trit comparison. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import comb

from aligned_network import step, require


def compositions(total, pieces):
    for cuts in combinations(range(1,total),pieces-1):
        yield tuple(b-a for a,b in zip((0,)+cuts,cuts+(total,)))


def offset(gaps,mod):
    v, p, trit = 0, 0, 1
    for gap in gaps:
        p += gap
        v += trit * pow(2,-p,mod)
        trit *= 3
    return v%mod


def word(gaps,zeros):
    bits = [1]
    for gap in gaps:
        bits += [0]*(gap-1)+[1]
    return bits[::-1] if zeros==0 else [0]*zeros+bits[::-1]


def input_residue(bits,add):
    x = z = s = 0
    for i,e in enumerate(bits):
        bit = e ^ (z%2)
        x += bit<<i
        z = step(z+3**s*bit,add)
        s += e
    return x


def through(x,bits,add):
    for e in bits:
        require(e==x%2)
        x = step(x,add)
    return x


def replay_words(n,h,tmax):
    H = n+h+1
    mod = 3**H
    half = pow(2,-1,mod)
    sources = refs = 0
    worst_shift = 0
    for t in range(H,tmax+1):
        count = 0
        for seq in compositions(t,n+h+1):
            g, d, zeros = seq[:n],seq[n:n+h],seq[-1]-1
            p, s = sum(g),sum(d)
            ell = 1+p+zeros
            src = word(g+d,zeros)
            ref = word(g,zeros)
            require(t==ell+s and len(src)==t and len(ref)==ell)
            base = half*(1+3*offset(g,mod))
            carry = 3**(n+1)*pow(2,-1-p,mod)*offset(d,mod)
            count += 1
            for add in (1,-1,5):
                u = input_residue(src,add)
                b = through(u,src,add)
                require((b-add*(base+carry))%mod==0)
                require(through((7<<t)+u,src,add)==7*mod+b)
                sources += 1
                residue = input_residue(ref,add)
                for c in (-3**h,-add,0,1,3**h):
                    low = (residue-c)*pow(3**h,-1,1<<ell) % (1<<ell)
                    bp = through(3**h*low+c,ref,add)
                    require((bp-add*base-3**(n+1)*c*pow(2,-ell,mod))%mod==0)
                    require(through(3**h*((7<<ell)+low)+c,ref,add)==7*mod+bp)
                    if add==1:
                        require(-mod<=bp<3*mod and 0<=b<2*mod)
                        # Integer lifts of any coupled residues have bounded shift.
                        worst_shift = max(worst_shift, abs((b//mod)-(bp//mod)))
                    refs += 1
        require(count==comb(t-1,H-1))
    return {"n":n,"h":h,"last_clock":tmax,"sources":sources,
            "references":refs,"max_lift_index_difference":worst_shift}


def trit_distance(n,h,last):
    """Sum the exact TV contribution through an observed clock cutoff."""
    base, high = 3**n, 3**h
    mod = base*high
    mixed = moved = mass = Fraction()
    classes = 0
    for p in range(n,last+1):
        cnt = Counter(offset(g,mod) for g in compositions(p,n))
        low = Counter()
        for x,size in cnt.items():
            low[x%base] += size
        delta = Fraction(sum(abs(high*cnt[y]-low[y%base]) for y in range(mod)),
                         2*high*(1<<p))
        shifts = [
            Fraction(sum(abs(cnt[y]-cnt[(y+j*base)%mod]) for y in range(mod)),
                     2*(1<<p)) for j in range(high)]
        require(max(shifts)<=2*delta)
        require(sum(cnt.values())==comb(p-1,n-1))
        moved += max(shifts)
        mixed += delta
        mass += Fraction(sum(cnt.values()),1<<p)
        classes += high
    return {"n":n,"h":h,"last_free_clock":last,
            "observed_TV":str(mixed),"omitted_probability":str(1-mass),
            "sum_worst_shift_TV":str(moved),"tested_shifts":classes}


def label_oracle(cap,add,plant):
    table = {1:(0,0)}
    if plant:
        table[5]=(1,0)

    def query(start):
        x = start
        visited = set()
        while x<=cap and x not in table and x not in visited:
            visited.add(x)
            x = step(x,add)
        value = (0,1) if x>cap else table.get(x,(1,0))
        for y in visited:
            table[y]=value
        return value
    return query


def sample(k,cap,add,plant,h=2,m=6):
    X = 1<<k
    N = X//32
    query = label_oracle(cap,add,plant)
    records = {}
    for mode,index in ([("plant",0)] if plant else [("cycle",0),("stay",1)]):
        def g(x):
            return query(x)[index]
        bad = sum(g(x) for x in range(X,2*X))
        error = sum(g(x)*max(0,min(2*X-1,x)-max(X,x-N+1)+1)
                    for x in range(X,2*X+N-1))
        require(error==sum(g(x+j) for x in range(X,2*X) for j in range(N)))
        total = minimum = maximum = 0
        for s in range(h,m+1):
            width = 1<<(k-s-1)
            for block in (2,3):
                starts = range(block*width,(block+1)*width)
                counts = {
                    c:sum(g(3**h*z+c) for z in starts)
                    for c in range(-3**h,3**h+1)}
                climb = sum(g((z<<h)-add) for z in starts)
                require(climb==counts[-add])
                weight = comb(s-1,h-1)
                total += weight*climb
                minimum += weight*min(counts.values())
                maximum += weight*max(counts.values())
        records[mode]={"zeroes":bad,"J_error_squared":error,
                       "X_times_reference":total,"X_times_block_min":minimum,
                       "X_times_block_max":maximum}
    return {"X":X,"N":N,"cap":cap,"add":add,"h":h,"m":m,"data":records}


def run():
    k = 12
    return {
        "words":replay_words(2,2,12),
        "TV":[trit_distance(n,h,16) for n,h in ((2,2),(4,1),(5,1))],
        "outcomes":[sample(k,cap,add,plant) for cap in (3*(1<<k),8*3**(k+1))
                    for add,plant in ((1,False),(1,True),(-1,False),(5,False))]
    }


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
