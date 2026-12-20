"""Exact tests of orbit-record relabeling, coverage and deletion. Python 3.10+."""
from fractions import Fraction as F
from itertools import product
import json


def require(ok):
    if not ok:
        raise ArithmeticError("test failed")


def step(x):
    return (3*x+1)//2 if x % 2 else x//2


def parities(x,n):
    code = 0
    for i in range(n):
        code += (x%2) << i
        x = step(x)
    return code


def final(x,n):
    for _ in range(n):
        x = step(x)
    return x


def check_triangular():
    count = 0
    for k in range(1,9):
        n = 1 << k
        bits = [parities(x,k) for x in range(n)]
        for mask in range(n):
            seen = {(x&mask)|(bits[x]&~mask) for x in range(n)}
            require(len(seen)==n)
            count += 1
    return count


def lifts(m,k):
    """Construct a start in every low k-bit cylinder visiting m."""
    m0 = 1 if k==0 else 2*3**(k-1)
    for a in range(1<<k):
        s = parities(a,k).bit_count()
        b = final(a,k)
        if s == 0:
            r = 0
        else:
            r = next(e for e in range(2*3**(s-1)) if (pow(2,e,3**s)*m-b)%3**s==0)
        u = ((m << r)-b)//3**s
        x = a + (u << k)
        require(0<x<(m+1)<<(k+m0))
        require(x%(1<<k)==a)
        require(final(x,k+r)==m)
        yield x,r


def first_cover_cost(row_losses, shifts):
    n = len(row_losses)
    assigned = []
    for u in range(n):
        hit = next((u^v for v in shifts if row_losses[u^v] is not None),None)
        assigned.append(F(1) if hit is None else row_losses[hit])
    return sum(assigned)/n


def check_translation():
    tests = 0
    # Costs refer to squared Euclidean error of the original row.
    n = 4
    for mask in range(1,1<<n):
        losses = [F((u+1)**2,1024) if (mask>>u)&1 else None for u in range(n)]
        population = mask.bit_count()
        delta = F(population,n)
        mean = sum(x for x in losses if x is not None)/population
        require(mean <= F(1,64))
        for t in range(1,5):
            observed = sum(first_cover_cost(losses,sh) for sh in product(range(n),repeat=t))/(n**t)
            expected = (1-delta)**t + mean*(1-(1-delta)**t)
            require(observed == expected)
            tests += 1
    require((F(3,2))**5 < 8 and 3**5 < 2**8)
    require(1+5+F(25,2)+F(125,6)+F(625,24)+F(3125,120)+F(15625,720)>100)
    require(F(1,64)+F(1,100)<F(1,36))
    return tests


def check_deletion():
    # Every pair of deterministic decoders on a three-word support.
    tests = 0
    for pairs in product(list(product(range(3),repeat=2)),repeat=3):
        bad = {u for u,v in enumerate(pairs) if v!=(u,u)}
        remove = bad | {pairs[u][0] for u in bad}
        left = [(u,v) for u,v in pairs if u not in remove]
        require(len(left)>=3-2*len(bad))
        require(all(u==v for u,v in left) and len(set(left))==len(left))
        tests += 1
    return tests


def sign(x,y):
    return 1-2*((x&y).bit_count()&1)


def check_walsh():
    tests = 0
    for size in (2,4,8):
        for a,b,c in product(range(size),repeat=3):
            entry = sum(sign(a,x)*sign(b,y)*sign(c,x^y)
                        for x,y in product(range(size),repeat=2))
            require(entry == size*size*int(a==b==c))
            tests += 1
    return tests


def check_average():
    total = 0
    for mask in range(1,256):
        delta = F(mask.bit_count(),8)
        present = [int((mask>>u)&1) for u in range(8)]
        for t in (1,2,3):
            measured = 0
            for shifts in product(range(8),repeat=t):
                for u in range(8):
                    hits = sum(present[u^v] for v in shifts)
                    measured += (2-hits)**2
            measured = F(measured,4*8**(t+1))
            expected = t*delta*(1-delta)/4+(t*delta/2-1)**2
            require(measured==expected)
            total += 1
    return total


def run():
    result = {"triangular_maps":check_triangular(),
              "shift_expectations":check_translation(),
              "decoder_pairs":check_deletion(),
              "walsh_entries":check_walsh(),
              "subset_averages":check_average(),
              "prefix_lifts":[]}
    for m in (1,5,7,13,53):
        for k in (3,5,7):
            samples=list(lifts(m,k))
            result["prefix_lifts"].append(
                {"root":m,"bits":k,"rows":len(samples),
                 "largest_exponent":max(r for x,r in samples),
                 "largest_bit_length":max(x.bit_length() for x,r in samples)})
    return result


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
