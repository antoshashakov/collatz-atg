"""Check the long suffix test and give directed bounds on the clipped mean.

All counts and comparisons use integers. The only radicals enter through
isqrt in a dyadic enclosure, with its own error on every summand.
"""
import argparse
from functools import cache
from itertools import product
import json
from math import isqrt
from pathlib import Path

Q = 2**42
OUT = Path(__file__).resolve().parents[1] / "evidence" / "long-suffix.json"


@cache
def root(h, d):
    return isqrt((3**h * Q**2) >> d)


@cache
def triple(h):
    return 3**h


def integer_word(x, t, c, planted):
    n = x
    counts = [0]
    for _ in range(t):
        v = n & 1
        counts.append(counts[-1]+v)
        if v:
            n = (3*n+c)//2
            if x in planted:
                n -= (n % 2 == 0)
        else:
            n //= 2
        x = n
    return counts


def weigh(word, start_max, k):
    t = len(word)-1
    z, a = 0, 0
    for i in range(start_max+1):
        h = word[t]-word[i]
        z += root(h, t-i)
        a = max(a, triple(h) << i)
    return (min(z, k*Q), min(z+start_max+1, k*Q), a)


def fair(t):
    # Check the suffix histogram all the way back to the first input.
    from math import comb
    table = [[0]*(t-i+1) for i in range(t+1)]
    for x in range(1, 2**t+1):
        c = integer_word(x, t, 1, ())
        for i in range(t+1):
            table[i][c[-1]-c[i]] += 1
    for i, row in enumerate(table):
        assert row == [2**i * comb(t-i, j) for j in range(t-i+1)]
    return sum(map(len, table))

def row(k, c, plant):
    t, u = 28*k, 27*k
    X, N = 2**k, 2**(k-5)
    planted = set()
    if plant:
        n = 5
        for _ in range(3*t):
            planted.add(n)
            z = (3*n+1)//2
            n = z-(z % 2 == 0)
        assert (n+1)*2**t > (3*X+1)*3**t
    vals = [0, 0]
    cuts = [1, 4, 16, 64, k*k]
    over = [0]*len(cuts)
    mass = clipped = 0
    check = {}
    for i in range(X+N-1):
        a = X+i
        w = min(i+1, N, X+N-1-i)
        lo, hi, h = weigh(integer_word(a, t, c, planted), u, k)
        vals[0] += lo*w
        vals[1] += hi*w
        clipped += w*(lo == k*Q)
        mass += w
        for j, b in enumerate(cuts):
            over[j] += w*(h > (b << t))
        if k == 8:
            check[a] = lo, hi, h
    assert mass == X*N
    assert vals[0] <= vals[1] <= vals[0]+(u+1)*mass
    # If any multiplier exceeds b^2, the unrounded cost is ≥ min(b,k).
    for b, v in zip(cuts, over):
        assert min(isqrt(b), k)*Q*v <= vals[1]
    if check:
        addresses = [X+i+j for i, j in product(range(X), range(N))]
        assert [sum(check[x][r] for x in addresses) for r in (0, 1)] == vals
        assert [sum(check[x][2] > (b << t) for x in addresses) for b in cuts] == over
        # Independent reversed multiplication of a few exact trajectories.
        for x in addresses[::103]:
            marks = []
            n = x
            for _ in range(t):
                marks.append(3 if n % 2 else 1)
                z = (3*n+c)//2 if n % 2 else n//2
                n = z - (n in planted and z % 2 == 0)
            p = 1
            q = m = 0
            for i in range(t-1, -1, -1):
                p *= marks[i]
                if i <= u:
                    m = max(m, p << i)
                    q += isqrt(p*Q**2//(2**(t-i)))
            assert (min(k*Q, q), min(k*Q, q+u+1), m) == check[x]
    return dict(k=k, t=t, starts_through=u, c=c, planted=plant, cells=mass,
                thresholds=cuts, count_over=over, certified_clipped=clipped,
                mean_lower=vals[0]//mass, mean_upper=(vals[1]+mass-1)//mass)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Assertions are required.")
    js = dict(scale=Q, histograms=[fair(t) for t in (4, 8, 12, 15)],
              rows=[row(k, c, b) for k in (8, 10, 12, 14)
                    for c, b in ((1, False), (-1, False), (5, False), (1, True))])
    if args.check:
        assert json.loads(OUT.read_text()) == js
        print("16 cell tables, 4 entrywise replays, reversed products and",
              sum(js["histograms"]), "binomial counts passed")
    else:
        OUT.write_text(json.dumps(js, indent=2)+"\n")
        for r in js["rows"]:
            print(r["k"], r["c"], r["planted"], r["mean_upper"]/Q,
                  r["count_over"], r["cells"])


if __name__ == "__main__":
    main()
