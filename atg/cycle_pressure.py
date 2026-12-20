"""Exact weighted parity-word estimates. Run with Python 3.10+ and no packages.

The proof that the finite estimates suffice is in cycle-pressure.md.
Default mode checks the certificate. Use --print to produce its JSON.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
import json


S = 1 << 32


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def ceil(a, b):
    return -((-a)//b)


def ln_interval(z):
    """Bounds on S ln(z) for 1 <= z <= 3 using the atanh series."""
    require(1 <= z <= 3)
    n, d = z.numerator, z.denominator
    a, b = n - d, n + d
    lo = sum((2*S*a**i)//(i*b**i) for i in range(1, 32, 2))
    # At most 16 units for rounding, plus <1 unit for the tail starting at 33.
    return lo, lo+17


@lru_cache(None)
def log_interval(z, base):
    """Bounds on S log_base(z) for base 2 or 3."""
    require(z > 0 and base in (2,3))
    if z < 1:
        a, b = log_interval(1/z, base)
        return -b, -a
    c = 0
    while z >= base:
        z /= base
        c += 1
    a, b = ln_interval(z)
    u, v = ln_interval(F(base))
    return S*c + S*a//v, S*c + ceil(S*b, u)


def normalize(z):
    while z < 1:
        z *= 3
    while z >= 3:
        z /= 3
    return z


def ceil_power(a, b, scale):
    """Return the least integer j with (j/scale)^b >= 2^a."""
    lo, hi = 0, scale << ceil(a,b)
    target = (scale ** b) << a
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**b >= target:
            hi = mid
        else:
            lo = mid
    require((hi-1)**b < target <= hi**b)
    return hi


def band(cap, divisor):
    def weights(z):
        w = []
        while z <= cap:
            w.append(divisor)
            z *= 3
        return w+[1]
    return [F(1), F(2), cap], weights, divisor


def reciprocal(beta, grid=256, scale=1<<16):
    table = [ceil_power(beta*j, grid, scale) for j in range(grid+1)]

    def weights(z):
        w = []
        while z < grid:
            w.append(table[ceil(grid*z.denominator,z.numerator)])
            z *= 3
        return w+[table[1]]
    return [F(1), F(2)]+[F(grid,j) for j in range(1,grid+1)], weights, scale


def partition(length, markers):
    ends = {F(1),F(3)}
    for i in range(length):
        for marker in markers:
            ends.add(normalize(marker*2**i))
    return pairwise(sorted(ends))


def instructions(z, length, weights):
    ops = []
    for _ in range(length):
        d = int(z < 2)
        ops.append((d, weights(z)))
        z = z*(3 if d else 1)/2
    return ops


def entry(row,k):
    return row[min(k,len(row)-1)]


def vector(ops):
    """Unnormalized weighted masses. The last entry repeats forever."""
    row = [1]
    for d, w in reversed(ops):
        new = [a+b for a, b in pairwise(row + [row[-1]])]
        if d:
            new.insert(0,row[0])
        row = [entry(new,k)*entry(w,k) for k in range(max(len(w),len(new)))]
    return row


def check_brute(ops):
    top = len(ops) + max(len(w) for d,w in ops)
    row = vector(ops)
    for start in range(top + 1):
        total = 0
        for word in product([0,1],repeat=len(ops)):
            k, mass = start, 1
            for e,(d,w) in zip(word,ops):
                mass *= entry(w,k)
                k += e - d
                if k < 0:
                    break
            else:
                total += mass
        require(total == entry(row,start))


def pressure(length, design):
    markers, weights, scale = design
    total = 0
    digest = sha256()
    size = 0
    for a,b in partition(length+1,markers):
        size += 1
        ops = instructions((a+b)/2,length+1,weights)
        extended = vector(ops)
        base = vector(ops[:-1])
        bound = max(F(entry(extended,k),scale*entry(base,k))
                    for k in range(max(len(extended),len(base))))
        width = log_interval(b/a,3)
        rate = log_interval(bound,2)
        total += max(u*v for u in width for v in rate)
        digest.update(f"{a} {b} {bound}\n".encode())
    return {
        "lookahead": length, "cells":size,
        "pressure_ub_units_2^-32":ceil(total,S),
        "cell_sha256":digest.hexdigest()
    }


def certify_band(length, threshold, divisor, target, alpha=F(1,2)):
    cap = F(threshold)+F(1,1000000)
    info = pressure(length,band(cap,divisor))
    rate = info["pressure_ub_units_2^-32"]
    log_d = log_interval(F(divisor),2)[1]
    require(rate+F(target)*log_d < alpha*S)
    return {**info,"R":threshold,"inflated_R":str(cap),"inverse_weight":divisor,
            "period_exponent":str(alpha),"excursion_fraction_gt":target}


def certify_reciprocal(length, beta, target, alpha=F(1,2)):
    info = pressure(length,reciprocal(beta))
    rate = info["pressure_ub_units_2^-32"]
    require(rate < (alpha + beta*F(target))*S)
    return {**info,"beta":beta,"grid":256,"weight_scale":1<<16,
            "period_exponent":str(alpha),"reciprocal_mean_lt":target}


def run():
    for design in (band(F("4.15"),4),reciprocal(3,grid=8)):
        for a,b in partition(6,design[0]):
            check_brute(instructions((a+b)/2,6,design[1]))
    cases = [
        certify_band(16,"3",3,"0.194"),
        certify_band(16,"3.5",3,"0.129"),
        certify_band(16,"4",4,"0.0749"),
        certify_band(16,"4.15",4,"0.0623"),
        certify_band(16,"4.5",5,"0.0355"),
        certify_band(16,"5",8,"0.0165"),
        certify_band(16,"5.5",32,"0.0038"),
        certify_band(16,"5.75",4000,"0.000031"),
        certify_band(16,"3",4,"0.096",F(1,3)),
        certify_band(16,"3.5",7,"0.046",F(1,3)),
        certify_band(16,"4",20,"0.0125",F(1,3)),
        certify_band(16,"4.15",32,"0.0056",F(1,3)),
        certify_reciprocal(24,3,"0.5096"),
        certify_reciprocal(20,4,"0.559",F(1,3))
    ]
    return {"version":1,"result":cases}


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--print",action="store_true")
    args = parser.parse_args()
    result = run()
    if args.print:
        print(json.dumps(result,indent=2))
    else:
        expected = Path(__file__).with_name("cycle-pressure.json")
        require(result == json.loads(expected.read_text(encoding="utf-8")))
        print(f"Verified {len(result['result'])} weighted-word certificates.")
