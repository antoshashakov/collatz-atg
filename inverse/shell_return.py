"""Exact last-visit accounting and small trit shell tests."""
import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

from finite_trace import approach, marked, odd_step
from harmonic_trace import row

OUT = Path(__file__).with_suffix(".json")
PREC = 10**10


def interval(x):
    return [PREC*x//1, -((-PREC*x)//1)]


def inside(y, height):
    return height <= y and 2*y < 3*height


def gap(y, height, n, shift=1):
    for i in range(1, n+1):
        a = 3*y+shift
        y = a//(a & -a)
        if inside(y, height):
            return i
    return n+1


def telescopes():
    # Validate the gap sum and first crossing at each tested height.
    controls = []
    for shift in (1, -1, 5):
        tests, multiple, early, tight = 0, 0, 0, 0
        for x in range(1, 256, 2):
            states = [x]
            for _ in range(64):
                a = 3*states[-1]+shift
                states.append(a//(a & -a))
            for h in (2, 4, 8, 16, 32, 64, 128, 256):
                idx = [i for i, y in enumerate(states) if inside(y, h)]
                gaps = [min(64, gap(states[i], h, 64, shift)) for i in idx]
                assert sum(gaps) <= 128
                if idx and idx[0] < 16:
                    assert sum(t for i, t in zip(idx, gaps) if i <= 32) >= 16
                    early += 1
                tests += 1
                multiple += len(idx) > 1
                tight += sum(gaps) == 128
                if x < h and max(states) >= h and shift == 1:
                    first = next(z for z in states if z >= h)
                    assert inside(first, h)
        controls.append({"shift": shift, "paths": tests, "early": early,
                         "repeated_shell": multiple, "tight_upper": tight})
    # A plant can assign exit at 5 without changing the ordinary path from 7.
    y = 7
    for _ in range(4):
        y = odd_step(y)
    assert y == 5
    return controls


def check_shell(split_records, total, n, height, heavy):
    """Compare two rational sums with all source and time indices retained."""
    coeff = [defaultdict(F) for _ in range(n)]
    last = []
    clocks = 0
    for t, arrivals in enumerate(split_records[:n]):
        for a, mass in arrivals.items():
            y, term, stop = a, mass, None
            for j in range(t, n):
                if inside(y, height):
                    coeff[j][y] += term
                    stop = (j, y, term)
                    clocks += 1
                term -= term/(3*y+1)
                y = odd_step(y)
            if stop:
                last.append(stop)
    # A separate direct loop computed the rows before the first-mark split.
    for j in range(n):
        for y in range(height | 1, (3*height+1)//2, 2):
            assert total[j].get(y, 0) >= coeff[j].get(y, 0)
    def allowed(j, y):
        return not heavy or (y*total[j][y])**2 >= height
    left = sum((term for j, r in enumerate(coeff) for y, term in r.items()
                if allowed(j, y) and gap(y, height, n-j-1) > n-j-1), F(0))
    right = sum((term for j, y, term in last if allowed(j, y)), F(0))
    assert left == right
    return {"height": height, "heavy": heavy, "n": n,
            "site_dates": sum(map(len, coeff)), "visits": clocks,
            "selected": len(last), "mass_per_clock": interval(left/n)}


def truncated():
    n = 32
    arrivals = [defaultdict(F) for _ in range(n)]
    total = [defaultdict(F) for _ in range(n)]
    for x in range(1, 4096, 2):
        y, mass = x, F(1, x)
        for j in range(n):
            total[j][y] += mass
            mass -= mass/(3*y+1)
            y = odd_step(y)
        d, a, w = approach(x)
        if d < n:
            arrivals[d][a] += w/x
    return [check_shell(arrivals, total, n, h, flag)
            for h in (4, 8, 16, 32, 64, 128) for flag in (False, True)]


def compressed(r, n, h):
    # Replace all arrival times past r by the common last layer M_r.
    layers = [defaultdict(F) for _ in range(r+1)]
    for x in range(1, 1 << (8*r), 2):
        y, mass = x, F(1, x)
        for t in range(r+1):
            if marked(y):
                layers[t][y] += mass
                break
            mass -= mass/(3*y+1)
            y = odd_step(y)
    sites = set().union(*layers)
    results = {"A": [0, 0], "B": [0, 0]}
    for a in sites:
        visits, y, total_div = [], a, 0
        for i in range(2*n+1):
            if inside(y, h):
                visits.append((i, y, total_div))
            z = 3*y+1
            total_div += (z & -z).bit_length()-1
            y = z//(z & -z)
        for j, (i, y, divisions) in enumerate(visits):
            if i > n:
                break
            g = visits[j+1][0]-i if j+1 < len(visits) else n
            w = F(a*3**i, y << divisions)
            for name, layer, count in (("B", min(n-i, r), min(n, g)),
                                       ("A", r, min(n-i, g))):
                term = w*layers[layer].get(a, 0)*count/n
                lo, hi = interval(term)
                results[name][0] += lo
                results[name][1] += hi
    return {"r": r, "n": n, "height": h, "sites": len(sites), **results}


def log_on_unit(z):
    # 1 <= z <= 2. 0 <= (z-1)/(z+1) <= 1/3.
    w = (z-1)/(z+1)
    lo = 2*sum(w**i/i for i in range(1, 35, 2))
    return lo, lo+F(9, 4*35*3**35)


LN2 = log_on_unit(F(2))


def log_bounds(x):
    assert x >= 1
    e = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 1 << e:
        e -= 1
    unit = x/(1 << e)
    scale = 1 << 48
    ul = F(unit*scale//1, scale)
    uh = F(-((-unit*scale)//1), scale)
    return e*LN2[0]+log_on_unit(ul)[0], e*LN2[1]+log_on_unit(uh)[1]


def entropy(weights):
    Z = sum(weights)
    assert Z > 0
    lo = hi = 0
    for v in weights:
        if not v:
            continue
        low, high = log_bounds(Z/v)
        lo += (PREC*v/Z*low)//1
        hi -= (-PREC*v/Z*high)//1
    assert 0 <= lo <= hi
    return [lo, hi]


def shell(rows, h, n):
    from math import isqrt
    b = isqrt(h.bit_length()-1)
    assert b <= n
    prices, mix = {}, []
    A, B, raw = F(0), F(0), F(0)
    for y in range(h | 1, (3*h+1)//2, 2):
        g = gap(y, h, n)
        u = F(min(g, n), n)
        def density(j):
            v, den = rows[j]
            return F(v[y % len(v)], den)
        for j in range(n):
            l = density(j)
            if l*l >= h and g > n-1-j:
                A += l/(y*n)
        p = density(n)
        if p*p >= h:
            B += p*u/y
            prices[y] = str(u)
        raw += p
        mix.append((1-u)*density(b)+u*p)
    return {"height": h, "n": n, "reference_depth": b, "in_range": n**25 >= h**24,
            "size": len(mix), "heavy_prices": {str(k): v for k, v in prices.items()},
            "A": interval(A), "B": interval(B), "mean": interval(raw/len(mix)),
            "mixed_mean": interval(sum(mix)/len(mix)), "entropy_nats": entropy(mix)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    rows = [([1], 1)]
    for j in range(8):
        rows.append(row(*rows[-1]))
    body = {"precision": PREC, "controls": telescopes(),
            "truncated_mark_paths": truncated(),
            "compressed": [compressed(r, n, h) for r, n, h in
                           ((1, 8, 8), (1, 128, 128), (1, 512, 512), (2, 64, 64))],
            "rows": [shell(rows, h, n) for h, n in
                     ((4, 8), (6, 8), (8, 8), (4, 1), (12, 3), (82, 7), (128, 8))]}
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified last visits, return prices, two trit tests and entropy intervals.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
