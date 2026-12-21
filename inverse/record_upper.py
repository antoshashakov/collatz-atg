"""Exact record-cone split and the shell return bounds for two clocks."""
import argparse
import json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from harmonic_trace import row
from shell_return import gap, interval, PREC

OUT = Path(__file__).with_suffix(".json")
# Keep the absolute row denominator rather than recomputing the law per atom.
ROWS = [([1], 1)]


@lru_cache(None)
def density(n, y):
    table, den = ROWS[n]
    return F(table[y % len(table)], den)


@lru_cache(None)
def cone(n, y, budget=0):
    # budget=5P−8j. Charge back only first gaps that can matter in n steps.
    if budget < 0:
        return F(0)
    if budget >= 3*n:
        return density(n, y)
    value = density(n, y)
    e = 1
    while budget+5*e-8 < 3*(n-1):
        z, rem = divmod((y << e)-1, 3)
        if not rem:
            value -= F(3, 1 << e)*(density(n-1, z)-cone(n-1, z, budget+5*e-8))
        e += 1
    assert 0 <= value <= density(n, y)
    return value


@lru_cache(None)
def record_words(n):
    # Words are printed in forward time, with every positive prefix dense.
    if not n:
        return [()]
    return [w+(e,) for w in record_words(n-1)
            for e in range(1, (8*n-1)//5-sum(w)+1)]


def dense(a, extended=False):
    x, s = a, 0
    num, den = (317, 200) if extended else (8, 5)
    last = ((a**5).bit_length()-1)//3 if extended else a.bit_length()-1
    if extended == 2:
        while 3**(last+1) <= a << (last+1):
            last += 1
        assert 3**last <= a << last and 3**(last+1) > a << (last+1)
    for t in range(1, last+1):
        s += x & 1
        if num*s <= den*t:
            return False
        x = (3*x+1)//2 if x & 1 else x//2
    return True


def split(n, y):
    short, long = F(0), F(0)
    counts = [0, 0]
    for j in range(n+1):
        for w in record_words(j):
            a = y
            for e in reversed(w):
                a, rem = divmod((a << e)-1, 3)
                if rem:
                    break
            else:
                t = sum(w)
                assert a > 0 and a & 1
                term = F(3**j, 1 << t)*cone(n-j, a)
                if (1 << t) <= a:
                    assert 3**j <= y
                    short += term
                    counts[0] += 1
                else:
                    assert dense(a)
                    long += term
                    counts[1] += 1
    assert short+long == density(n, y)
    return short, long, counts


def explicit(h, n, horizon, extended=False):
    total = F(0)
    num, den = (317, 200) if extended else (8, 5)
    eligible, retained = 0, 0
    for a in range(1, horizon+1, 2):
        if not dense(a, extended):
            continue
        eligible += 1
        y, t = a, 0
        prices = 0
        for j in range(1, n+1):
            z = 3*y+1
            t += (z & -z).bit_length()-1
            if den*t >= num*j:
                break
            y = z//(z & -z)
            long = (1 << (3*t)) > a**5 if extended else (1 << t) > a
            if extended == 2:
                long = 3**t > a << t
            if long and h <= y and 2*y < 3*h:
                g = min(n, gap(y, h, n))
                prices += g
                total += F(3**j*g, n*y*(1 << t))
                retained += 1
        assert prices <= 2*n
    return {"height": h, "depth": n, "horizon": horizon,
            "eligible": eligible, "retained_terms": retained, "F": interval(total)}


def exponents():
    # 1.58496 < log2(3) < 1.585, no floating point.
    assert 2**158496 < 3**100000 < 2**158500
    gamma, kappa, scale = F(158496, 100000), F(317, 200), F(5, 3)
    xi = scale*(kappa-1)/(1+scale*(gamma-1))
    gain = F(6916, 100000)-F(989, 1000)*(1-gamma/kappa)*scale
    assert xi < F(494, 1000) and gain > F(691, 10000)
    return {"short_power_upper": str(xi), "tail_power_lower": str(gain)}


def certificate():
    for _ in range(7):
        ROWS.append(row(*ROWS[-1]))
    tests = []
    short_examples, long_examples = [], []
    for n in range(1, 8):
        sums = [F(0), F(0)]
        counts = [0, 0]
        largest = F(0)
        for y in range(1, 256, 2):
            u, v, c = split(n, y)
            sums[0] += u/y
            sums[1] += v/y
            counts[0] += c[0]
            counts[1] += c[1]
            largest = max(largest, cone(n, y))
            if 3*(u+v)**2 >= 2*y and y >= 3:
                case = [n, y, interval(u), interval(v)]
                (short_examples if u >= v else long_examples).append(case)
        tests.append({"n": n, "terminal_words": len(record_words(n)),
                      "counts": counts, "cone_observed_max": interval(largest),
                      "short_reciprocal": interval(sums[0]),
                      "long_reciprocal": interval(sums[1])})
    cases = [(64, 64, 32), (256, 256, 64), (1024, 1024, 256),
             (4096, 4096, 1024), (16384, 16384, 1024)]
    return {"precision": PREC, "rows": tests, "candidate_short": short_examples,
            "candidate_long": long_examples,
            "forward": [explicit(h, n, a) for h, n, a in cases],
            "exponents": exponents(),
            "extended": [explicit(h, n, a, True) for h, n, a in cases],
            "critical": [explicit(h, n, a, 2) for h, n, a in cases]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    body = certificate()
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified cone recursion, record split, two exponents and 15 finite upper sums.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
