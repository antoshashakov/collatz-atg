"""Exact finite checks for phase-packets.md and sparse-boundary.md."""
import argparse
import json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


def step(x, sign=1):
    return (3*x + sign)//2 if x & 1 else x//2


def segment(x, n):
    p = 0
    for _ in range(n):
        p += x & 1
        x = step(x)
    return x, p


def valuation_two(n):
    return (n & -n).bit_length() - 1


@lru_cache(None)
def numerator(n, y):
    # 2**n B**n 1(y). This trit recurrence is valid at negative y too.
    if n == 0:
        return 1
    a = numerator(n-1, 2*y)
    if y % 3 == 2:
        a += 3*numerator(n-1, (2*y-1)//3)
    return a


def negative_layer(e):
    hits = []
    for v in range(1, (1 << e)+1):
        remaining, w = e, v
        while w > 1 and remaining >= 0 and w <= (1 << remaining):
            remaining -= 1 - (w & 1)
            w = step(w, -1)
        if w == 1 and remaining == 0:
            hits.append(v)
    return hits


def branches():
    cases = [0, 0]
    for x in range(3, 8192, 4):
        r = valuation_two(x+1)
        y, p = segment(x, r)
        assert p == r and y == 3**r*((x+1) >> r)-1
        if y % 4 == 0:
            assert segment((x-1)//2, r+1) == segment(x, r+2) == (y//4, r)
            cases[0] += 1
        else:
            assert segment(3*x+2, r) == (3*y+2, r)
            end, n = segment(x, r+2)
            assert n == r+1 and segment(3*x+2, r+2) == (end, r)
            assert step(3*x+1) == step(x)
            assert numerator(r, y) == numerator(r, 3*y+2) == numerator(r, -1)
            cases[1] += 1
    prices = {}
    for r in (2, 3, 4):
        price = Fraction(4*numerator(r, -1), 3**(r+1))
        if r <= 3:
            residue = pow(2, -1, 3**(r+1))
            assert numerator(r+1, residue) == 7
            price += Fraction(7, 3**(r+1))
        prices[r] = str(price)
        assert price >= Fraction(59, 27)
    return {"shorter": cases[0], "same_date": cases[1], "lower_bounds": prices}


def inverse_rows(y, length, limit):
    row = [(y, 0)]
    for i in range(length+1):
        yield i, row
        nxt = []
        for z, e in row:
            if e < limit:
                nxt.append((2*z, e+1))
            if z % 3 == 2:
                nxt.append(((2*z-1)//3, e))
        row = nxt


def exact_cores(r, k, layers):
    # Force two runs separated by one even, and z == 1 (mod 3).
    u = -pow(3**r, -1, 2**(r+1)) % 2**(r+1)
    while (2**r*u-1) % 3 != 1:
        u += 2**(r+1)
    z = 2**r*u-1
    w = (3**r*u-1)//2
    edge = (4*z-1)//3
    assert segment(edge, 2) == (z, 1)
    assert segment(z, r+1) == (w, r)
    assert (w+1) % 2**r == 0
    d = 2*r+1
    target, p = segment(z, d)
    assert p == 2*r
    checks = {}
    for j, row in inverse_rows(target, d+2, k+2):
        if j < d:
            continue
        no = j-d
        if no == 2:
            assert {x for x, e in row if e == 2} == {edge}
            assert all(e >= 2 for _, e in row)
            continue
        assert all(e >= 1+no for _, e in row)
        sizes = []
        for i in range(k+1):
            got = {x for x, e in row if e == 1+no+i}
            expected = {2**no*3**i*(z+1)-v
                        for core in (0, 1) if i+no >= core
                        for v in layers[i+no-core]}
            assert got == expected
            sizes.append(len(got))
        checks["after" if no == 0 else "before"] = sizes
    return {"odd_run": r, "z": z, "terminal": target, **checks}


def compute():
    layers = [negative_layer(e) for e in range(11)]
    counts = list(map(len, layers))
    partial = sum(Fraction(c, 3**i) for i, c in enumerate(counts))
    upper = partial + 3*Fraction(2, 3)**len(counts)
    gap = Fraction(3, 2) - Fraction(3, 4)*upper
    assert upper < Fraction(26, 15) and gap > Fraction(1, 5)
    # Below these alternatives the stated positive shortcut argument changes.
    assert step(1, -1) == 1
    assert (2*1-5)//3 == -1 and step(-1, 5) == 1
    # A planted edge at the parity switch spoils the exact pair meeting.
    witness = next(x for x in range(3, 100, 4)
                   if segment(x, valuation_two(x+1))[0] % 4 == 2)
    r = valuation_two(witness+1)
    y, _ = segment(witness, r)
    actual = step(step(y))
    altered = step(step(y)+1)
    assert actual != altered
    return {
        "branches": branches(),
        "negative_counts": counts,
        "partial": str(partial), "upper": str(upper), "gap_lower": str(gap),
        "two_runs": [exact_cores(r, 5, layers) for r in (8, 16, 32, 64)],
        "controls": {"minus_fixed": 1, "plus_five_negative_parent": -1,
                     "planted_at": y, "true_end": actual, "changed_end": altered},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = json.dumps(compute(), indent=2) + "\n"
    if args.check:
        assert Path(__file__).with_name("phase-packets.json").read_text(encoding="utf8") == output
        print("phase packets OK")
    else:
        print(output, end="")
