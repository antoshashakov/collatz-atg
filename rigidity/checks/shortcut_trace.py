"""Integer checks for the moved-conductor shortcut and odd-clock tests."""
import argparse
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

FILE = Path(__file__).resolve().parents[1] / 'evidence' / 'shortcut_trace.json'
SCALE = 10**11


def step(x, a=1):
    return (3*x+a)//2 if x & 1 else x//2


def run(x, d, a=1):
    for _ in range(d):
        x = step(x, a)
    return x


def chi(x):
    return 1 if x & 1 else -1


def moved(x, d):
    return chi(run(x, d))


def primitive(x, h):
    age = 0
    for i in range(h):
        if x & 1:
            age = h-i
        x = step(x)
    if not age:
        return 0
    return ((1 << h) - (1 << (age-1)))*chi(x)


def test_filters():
    records = []
    for h in range(2, 10):
        m = 1 << (h+1)
        p = [primitive(x, h) for x in range(m)]
        assert all(p[i] == -p[i+m//2] for i in range(m//2))
        if h == 2:
            assert p == [0, 2, -3, -3, 0, -2, 3, 3]
        for d in range(4):
            b = 1 << (h+d)
            for y in range(b):
                assert primitive(run(y, d), h) == -primitive(run(y+b, d), h)
        # e fixed. A first odd at date 0 has charge from dates j=1..e.
        # For j <= h the weight is 1-2^(j-1-h); all earlier inputs drop
        # out of the age. Those j>h have charge zero.
        for e in range(1, 100):
            numerator = sum((1 if j == e else -1)*((1 << h)-(1 << (j-1)))
                            for j in range(1, min(h,e)+1))
            assert numerator == (2-min(e,h+1))*(1 << h)-1
        records.append({"h": h, "primitive_modulus": m, "max_e_checked": 99,
                        "numerators": p if h <= 3 else None})
    return records


def advance(row):
    d = len(row)
    out = [(row[2*y % d] + (3*row[((2*y-1)//3) % d] if y % 3 == 2 else 0))
           for y in range(3*d)]
    assert sum(out) == 6*sum(row)
    return out


def direct_words(n, tab):
    # Push a fair trit input through the fixed word. At the output it
    # is uniform on its residue modulo 3^(# odd steps).
    expected = [0]*len(tab)
    for mask in range(1 << n):
        r, m = 0, 1
        for j in range(n):
            if (mask >> j) & 1:
                m *= 3
                r = 3*r+1
            r = (r + (r & 1)*m)//2
        for k in range(r, len(tab), m):
            expected[k] += m
    assert expected == tab


def signed_source(tabs, j):
    q = 3**(j+1)
    def diff(k, x):
        return F(tabs[k+1][x % (3**(k+1))]-2*tabs[k][x % (3**k)], x*(2**(k+1)))
    values = [F(0)]*(3*q+1)
    src = [F(0)]*(3*q+1)
    for x in range(1, 6*q+1):
        z = step(x)
        if z > 3*q:
            continue
        val = diff(j, x)*(F(3*x, 3*x+1) if x & 1 else 1)
        values[z] += val
        if x > q:
            src[z] += val
    assert all(values[x] == diff(j+1, x) for x in range(1, 3*q+1))
    return {"index": j+1, "source_count": sum(bool(z) for z in src),
            "total_variation_floor": int(sum(map(abs, src))*SCALE)}


def test_row(n, tabs):
    m = isqrt(n)
    num = tabs[n]
    den = 2**n*n
    small = tabs[m]
    gap = n-m
    data = {}
    for h in sorted({0, n//3, n, 2*n}):
        total = 0
        for y in range(1, len(num)+1):
            dy = num[y % len(num)]-(small[y % len(small)] << gap)
            total += SCALE*dy*moved(y,h)//(den*y)
        data[str(h)] = [total, total+len(num)]
    return {"n": n, "m": m, "Z_by_H": data}


def convex_test(n, cutoff):
    # Only build the initial rows actually needed to evaluate the
    # low prefix. Outside a complete period, wrap if and only if
    # the previous row is already known in full.
    old = [1]
    for j in range(1, n+1):
        period = 3**j
        length = min(period, (cutoff << (n-j))+1)
        new = []
        for y in range(length):
            i = (2*y) % (period//3)
            z = ((2*y-1)//3) % (period//3)
            new.append(old[i] + (3*old[z] if y%3 == 2 else 0))
        old = new
    p, v = 0, 0
    for y in range(1, cutoff+1):
        p += old[y % (3**n)] - (1 << n)
        v += p
    return str(F(v, 1 << n))


def certificate():
    tabs = [[1]]
    for n in range(1, 10):
        tabs.append(advance(tabs[-1]))
        if n <= 7:
            direct_words(n, tabs[n])
    for h in range(13):
        assert all(moved(x,h) == -moved(x+(1 << h), h) for x in range(1 << h))
    # Exact obstruction from the negative-sign law. Positive 1 is fixed
    # and odd, while its weight is expansive instead of discounted.
    assert step(1,-1) == 1
    assert step(-1,5) == 1 and step(5) == 8
    assert run(1,2) == 1
    convex = {str(y): convex_test(13,y) for y in (672,673,5138,5639)}
    assert F(convex["673"]) > 0 and F(convex["5639"]) > 70000
    return {"scale": SCALE, "rows": [test_row(n,tabs) for n in range(2,10)],
            "convex_test_n_13": convex,
            "signed_sources": [signed_source(tabs, j) for j in range(6)],
            "filters": test_filters(), "controls": {"minus_one_expansion": "3/2",
            "plus_five_invalid_source": -1, "deleted_edge_at_5": [5,8],
            "actual_positive_return": [1,2,1]}}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check', action='store_true')
    args = p.parse_args()
    if not __debug__:
        p.error('Assertions required')
    result = certificate()
    if args.check:
        assert result == json.loads(FILE.read_text(encoding='utf-8'))
        print('checked 8 shortcut rows, 6 signed sources, and primitive filters')
    else:
        print(json.dumps(result, indent=2))
