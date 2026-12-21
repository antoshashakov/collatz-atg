"""Exact finite checks for odd-ap.md, negative-lifts.md and lift-annulus.md."""

import argparse
from fractions import Fraction as F
from math import ceil
import json
from pathlib import Path

FILE = Path(__file__).resolve().parents[1] / "evidence" / "negative_lifts.json"
SCALE = 1 << 48


def T(x, q=1):
    return (3*x+q)//2 if x % 2 else x//2


def orbit(x, steps, q=1):
    out = [x]
    for _ in range(steps):
        x = T(x, q)
        out.append(x)
    return out


def finite_factor(d):
    # Finite phase argument, all nonzero frequencies. Test the
    # divisibility alternative for every step as a rational inequality.
    n = (d-1).bit_length()
    H = ((n+1)**2-1).bit_length() + 5
    S = 2**H
    assert 4*n*(H+1) < S
    tiny = 0
    for x in range(1, d):
        c = x if 2*x <= d else x-d
        if (20+2*S)*abs(c) >= d:
            continue
        tiny += 1
        assert c % 4**(n-1)
        for b in range(2, H+1):
            y = (9*c*pow(2, -b, d)) % d
            r = y if 2*y <= d else y-d
            if (20+2*S)*abs(r) <= d:
                assert 2**b*r == 9*c
    assert all(((3*x+1)*pow(2, -1, d)) % d in range(d) for x in range(d))
    return {"d": d, "pairs": n, "H": H, "tiny_nonzero": tiny}


def projected_value(y, r, d, memo):
    # 2^r B^r g(y), evaluated by inverse recursion.
    key = (y, r)
    if key in memo:
        return memo[key]
    if r == 0:
        value = d*int(y % d == d-1)
    else:
        value = projected_value(2*y, r-1, d, memo)
        if y % 3 == 2:
            value += 3*projected_value((2*y-1)//3, r-1, d, memo)
    memo[key] = value
    return value


def bound(num, den):
    a = sum(SCALE*x//(den*y) for y, x in num.items())
    return [a, a+len(num)]


def low(D, H):
    d = 2**D-1
    den = D*(D+1)//2 * 2**D
    max_y = H*d
    num = {y: -D*2**D*d*int(y%d == d-1) for y in range(1, max_y)}
    hits = 0
    max_visits = 0
    for m in range(1, H*2**D+2):
        x = m*d-1
        b = m+1
        # For this lift b_j V_j = (m+1) A_j exactly.
        V = F(1)
        am = 1
        partial = F(1, b)
        visits = 0
        for j in range(1, D+1):
            assert x%2 == b%2
            if x%2:
                am *= 3
                V *= F(3*b, 3*b-1)
            x = T(x)
            b = T(b, -1)
            assert x + b == m * 2**(D-j)*am
            assert b*V == F(am*(m+1), 2**j)
            assert 2*x >= d-1
            partial += 1/(b*V)
            if x < max_y:
                num[x] += d*am*2**(D-j)
                assert b*V <= 3*H
                visits += 1
        assert partial <= 6 and visits <= 18*H
        hits += visits
        max_visits = max(max_visits, visits)
    memo = {}
    for y, value in num.items():
        check = sum(projected_value(y, r, d, memo)*2**(D-r)
                    for r in range(1, D+1))
        assert value == check-D*2**D*d*int(y%d == d-1)
    return {"D": D, "H": H, "hits": hits, "max_visits": max_visits,
            "signed": bound(num, den),
            "positive": bound({y: a for y, a in num.items() if a>0}, den)}


def shifted_weight(x, cap, cache):
    # W_cap(x)/x from exact finite first exits. The path under
    # consideration is always in the cap until its last departure.
    path, seen = [], set()
    while x <= cap and x not in cache and x not in seen:
        seen.add(x)
        path.append(x)
        x = T(x)
    value = F(1,x) if x > cap else cache.get(x,F(0))
    for z in reversed(path):
        value *= F(3 if z%2 else 1, 2)
        cache[z] = value
    return value


def widened(D, H):
    # Compact-replacement identity for small D. Use trit depth 1 to
    # stress a nonconstant replacement even below D=8.
    q = 2**D
    Z = H*q*q
    Y = ceil(F((Z+1)*3**D, q))
    u = [F(0)]*(Z+1)
    for m in range(1, Z//(q-1)+1):
        for b in range(1, m+1):
            x = m*q-b
            if x <= Z:
                u[x] += F(q,m)
                for j, (y, z) in enumerate(zip(orbit(x,D),orbit(b,D,-1))):
                    assert y+z == 2**(D-j)*m*3**sum(a%2 for a in orbit(x,j)[:-1])
    cache = {}
    defect = [F(0)] * Y
    for start in range(1,Z+1):
        c = u[start]-(start%3)  # rho_1=(0,1,2)
        defect[start] -= D*c
        x = start
        for _ in range(D):
            c *= F(3 if x%2 else 1, 2)
            x = T(x)
            assert x < Y
            defect[x] += c
    P = F(0)
    M = F(0)
    for y, a in enumerate(defect):
        if not a:
            continue
        cost = a*shifted_weight(y, Y, cache)
        if cost > 0:
            P += cost
        else:
            M -= cost
    assert P == M
    return {"D": D, "H": H, "Z": Z, "Y": Y,
            "changed": sum(bool(a) for a in defect),
            "positive_equals_negative_floor": SCALE*P.numerator//P.denominator}


def certificate():
    minus, plus = orbit(6,3,-1), orbit(30,5,5)
    assert 2*minus[-1] < 6
    assert 2*plus[-1] < 30
    assert orbit(6,3) == [6,3,5,8]
    out = {"scale": SCALE, "low": [low(D,H) for D,H in
                [(3,1),(5,1),(7,2),(9,3)]],
           "finite_factor": [finite_factor(d) for d in (7,31,127,511,8191,131071)],
           "widened": [widened(D,H) for D,H in [(3,1),(4,2),(5,2)]],
           "controls": {"minus":minus,"plus5":plus,"true":orbit(6,3),
                        "planted":[6,3,5,7]}}
    assert any(row["positive_equals_negative_floor"] > 0 for row in out["widened"])
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Assertions required")
    result = certificate()
    if args.check:
        assert result == json.loads(FILE.read_text(encoding="utf-8"))
        print("checked finite factor, negative lifts, compact changes and controls")
    else:
        print(json.dumps(result, indent=2))
