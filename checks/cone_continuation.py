"""Integer replay of the continuation cut, the first-exit comparison and its margins."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json

from arrival_kernel import log_bounds

OUT = Path(__file__).resolve().parents[1]/"evidence"/"cone-continuation.json"


def margins():
    a, b = log_bounds(2)
    c, d = log_bounds(3)
    lo = F(15849625, 10**7)
    hi = F(15849626, 10**7)
    assert lo < c/b <= d/a < hi
    k = F(317, 200)
    assert a > F(69, 100) and 2/(3*(k-hi)*a) < 30000

    def deficit(p):
        return 1-(p*log_bounds(1/p)[1]+(1-p)*log_bounds(1/(1-p))[1])/a

    assert deficit(1/k) > F(5003, 100000)
    assert 1/(1+(hi-1)*5/3) > F(505, 1000)
    assert 1/F(69, 100)-(hi-1)*2/3 > hi*2/3
    assert F(9654, 10000)-(1-lo/k) > F(9652, 10000)
    powers = [F(69, 100)*deficit(1/k), F(505, 1000)*deficit(F(2, 3)),
              1-F(9654, 10000), deficit(F(9652, 10000)/hi)]
    scaled = [int(z*10**7) for z in powers]
    assert min(scaled) > 345000
    return dict(gamma=[str(lo), str(hi)], lower_bounds_in_units_1e7=scaled)


def check_small():
    peak, pos, length, steps = 0, 0, 0, 0
    for n in range(1, 150001):
        x = n
        d = 0
        while x != 1:
            if x > peak:
                peak, pos = x, n
            x = (3*x+1)//2 if x % 2 else x//2
            d += 1
            assert d < 10000
        steps += d
        length = max(length, d)
    return dict(max_start=150000, peak=peak, first_peak_input=pos, length=length, total_steps=steps)


def audit_paths(knum, kden, budget=22):
    stats = Counter()
    witness = None

    def read(z, m):
        p = 0
        for _ in range(m):
            p += z % 2
            z = (3*z+1)//2 if z % 2 else z//2
        return p

    def visit(a, P, Z):
        nonlocal witness
        r, t, y = len(P)-1, P[-1], Z[-1]
        stats["words"] += 1
        # Restore every possible marked prefix and check the usable forward bits.
        powers = [(3**j).bit_length() for j in range(r+1)]
        score = [kden*s-knum*j for j, s in enumerate(P)]
        minimum = r
        for i in reversed(range(r)):
            if score[i] < score[minimum]:
                minimum = i
            n = minimum
            if i == n:
                continue
            l = n-i
            assert P[n]-P[i] <= knum*l//kden
            m = min(l, P[n]-powers[n])
            assert m >= 0
            assert read(Z[n], m)*knum >= m*kden
            stats["continuation_cuts"] += 1
            stats["ties"] += int(score[n] == score[i])
            stats["positive_clock"] += int(m > 0)
            if m >= 2 and i > 0 and n < r and witness is None:
                witness = dict(target=a, clocks=P, states=Z, cut=[i, n], bits=m)
        for sign, num, den in ((-1, 9, 5), (1, 11, 5)):
            vals = [sign*(den*s-num*j) for j, s in enumerate(P)]
            h = vals.index(max(vals))
            if h:
                m = P[h]-powers[h]
                p = read(Z[h], m)
                assert (num*p >= den*m) if sign == -1 else (num*p <= den*m+num)
                stats["extrema"] += 1
        for s in range(t+1, budget+1):
            if kden*s < knum*(r+1):
                continue
            z, rem = divmod((y << (s-t))-1, 3)
            if not rem:
                assert z % 2 and z > 0 and (3*z+1) >> (s-t) == y
                visit(a, P+[s], Z+[z])

    for a in (1, 3, 5, 7, 11, 23, 27, 41, 97, 127, 255, 65537):
        visit(a, [0], [a])
    return dict(kappa=str(F(knum, kden)), budget=budget, counts=dict(stats), sample=witness)


def comparison(k, high=False, add=1, plant=False):
    X = 1 << k
    N = X//32
    L = X*X if high else 3*X

    def step(z):
        if plant and z == 4:
            return L+1
        return (3*z+add)//2 if z % 2 else z//2

    @lru_cache(None)
    def strict(y):
        seen, s = set(), 0
        while y <= L and y not in seen:
            seen.add(y)
            s += 117 if y % 2 else -200
            if s <= 0:
                return False
            y = step(y)
        return y > L

    extra, counts = None, Counter()
    for x in range(X, 2*X+N-1):
        w = min(N, x-X+1, 2*X+N-1-x)
        path, seen, z = [], set(), x
        while z not in seen:
            if plant and z > L:
                break
            seen.add(z)
            path.append(z)
            z = step(z)
        if plant and z > L:
            path.append(z)
        d = next((j for j, y in enumerate(path) if y > L), None)
        if add == 1 and not plant:
            # No more strict records after the first repetition in these checks.
            assert z in (1, 2) and max(path[path.index(z):]) <= L
        claims, odds = [], []
        for j, y in enumerate(path):
            if y % 2:
                if y <= L and strict(y) and all(
                    200*(j-p) >= 317*i for i, p in enumerate(reversed(odds), 1)
                ):
                    claims.append([j, y])
                odds.append(j)
        good = [(i, y) for i, y in claims if d is not None and i < d]
        if len(good) != int(d is not None):
            counts["missing_cut"] += w
            assert plant
        if claims:
            assert d is not None
        if len(claims) > 1 and extra is None:
            extra = dict(address=x, exit=d, claims=claims)
        counts["cells"] += w
        counts["true_exit"] += w * int(d is not None)
        counts["uncapped_claims"] += w*len(claims)
        counts["claims_after_exit"] += w*(len(claims)-len(good))
        if d is not None and d > k:
            counts["late"] += w
            counts["late_premature"] += w*(len(claims)-len(good))
    assert counts["cells"] == X*N
    return dict(k=k, L=L, add=add, planted=plant, counts=dict(counts), duplicate=extra)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    ns = p.parse_args()
    data = dict(margins=margins(), small=check_small(),
                continuation=[audit_paths(317, 200), audit_paths(5, 3)],
                comparisons=[comparison(k, cap) for k in (5, 6, 7, 8, 9, 10, 12)
                             for cap in (False, True)],
                controls=[comparison(9, add=c) for c in (-1, 5)]+[comparison(9, plant=True)])
    assert data["continuation"][1]["counts"]["ties"] > 0
    assert data["controls"][-1]["counts"]["missing_cut"] > 0
    data["scope"] = ("Exact finite computations only. Claims use all odd records through L. "
                     "In the controls the enumeration ends at the first repeat or planted exit.")
    if ns.check:
        assert data == json.loads(OUT.read_text(encoding="utf-8"))
        print("Matched the small cap, entropy margins, marked cuts and first-exit claims.")
    else:
        OUT.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")
        print(data["margins"], data["small"])
        print([item["counts"] for item in data["continuation"]])
        print([item["duplicate"] for item in data["comparisons"] if item["duplicate"]])


if __name__ == "__main__":
    main()
