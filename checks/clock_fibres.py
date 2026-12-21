"""Exact endpoint, parity-clock, segment and grouped-price checks for clock-fibres.md."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

from arrival_kernel import certify

OUT = Path(__file__).resolve().parents[1] / "evidence" / "clock-fibres.json"


def step(x, q):
    return (3*x+q)//2 if x % 2 else x//2


def run(x, limit, q):
    """Return departures and endpoint, or None on repetition."""
    path, seen = [], set()
    while x <= limit:
        if x in seen:
            return None
        seen.add(x)
        path.append(x)
        x = step(x, q)
        assert x > 0
    return path + [x]


def strict(path):
    score = 0
    for w in path[:-1]:
        score += 317*(w % 2) - 200
        if score <= 0:
            return False
    return True


def width(path, q, groups, horizon=40):
    x, p, den, corr, minimum = path[0], 0, 1, 0, path[0]
    prod = F(1)
    for d, y in enumerate(path[:horizon+1]):
        minimum = min(minimum, y)
        # corr/den is the accumulated correction and has no rounding.
        assert x*den + q*corr == y*(1 << d)
        assert x*den*prod.denominator == (y << d)*prod.numerator
        assert den == 3**p
        if q == 1:
            assert F(corr, den) == y*F(2**d, den)*(1-prod)
        if q > 0:
            assert 0 < prod <= 1
        else:
            assert prod >= 1
        if d and (d <= 12 or d in (20, 32, 40)):
            groups[d, p, y].append((x, minimum))
        if y % 2:
            corr = 3*corr + (1 << d)
            p += 1
            den *= 3
            prod *= F(3*y, 3*y+q)
    return min(len(path), horizon+1)


def reverse(y, d, p, q):
    """All starting integers at a prescribed value and both clocks."""
    if p < 0 or p > d:
        return
    if d == 0:
        yield y
        return
    yield from reverse(2*y, d-1, p, q)
    if (2*y-q) % 3 == 0 and 2*y-q > 0:
        z = (2*y-q)//3
        assert z % 2
        yield from reverse(z, d-1, p-1, q)


def partial(start, d, q):
    xs, seen = [start], set()
    for _ in range(d):
        if xs[-1] in seen:
            return None
        seen.add(xs[-1])
        xs.append(step(xs[-1], q))
    return xs


def raw(q, size=640):
    groups = defaultdict(list)
    checks = comparisons = 0
    for x in range(1, size+1):
        xs, seen = [x], set()
        for _ in range(40):
            if xs[-1] in seen:
                break
            seen.add(xs[-1])
            xs.append(step(xs[-1], q))
        checks += width(xs, q, groups)
    for (d, p, y), points in groups.items():
        if d > 12:
            continue
        inv = set()
        for x in reverse(y, d, p, q):
            if x <= size:
                xs = partial(x, d, q)
                if xs:
                    inv.add((x, min(xs)))
        assert inv == set(points)
        comparisons += 1
    rows = []
    for b in (1, 8, 32, 128):
        active = [(g, [x for x, m in pts if m >= b]) for g, pts in groups.items()]
        active = [(g, xs) for g, xs in active if xs]
        tag, ys = max(active, key=lambda w: (len(w[1]), w[1][-1]-w[1][0]))
        rows.append(dict(floor=b, occupied=len(active), nonsingle=sum(len(xs) > 1 for _, xs in active),
                         largest=list(tag), inputs=ys, greatest_width=max(xs[-1]-xs[0] for _, xs in active)))
    return dict(q=q, uniform_starts=size, prefix_equations=checks,
                groups_inverted=comparisons, summary=rows)


def last_cut(path):
    # All times through the sampled exit, allowing a final short odd gap.
    scores = [0]
    for x in path[:-1]:
        scores.append(scores[-1]+317*(x % 2)-200)
    i = max(range(len(scores)), key=lambda j: (-scores[j], j))
    assert strict(path[i:])
    assert scores[i] == min(scores[:i+1])
    return i


def cap(X, L):
    # Exact small and large cap checks. Group even when the theorem only
    # asserts the energy upper at the larger caps.
    bands = defaultdict(list)
    complete = defaultdict(list)
    high = low = 0
    prices = []
    for a in range(1, X+1):
        path = run(a, L, 1)
        if path is None or not strict(path):
            continue
        D = 1 << (a.bit_length()-1)
        j = next(i for i, z in enumerate(path) if z < D or z > L)
        tag = D, j, sum(z % 2 for z in path[:j]), path[j]
        assert min(path[:j]) >= D and path[j]*2 >= D
        assert max(path[:j]) <= L
        assert a <= F(tag[3] << j, 3**tag[2])
        low += path[j] < D
        high += path[j] > L
        bands[tag].append(a)
        prices.append(F(1, a))
    E = sum((sum(F(1, a) for a in group)**2 for group in bands.values()), F(0))
    assert sum(prices)**2 <= len(prices)*E
    assert E >= sum(v*v for v in prices)
    N = X//32
    cells = 0
    for x in range(X, 2*X+N-1):
        path = run(x, L, 1)
        if path is None:
            continue
        d, y = len(path)-1, path[-1]
        p = sum(z % 2 for z in path[:-1])
        i = last_cut(path)
        r = sum(z % 2 for z in path[:i])
        Z = F(y << d, 3**p)
        Zp = F(y << (d-i), 3**(p-r))
        assert Zp == Z*F(3**r, 2**i)
        assert x <= Z and path[i] <= Zp and path[i] % 2
        mult = min(N-1, x-X)-max(0, x-2*X+1)+1
        assert 1 <= mult <= N
        cells += mult
        complete[d, y].append((p, x, min(path), mult))
    if X <= 128:
        brute = sum(run(n+j, L, 1) is not None for n in range(X, 2*X) for j in range(N))
        assert brute == cells
    if L >= X*X:
        assert all(len(run(a, L, 1))-1 >= 5*(X.bit_length()-1)//3
                   for group in bands.values() for a in group)
    return dict(X=X, L=L, high_cap=L >= X*X, records=len(prices), downward=low, upward=high,
                groups=len(bands), multiple_groups=sum(len(g)>1 for g in bands.values()),
                energy=str(E), errors=cells, total=X*N, occupied_dates_and_values=len(complete),
                peak_cells=max((sum(w[-1] for w in g) for g in complete.values()), default=0))


def collision():
    # First force one exact meeting. Then lift both inputs with one offset.
    base = [311291, 311295]
    first = [partial(a, 56, 1) for a in base]
    assert all(strict(p) and p[-1] == 648425 for p in first)
    assert all(sum(z % 2 for z in p[:-1]) == 36 for p in first)
    assert all(x != y for x, y in zip(first[0][:-1], first[1][:-1]))
    k = 18
    m = (-648426*pow(3**36, -1, 1 << k)) % (1 << k)
    starts = [a+(m << 56) for a in base]
    X = 1 << starts[0].bit_length()
    paths = [partial(x, 56+k, 1) for x in starts]
    L = max(max(p[:-1]) for p in paths)
    assert L >= 3*X
    for x, p in zip(starts, paths):
        assert X//2 <= x < X and p[56] == 648425+m*3**36
        assert min(p) == x and p[-1] > L
        assert run(x, L, 1) == p and strict(p)
        assert all(3**sum(z % 2 for z in p[:j]) > 2**j for j in range(1,len(p)))
        assert sum(z % 2 for z in p[:-1]) == 54
    assert paths[0][56:] == paths[1][56:]
    return dict(base=base, base_endpoint=first[0][-1], meeting_date=56, meeting_odd_count=36,
                lift=m, starts=starts, X=X, cap=L, exit=paths[0][-1], date=56+k,
                odd_count=54, first_common=paths[0][56],
                cross_term=str(F(2, starts[0]*starts[1])))


def main():
    pars = certify()
    s = F(9309, 10000)
    b = 1-s
    assert F(pars["sigma_upper"]) < s
    assert 1-s*s == F(13342519, 10**8)
    assert 1-s*s+b > F(2025, 10000)
    assert 1-F(95, 100)**2 == F(975, 10000)
    assert F(93084, 100000) + F(989, 1000)/50000 < s
    # A planted terminal at the first even edge is off the affine table.
    assert step(4, 1) == 2 and 2*5 != 4
    return dict(collision=collision(), powers=dict(sigma=str(s), beta=str(b), peak=str(1-s*s), energy=str(1-s*s+b)),
                planted={"start":4, "image":5, "predicted":2},
                systems=[raw(q) for q in (1, -1, 5)],
                caps=[cap(x, l) for x in (32, 64, 128, 512, 2048) for l in (3*x, x*x)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    result = main()
    if parser.parse_args().check:
        assert result == json.loads(OUT.read_text(encoding="utf8"))
        print("clock_fibres OK")
    else:
        print(json.dumps(result, indent=2))
