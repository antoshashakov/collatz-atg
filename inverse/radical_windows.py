"""Finite exact checks for radical-windows.md. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import json


def shortcut(x, c=1):
    return ((3 * x + c) if x % 2 else x) // 2


def local(A, c, length):
    x, p = A, 0
    z = F(A)
    for i in range(length):
        y = shortcut(x, c)
        q = p + x % 2
        zz = F((1 << (i + 1)) * y, 3 ** q)
        step = F(c * (1 << i), 3 ** q) if x % 2 else F(0)
        assert zz - z == step
        assert abs(zz - A) <= abs(c) * (i + 1) * (1 << (i + 1))
        x, p, z = y, q, zz


def radical_table(n):
    out = [1] * (n + 1)
    seen = bytearray(n + 1)
    for p in range(2, n + 1):
        if seen[p]:
            continue
        for i in range(p, n + 1, p):
            seen[i] = 1
            if p > 3:
                out[i] *= p
    return out


def marks(n, exponents):
    """All reduced odd fractions in (1), exactly, for each 1 <= x <= n."""
    rad = radical_table(2 * n * n)
    out = {e: {x: [] for x in range(1, n + 1)} for e in exponents}
    for x in range(1, n + 1):
        # A numerator outside [1, 2*x*w] cannot occur.
        # For coprime v,w, rad_6(vw) = rad_6(v)*rad_6(w).
        rmax = 0
        while (rmax + 1) ** 10 <= x ** 9:
            rmax += 1
        for w in range(1, x + 1, 2):
            if rad[w] > rmax:
                continue
            lo = max(1, (x + 1 - rmax) * w)
            hi = (x - 1 + rmax + 1) * w
            # Keep one additional unit of radius for fractional distances.
            lo = max(1, lo - w)
            for v in range(lo | 1, hi + 1, 2):
                r = rad[w] * rad[v]
                if r > rmax or gcd(v, w) != 1:
                    continue
                z = r * (w + abs(x * w - v))
                if z > (rmax + 1) * w:
                    continue
                for e in exponents:
                    a, b = e
                    if z ** b <= w ** b * x ** a:
                        out[e][x].append(F(v, w))
    # Independent unpruned replay on a smaller square.
    for x in range(1, 35):
        direct = {e: [] for e in exponents}
        for w in range(1, x + 1, 2):
            for v in range(1, 2 * x * w + 1, 2):
                if gcd(v, w) != 1:
                    continue
                q = v * w
                d = 1
                p = 2
                while p * p <= q:
                    if q % p == 0:
                        if p > 3:
                            d *= p
                        while q % p == 0:
                            q //= p
                    p += 1
                if q > 3:
                    d *= q
                z = d * (w + abs(x * w - v))
                for e in exponents:
                    a, b = e
                    if z ** b <= w ** b * x ** a:
                        direct[e].append(F(v, w))
        for e in exponents:
            assert direct[e] == out[e][x]
    return out


def radius(a):
    return isqrt(a.bit_length() - 1)


def factor(a):
    h = ((a ** 19).bit_length() - 1) // 20
    assert (1 << (20 * h)) <= a ** 19 < (1 << (20 * (h + 1)))
    return 1 + F(1, 1 << h)


def odd(a):
    u = 3 * a + 1
    e = (u & -u).bit_length() - 1
    return u >> e, e


def crossing(b, target):
    seen, states, score = set(), [b], [F(1)]
    while states[-1] < target:
        x = states[-1]
        if x in seen:
            return [], []
        seen.add(x)
        y, e = odd(x)
        states.append(y)
        score.append(score[-1] * F(3, 1 << e) / factor(x))
    return states, score


def replay(m, n, ymax):
    # For these small x, 1 percent of log_2 x rounds to zero.
    # Also exercise the normalization over the longer cleanliness windows.
    clean = set()
    max_occupancy = 0
    for x in range(1, ymax, 2):
        values, y, p, count = set(), x, 0, 0
        for i in range(radius(x) + 1):
            assert y <= n
            for v in m[y]:
                U = v * F(1 << i, 3 ** p)
                assert U.numerator & -U.numerator == 1 << i
                assert U.denominator % 2 == 1
                assert U not in values
                values.add(U)
                count += 1
            y, p = shortcut(y), p + y % 2
        max_occupancy = max(max_occupancy, count)
        if count == 0:
            clean.add(x)

    total = 0
    transfers = 0
    records = []
    for Y in range(2, ymax + 1):
        passing = set()
        paths = {}
        for b in range(1, Y, 2):
            states, score = crossing(b, Y)
            if states:
                total += 1
                paths[b] = (states, score)
                if b in clean and b % 3:
                    if all(score[t] > 1 for t in range(1, len(states))
                           if states[t] in clean or t + 1 == len(states)):
                        passing.add(b)
        cutoff = min(passing, default=Y)
        records.append([Y, cutoff])
        for b, (states, score) in paths.items():
            candidates = [i for i in range(1, len(states))
                          if states[i] in clean or i + 1 == len(states)]
            s = min(candidates, key=lambda j: (score[j], -j))
            assert cutoff <= states[s]
            assert states[s] % 3
            if s + 1 < len(states):
                transfers += 1
                assert states[s] in passing
            for i in candidates:
                assert i <= s or score[i] > score[s]
    return dict(fractions=sum(map(len, m.values())),
                marked_states=sum(bool(v) for v in m.values()),
                max_marks=max(map(len, m.values())),
                max_on_cleanliness_window=max_occupancy,
                starts_clean=len(clean),
                first_crossings=total,
                extracted_below_target=transfers,
                nonsentinel_cutoffs=[r for r in records if r[0] != r[1]])


def main():
    margin = 19 * F(978, 1000) - 20 * F(909, 1000) - 19 * 4 * F(1, 1000)
    assert margin == F(326, 1000)
    assert F(1, 1000) + F(1002, 1000) * F(901, 1000) < F(905, 1000)
    assert F(691, 10000) < min(1 - F(93088, 100000), F(95, 1100))
    for c in [-1, 1, 5]:
        for A in range(1, 257):
            local(A, c, 36)
    for h in range(2, 65):
        x = (1 << h) - 1
        for i in range(h):
            assert x % 2
            x = shortcut(x)
        assert x == 3 ** h - 1 and 2 ** 10 <= x ** 9
    # A planted absorbing value at 3^h keeps a genuine radical-one mark
    # at every date. Its normalized ratio is 2/3 instead of near 1.
    for h in [10, 100, 1000]:
        x = 3 ** h
        assert F(2 * x, 3) - x != F(1, 3)
    n, ymax = 160, 64
    runs = marks(n, [(9, 10), (1, 2), (1, 4)])
    results = dict(max_x=n, max_target=ymax, normalized_maps=[-1, 1, 5],
                   identity_checks=3 * 256 * 36, mersenne_endpoints=63,
                   radical_margin=str(margin),
                   by_exponent={str(F(*e)): replay(m, n, ymax)
                                for e, m in runs.items()})
    raw = json.dumps(results, indent=2) + "\n"
    Path(__file__).with_suffix(".json").write_text(raw, encoding="utf-8")
    print(raw)


if __name__ == "__main__":
    main()
