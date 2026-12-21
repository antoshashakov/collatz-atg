"""Exact finite replay for packet-radicals.md, Python 3.10+, standard library."""
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path
import json

TILES = {-1: "111110100", 0: "111011100", 1: "111101001"}
P, Q, C, SHIFT = 729, 512, 217, 817
STEP = 120 * C


def radical6(n):
    assert n
    n = abs(n)
    r = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            if p > 3:
                r *= p
            while n % p == 0:
                n //= p
        p += 1
    return r * (n if n > 3 else 1)


def v3(x):
    assert x > 0
    v = 0
    while x % 3 == 0:
        v += 1
        x //= 3
    return v


def affine(bits):
    t, B, n = 1, 0, 0
    for b in bits:
        if b == "1":
            B = 3 * B + t
            n += 1
        else:
            assert b == "0"
        t *= 2
    return t, 3 ** n, B


def simulate(bits, c, defect=-1):
    Q0, P0, B = affine(bits)
    a = (-c * B * pow(P0, -1, Q0)) % Q0
    assert a > 0
    x, out = a, [a]
    for i, bit in enumerate(bits):
        assert x % 2 == int(bit)
        x = (3 * x + c) // 2 if x % 2 else x // 2
        if i == defect:
            x += 1 << (len(bits) - i - 1)
        out.append(x)
    if defect == -1:
        assert Q0 * x == P0 * a + c * B
    return out


def signed(word):
    s = 0
    for j, b in enumerate(word):
        s = P * s + b * Q ** j
    return s


def first_prime(m):
    p = 2
    while p ** 20 < 1 << (19 * m):
        p *= 2
    lo, hi = p // 2, p
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** 20 >= 1 << (19 * m):
            hi = mid
        else:
            lo = mid
    p = hi
    while any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        p += 1
    assert 1 << (19 * m) <= p ** 20 and p ** 25 <= 1 << (24 * m)
    return p


def packets(m, p):
    """Deterministic binary collisions in a permuted enumeration."""
    coeff = [pow(P, m - j - 1, p) * pow(Q, j, p) % p for j in range(m)]
    seen = {}
    found = []
    for i in range(1 << m):
        mask = (i * 2654435761) % (1 << m)
        total = sum(coeff[k] for k in range(m) if (mask >> k) & 1) % p
        if total in seen:
            old = seen[total]
            w = [((mask >> k) & 1) - ((old >> k) & 1) for k in range(m)]
            assert signed(w) and signed(w) % p == 0
            if w[0] and w[-1] and w not in found and [-x for x in w] not in found:
                found.append(w)
            if len(found) == 4:
                return found
        else:
            seen[total] = mask
    raise ValueError("Insufficient collisions in this small test range")


def test_tile_word(m):
    p = first_prime(m)
    sizes = [m, m + isqrt(isqrt(m)), m + isqrt(m), m + isqrt(isqrt(m ** 3))]
    pieces = [[0] * (n - m) + w for n, w in zip(sizes, packets(m, p))]
    prefix = [(i % 3) - 1 for i in range(m)]
    prefix[-1] = 1
    bits = "".join(TILES[j] for piece in [prefix] + pieces for j in piece)
    count = 0
    for j, bit in enumerate(bits, 1):
        count += int(bit)
        assert 3 ** count > 1 << j
    for piece in [prefix] + pieces:
        raw = "".join(TILES[j] for j in piece)
        count = 0
        for j, bit in enumerate(raw, 1):
            count += int(bit)
            assert 3 ** count >= 1 << (j - 1)
        q, t, offset = affine(raw)
        shifted = C * offset + SHIFT * (q - t)
        assert shifted == STEP * signed(piece)
        assert v3(abs(shifted)) == 1
    lifts = {}
    for c in [1, -1, 5]:
        states = simulate(bits, c)
        lifts[c] = states[0]
        for i, digit in enumerate(prefix + sum(pieces, [])):
            z = C * states[9 * i] + c * SHIFT
            zz = C * states[9 * (i + 1)] + c * SHIFT
            assert Q * zz == P * z + c * STEP * digit
        start = 9 * m
        z = C * states[start] + c * SHIFT
        assert z > 0 and v3(z) == 1
        for w in pieces:
            n = len(w)
            start += 9 * n
            zz = C * states[start] + c * SHIFT
            assert zz > 0 and v3(zz) == 1
            u, d = Q ** n * zz, P ** n * z
            assert u - d == c * STEP * signed(w)
            assert u != d and (u - d) % p == 0
            g = gcd(u, d)
            assert v3(u // g) - v3(d // g) == -6 * n
            z = zz
    assert all((v - c * lifts[1]) % (1 << len(bits)) == 0 for c, v in lifts.items())
    # Keep the observed bits but alter the last step of the first packet.
    stop = 9 * (m + sizes[0])
    states = simulate(bits, 1, stop - 1)
    z = C * states[9 * m] + SHIFT
    zz = C * states[stop] + SHIFT
    assert (Q ** sizes[0] * zz - P ** sizes[0] * z) % p != 0
    return dict(m=m, p=p, lengths=sizes, pieces=["".join("-0+"[b + 1] for b in w)
                                                  for w in pieces],
                shortcuts=len(bits), positive_lift_hex=hex(lifts[1]),
                lift_bits={str(c): n.bit_length() for c, n in lifts.items()},
                planted_step_breaks_first_congruence=True)


def star_checks():
    # Test the endpoint gcd accounting over actual odd-step paths.
    checks = 0
    for a in range(1, 100, 2):
        x = [a]
        E = [0]
        for _ in range(7):
            w = 3 * x[-1] + 1
            e = (w & -w).bit_length() - 1
            E.append(E[-1] + e)
            x.append(w >> e)
        N = len(x) - 1
        edges = {}
        for i, j in combinations(range(N + 1), 2):
            u = (1 << (E[j] - E[i])) * x[j]
            d = 3 ** (j - i) * x[i]
            g = gcd(u, d)
            assert u > d and gcd(u - d, 6) == 1
            edges[i, j] = u - d, g, Fraction(u, d)
        for i, j in combinations(range(N), 2):
            assert edges[i, j][0] % gcd(edges[i, N][0], edges[j, N][0]) == 0
            assert edges[j, N][0] % gcd(edges[0, j][0], edges[0, N][0]) == 0
        for dates in combinations(range(N), 3):
            graphs = [
                [(i, N) for i in dates],
                [(0, i + 1) for i in dates],
                list(zip(dates, dates[1:] + (N,))),
            ]
            for graph in graphs:
                vertices = {i for e in graph for i in e}
                g = prod(edges[e][1] for e in graph)
                rs = 1
                for i in vertices:
                    r = radical6(x[i])
                    rs *= r // gcd(rs, r)
                full = prod(x[i] for i in vertices)
                assert full % (rs * g) == 0
                checks += 1
    return checks


def main():
    assert all(affine(bits) == (Q, P, SHIFT + 120 * j)
               for j, bits in TILES.items())
    assert P ** 100 < Q ** 100 * (1 << 51)
    assert 3 * Fraction(95, 100) - 5 * Fraction(51, 100) == Fraction(3, 10)
    # A finite illustration of the asymptotic valuation test.
    m = 100 ** 4
    sizes = [m, m + 100, m + 100 ** 2, m + 100 ** 3]
    assert all(abs(sum(b * n for b, n in zip(u, sizes))) >= 100
               for u in product(range(-4, 5), repeat=4) if any(u))
    data = dict(tiles=TILES, base_shift=SHIFT,
                gcd_checks=star_checks(), tests=[test_tile_word(m) for m in [12, 15, 18, 20]])
    raw = json.dumps(data, indent=2) + "\n"
    Path(__file__).with_suffix(".json").write_text(raw, encoding="utf-8")
    print(raw)


if __name__ == "__main__":
    main()
