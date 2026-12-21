"""Finite identities and fixtures from common-words.md. Python 3.10+, stdlib."""
from fractions import Fraction
from itertools import permutations, product
from math import prod
from pathlib import Path
import json
import sys


def ord_p(x, p):
    if isinstance(x, Fraction):
        return ord_p(x.numerator, p) - ord_p(x.denominator, p)
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def cube_floor(n):
    t = 0
    while (t + 1) ** 3 <= n:
        t += 1
    return t


def clocks(word):
    p = [0]
    for bit in word:
        p.append(p[-1] + int(bit))
    return p


def lift(word, c, defect=None):
    # Canonical positive lift, including the break letters.
    h, B = 0, 0
    for j, parity in enumerate(word):
        if parity == "1":
            h += 1
            B = 3 * B + (1 << j)
    n = len(word)
    a = (-c * B * pow(3**h, -1, 1 << n)) % (1 << n)
    assert a > 0
    x = [a]
    for j, parity in enumerate(word):
        t = x[-1]
        assert t % 2 == int(parity)
        y = (3 * t + c) // 2 if t % 2 else t // 2
        if j == defect:
            y += 1 << (n - 1 - j)
        assert y > 0
        x.append(y)
    if defect is None:
        assert x[-1] << n == 3**h * x[0] + c * B
    return x


def template(m, seed):
    assert m % 64 == 0
    u, v = cube_floor(m), cube_floor(m**2)

    def tiles(j):
        out = []
        for d in range(m // 64):
            pos = 8 + ((j + 19 * d + d * d) % 48)
            out.append("1" * pos + "0" + "1" * (63 - pos))
        return "".join(out)

    W, V = tiles(seed), tiles(seed + 7)
    word = W + V + W + "0" + "1" * (u - 1) + W[:m-v] + str(1 - int(W[m-v]))
    p = clocks(word)
    assert all(3**p[j] > 1 << j for j in range(1, len(p)))
    pairs = [(0, 2 * m, m), (0, 3 * m + u, m - v)]
    for a, b, L in pairs:
        assert word[a:a+L] == word[b:b+L] and word[a+L] != word[b+L]
    assert len(word) == pairs[-1][1] + pairs[-1][2] + 1
    return word, p, pairs


def row(x, p, pair, r):
    a, b, L = pair
    assert 0 < r < L and x[a+r] % 2 and x[b+r] % 2
    assert not (x[a+r] % 3 == 0 or x[b+r] % 3 == 0)
    count = p[a+r] - p[a]
    assert count == p[b+r] - p[b] and count >= 1
    D = x[b] - x[a]
    Dr = x[b+r] - x[a+r]
    assert (Dr << r) == D * 3**count and ord_p(D, 2) == L
    R = Fraction(x[b+r], x[a+r])
    delta = R.numerator - R.denominator
    assert ord_p(delta, 2) == L - r
    assert ord_p(delta, 3) == ord_p(D, 3) + count
    A = Fraction(x[a+r] << (a+r), 3**p[a+r])
    B = Fraction(x[b+r] << (b+r), 3**p[b+r])
    mu = Fraction(1 << (b-a), 3**(p[b] - p[a]))
    v = Fraction(D << b, 3**p[b])
    assert B == mu * A + v and R == B / (mu * A)
    assert ord_p(mu, 2) == b - a and ord_p(v, 2) == b + L
    return A, B, mu, v, R


def inverse_test(rows):
    # Recover the three fixed parameters and the 2h labels projectively
    # from every ordering of the chain and the raw ratios.
    values = [item for A, B, *_ in rows for item in [A, B]]
    checks = 0
    for perm in permutations(range(len(values))):
        raw = [values[i] for i in perm]
        links = [b / a for a, b in zip(raw, raw[1:])]
        rec = [None] * len(raw)
        u = Fraction(1)
        rec[perm[0]] = u
        for j, link in enumerate(links):
            u *= link
            rec[perm[j+1]] = u
        for j, (A, B, mu, v, R) in enumerate(rows):
            aa, bb = rec[2*j:2*j+2]
            assert mu == bb / (R * aa)
            assert v / raw[0] == bb - mu * aa
            assert aa == (v / raw[0]) / (mu * (R - 1))
            assert bb == (v / raw[0]) * R / (R - 1)
        checks += 1
    return checks


def joint_inputs(x, p, pairs, shifts, rows):
    dates = []
    for (a, b, _), r in zip(pairs, shifts):
        dates.extend([a+r, b+r])
    assert len(dates) == len(set(dates))
    dates.sort()
    N = len(x) - 1
    U = [Fraction(x[t] << t, 3**p[t]) for t in dates]
    q = Fraction(1)
    cost = Fraction(x[dates[0]])
    for j, (s, t) in enumerate(zip([0] + dates, dates)):
        # 2^(g_t - min g) over [s,t] by direct maximization.
        q *= max(Fraction(3**(p[t] - p[u]), 1 << (t-u)) for u in range(s, t+1))
        if j:
            Y = U[j] / U[j-1]
            M = min(x[s:t+1])
            assert 0 < 1 - 1/Y <= Fraction(N, 3 * M)
            cost *= Fraction(x[t], M)
    assert q <= Fraction(3, 2)**p[dates[-1]]
    assert cost <= x[0] * q * (1 + N) ** len(dates)
    numerator = prod(x[t] for t in dates)
    for z in [row[-1] for row in rows] + [b/a for a, b in zip(U, U[1:])]:
        n = z.numerator * z.denominator
        while n % 2 == 0:
            n //= 2
        while n % 3 == 0:
            n //= 3
        assert numerator % n == 0


def coefficient_test(vector, N):
    q = 1
    while (q+1)**10 <= N:
        q += 1
    tests = [abs(sum(c * k for c, k in zip(coef, vector)))
             for coef in product(range(-q, q+1), repeat=len(vector)) if any(coef)]
    return min(tests), min(tests)**10 > N


def valley(m):
    assert m % 24 == 0
    prefix = 13*m//4
    u, v = cube_floor(m), cube_floor(m**2)
    size = prefix + 2*m
    D = (3**(5*size//6)).bit_length() - size - 2

    def tiles(length, seed):
        return "".join("111101" if (j * j + j + seed) % 7 < 3 else "111011"
                       for j in range(length // 6))

    A, W, V = tiles(prefix, 0), tiles(m, 1), tiles(m, 2)
    word = A + W + V + "0"*D + W + "0" + "1"*(u-1) + V[:m-v] + str(1 - int(V[m-v]))
    pairs = [(prefix, size+D, m), (prefix+m, size+D+m+u, m-v)]
    p = clocks(word)
    assert all(3**p[j] > 1 << j for j in range(1, len(p)))
    assert 2 << (size+D) < 3**p[size+D] < 4 << (size+D)
    x = lift(word, 1)
    selected = []
    for a, b, L in pairs:
        assert word[a:a+L] == word[b:b+L] and word[a+L] != word[b+L]
        assert 3**p[a] > 1 << (a+m)
        r = max(r for r in range(L) if word[a+r] == "1")
        selected.append(r)
    rows = [row(x, p, pair, r) for pair, r in zip(pairs, selected)]
    joint_inputs(x, p, pairs, selected, rows)
    vector = [2*m+D, 2*m+D+u, m+u-v]
    return dict(m=m, length=len(word), zeroes=D, date_vector=vector,
                cut_shifts=selected, lift_hex=hex(x[0]))


def summary():
    checks = grids = perms = full = defects = 0
    samples = []
    for m in [64, 128, 256, 512]:
        word, p, pairs = template(m, m // 64)
        choices = []
        for j, (a, b, L) in enumerate(pairs):
            choices.append([r for r in range(L-1, 1, -1)
                            if r % 2 == j and word[a+r] == "1"][:4])
        vector = [b-a for a, b, _ in pairs]
        vector.append(sum(pairs[1][1:]) - sum(pairs[0][1:]))
        minimum, passed = coefficient_test(vector, len(word))
        lifts = {}
        for c in [1, -1, 5]:
            x = lift(word, c)
            lifts[c] = x[0]
            table = []
            for pair, offsets in zip(pairs, choices):
                rows = [row(x, p, pair, r) for r in offsets]
                assert len(set(line[-1] for line in rows)) == len(offsets)
                assert len(set(line[2:4] for line in rows)) == 1
                table.append(rows)
                checks += len(rows)
            assert ord_p(table[1][0][3] / table[0][0][3], 2) == vector[-1]
            for indices in product(range(4), repeat=2):
                shifts = [choices[j][r] for j, r in enumerate(indices)]
                rows = [table[j][r] for j, r in enumerate(indices)]
                grids += 1
                if indices == (0, 0):
                    perms += inverse_test(rows)
                if c == 1:
                    joint_inputs(x, p, pairs, shifts, rows)
                    full += 1
        assert all((a - c * lifts[1]) % (1 << len(word)) == 0 for c, a in lifts.items())
        # A single planted transition preserves the parity word yet destroys
        # the constant intercept in (3) on the first pair.
        _, b, L = pairs[0]
        x = lift(word, 1, b)
        r = choices[0][0]
        assert (x[b+r] - x[r]) << r != 3**p[r] * (x[b] - x[0])
        defects += 1
        # Exact auxiliary checks. These assert no Vojta onset.
        N = len(word)
        total = sum(p[a+L] - p[a] for a, b, L in pairs)
        def count_test(d):
            return (1 << (d * p[-1] - N)) >= 3**(d * (p[-1] - total))
        samples.append(dict(m=m, length=N, positive_lift_hex=hex(lifts[1]),
                            lift_bits={str(c): a.bit_length() for c, a in lifts.items()},
                            vector=vector, min_abs_coefficient_test=minimum,
                            date_screen=passed, odd_screen_one_fifth=count_test(5),
                            odd_screen_one_sixth=count_test(6)))
    # Whole tiles in the second short copy and a known final break bit.
    m, u, v = 2**18, 64, 4096
    N = 4*m + u - v + 1
    total = (2*m - v)*63//64
    ones = (4*m - v)*63//64 + (u - 1)  # Last bit zero since W[m-v] is one.
    dates = [2*m, 3*m + u, m + u - v]
    minimum, passed = coefficient_test(dates, N)
    assert passed and (1 << (5 * ones - N)) >= 3**(5 * (ones - total))
    large = dict(m=m, length=N, ones=ones, copied_ones=total, vector=dates,
                 min_abs_coefficient_test=minimum, odd_screen_one_fifth=True, date_screen=True)
    assert 3**(126 * 100) < 1 << (313 * 64)  # 2 - 2 lambda_* > 0.87
    assert 3**100000 < 1 << 158497
    assert 3**100000 > 1 << 158496
    return dict(small_rows=checks, grid_points=grids, orderings=perms,
                positive_joint_tuples=full, planted_defects=defects, samples=samples,
                large_counts_only=large, valley=[valley(96), valley(192)])


if __name__ == "__main__":
    certificate = Path(__file__).with_suffix(".json")
    output = json.dumps(summary(), indent=2, sort_keys=True) + "\n"
    if "--check" in sys.argv:
        assert output == certificate.read_text(encoding="utf-8")
        print("common_words.json verified")
    else:
        certificate.write_text(output, encoding="utf-8")
