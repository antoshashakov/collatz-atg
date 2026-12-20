"""Exact first-support checks. No infinite labels are inferred from a cutoff."""
from fractions import Fraction
from itertools import product
import json


def shortcut(x):
    return (3 * x + 1) // 2 if x % 2 else x // 2


def survive(m, x, t):
    for _ in range(t + 1):
        if x < m:
            return 0
        x = shortcut(x)
    return 1


def pow2(z):
    return Fraction(2) ** z


def check(m, d, q, label):
    assert 2 <= d and 2 * (d - 1) < m and q >= 1
    count = 0
    for i, j, k in product(range(d), repeat=3):
        h = label(m + i + j - 2 * k)
        val = h * pow2(q * i * i) * pow2(q * j * j) / pow2(2 * q * k * k)
        assert val.denominator == 1
        assert int(val) % (2**q) == (label(m) if i == j == k else 0)
        count += 1
    return count


def main():
    checks = 0
    tables = 0
    for d in range(2, 6):
        m = 2 * d - 1
        for bits in product([0, 1], repeat=2 * d - 1):
            def f(x):
                return 0 if x < m else bits[x - m]
            for q in (1, 4):
                checks += check(m, d, q, f)
                tables += 1
    samples = []
    for m in (3, 7, 27, 31, 97, 703):
        d = min((m + 1) // 2, 12)
        x, t = m, 0
        while x >= m:
            x = shortcut(x)
            t += 1
            if t > 5000:
                raise RuntimeError("finite test cap reached")
        for date in [t - 1, t]:
            memo = {z: survive(m, z, date) for z in range(m - 2*d + 2, m + 2*d - 1)}
            assert memo[m] == (date < t)
            checks += check(m, d, 3, memo.__getitem__)
            tables += 1
        samples.append(dict(start=m, first_drop=t, endpoint=x, dimension=d))
    # Moving a pulse below m breaks integrality at i=j=0, k=1.
    assert pow2(-2) == Fraction(1, 4)
    # Mere linear weighting leaves off-diagonal ties such as (0, 2, 1).
    assert 0 + 2 == 2 * 1 and 0**2 + 2**2 - 2 * 1**2 == 2
    print(json.dumps(dict(tables=tables, entries=checks, shortcut_examples=samples,
                          moved_pulse="1/4 at (0,0,1) with q=1",
                          linear_tie=[0, 2, 1]), indent=2))


if __name__ == "__main__":
    main()
