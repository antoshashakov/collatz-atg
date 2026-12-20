"""Replay a simultaneous Fourier trace using only signed integers and rationals."""
from fractions import Fraction as F
from itertools import product
from math import prod
import json


def coefficient(dot, n):
    """Normalized trace of a primitive 2^n-th root raised to dot."""
    r = dot % (1 << n)
    return int(r == 0) - int(r == 1 << (n - 1))


def sign_by_reduction(s, n):
    """Independent calculation modulo Phi_(2^n) = X^(2^(n-1))+1."""
    half = 1 << (n - 1)
    pol = [0] * half
    for u in range(1, 2 * half, 2):
        div, rem = divmod(u * s, half)
        pol[rem] += (-1)**div
    assert not any(pol[1:])
    return F(pol[0], half)


def cyclic(v, N):
    return int(sum(v) % N == 0)


def test(n, t):
    N = 1 << n
    b = 2
    q = (t - 1)*b + 2*n*t + 3
    Q, B = q - (t - 1)*b - 2*n*t, t*(b + 2*n)
    rows = list(product(range(N), repeat=3))
    c = {v: cyclic(v, N) for v in rows}
    g = {v: (int(v == (0, 0, 0)) - int(v == (1, 1, 0))) * (1 << q) for v in rows}
    e = {v: F(int(v == (0, 1, 0)), 1 << b) for v in rows}
    z = {v: c[v] - e[v] - g[v] for v in rows}
    zg = {v: c[v] - e[v] for v in rows}
    choices = list(product(rows, repeat=t))
    weights = []
    for w in choices:
        zn, un, cn = [prod(data[y] for y in w) for data in (z, zg, c)]
        weights.append((sum(w, ()), zn, un - zn, cn - un))
    den = N**(2*t)
    error2 = 0
    for out in choices:
        y = sum(out, ())
        a, h, l = 0, 0, 0
        for x, z0, g0, e0 in weights:
            s = coefficient(sum(v*w for v, w in zip(x, y)), n)
            if s:
                a += s*z0
                h += s*g0
                l += s*e0
        a, h, l = (F(x, den) for x in (a, h, l))
        assert (a * 2**B).denominator == 1
        assert (h / 2**Q).denominator == 1
        assert a + h + l == int(all(i == j == k for i, j, k in out))
        error2 += l*l
    assert error2 <= N**t*((1 + F(1, 2**b*N))**t - 1)**2
    assert F(coefficient(0, n), den).denominator == 2**(2*n*t)
    return dict(N=N, t=t, b=b, q=q, B=B, Q=Q, entries=len(choices), squared_error=str(error2))


def reaches_five_before_one(x):
    path = []
    while x not in (1, 5):
        path.append(x)
        if len(path) > 1000:
            raise RuntimeError("indeterminate test input")
        x = x // 2 if x % 2 == 0 else (3*x + 1)//2
    return path + [x]


def control():
    # For N=2 also seek orbits separating before reaching 1.
    for N in (2, 4, 8, 16):
        for w in product(range(N), repeat=3):
            assert sum(sum(w) == j*N for j in range(3)) == cyclic(w, N)
    N = 2
    for m in range(6, 20000, 2):
        center = reaches_five_before_one(m)[-1]
        if all(reaches_five_before_one(m+s)[-1] != center
               for s in range(-2*N, 3*N-2) if s):
            paths = [reaches_five_before_one(m+s) for s in range(-2*N, 3*N-2)]
            label = {v[0]: int(v[-1] == center) for v in paths}
            for w in product(range(N), repeat=3):
                assert sum(label[m+sum(w)-t*N] for t in range(3)) == cyclic(w, N)
            return dict(center=m, paths=paths, continuation_from_five=[5, 8, 4, 2, 1])
    raise RuntimeError("no control in stated search range")


if __name__ == "__main__":
    for n in range(1, 7):
        for s in range(2**n):
            assert coefficient(s, n) == sign_by_reduction(s, n)
    print(json.dumps(dict(trace_residues=126,
                          cases=[test(1, 1), test(1, 2), test(2, 1), test(3, 1)],
                          wrong_target=control()), indent=2))
