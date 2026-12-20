"""Check finite ingredients of the two-error Hankel transfer using integers."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import permutations, product
import json
from math import isqrt
from pathlib import Path

from hankel import bit_rank, labels
from mixed_rank import eye, reduce_rows, mm


def finite(d, wrapped, q=37):
    x = 64*d
    p = d if wrapped else 2*d-1
    f = [int(u != 0) for u in labels(3*x, 1)]
    rank, pivots = bit_rank(f[x:2*x+p-1], p)
    assert rank == p
    a = [f[x+i:x+i+p] for i in pivots]
    inv, r, det = reduce_rows([row + e for row, e in zip(a, eye(p))], p)
    assert r == p and det.denominator == 1 and int(det) & 1
    mod = 2**q
    inverse = [[z.numerator * pow(z.denominator, -1, mod) % mod
                for z in row[p:]] for row in inv]
    assert [[z % mod for z in row] for row in mm(inverse, a)] == eye(p)
    for sg in [1, -1]:
        fold = [[int(i == j % d)*sg**(j//d) for j in range(p)] for i in range(d)]
        local = mm(fold, inverse)
        off = [(j+k) % d if wrapped else j+k for j, k in product(range(d), repeat=2)]
        table = [[f[x+i+t] for t in off] for i in pivots]
        c = mm(local, table)
        assert all((row[h] - fold[i][t]) % mod == 0
                   for i, row in enumerate(c) for h, t in enumerate(off))
    return {"d": d, "wrapped": wrapped, "x": x, "escape_cap": 3*x, "q": q,
            "pivots": pivots, "minor_det": int(det)}


def signed(d):
    h = d//2-1
    # v = e_h - e_(h+d), P = vv^t/2. Both weights equal d/2.
    w = [sum(j+k == t for j, k in product(range(d), repeat=2))
         for t in range(2*d-1)]
    assert w[h] == w[h+d] == d//2
    tr = (w[h] + w[h+d])//2
    a = [(1-sg)**2 * w[h]//2 for sg in (1, -1)]
    assert a == [0, d] and sum(a) == 2*tr
    assert all(sum(w[i::d]) == d for i in range(d))
    return {"d": d, "trace": tr, "positive_fold": a[0], "negative_fold": a[1]}


def stabilizer():
    # Check the linear averaging map on a spanning set.
    d = 2
    coords = list(product(range(d), repeat=3))
    signs = list(product((1, -1), repeat=d))
    perms = list(permutations(range(d)))
    m = len(signs)**2 * len(perms)
    for i, j, k in coords:
        total = {z: 0 for z in coords}
        for a, b, p in product(signs, signs, perms):
            total[p[i], p[j], p[k]] += a[i] * b[j] * a[k] * b[k]
        for (u, v, w), t in total.items():
            assert d*t == (m if i == j == k and u == v == w else 0)
    return {"d": d, "basis_size": len(coords), "maps": m}


def phase8(j, scale):
    # Integer nearest to scale * exp(pi*i*j/4), rounded per component.
    t = isqrt(scale**2//2)
    u = t + int(2*scale**2 > (2*t+1)**2)
    assert (2*u-1)**2 <= 2*scale**2 <= (2*u+1)**2
    return [(scale, 0), (u, u), (0, scale), (-u, u), (-scale, 0), (-u, -u),
            (0, -scale), (u, -u)][j % 8]


def rounding(sg):
    # d=4 permits exact rounding using a single square root comparison.
    d, n, q = 4, 2, 120
    scale = 2**(4*n)
    denom = scale**3
    coords = list(product(range(d), repeat=3))
    neg = int(sg == -1)
    error = 0
    largest = 0
    for a, b, c in coords:
        zz = gg = uu = 0
        for i, j, k in coords:
            # Undo sign, apply normalized Fourier and first-leg scalar 1/sqrt(d).
            u, v = phase8((neg-2*a)*i, scale//4)
            w, x = phase8((2*b-neg)*j, scale//2)
            y, z = phase8((2*c-neg)*k, scale//2)
            mult = u*w*y - v*x*y - v*w*z - u*x*z
            signal = sg**((j+k)//d) if i == (j+k) % d else 0
            large = 2**q if (i, j, k) == (1, 1, 2) else 0
            zz += mult*(signal-large)
            gg += mult*large
            uu += mult*signal
        assert zz + gg == uu and gg % 2**q == 0
        largest = max(largest, abs(gg))
        error += (uu - denom*int(a == b == c))**2
    rel2 = Fraction(error, denom**2*d)
    assert rel2 < Fraction(1, 1000)
    assert bool(rel2) == bool(neg)
    assert largest // denom > 2**100
    return {"d": d, "sign": sg, "rounding_bits": 4*n, "q": q,
            "relative_error_squared": str(rel2), "remaining_precision": q-12*n}


def suite():
    return {"finite_minor_extraction": [finite(d, w) for d in [8, 16] for w in [False, True]],
            "sign_obstruction": [signed(d) for d in (4, 8, 16)],
            "stabilizer": stabilizer(), "rounded_fourier": [rounding(s) for s in [1, -1]]}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    out = suite()
    if args.check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "hankel_tensor.json"
        if out != json.loads(path.read_text(encoding="utf-8")):
            raise SystemExit("Hankel tensor checks differ")
        print("OK: 4 finite extractions, 3 signed folds, 32 local maps and 2 rounded transforms")
    else:
        print(json.dumps(out, indent=2))
