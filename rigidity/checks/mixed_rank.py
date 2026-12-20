"""Replay a sharp rank-vs-precision construction over the rationals.

Only the Python standard library is needed. The selected examples can be
replaced by any integers 1 <= r < n and b >= 1 with floor(br/(n-r)) >= 1.
"""
from __future__ import annotations

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path


def cols(rows):
    return [list(col) for col in zip(*rows)]


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in cols(b)] for row in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def reduce_rows(a, width=None):
    """Rational Gaussian elimination. Return RREF, pivot count and pivot product."""
    a = [list(map(Fraction, row)) for row in a]
    rank = 0
    det = Fraction(1)
    for j in range(width if width is not None else len(a[0])):
        i = next((i for i in range(rank, len(a)) if a[i][j]), None)
        if i is None:
            continue
        if i != rank:
            a[i], a[rank] = a[rank], a[i]
            det = -det
        pivot = a[rank][j]
        det *= pivot
        a[rank] = [x / pivot for x in a[rank]]
        for i in range(len(a)):
            if i != rank and (c := a[i][j]):
                a[i] = [x - c * y for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return a, rank, det


def det(a):
    _, rank, val = reduce_rows(a)
    return val if rank == len(a) else Fraction()


def inv(a):
    n = len(a)
    out, rank, val = reduce_rows([u + v for u, v in zip(a, eye(n))], n)
    assert rank == n and abs(val) == 1
    assert all(x.denominator == 1 for row in out for x in row)
    return [[int(x) for x in row[n:]] for row in out]


def interval_frame(n, r):
    """Return an r by n integer matrix with unimodular cyclic r-intervals."""
    assert 1 <= r <= n
    if n == r:
        return eye(r)
    if n >= 2 * r:
        # Insert as many complete copies of the initial r columns as possible.
        turns, rem = divmod(n, r)
        small = interval_frame(r + rem, r)
        return [row[:r] * (turns - 1) + row for row in small]
    d = n - r
    dual = interval_frame(n, d)
    normal = mm(inv([row[:d] for row in dual]), dual)
    a = [row[d:] for row in normal]
    return [[-x for x in col] + e for col, e in zip(cols(a), eye(r))]


def frame_projection(n, r):
    v = interval_frame(n, r)
    rows = []
    for i in range(n):
        window = [[row[j % n] for j in range(i - r + 1, i + 1)] for row in v]
        # The last inverse row is 1 on column i, 0 on the preceding r-1.
        rows.append(inv(window)[-1])
    band = mm(rows, v)
    for i, row in enumerate(band):
        assert row[i] == 1 and set(row) <= {-1, 0, 1}
        assert not any(row[(i - j) % n] for j in range(1, r))
    assert reduce_rows(band)[1] == r
    return v, band


def construct(n, r, b):
    d = n - r
    q = b * r // d
    assert b >= d and q >= 1
    frame, band = frame_projection(n, r)
    e = [i * b // d for i in range(n)]
    z = [[x * Fraction(2) ** (e[i] - e[j]) for j, x in enumerate(row)]
         for i, row in enumerate(band)]
    g = [[-x if i > j else 0 for j, x in enumerate(row)] for i, row in enumerate(z)]
    err = [[-x if i < j else 0 for j, x in enumerate(row)] for i, row in enumerate(z)]
    assert reduce_rows(z)[1] == r
    assert all((x * 2 ** b).denominator == 1 for row in z for x in row)
    assert all(x % 2 ** q == 0 for row in g for x in row)
    assert all(z[i][j] + g[i][j] + err[i][j] == int(i == j)
               for i in range(n) for j in range(n))
    cap = Fraction(1, 2 ** (b // d) - 1)
    assert all(sum(map(abs, col)) <= cap for col in cols(err))
    assert all(sum(map(abs, row)) <= cap for row in err)
    return frame, band, e, z, g, err


def one_check(n, r, b, full=False):
    v, band, e, z, g, err = construct(n, r, b)
    q = b * r // (n - r)
    out = {
        "n": n, "rank": r, "denominator_bits": b, "precision": q,
        "gap": q * (n - r) - b * r,
        "next_gap": (q + 1) * (n - r) - b * r,
        "max_column_l1_error": str(max(sum(map(abs, col)) for col in cols(err))),
        "relative_frobenius_error_squared": str(sum(x*x for row in err for x in row) / n),
    }
    assert out["gap"] <= 0 < out["next_gap"]
    if n <= 9:
        minors = [det([[row[j] for j in js] for row in v])
                  for js in combinations(range(n), r)]
        assert set(minors) <= {-1, 0, 1}
        out["maximal_minors_checked"] = len(minors)
    if full:
        out.update({
            "frame": v, "band": band, "powers": e,
            "Z": [list(map(str, row)) for row in z],
            "G": [list(map(str, row)) for row in g],
            "E": [list(map(str, row)) for row in err],
        })
        if n <= 10:
            # This includes all pairwise arrival patterns on these columns,
            # without any assumption that they arise on a trajectory.
            a = list(product((0, 1), repeat=n))
            m, p, l = mm(a, z), mm(a, g), mm(a, err)
            assert all(x + y + w == a[i][j] for i, row in enumerate(m)
                       for j, x in enumerate(row)
                       for y, w in [(p[i][j], l[i][j])])
            assert max(abs(x) for row in l for x in row) <= Fraction(1, 2 ** (b // (n-r)) - 1)
            assert reduce_rows(m)[1] == r
            out["all_binary_rows_checked"] = len(a)
    return out


def suite():
    checks = [one_check(n, r, b) for n in range(2, 13) for r in range(1, n)
              for b in (4 * (n-r), 7 * (n-r) + 1)]
    return {
        "method": "exact rational elimination, cyclic windows, determinant and lattice checks",
        "cases": len(checks),
        "precision_boundary_hits": sum(c["gap"] == 0 for c in checks),
        "maximal_minors": sum(c.get("maximal_minors_checked", 0) for c in checks),
        "examples": [one_check(5, 2, 48, True), one_check(7, 4, 25, True)],
        "checks": checks,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--one", type=int, nargs=3, metavar=("N", "R", "B"))
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with Python assertions enabled")
    data = one_check(*args.one, full=True) if args.one else suite()
    if args.check:
        if args.one:
            parser.error("--check verifies the default suite")
        path = Path(__file__).resolve().parents[1] / "evidence" / "mixed_rank.json"
        if data != json.loads(path.read_text(encoding="utf-8")):
            raise SystemExit("Mixed-rank evidence differs")
        print(f'OK: {data["cases"]} precision cases and {data["maximal_minors"]} frame minors')
    else:
        print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
