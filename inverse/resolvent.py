"""Small exact pole test for cyclic-resolvent.md. Only Python's standard library."""
from argparse import ArgumentParser
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json

X, N, L = 512, 16, 2048
Q, P, d, p = 3**9, 2*3**8, 16, 39051073
A = 2**d


def labels(x, shift):
    seen = set()
    while 1 < x <= L and x not in seen:
        seen.add(x)
        x = (3*x+shift)//2 if x % 2 else x//2
    return (1, 1) if x == 1 else ((1, 0) if x > L else (0, 1))


def rank(series):
    piv = {}
    used = []
    for i in range(X):
        a = [x % p for x in series[i:i+N]]
        for j in range(N):
            if not a[j]:
                continue
            if j in piv:
                a = [(t-a[j]*u) % p for t, u in zip(a, piv[j])]
            else:
                piv[j] = [t*pow(a[j], -1, p) % p for t in a]
                used.append(i)
                break
        if len(piv) == N:
            break
    return {"rank": len(piv), "row_offsets": used}


def check():
    assert all(p % j != 0 for j in range(2, isqrt(p)+1))
    assert pow(A, P, p) == 1 and all(pow(A, P//j, p) != 1 for j in (2, 3))
    logs = {pow(2, j, Q): j for j in range(P)}
    assert len(logs) == P
    reports = []
    for shift, kinds in ((1, ("cycle", "stay")), (-1, ("cycle", "stay")),
                         (5, ("multiple5",))):
        ms = range(X, 2*X+N-1)
        ts = [3*(m//(m & -m)) + shift for m in ms]
        assert max(ts) < Q and max(ts) <= 2*L
        upper_squared = X*N*(2*Fraction(max(ts), Q)**d)**2
        assert upper_squared < Fraction(1, 10**18)
        for kind in kinds:
            def bit(x):
                if kind == "multiple5":
                    return int(x % 5 == 0)
                return labels(x, shift)[kind == "stay"]

            H = [bit(m) for m in ms]
            assert H == [bit(t//(t & -t)) for t in ts]
            ys = [y for y in range(1, L+1, 2) if y % 3 and bit(y)]
            C = sum(pow(y, -d, p)*pow(A, logs[y], p) for y in ys) % p
            assert C
            DF = [C*pow(t, d, p)*pow(A, -logs[t], p) % p for t in ts]
            # Check the factorization directly against the kernel on all rows.
            lookup = {y: pow(y, -d, p) for y in ys}
            powers = [pow(A, j, p) for j in range(P)]
            for t, v in zip(ts, DF):
                s = sum(lookup[y]*powers[(logs[y]-logs[t]) % P] for y in ys)
                assert (s*pow(t, d, p)-v) % p == 0
            a, b = rank(H), rank(DF)
            assert b["rank"] == N
            reports.append({"shift": shift, "bit": kind, "C": C, "actual": a,
                            "numerator": b, "max_t": max(ts),
                            "frobenius_squared_upper": str(upper_squared)})
    return {"X": X, "N": N, "L": L, "Q": Q, "P": P, "d": d, "p": p, "cases": reports}


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    data = check()
    path = Path(__file__).with_suffix(".json")
    if parser.parse_args().check:
        assert data == json.loads(path.read_text(encoding="utf8"))
        print("All cyclic kernel and pole checks passed.")
    else:
        path.write_text(json.dumps(data, indent=2)+"\n", encoding="utf8")
