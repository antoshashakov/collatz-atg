"""Integer and rational checks for prefix-cap, local-period and relative-volume.

Run with --check to compare with the saved report. All example sizes are small.
No transcendental approximations or sampled assertions are used.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
import json

from volume import T, analyze, finite


def prefix_constants():
    # Check the linear inequalities at the lower endpoint. All the margins
    # have the form a*b - c with c nonnegative and a positive.
    b = 2**80
    low, high = F(79, 50), F(793, 500)
    assert 2**79 < 3**50 and 3**500 < 2**793
    R, d, K = F(233, 1000)*b, F(8, 5)*b, F(11, 1000)*b
    assert (2-low)*F(3, 5)*b - F(2, 100)*b + 2 < R
    assert (2-high)*b - R - 1 >= F(18, 100)*b
    assert 2*b + F(3, 5)*high*b + 1 + R + K <= F(16, 5)*b
    assert high*d + 1 <= 4*b
    assert F(18, 100)*b - 1 >= F(17, 100)*b
    assert F(16, 5) <= 19*F(17, 100)
    assert (high-1)*d + 1 <= b
    assert 1 + (F(4, 5)+19)*F(4, 3) <= 28
    assert F(1, 2)*high < F(9, 10)
    return {"minimum_b": b, "log2_3_bracket": [str(low), str(high)],
            "complete_block_time_factor": 19, "interior_time_factor": 28}


def prefix_counts():
    targets = (1, 5, 7, 13)
    out = []
    for X in (256, 1024, 4096, 16384):
        by_target = {a: {} for a in targets}
        for n in range(1, X+1, 2):
            y = n
            while y < X:
                y *= 2
            assert X <= y < 2*X
            x, seen, t = n, set(), 0
            while x <= X and x not in seen:
                if x in by_target:
                    assert y not in by_target[x]
                    by_target[x][y] = t
                seen.add(x)
                x = T(x)
                t += 1
        for a in targets:
            hits = by_target[a]
            for y, t in hits.items():
                extra = (y & -y).bit_length()-1
                x = y
                for i in range(t+extra):
                    assert x <= (2*X if i < extra else X)
                    x = T(x)
                assert x == a
            times = sorted(hits.values())
            out.append({"X": X, "target": a, "odd_starts_and_doubled_images": len(times),
                        "median_upper_time": times[len(times)//2], "max_time": max(times)})
    return out


def small_periods():
    # Enumerate every reversible binary recurrence through degree seven.
    counts = Counter()
    for d in range(1, 8):
        for c in range(1, 2**d, 2):
            for start in range(2**d):
                word = start
                for p in range(1, 2**d+1):
                    nxt = (c & word).bit_count() % 2
                    word = (word >> 1) | (nxt << (d-1))
                    if word == start:
                        break
                assert word == start
                dyadic = p & -p
                odd = p//dyadic
                tri = 1
                while odd % (3*tri) == 0:
                    tri *= 3
                assert dyadic <= 8 and tri <= 12
                assert gcd(p//gcd(p, 8*27), 6) == 1
                counts[p] += 1
    out = []
    for shift in (-1, 1, 5):
        residual = set()
        for p in counts:
            p //= gcd(p, 8*27)
            # Commutator at all residues of the final period.
            roots = list(range(p))

            def root(t):
                while roots[t] != t:
                    t = roots[t]
                return t

            for t in range(p):
                roots[root((6*t+shift) % p)] = root((6*t+2*shift) % p)
            components = len({root(t) for t in range(p)})
            assert components == gcd(shift, p)
            residual.add(components)
        out.append({"shift": shift, "possible_class_counts": sorted(residual)})
    return {"recurrences_with_initial_states": sum(counts.values()),
            "distinct_periods": sorted(counts), "after_decimation": out}


def placement_bounds():
    out = []
    for J in (0, 1, 2, 4, 16, 127, 1023, 65535):
        logceil = (2*J+1).bit_length()
        M = 1 << (16*(J+1)*logceil-1).bit_length()
        u = M.bit_length()-1
        assert 8*J <= M and (2+u)*J <= 2*M
        assert M+M+3*(J-M) < 0
        B, Y = 256*M*M, 2**20*M
        X, N = B*Y, B*Y//32
        v = 0
        while 3**v < 2*M:
            v += 1
        minimum = N
        cases = 0
        for i, j in product(range(u+2), range(v+2)):
            lam = 2**i * 3**j
            assert lam < 36*M*M
            covered = 0
            powers = 0
            for a in range(B.bit_length()+1):
                c = 2**a
                # Centres cx in [X+N/4, 2X+N/2). Count whole subintervals.
                stride = c*lam
                first = max(Y, (X+N//4+stride-1)//stride)
                last = min(2*Y-1, (2*X+N//2-1)//stride)
                if last < first:
                    continue
                covered += last-first+1
                powers += 1
                assert c <= 2*B and 33*c*M <= N//16
                # The number of placements is a concave function on each
                # interval. Both endpoints suffice for a lower bound.
                for n in (first, last):
                    lo = max(0, stride*n-2*X+1+32*c*M)
                    hi = min(N-1-c*M, stride*n-X-32*c*M)
                    minimum = min(minimum, hi-lo+1)
                cases += 1
            assert covered == Y and powers <= 3
        assert minimum >= N//8
        out.append({"J": J, "M": M, "B": B, "covered_dilates": (u+2)*(v+2),
                    "power_intervals": cases, "minimum_placement_fraction": str(F(minimum, N))})
    return out


def rational_rotation():
    # Check |Q log_2(3/2) - p| < 1/Q with integer power comparisons.
    out = []
    for q in range(2, 201):
        z = 3**(q*q)
        j = z.bit_length()-1
        for p in {(j//q)-q, (j//q)-q+1}:
            r = q*(q+p)
            if not 2**(r-1) < z < 2**(r+1) or gcd(p, q) != 1:
                continue
            # Rational lower bound for n<=q/2 by subtracting n/q^2.
            gap = min(F(min(n*p % q, -n*p % q), q)-F(n, q*q)
                      for n in range(1, q//2+1))
            assert gap >= F(1, 2*q)
            out.append({"p": p, "Q": q, "separation_bound": str(gap)})
    return out


def fourth_moment(cols, h):
    m = len(cols)
    return F(sum((h-2*(a ^ b).bit_count())**2 for a in cols for b in cols),
             (m*h)**2)


def moment_check():
    # Exact integration on a tiny domain. A bit is turned into a sign.
    a = ((1, 1, -1), (-1, 1, 1))
    cols = [sum(2**i for i in range(2) if a[i][j] > 0) for j in range(3)]
    main = fourth_moment(cols, 2)
    values = []
    for s in (1, 2, 3):
        total, count = 0, 0
        for rows in product(range(2), repeat=s):
            for js in product(range(3), repeat=s):
                total += sum(sum(a[i][j]*a[k][j] for j in js)**2 for i in rows for k in rows)
                count += 1
        moment = F(total, count*s**4)
        prob = F((s-1)**2, s**2)
        assert moment == prob*main + 1-prob
        values.append(str(moment))
    return {"population_fourth": str(main), "normalized_samples_1_to_3": values}


def cancellation_cost(series, X, B):
    N, Y = X//32, X//B
    # Rank-one Z with b=q and G shifted by multiples of 2^q.
    # Scale Z,U by m=2^q. The four row/column types suffice.
    q = 80
    m = 2**q
    scale_err = {}
    for u, v in product((0, 1), repeat=2):
        z = (m-u)*(1+m*v)
        g = -m*v
        assert g % m == 0
        assert z+m*g == m-u-m*u*v
        for a in (0, 1):
            scale_err[a,u,v] = (a*m-z-m*g)**2
    # r=1, beta=q, J=2, R=6. U has rank two via the displayed factorization.
    assert 2**q > 4*6
    total = sum(scale_err[series[i+j], (i % 31 == 0), (j % 17 == 0)]
                for i in range(X) for j in range(N))
    sampled = [0]*B
    for a in range(B):
        for x in range(5*Y//4, 3*Y//2):
            for y in range(Y//32):
                i, j = B*x-a-X, B*y+a
                assert 0 <= i < X and 0 <= j < N
                sampled[a] += scale_err[series[i+j], (i % 31 == 0), (j % 17 == 0)]
    sample_count = B*(Y//4)*(Y//32)
    assert sum(sampled) <= total and X*N == 4*B*sample_count
    return {"q": q, "b": q, "rank_Z": 1, "rank_U": 2,
            "epsilon": str(F(total, X*N*m*m)),
            "sample_average": str(F(sum(sampled), sample_count*m*m)),
            "sample_to_global_ratio": str(F(sum(sampled)*4*B, total)),
            "adversarial_phase_support_ratio": 4*B}


def controls():
    X, B = 4096, 4
    N, Y = X//32, X//B
    out = []
    u = next(n for n in range(3*X//2+1, 2*X) if n % 12 == 7)
    defect = {u, T(u), T(T(u))}
    assert all((i in defect) == (T(i) in defect) for i in range(1, 3*X+1))
    for kind, shift, cap in (("cycle", 1, 3*X), ("stay", 1, 3*X), ("stay", 1, 64*X),
                             ("cycle", -1, 3*X), ("cycle", 5, 3*X), ("mod5", 5, None),
                             ("avoid3", 1, None), ("avoid5", 1, None), ("local", 1, 3*X)):
        def label(n):
            if kind == "avoid3":
                return int(n != 3*(n & -n))
            if kind == "local":
                return int(n not in defect)
            return finite(n, kind, cap, shift)

        high = [label(n) for n in range(X, 2*X+N-1)]
        low = [label(n) for n in range(Y, 2*Y)]
        data = analyze(high, X, [j//16*16 for j in range(N)])
        changes = sum(a != b for a, b in zip(low, low[1:]))
        block = [low[i] for i in range(Y//4, Y//2+Y//32-1)]
        assert all(a == high[B*(Y//4+i)] for i, a in enumerate(block))
        cols = [sum(block[i+j] << i for i in range(Y//4)) for j in range(Y//32)]
        if kind == "local":
            assert data["rank_mod2"] == N and data["ones_squared_error"] == N
            assert min(low) == 1
        if kind == "mod5":
            assert data["rank_mod2"] == 5 and changes > Y//3
        if kind == "avoid3":
            assert low.count(0) == 1
        out.append({"kind": kind, "shift": shift, "cap": cap, "X": X, "Y": Y,
                    "low_zeros": low.count(0), "low_changes": changes, **data,
                    "low_sign_block_fourth": str(fourth_moment(cols, Y//4)),
                    "mixed_sample": cancellation_cost(high, X, B)})
    return out


def report():
    return {"block_constants": prefix_constants(), "cap_counts": prefix_counts(),
            "binary_periods": small_periods(), "placements": placement_bounds(),
            "rotation": rational_rotation(), "fourth": moment_check(), "labels": controls()}


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = Path(__file__).with_suffix(".json")
    result = report()
    rendered = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    if args.check:
        if output.read_text(encoding="utf-8") != rendered:
            raise SystemExit("relative_volume.json differs")
        print("relative volume checks passed")
    else:
        output.write_text(rendered, encoding="utf-8")
