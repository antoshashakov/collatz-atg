"""Small exact tests for the variable block and trimmed variation estimates."""

from argparse import ArgumentParser
from fractions import Fraction as F

from pathlib import Path
import json

from volume import finite


def binomial_weights(n):
    value = 1
    yield value
    for i in range(1, n+1):
        value, rem = divmod(value*(n+1-i), i)
        assert rem == 0
        yield value


def binomial_check():
    result = []
    for d, t in ((1, 5000), (2, 20000), (3, 512), (5, 2048), (8, 8192)):
        for s in ((3**d).bit_length()-1, (3**d).bit_length()):
            assert 2**s < 2*3**d < 2**(s+2)
            shorter = iter(binomial_weights(t-s))
            maximum, distance2, common = 0, 0, 0
            for j, val in enumerate(binomial_weights(t)):
                alt = next(shorter) << s if d <= j <= t-s+d else 0
                maximum = max(maximum, alt)
                common += min(val, alt)
                distance2 += abs(val-alt)
            denominator = 2**t
            assert common*2 + distance2 == 2*denominator
            assert maximum**2*(t-s+1) <= denominator**2
            assert distance2 <= 2*(s+d)*maximum and 4*common >= 3*denominator
            result.append({"d": d, "s": s, "t": t, "in_small_rotation_range": 10000*d*d <= 2*t,
                           "common_mass_floor_ppm": (10**6*common)//denominator})
    return result


def dist_num(z, m):
    return min(z % (2*m), -z % (2*m))


def best_cut(row_counts, X, N, m):
    # row_counts holds packed bit windows. Optimize over several unequal
    # cuts after rounding each row mean to the nearest grid point.
    costs = {}
    for a in (N//4, 3*N//8, N//2, 5*N//8, 3*N//4):
        cost = 0
        for row in row_counts:
            for w, ones in ((a, (row & ((1 << a)-1)).bit_count()),
                            (N-a, (row >> a).bit_count())):
                z = (2*ones*m+w)//(2*w)
                cost += ones*(m-z)**2 + (w-ones)*z*z
        costs[a] = cost
    return min(costs, key=lambda a: (costs[a], abs(N-2*a))), costs


def test_label(kind, shift, multiplier):
    X, N = 2048, 64
    W, m = N//16, 16
    cap = X*multiplier if multiplier is not None else None

    def label(n):
        if kind == "avoid3":
            return int(n != 3*(n & -n))
        return finite(n, kind, cap, shift)

    table = [0] + [label(n) for n in range(1, 2*X+N)]
    values = table[X:]
    word = sum(x << i for i, x in enumerate(values))
    rows = [(word >> i) & ((1 << N)-1) for i in range(X)]
    cut, costs = best_cut(rows, X, N, m)
    out = []
    for perturb in (False, True):
        E = []
        Z = []
        for i, row in enumerate(rows):
            u, v = (row & ((1 << cut)-1)).bit_count(), (row >> cut).bit_count()
            left = (2*u*m+cut)//(2*cut)
            right = (2*v*m+N-cut)//(2*(N-cut))
            z = []
            e = []
            for j in range(N):
                base = left if j < cut else right
                small = ((-1)**(i+j) if perturb else 0)
                # The large term is constant inside each group in each row,
                # hence preserves rank two in the unperturbed example.
                large = 2**100 * (1 + i % 7 + int(j >= cut))
                scaled = base + small + m*large
                G = -large
                residual = m*((row >> j) & 1) - scaled - m*G
                assert G % 2**100 == 0 and residual == m*values[i+j]-base-small
                z.append(scaled)
                e.append(residual)
            Z.append(z)
            E.append(e)
        eta = sum(v*v for row in E for v in row)
        if not perturb:
            assert eta == costs[cut]
        trimmed = {}
        p = {}
        for d in range(1, W+1):
            costs_j = []
            for j in range(N-d):
                cost = sum(dist_num(row[j+d]-row[j], m)**2 for row in Z)
                costs_j.append((cost,j))
            ordered = sorted(costs_j, reverse=True)
            trimmed[d] = {j for _,j in ordered[:N//8]}
            p[d] = sum(c for c,j in ordered[N//8:])
        if not perturb:
            assert sum(p.values()) == 0
        else:
            assert p[1] > 0
        records = []
        for B in (1, 2):
            Y = X//B
            for h in range(1, W//(2*B)+1):
                changes, positions, minimum = 0, 0, N
                total_rhs, total_lhs = 0, 0
                for n in range(Y, 2*Y):
                    a = B if B*n >= X+N//4 else 2*B
                    location = a*n
                    d = a*h
                    delta = abs(table[n]-table[n+h])
                    changes += delta
                    eligible = 0
                    for j in range(N-d):
                        i = location-j-X
                        if j in trimmed[d] or not 0 <= i < X:
                            continue
                        assert values[i+j] == table[n] and values[i+j+d] == table[n+h]
                        diff = dist_num(Z[i][j+d]-Z[i][j], m)
                        rhs = 3*(E[i][j]**2 + E[i][j+d]**2 + diff**2)
                        lhs = m*m*delta
                        assert lhs <= rhs
                        total_lhs += lhs
                        total_rhs += rhs
                        eligible += 1
                    assert eligible >= N//16
                    minimum = min(minimum, eligible)
                    positions += eligible
                assert m*m*(N//16)*changes <= total_lhs <= total_rhs
                assert total_rhs <= 3*(4*eta + p[B*h]+p[2*B*h])
                records.append({"B": B, "h": h, "changes": changes,
                                "pair_count": positions, "minimum_placements": minimum})
        out.append({"alternating_perturbation": perturb,
                    "epsilon": str(F(eta, m*m*X*N)),
                    "tau": str(F(sum(p.values()), W*m*m*X*N)),
                    "eta_squared": str(F(eta, m*m)), "comparisons": records})
    return {"kind": kind, "shift": shift, "L": cap, "X": X, "N": N, "W": W,
            "chosen_cut": cut, "q": 100, "b": 4, "fits": out}


def report():
    return {"binomial": binomial_check(),
            "cases": [test_label(*case) for case in (
                ("cycle", 1, 3), ("stay", 1, 3), ("stay", 1, 64),
                ("cycle", -1, 3), ("cycle", 5, 3), ("mod5", 5, None),
                ("avoid3", 1, None), ("avoid5", 1, None))]}


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    path = Path(__file__).with_suffix(".json")
    result = json.dumps(report(), ensure_ascii=False, indent=2) + "\n"
    if parser.parse_args().check:
        if path.read_text(encoding="utf-8") != result:
            raise SystemExit("block_scale.json differs")
        print("block comparisons passed")
    else:
        path.write_text(result, encoding="utf-8")
