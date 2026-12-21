"""Two-clock cone and exact stay-matrix split, using integer arithmetic."""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "evidence" / "arrival-kernel.json"
TARGETS = (1, 3, 5, 7, 23, 27, 127, 255, 65537, 3**12 - 1)


def log_bounds(value, terms=32):
    """Enclose the natural logarithm on [1,3] by its positive atanh series."""
    value = Fraction(value)
    assert 1 <= value <= 3
    r = (value - 1) / (value + 1)
    z = sum(2 * r**i / i for i in range(1, 2 * terms, 2))
    return z, z + 2 * r**(2 * terms + 1) / ((2 * terms + 1) * (1 - r*r))


def certify():
    # gamma in this interval by cross multiplication of atanh enclosures.
    a, b = log_bounds(2)
    c, d = log_bounds(3)
    lo = Fraction(15849625, 10**7)
    hi = Fraction(15849626, 10**7)
    assert lo < c/b <= d/a < hi
    kappa = Fraction(317, 200)
    loss = 1 - lo/kappa
    sigma = Fraction(93084, 100000) + Fraction(989, 1000)*loss*5/3
    assert sigma < Fraction(93088, 100000)
    assert 1 + (hi-1)*5/3 < 2 and 1/(1+(hi-1)*5/3) > Fraction(505, 1000)
    assert loss < Fraction(1, 1000)
    # 1-H is increasing on [1/2,1]. Bound H above, in bits.
    def deficit(p):
        return 1 - (p*log_bounds(1/p)[1] + (1-p)*log_bounds(1/(1-p))[1])/a
    assert deficit(1/kappa) > Fraction(5003, 100000)
    assert deficit(1/kappa)*Fraction(505, 1000) > Fraction(25, 1000)
    assert deficit(Fraction(967, 1000)/hi) > Fraction(35, 1000)
    lam = Fraction(999999, 10**6)
    assert kappa*lam > hi and 1-lam < deficit(1/kappa)*(kappa-hi)*lam
    return {"gamma_lower": str(lo), "gamma_upper": str(hi),
            "kappa": str(kappa), "sigma_upper": str(sigma), "admissible_lambda": str(lam)}


def cone_rows(R, M):
    """Count all legal reversed prefixes by their exact rational offsets."""
    mod = [3**i for i in range(R+1)]
    rows = [Counter() for _ in range(R+1)]
    def step(r, s, offset):
        # offset is 2^s V_r. Test the full unrestricted modular equation.
        rows[r][s, offset * pow(2**s, -1, mod[r]) % mod[r]] += 1
        if r == R:
            return
        for g in range(1, M+1-s):
            if 200*(s+g) >= 317*(r+1):
                step(r+1, s+g, (offset << g) + mod[r])
    step(0, 0, 0)
    return rows


def inverse_counts(a, R, M):
    """Independent recursion by positive predecessor, no trit arithmetic."""
    rows = [Counter() for _ in range(R+1)]
    def step(r, s, y):
        rows[r][s] += 1
        if r == R:
            return
        for g in range(1, M+1-s):
            if 200*(s+g) < 317*(r+1):
                continue
            x, rem = divmod((y << g)-1, 3)
            if rem == 0:
                assert x > 0 and x%2 and 3*x+1 == y << g
                step(r+1, s+g, x)
    step(0, 0, a)
    return rows


def cone_test(R=8, M=20):
    rows = cone_rows(R, M)
    hist = {}
    for a in TARGETS:
        by_tree = inverse_counts(a, R, M)
        prev = [0]*(M+1)
        out = []
        for r in range(R+1):
            row = [rows[r][s, a % 3**r] for s in range(M+1)]
            assert row == [by_tree[r][s] for s in range(M+1)]
            # J_r at s times 2^M. Convolution restricted to s<=M is exact.
            mass = [x*3**r*2**(M-s) for s, x in enumerate(row)]
            dif = [x-sum(prev[s-g]//(2**g) for g in range(1, s+1))
                   for s, x in enumerate(mass)]
            out.append([sum(mass), max(mass), sum(map(abs, dif))])
            prev = mass
        hist[str(a)] = out
    return {"odd_depth": R, "binary_limit": M, "denominator": 2**M,
            "counts": [sum(row.values()) for row in rows],
            "columns": ["mass_through_limit", "peak", "increment_l1_through_limit"],
            "test_rows": hist}

def trajectory(z, L, c, plant):
    seen = set()
    path = []
    while z <= L and z not in seen:
        path.append(z)
        seen.add(z)
        if z == plant:
            z = L+1
        elif z%2:
            z = (3*z+c)//2
        else:
            z //= 2
    return path + [z]


def split_test(k, high, c=1, plant=None):
    X, N = 1 << k, 1 << (k-5)
    L = X*X if high else 3*X
    counts = Counter()
    peaks = Counter()
    starts = Counter()
    small = set()
    bad = Counter()
    sample = None
    for x in range(X, 2*X+N-1):
        mult = min(N, x-X+1, 2*X+N-1-x)
        counts["cells"] += mult
        path = trajectory(x, L, c, plant)
        if path[-1] <= L:
            continue
        d = len(path)-1
        counts["exiting"] += mult
        counts["late"] += mult*(d > k)
        peaks[path[-1], d] += mult
        # Last minimum over every shortcut, including the exit itself.
        scores = [0]
        for w in path[:-1]:
            scores.append(scores[-1]+(117 if w%2 else -200))
        cut = min(range(d+1), key=lambda j: (scores[j], -j))
        if cut == d or path[cut]%2 == 0:
            counts["no_odd_cut"] += mult
            assert plant is not None
            continue
        odds = [i for i in range(d) if path[i]%2]
        v = odds[0]
        r = max(range(len(odds)), key=lambda j: (200*(odds[j]-v)-317*j, j))
        a, s = path[odds[r]], odds[r]-v
        assert cut == odds[r]
        assert all(200*(cut-odds[r-i]) >= 317*i for i in range(1, r+1))
        # Replay the positive inverse and the clock on the same word.
        y = a
        for i in range(r, 0, -1):
            e = odds[i]-odds[i-1]
            y, rem = divmod((y << e)-c, 3)
            assert rem == 0 and y == path[odds[i-1]]
        assert (y << v) == x
        assert trajectory(a, L, c, plant) == path[cut:]
        valid = [i for i in range(d) if path[i]%2 and
                 scores[i] == min(scores[:i+1]) and scores[i] < min(scores[i+1:])]
        assert valid == [cut]
        starts[a] += mult
        if a <= math.isqrt(X):
            small.add(a)
        if d-cut < 5*(a.bit_length()-1)//3:
            counts["short"] += mult
            if d > k:
                counts["short_late"] += mult
        for i in range(d):
            if (path[i+1]+1)*2 > 3*(path[i]+1):
                bad["shifted_growth"] += mult
            if path[i]%2 and (3*path[i]+1)//2 != path[i+1]:
                bad["positive_identity"] += mult
        if sample is None or cut > sample[1]:
            sample = [x, cut, a, r, s, d, path[-1]]
    assert counts["cells"] == X*N
    assert sum(starts.values())+counts["no_odd_cut"] == counts["exiting"]
    if c == 1 and plant is None:
        assert not bad
    selected = {}
    for (y, d), mass in peaks.items():
        selected[y] = max(selected.get(y, 0), mass)
    # Unseen entries passing the screen may also be present in the sum.
    candidates = set()
    for a in range(1, math.isqrt(X)+1, 2):
        pa = trajectory(a, L, c, plant)
        if pa[-1] <= L:
            continue
        score = 0
        for w in pa[:-1]:
            score += 117 if w%2 else -200
            if score <= 0:
                break
        else:
            candidates.add(a)
    assert small <= candidates
    return {"k": k, "L": L, "addend": c, "plant": plant, "counts": dict(counts),
            "record_anchors": len(starts), "best_dates_total": sum(selected.values()),
            "maximum_date_atom": max(peaks.values(), default=0), "violations": dict(bad),
            "small_records": sorted(candidates),
            "small_cost": str(sum((Fraction(1,a) for a in candidates), Fraction(0))),
            "example_x_cut_a_r_s_d_F": sample}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rows = [split_test(k, high) for k in (5, 6, 8, 10, 12, 14) for high in (False, True)]
    controls = [split_test(9, False, c, plant) for c, plant in [(-1, None), (5, None), (1, 4)]]
    assert controls[-1]["counts"]["no_odd_cut"] > 0
    data = {"scalars": certify(), "kernel": cone_test(), "original": rows, "controls": controls}
    data["note"] = ("Finite rows and exact identities only. The depth truncation is used only "
                    "for the cone table. No asymptotic constant or fate of a new input is certified.")
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == data
        print("Checked cone words, rational exponents, unique cuts and all overlap weights.")
    else:
        OUT.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
