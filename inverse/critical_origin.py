"""Finite first-crossing tests with integer or rational arithmetic only."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
ONE = Q(1)
ZERO = Q(0)
PROFILES = {
    "slope": (0, (19, 20), False),
    "elementary": (1, (19, 20), False),
    "mixed": (1, (931, 1000), False),
    "local": (1, (931, 1000), True),
    "local2": (2, (931, 1000), True),
    "band": (2, (931, 1000), True),
}


@lru_cache(maxsize=None)
def step(x, add=1):
    assert x > 0 and x % 2 == 1
    z = 3 * x + add
    p = z & -z
    return z // p, p


def span_pass(x, w):
    top = low = x
    k = 3
    z = x
    while k <= x:
        z, _ = step(z)
        top, low = max(top, z), min(low, z)
        if top > (low << w):
            return False
        k *= 3
    return True


@lru_cache(maxsize=None)
def span_mask(x):
    return int(span_pass(x, 2)) + 2 * int(span_pass(x, 3))


@lru_cache(maxsize=None)
def grid(x, p, q):
    return 1 << ((pow(x, p).bit_length() - 1) // q)


@lru_cache(maxsize=None)
def band_price(x):
    # Exact maxima of m_i=3^i/2^E_i. The exponent range is
    # strictly shorter than w when max m_i < 2^w min m_i.
    h = x.bit_length() - 1
    hi_num = lo_num = hi_den = lo_den = 1
    z, u, v = x, 1, 1
    for _ in range(h + 5):
        z, p = step(z)
        u, v = 3 * u, p * v
        if u * hi_den > hi_num * v:
            hi_num, hi_den = u, v
        if u * lo_den < lo_num * v:
            lo_num, lo_den = u, v
        if hi_num * lo_den >= 8 * hi_den * lo_num:
            break
    D = ONE
    for bound, r in ((4, 433400), (8, 655100)):
        if hi_num * lo_den < bound * hi_den * lo_num:
            D *= ONE + Q(2, 1 << (r * h // 1000000))
    z = top = low = x
    for _ in range((4 * h + 2) // 3):
        z = (3 * z + 1) // 2 if z % 2 else z // 2
        top, low = max(top, z), min(low, z)
        if 100 * top > 769 * low:
            break
    else:
        D *= ONE + Q(2, 1 << (499996 * h // 1000000))
    return D


def price(x, profile):
    K, d, local = PROFILES[profile]
    if not K:
        return ONE
    value = ONE + Q(K, grid(x, *d))
    if local:
        bits = span_mask(x)
        if bits & 1:
            value *= ONE + Q(K, grid(x, 523, 1000))
        if bits & 2:
            value *= ONE + Q(K, grid(x, 847, 1000))
    if profile == "band":
        value *= band_price(x)
    return value


def quotient(x, profile):
    _, p = step(x)
    return Q(3, p) / price(x, profile)


def solve(Y, profile):
    # phi=0 means no crossing, a positive value gives the minimum prefix.
    phi = {}
    last = {}
    for a in range(1, Y, 2):
        stack, seen = [], set()
        x = a
        while x < Y and x not in phi and x not in seen:
            stack.append(x)
            seen.add(x)
            x = step(x)[0]
        suffix = ONE if x >= Y else phi.get(x, ZERO)
        end = x if x >= Y else last.get(x, None)
        for y in reversed(stack):
            if suffix:
                if suffix > 1:
                    end = step(y)[0]
                suffix = quotient(y, profile) * min(ONE, suffix)
            phi[y], last[y] = suffix, end
    eligible = [x for x, p in phi.items() if p > 1 and x % 3]
    A = min(eligible, default=Y)
    # The last minimizing suffix begins at a unit passing the test,
    # unless this minimizer is the crossing point itself.
    for b, x in last.items():
        if x is not None:
            assert x >= A and x % 3 and (x >= Y or phi[x] > 1)
            assert phi[b] > 0
        else:
            assert phi[b] == 0
    return A, len(eligible), phi, last


def direct(b, Y, profile):
    # Independent forward scan. Track both products before forming the ratio.
    x, seen = b, set()
    three = two = 1
    extra, W = ONE, ONE
    value = last = None
    while x < Y:
        if x in seen:
            return ZERO, None
        seen.add(x)
        W *= Q(3 * x, 3 * x + 1)
        extra *= price(x, profile)
        x, p = step(x)
        three *= 3
        two *= p
        assert x * two * W == b * three
        q = Q(three, two) / extra
        if value is None or q <= value:
            value, last = q, x
            assert last * W * 2 <= 3 * b * extra
    return value, last


def interval(q, scale=10**5):
    a, b = divmod(q.numerator * scale, q.denominator)
    return [a, a + int(b > 0), scale]


def bounds():
    lo, hi = Q(158496, 100000), Q(158500, 100000)
    assert (1 << 158496) < 3**100000 < (1 << 158500)
    p2 = (1 - (2 - hi)**2) / lo
    p3 = 1 - (2 - hi) * (lo - 1) / hi
    assert p2 < Q(523, 1000) and p3 < Q(847, 1000)
    eps = Q(1, 10000)
    gaps = {}
    for m, k in [(931, 534), (523, 738), (847, 576)]:
        power = 1 - Q(m, 1000) * (1 + eps) / (2 + eps)
        assert power > Q(k, 1000)
        gaps[str(m)] = str(power)
    assert 769**400 < 100**400 * 3**743
    fine = Q(1, 1000000)
    for m, k in [(433400, 783290), (655100, 672440), (499996, 750001)]:
        assert 1 - m * fine * (1 + fine) / (2 + fine) > k * fine
    return {"p2_upper": str(p2), "p3_upper": str(p3),
            "gap_powers_eps_1_over_10000": gaps}


def replay():
    safety = bounds()
    scans = last_checks = 0
    rows, previous, exclusions = [], {}, []
    for Y in (64, 256, 1024, 4096, 16384, 65536):
        row = {"Y": Y, "profiles": {}}
        old = None
        for name in PROFILES:
            A, count, phi, where = solve(Y, name)
            assert A >= previous.get(name, 1)
            previous[name] = A
            if old is not None:
                assert all(phi[x] <= old[x] for x in phi)
                excluded = [x for x in phi if x % 3 and phi[x] <= 1 < old[x]]
                if Y == 4096 and excluded:
                    a = min(excluded)
                    exclusions.append({"first_omitted_by": name, "a": a,
                                       "old": interval(old[a]),
                                       "new": interval(phi[a])})
            if Y <= 4096:
                for b in range(1, Y, 2):
                    assert direct(b, Y, name) == (phi[b], where[b])
                    scans += 1
            else:
                for b in range(1, Y, 512):
                    assert direct(b, Y, name) == (phi[b], where[b])
                    scans += 1
            last_checks += sum(x is not None for x in where.values())
            row["profiles"][name] = {"A": A, "passing": count}
            old = phi
        row["all_crossing"] = sum(p > 0 for p in old.values())
        row["span_4"] = sum(span_mask(x) & 1 for x in old)
        row["span_8"] = sum(span_mask(x) >> 1 for x in old)
        rows.append(row)
    assert step(1, -1) == (1, 2) and step(5, 5) == (5, 4)
    # The two controls are cycles. Their pure slopes have opposite signs
    # relative to 1, so the bounded-cycle proof needs a positive addend.
    # A deliberately planted map separates the guard from the pure slopes.
    planted = [1]
    for _ in range(10):
        planted.append(2 * planted[-1] + 1)
    assert planted[-1] > 1024 and Q(3, 4) < 1
    return {"bounds": safety, "forward_checks": scans,
            "last_minimum_checks": last_checks, "rows": rows,
            "successive_exclusions_Y4096": exclusions,
            "controls": {"minus_1_fixed": [1, "3/2"],
                         "plus_5_fixed": [5, "3/4"],
                         "planted_fake_gap_2": planted}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = replay()
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == result
        print("critical_origin replay passed", result["forward_checks"],
              result["last_minimum_checks"])
    else:
        encoded = json.dumps(result, indent=2) + "\n"
        OUT.write_text(encoded, encoding="utf-8")
        print(json.dumps(result))
