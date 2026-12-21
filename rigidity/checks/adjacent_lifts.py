"""Integer checks of paired exit clocks and the arithmetic of moving lifts."""

import argparse
import json
from fractions import Fraction
from pathlib import Path


def step(x, q=1):
    return (3 * x + q) // 2 if x % 2 else x // 2


def walk(x, t, q=1):
    p = 0
    maximum = x
    for _ in range(t):
        p += x % 2
        x = step(x, q)
        maximum = max(x, maximum)
    return x, p, maximum


def lift(m, d):
    return m * (2**d - 1) - 1


def near_critical(n):
    # Smallest D with (2/sqrt(3))^D >= 2^n.
    d = n
    while 4**d < 4**n * 3**d:
        d += 1
    return d


def adaptive(m, n):
    b = m + 1
    end = near_critical(2 * n)
    best = None
    for i in range(end + 1):
        if i >= n and (best is None or b < best[0]):
            best = b, i
        b = step(b, -1)
    return best[1]


def octave(n, j, variable):
    count = 0
    largest = 0
    mismatch = 0
    total_log = 0
    d0 = near_critical(n)
    for m in range(2**n, 2 ** (n + 1)):
        d = adaptive(m, n) if variable else d0
        first = walk(lift(m, d), d + n)
        second = walk(lift(m, d + j), d + j + n)
        b, a, _ = walk(m + 1, d, -1)
        c, e, _ = walk(b, j, -1)
        largest = max(largest, b)
        total_log += b.bit_length()
        z = m * 3**a
        assert walk(lift(m, d), d)[:2] == (z - b, a)
        assert walk(lift(m, d + j), d + j)[:2] == (z * 3**e - c, a + e)
        assert max(first[2], second[2]) <= 2 ** (20 * n)
        count += first[:2] == second[:2]
        mismatch += first[0] == second[0] and first[1] != second[1]
    return {
        "n": n,
        "J": j,
        "D": "adaptive" if variable else d0,
        "starts": 2**n,
        "comparison_steps": n,
        "exact_pairs": count,
        "equal_state_wrong_count": mismatch,
        "largest_b_D": largest,
        "sum_b_D_bit_lengths": total_log,
    }


def exit_data(x, cap):
    p, t, w = 0, 0, Fraction(1)
    seen = set()
    while x <= cap:
        if x in seen:
            return None
        seen.add(x)
        if x % 2:
            p += 1
            w *= Fraction(3 * x, 3 * x + 1)
        t += 1
        x = step(x)
    return x, t, p, w


def positive_exit():
    # Keep an actual finite exit after a merger. The large guaranteed cap in
    # the asymptotic theorem is unnecessary when both prefixes are checked.
    m, d, k = 7, 5, 2
    x, y = lift(m, d), lift(m, d + 1)
    u, p, h = walk(x, d + k)
    v, r, i = walk(y, d + 1 + k)
    assert (u, p) == (v, r)
    cap = max(h, i)
    a, b = exit_data(x, cap), exit_data(y, cap)
    assert a and b and a[0] == b[0] and a[1] + 1 == b[1] and a[2] == b[2]
    assert a[3] / x == 2 * b[3] / y
    return dict(m=m, D=d, J=1, K=k, cap=cap, x=x, y=y, meeting=u,
                exit=a[0], clocks=[a[1], b[1]], odd_count=a[2],
                W=[str(a[3]), str(b[3])])


def controls(example):
    x, y = example["x"], example["y"]
    d, k = example["D"], example["K"]
    out = {}
    for q in (-1, 5):
        one = walk(x, d + k, q)[:2]
        two = walk(y, d + k + 1, q)[:2]
        out[str(q)] = [list(one), list(two)]
    # A transition planted on the smaller initial address is visited
    # before the meeting, invalidating the inference for arbitrary labels.
    assert x != y
    v = y
    for _ in range(d + k + 1):
        assert v != x
        v = step(v)
    out["planted_stop"] = dict(vertex=x, triggered=[True, False])
    return out


def build():
    ex = positive_exit()
    return {
        "finite_exit": ex,
        "other_rules_at_same_dates": controls(ex),
        "octaves": [octave(n, j, variable) for n in (5, 8, 11)
                    for j in (1, 2) for variable in (False, True)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    result = build()
    if parser.parse_args().check:
        expected = Path(__file__).parents[1] / "evidence" / "adjacent_lifts.json"
        assert result == json.loads(expected.read_text(encoding="utf8"))
        print("adjacent_lifts OK")
    else:
        print(json.dumps(result, indent=2))
