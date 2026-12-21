"""Exact cap clocks and an integer check of the five-date comparison geometry."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import comb
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")


def center(k):
    # n <= k/(1-log_2(3)/2) iff 2^(2n) <= 4^k 3^n.
    n = 0
    while 4**(n+1) <= 4**k * 3**(n+1):
        n += 1
    return n


def walk(k):
    # Enumerate first descents by a drop k from the initial log scale.
    # Stop at dates through floor(k/nu)+4.
    z = center(k)
    layer, rows = {0: 1}, []
    for t in range(1, z+5):
        next_layer, hits = Counter(), Counter()
        for j, p in layer.items():
            for s in (j, j+1):
                if (1 << k) * 3**s <= (1 << t):
                    hits[s] += p
                else:
                    next_layer[s] += p
        if z <= t:
            assert len(hits) <= 1
            for j, count in hits.items():
                assert count <= comb(t, j)
                assert 1 << (t-1) < (1 << k)*3**j <= 1 << t
            rows.append({"date": t, "hits": sum(hits.values()), "odds": min(hits, default=None)})
        layer = next_layer
    return {"drop": k, "center": z, "five_dates": rows}


def check_geometry():
    # gamma between 1.5849 and 1.5850, all comparisons by powers.
    assert 2**15849 < 3**10000 < 2**15850
    assert 33**64 < 2**3 * 32**64
    for g in (Fraction(15849, 10000), Fraction(15850, 10000)):
        steps = [0, 2-g, 4-2*g, 1, 3-g, g]
        assert steps == sorted(steps)
        assert max(b-a for a, b in zip(steps, steps[1:])) == 2-g
        assert 2-g < Fraction(15, 16)-Fraction(1, 2)-Fraction(1, 100)


def counts(k, cap, shift, plant):
    X, N = 1 << k, 1 << (k-5)
    L = cap*X
    memo = {plant: (0, plant)} if plant else {}

    def exit_pair(x):
        path = {}
        while x <= L and x not in path and x not in memo:
            path[x] = None
            x = (3*x+shift)//2 if x & 1 else x//2
        d, y = (0, x) if x > L else memo.get(x, (None, 0))
        for n in reversed(path):
            if d is not None:
                d += 1
            memo[n] = d, y
        return d, y

    by_exit = defaultdict(Counter)
    for offset in range(X+N-1):
        d, y = exit_pair(X+offset)
        if d is not None and d > k:
            by_exit[y][d] += min(N, 1+offset, X+N-1-offset)
    if k == 8:
        direct = Counter(exit_pair(X+i+j) for i in range(X) for j in range(N))
        assert sum(v for (d, y), v in direct.items() if d is not None and d > k) == sum(
            sum(times.values()) for times in by_exit.values())
        for y, times in by_exit.items():
            for d, v in times.items():
                assert direct[d, y] == v
    z = center(k)
    pivots = []
    for m in [3, 5, 7, 27, 703, 1819, 7295]:
        if m >= X:
            continue
        d, y = exit_pair(m)
        if d is not None:
            times = by_exit.get(y, Counter())
            pivots.append({"m": m, "exit": y, "first": d, "center": z+d,
                           "five": [times[z+d+j] for j in range(5)]})
    late = sum(sum(c.values()) for c in by_exit.values())
    peak_sum = sum(max(c.values()) for c in by_exit.values())
    peak = max((max(c.values()) for c in by_exit.values()), default=0)
    return {"k": k, "cap_X": cap, "shift": shift, "plant": plant,
            "cells": X*N, "late": late, "peak_sum": peak_sum, "peak": peak,
            "pivots": pivots}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    check_geometry()
    body = {"walks": [walk(k) for k in (8, 16, 32, 64)],
            "windows": [counts(k, c, s, p) for k in (8, 12, 14, 16)
                        for c, s, p in [(3, 1, 0), (64, 1, 0), (3, 1, 5),
                                        (3, 1, 3), (3, -1, 0), (3, 5, 0)]]}
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified endpoint sums for 24 windows, 4 clock laws and five-date coverage.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
