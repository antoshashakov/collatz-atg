"""Count the normalized Hankel support by pre-exit minima, in integers."""
import argparse
import json
from collections import Counter
from math import gcd
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")


def step(x, shift):
    return (3*x+shift)//2 if x & 1 else x//2


def minimum_list(H):
    for x in range(2, H):
        if gcd(x, 6) == 1:
            y = x
            for _ in range(x.bit_length() - 1):
                y = step(y, 1)
                if y < x:
                    break
            else:
                yield x


def data(k, cap_x, shift, plant):
    X = 1 << k
    L, N = X*cap_x, X//32
    memo = {plant: (0, plant)} if plant else {}

    def orbit(x):
        path = {}
        while x <= L and x not in memo and x not in path:
            path[x] = None
            x = step(x, shift)
        t, m = memo.get(x, (None, None)) if x <= L else (0, x)
        for y in reversed(path):
            if t is not None:
                t += 1
                m = min(m, y)
            memo[y] = t, m
        return t, m

    costs = Counter()
    for a in range(X + N - 1):
        x = X+a
        t, m = orbit(x)
        if t is not None and t > k:
            assert orbit(m)[1] == m
            costs[m] += min(N, a+1, X+N-1-a)

    def first_arrival(x, m):
        seen = set()
        while m < x <= L and x != plant and x not in seen:
            seen.add(x)
            x = step(x, shift)
        return x == m

    # Independent direct checks of every actual minimum event at k=8.
    if k == 8:
        explicit = Counter()
        for i in range(X):
            for j in range(N):
                x = X+i+j
                y = x
                for t in range(k+1):
                    if y > L or y == plant:
                        break
                    y = step(y, shift)
                else:
                    for m in range(1, x+1):
                        if orbit(m)[1] == m and first_arrival(x, m):
                            explicit[m] += 1
        assert costs == explicit

    diagnostics = []
    for H in sorted({1 << (k//4), 32, 256}):
        if H > X:
            continue
        unit_cost = sum(v for m, v in costs.items() if m < H and gcd(m, 6) == 1)
        nonunit_cost = sum(v for m, v in costs.items() if m < H and gcd(m, 6) > 1)
        high_cost = sum(v for m, v in costs.items() if m >= H)
        assert unit_cost + nonunit_cost + high_cost == sum(costs.values())
        row = {"H": H, "unit_below": unit_cost, "nonunit_below": nonunit_cost,
               "at_least_H": high_cost}
        if shift == 1 and not plant and H**4 <= X:
            candidates = list(minimum_list(H))
            row["list_size"] = len(candidates)
            row["active"] = [m for m in candidates if orbit(m)[1] == m]
            assert unit_cost == sum(costs[m] for m in row["active"])
            assert nonunit_cost <= 2*H*N
        diagnostics.append(row)
    return {"k": k, "cap_X": cap_x, "shift": shift, "plant": plant,
            "cells": X*N, "late": sum(costs.values()), "origins": len(costs),
            "dominant_origins": [[m, v] for m, v in costs.most_common(3)],
            "diagnostics": diagnostics}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    rows = [data(k, c, shift, plant) for k in (8, 12, 16)
            for c, shift, plant in [(3, 1, 0), (64, 1, 0), (3, 1, 5),
                                     (3, 1, 3), (3, -1, 0), (3, 5, 0)]]
    body = {"windows": rows,
            "candidate_counts": {str(1 << h): len(list(minimum_list(1 << h)))
                                 for h in (4, 8, 12, 16, 18)}}
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified 18 integer minimum decompositions, 6 direct window checks and 5 lists.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
