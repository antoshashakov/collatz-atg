"""Exact verification of the two-window costs and finite delayed-exit diagnostics."""
import argparse
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")


def logs(x):
    # For 1 <= x <= 3, positive Taylor series in (x-1)/(x+1).
    assert 1 <= x <= 3
    z = (x-1)/(x+1)
    v = 2*sum(z**i/i for i in range(1, 51, 2))
    return v, v + 2*z**51/(51*(1-z*z))


def constants():
    ln2, ln2u = logs(F(2))
    ln3, ln3u = logs(F(3))
    g, gu = ln3/ln2u, ln3u/ln2
    a = F(63092975, 10**8)
    assert F(3, 2) < g < gu < 2 and F(1, 2) < a < 1/gu
    # 1-H2 is increasing for probability >1/2.
    assert 1-(a*logs(1/a)[1]+(1-a)*logs(1/(1-a))[1])/ln2 > F('.05')
    assert logs(1/(g-1))[1]/ln3 < F('.489')
    assert 2/(gu**2*ln2u) > F('1.14')
    losses = []
    for w, s, target in [(F(3, 5), F(0), F('.041')), (F(5, 8), F('.042'), F('.042'))]:
        a, b, d = 4, 4-2*w, 4-3*w
        e, f = 1-w, F('.489')*w-s
        assert a*d-b*b > 0
        loss = (d*e**2 + a*f**2 - 2*b*e*f)/(4*F('1.14')*(a*d-b*b))
        assert F('.05')-loss > target+F('.00005')
        losses.append([str(w), str(s), str(loss)])
    return losses


def log2i(n):
    return n.bit_length()-1


def window(k, cap, shift, plant):
    X = 1 << k
    N, L = X//32, X*cap
    hs = sorted({(k+3)//4, (k+1)//2, k-1, k})
    cases, high, classes = {h: Counter() for h in hs}, Counter(), Counter()
    by_exit = Counter()
    clocks = []
    for offset in range(X+N-1):
        x = X+offset
        weight = min(N, offset+1, X+N-1-offset)
        path, seen = [], set()
        while x <= L and x != plant and x not in seen:
            path.append(x)
            seen.add(x)
            x = (3*x+shift)//2 if x & 1 else x//2
        d = len(path)
        if x in seen or d <= k:
            continue
        path.append(x)
        by_exit[x] += weight
        prev, running = 0, []
        for i, z in enumerate(path):
            if z < path[prev]:
                prev = i
            running.append(prev)
        minimum = path[prev]
        for h in hs:
            H = 1 << h
            if minimum >= H:
                high[h] += 1
            # Find the first clock with b + p = d.
            b = next(i for i in range(d+1) if i+max(h, log2i(path[running[i]])) == d)
            a = running[b]
            p = d-b
            assert h <= p <= k+1 and path[a] == min(path[:b+1])
            assert p == max(h, log2i(path[a]))
            if path[a+p] >= path[a]:
                case = "first_nonnegative"
            else:
                assert a <= b < a+p <= d
                if path[-1] < path[b]:
                    assert plant
                    case = "terminal_below_second_start"
                else:
                    # (2c+q) and (2c+2q) as ratios, no floating point.
                    z, u, r = path[a+p], path[b], path[a]
                    assert z < r <= u <= path[d]
                    assert F(u, r)*F(u, z) == F(u*u, r*z)
                    assert F(u, z)*F(path[d], z) >= F(u*u, z*z)
                    case = "two_windows"
                    if shift == 1 and not plant and len(clocks) < 2:
                        clocks.append({"h": h, "positions": [a, b, a+p, d],
                                       "values": [r, u, z, path[d]], "start": path[0]})
            cases[h][case] += 1
        classes["late"] += 1
    rows = []
    for h in hs:
        H = 1 << h
        assert sum(cases[h].values()) == classes["late"]
        rows.append({"h": h, "windows": dict(cases[h]), "high_addresses": high[h],
                     "light_cells": sum(v for v in by_exit.values() if v*H <= X*N)})
    return {"k": k, "cap_X": cap, "shift": shift, "plant": plant,
            "total": X*N, "late_cells": sum(by_exit.values()),
            "late_addresses": classes["late"], "exits": len(by_exit),
            "largest": max(by_exit.values(), default=0), "diagnostics": rows,
            "examples": clocks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    body = {"losses": constants(),
            "windows": [window(k, c, s, plant) for k in (8, 12, 14)
                        for c, s, plant in [(3, 1, 0), (64, 1, 0), (3, 1, 5),
                                              (3, 1, 3), (3, -1, 0), (3, 5, 0)]]}
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified rational constants, two completed squares and 72 finite window cuts.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
