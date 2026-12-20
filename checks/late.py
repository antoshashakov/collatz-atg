"""Exact weighted exit-time counts. No floats and no unknown infinite labels."""
from __future__ import annotations
import argparse
from collections import Counter
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "evidence" / "late.json"


def crossing_clocks(L: int, shift: int, planted: int):
    # Return None for no exit. In one control also absorb on arrival at 5.
    known = {planted: 0} if planted else {}

    def clock(x: int) -> int | None:
        path = {}
        while x <= L and x not in known and x not in path:
            path[x] = None
            x = (3*x+shift)//2 if x % 2 else x//2
        value = 0 if x > L else known.get(x)
        for z in reversed(path):
            if value is not None:
                value += 1
            known[z] = value
        return value
    return clock


def scale(k: int, shift: int, planted: int, c: int):
    X = 1 << k
    N, L = X//32, c*X
    clock = crossing_clocks(L, shift, planted)
    times = Counter()
    for j in range(X+N-1):
        copies = min(N, j+1, X+N-1-j)
        times[clock(X+j)] += copies
    assert sum(times.values()) == X*N
    if k == 10:
        assert times == Counter(clock(X+i+j) for i in range(X) for j in range(N))
    def survived(t: int) -> int:
        return sum(w for v, w in times.items() if v is not None and v > t)
    lifts = []
    if shift == 1 and not planted:
        for s in (1, 2, 4, 6):
            d = k-s
            Y, B = 1 << d, 1 << s
            early = 0
            safe_later = set()
            for y in range(1, Y+1):
                v = clock(y)
                if v is None:
                    continue
                if v <= d:
                    early += 1
                    continue
                z = B*y
                steps = s
                while z < X:
                    z *= 2
                    steps += 1
                assert X <= z < 2*X
                assert clock(z) == steps + v > k
                safe_later.add(z)
            assert B*early <= Y
            assert len(safe_later) <= survived(k)
            lifts.append({"s":s, "early":early, "lifted_late":len(safe_later)})
    return {"k":k, "odd_add":shift, "absorb":planted, "cap_X":c, "cells":X*N,
            "all_exits":X*N-times[None], "early":sum(v for t,v in times.items()
                                                    if t is not None and t<=k),
            "late":{str(j):survived(j*k) for j in (1,2,3,4,5,6,8,12)},
            "last_exit":max((t for t in times if t is not None),default=0),
            "lifts":lifts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python with assertions enabled.")
    rows = [scale(k,add,p,c) for k in (10,12,14,16,18)
            for add,p,c in ((1,0,3),(1,0,64),(1,5,3),(-1,0,3),(5,0,3))]
    for r in rows:
        assert r["early"] + r["late"]["1"] == r["all_exits"]
    if args.check:
        assert rows == json.loads(OUT.read_text())
        print("Verified 25 weighted exit histograms, including 40 dyadic lifts.")
    else:
        OUT.write_text(json.dumps(rows,indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
