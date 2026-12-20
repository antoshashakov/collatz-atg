"""Compress intersecting real prefixes before computing the finite terminal system."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from clock_graph import ONE, EXIT, PLANT, code, inverse_min, outcomes, verify_clock
from hankel import bit_rank, shortcut


def baseline(x, steps, edges, inv):
    z = x
    for i in range(1, steps+1):
        z = edges[z]
        if z < 0 or z < x:
            return z, i, 0, z
    for i in range(1, steps+1):
        y = inv[i][z]
        if 0 < y < x:
            return y, steps, i, z
    return z, steps, 0, z


def split_chunks(rows, edges):
    # Every active chunk uses genuine edges. Their union is a partial map.
    # Accumulate distances to its sinks and mark any genuine periodic part.
    core = {}
    for x, steps in rows.items():
        z = x
        for _ in range(steps):
            core[z] = edges[z]
            z = edges[z]
    stop = {}
    loops = []
    for start in core:
        path = {}
        x = start
        while x in core and x not in stop and x not in path:
            path[x] = len(path)
            x = core[x]
        if x in path:
            ring = list(path)[path[x]:]
            loops.append(ring)
            for y in ring:
                stop[y] = (min(ring), 0)
        elif x not in core:
            stop[x] = (x, 0)
        for y in reversed(path):
            if y not in stop:
                stop[y] = (stop[core[y]][0], stop[core[y]][1]+1)
    return stop, loops


def project(X, add=1, plant=0, slack=0, show=False):
    cap = 3*X
    vertices = [v for v in range(2, cap+1) if v != plant]
    edges = {x: code(shortcut(x, add), cap, plant) for x in vertices}
    raw, original = outcomes(vertices, edges)
    inv = inverse_min(vertices, edges, cap, cap.bit_length()-1)
    zero = {v: 0 for v in vertices}
    anchor = {ONE: ONE, EXIT: EXIT, PLANT: PLANT}
    rows = {}
    elapsed = {t: 0 for t in anchor}
    for x in vertices:
        steps = max(1, x.bit_length()-1-slack)
        y, p, q, z = baseline(x, steps, edges, inv)
        verify_clock(x, y, p, q, z, edges, zero, raw)
        if y < x:
            anchor[x] = anchor[y]
            elapsed[x] = elapsed[y]+p-q
        else:
            rows[x] = steps
            anchor[x] = x
            elapsed[x] = 0
    stop, loops = split_chunks(rows, edges)
    roots = {min(ring) for ring in loops}
    def root(a):
        return stop[a][0] if a > 0 else a
    def read(x):
        return root(anchor[x])
    state = {root(x) for x in rows}
    qmap = {}
    for c in sorted(state):
        if c in roots:
            qmap[c] = c
        else:
            assert c not in rows
            qmap[c] = read(c)
            if raw[c][0] and qmap[c] > 0:
                assert raw[c][1] > raw[qmap[c]][1]
    reduced, cycles = outcomes(sorted(state), qmap)
    assert bool(original) == bool(cycles)
    for x in vertices:
        assert reduced[read(x)][0] == raw[x][0]
    forced = 0
    if add == 1 and not plant:
        for x in rows:
            if x % 3 == 2:
                y = (2*x-1)//3
                assert y in rows and root(x) == root(y)
                forced += 1
        assert len(rows)-forced >= len(state)
    width = X//32
    view = [reduced[read(x)][0] for x in range(X, 2*X+width-1)]
    cycle = bit_rank([t in (ONE, EXIT) for t in view], width)[0]
    stay = None if plant else bit_rank([t != EXIT for t in view], width)[0]
    result = {"x": X, "cap": cap, "add": add, "plant": plant, "slack": slack,
              "base_rows": len(rows), "joined_rows": len(state),
              "compulsory_odd_predecessors": forced if add == 1 and not plant else None,
              "largest_cluster": max(Counter(root(x) for x in rows).values(), default=0),
              "det_I_minus_Q": int(not cycles), "raw_periods": sorted(map(len, original)),
              "raw_loops_inside_chunks": sorted(map(len, loops)),
              "compressed_periods": sorted(map(len, cycles)),
              "cycle_or_plant_rank": cycle, "stay_rank": stay}
    if show:
        result["clock_rows"] = [[x, rows[x], root(x)] for x in rows]
        result["Q_and_terminal"] = sorted([c, y] for c, y in qmap.items())
    return result


def start_with_even_at(depth, evens):
    # Determine low input bits by imposing the desired shortcut parity.
    start = z = odd = 0
    for i in range(depth):
        if (z % 2 == 0) != (i in evens):
            start += 1 << i
            z += 3**odd
        odd += z % 2
        z = shortcut(z, 1)
    return start


def min_preimage(z, depth):
    front = [z]
    lo = z
    for _ in range(depth):
        front = [2*x for x in front]+[(2*x-1)//3 for x in front if x % 3 == 2]
        lo = min(lo, min(front))
    return lo


def two_evens():
    tested = 0
    for r in range(7, 17):
        for i, j in combinations(range(2, r), 2):
            if j == i+1 or j < 5:
                continue
            low = start_with_even_at(r, (i, j))
            x = next((a << r)+low for a in range(4, 8) if ((a << r)+low) % 3 == 2)
            y = (2*x-1)//3
            assert shortcut(y, 1) == x
            for v in [x, y]:
                z = v
                p = v.bit_length()-3
                for t in range(p):
                    if v == x:
                        assert (z % 2 == 0) == (t in (i, j))
                    z = shortcut(z, 1)
                    assert z > v
                assert min_preimage(z, p) == v
            tested += 1
    return tested


def suite():
    return {"two_even_pairs": two_evens(), "cases": [
        project(512, show=True), project(4096), project(4096, slack=2),
        project(16384), project(1024, -1), project(1024, 5),
        project(1024, plant=3), project(1024, plant=5)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python with assertions enabled")
    out = suite()
    if args.check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "first_return.json"
        assert out == json.loads(path.read_text(encoding="utf-8"))
        print(f"OK: {len(out['cases'])} complete cap graphs, "
              f"{out['two_even_pairs']} pairs of active starts")
    else:
        print(json.dumps(out, indent=2))
