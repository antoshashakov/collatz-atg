"""Exact first-return compression with cap-aware, unequal shortcut clocks."""

import argparse
from collections import Counter
from array import array
import json
from pathlib import Path

from hankel import bit_rank, shortcut

ONE, EXIT, PLANT = -1, -2, -3


def code(x, cap, plant):
    if x == 1:
        return ONE
    if x == plant:
        return PLANT
    if x > cap:
        return EXIT
    return x


def outcomes(vertices, edges):
    """Return terminal, distance to it and period (zero if finite)."""
    out = {a: (a, 0, 0) for a in (ONE, EXIT, PLANT)}
    cycles = []
    for start in vertices:
        path = {}
        x = start
        while x not in path and x not in out:
            path[x] = len(path)
            x = edges[x]
        if x in path:
            period = len(path)-path[x]
            cycle = list(path)[path[x]:]
            cycles.append(cycle)
            for y in cycle:
                out[y] = (0, -1, period)
        for y in reversed(path):
            if y in out:
                continue
            terminal, age, period = out[edges[y]]
            out[y] = (terminal, age+1 if terminal else -1, period)
    return out, cycles


def inverse_min(verts, edges, cap, depth):
    """Least source at each exact clock, disallowing internal terminals."""
    prior = array("I", [0])*(cap+1)
    for v in verts:
        prior[v] = v
    table = [prior]
    for _ in range(depth):
        row = array("I", [0])*(cap+1)
        for v in verts:
            z = edges[v]
            y = prior[v]
            if z > 0 and y and (not row[z] or y < row[z]):
                row[z] = y
        table.append(row)
        prior = row
    return table


def potential(vertices, edges, base, rate):
    # Minimize the source cost plus elapsed time on real and saved arcs.
    # Original short relays have nonnegative elapsed times, including zero.
    cost = {x: rate*(x.bit_length()-1) for x in vertices}
    limit = max(cost.values())
    buckets = [[] for _ in range(limit+1)]
    for x, h in cost.items():
        buckets[h].append(x)
    for d, bucket in enumerate(buckets):
        for x in bucket:
            if cost[x] != d:
                continue
            kind, y, p, q, _ = base[x]
            assert p >= q
            for v, delay in ((edges[x], 1), (y, p-q)):
                if v > 0 and cost[v] > d+delay:
                    cost[v] = d+delay
                    buckets[d+delay].append(v)
    assert all(edges[x] < 0 or cost[edges[x]] <= cost[x]+1 for x in vertices)
    return cost


def choose(x, edges, inv, cost, extra):
    p = x.bit_length()-1+extra
    z = x
    for i in range(1, p+1):
        z = edges[z]
        if z < 0:
            return "terminal", z, i, 0, z
        if z < x:
            return "fall", z, i, 0, z
    for q in range(1, min(len(inv), p+cost[x]+1)):
        y = inv[q][z]
        if not (0 < y < x):
            continue
        a = cost[x]+p
        b = cost[y]+q
        if b < a or (b == a and q <= p):
            return "short" if q < p else "tie" if q == p else "long", y, p, q, z
    return "row", z, p, 0, z


def follow(x, count, edges):
    for _ in range(count):
        assert x > 0
        x = edges[x]
    return x


def verify_clock(x, y, p, q, z, edges, cost, raw):
    assert follow(x, p, edges) == z == follow(y, q, edges)
    assert raw[x][0] == raw[y][0]
    if y < 0:
        return
    if raw[x][0]:
        assert raw[x][1] - raw[y][1] == p-q
    a = cost[x]+p
    b = cost[y]+q
    assert a > b or (a == b and (p > q or (p == q and y < x)))


def project(xsize, add, plant=0, rate=16, extra=0, mult=3, include_rows=False):
    cap = mult*xsize
    vertices = [v for v in range(2, cap+1) if v != plant]
    edge = {x: code(shortcut(x, add), cap, plant) for x in vertices}
    raw, original_cycles = outcomes(vertices, edge)
    width = xsize//32
    depth = (1+rate)*(cap.bit_length()-1)+extra
    inv = inverse_min(vertices, edge, cap, depth)
    zero = {v: 0 for v in vertices}
    base = {x: choose(x, edge, inv, zero, extra) for x in vertices}
    cost = potential(vertices, edge, base, rate)
    active, endpoint, elapsed = {}, {ONE: ONE, EXIT: EXIT, PLANT: PLANT}, {}
    counts, long_case = Counter(), None
    early = {k: 0 for k in endpoint}
    for x in vertices:
        c = base[x]
        if c[0] == "row":
            c = choose(x, edge, inv, cost, extra)
        kind, y, p, q, z = c
        verify_clock(x, y, p, q, z, edge, cost, raw)
        counts[kind] += 1
        if kind == "row":
            active[x] = (y, p-q)
            endpoint[x] = x
            early[x] = 0
        else:
            assert y < x
            endpoint[x] = endpoint[y]
            early[x] = early[y]+p-q
            if kind == "long" and long_case is None:
                long_case = [x, y, p, q, z, cost[x], cost[y]]
    qmap = {}
    for x, (y, span) in active.items():
        qmap[x] = endpoint[y]
        elapsed[x] = span+early[y]
    reduced, cycles = outcomes(list(active), qmap)
    periods = []
    for cycle in cycles:
        actual = raw[cycle[0]][2]
        lap = sum(elapsed[x] for x in cycle)
        assert lap > 0 and actual and lap % actual == 0
        periods.append([len(cycle), lap, actual])
    assert bool(cycles) == bool(original_cycles)
    count = len(active)
    assert count == sum(c[0] == "row" for c in base.values()) - counts["long"]
    for x in vertices:
        assert reduced[endpoint[x]][0] == raw[x][0]
    # Exact binary ranks on both bits, with a separate planted terminal if used.
    obs = range(xsize, 2*xsize+width-1)
    outcomes_seen = [reduced[endpoint[x]][0] for x in obs]
    cycle_rank = bit_rank([u in (ONE, EXIT) for u in outcomes_seen], width)[0]
    stay_rank = bit_rank([u != EXIT for u in outcomes_seen], width)[0] if not plant else None
    stats = {"x": xsize, "cap": cap, "add": add, "plant": plant, "rate": rate,
             "extra_horizon": extra, "actions": dict(counts),
             "active_count_before_price": count+counts["long"], "active_count": count,
             "first_long_x_y_p_q_z_hx_hy": long_case,
             "det_I_minus_Q": int(not cycles), "raw_cycle_lengths": sorted(map(len, original_cycles)),
             "compressed_laps_rows_clock_period": periods,
             "max_finite_reduced_time": max(v[1] for v in reduced.values()),
             "cycle_or_plant_rank_mod2": cycle_rank, "stays_rank_mod2": stay_rank}
    if include_rows:
        stats["signed_arcs_x_target_clock"] = [[x, qmap[x], elapsed[x]] for x in active]
    return stats


def one_step_helpers(bound):
    counter = 0
    for x in range(3, bound+1, 4):
        a = ((x+1) & -(x+1)).bit_length()-1
        u = (x+1) >> a
        if (3**a*u-1) % 4:
            continue
        def path(v, n):
            values = [v]
            for _ in range(n):
                values.append(shortcut(values[-1], 1))
            return values
        left = path(x, a+2)
        right = path((x-1)//2, a+1)
        assert left[-1] == right[-1] and max(right) <= max(left)
        counter += 1
    return {"bound": bound, "count": counter}


def suite():
    assert shortcut(3, 1) == 5
    assert shortcut(5, 1) == shortcut(shortcut(3, 1), 1)
    return {
        "unsafe_relay": {"x": 5, "y": 3, "p": 1, "q": 2, "z": 8,
                          "relay_then_real_step_clock": 0},
        "special_helpers": one_step_helpers(65536),
        "cases": [project(512, 1, include_rows=True), project(2048, 1),
                  project(4096, 1), project(4096, 1, extra=12),
                  project(1024, -1), project(1024, 5),
                  project(1024, 1, 3), project(1024, 1, 5)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    out = suite()
    if args.check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "clock_graph.json"
        assert out == json.loads(path.read_text(encoding="utf-8"))
        print(f"OK: {len(out['cases'])} complete cap graphs, "
              f"{out['special_helpers']['count']} clock-saving helpers")
    else:
        print(json.dumps(out, indent=2))
