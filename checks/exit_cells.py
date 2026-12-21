"""First-exit values and exact dates, with all Hankel multiplicities."""
import argparse
from collections import Counter, defaultdict
import json
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "evidence" / "exit-cells.json"


def follow(limit, add, ray):
    # Change at most one odd edge per ray term. Every step retains
    # T(x)+1 <= 3(x+1)/2 when add=1. The ray starts at 5.
    edges = {}
    x = 5
    while ray and x <= limit:
        v = (3*x+1)//2
        z = v - (v % 2 == 0)
        assert x < z and z % 2 and 2*z <= 3*x+1
        if v != z:
            edges[x] = z
        x = z
    memo = {}

    def step(n):
        return edges.get(n, (3*n+add)//2) if n & 1 else n//2

    def exit_pair(n):
        seen = {}
        while n <= limit and n not in seen and n not in memo:
            seen[n] = None
            n = step(n)
        y, t = (n, 0) if n > limit else memo.get(n, (0, 0))
        for x in reversed(seen):
            t += bool(y)
            memo[x] = y, t
        return y, t

    return step, exit_pair, len(edges), x if ray else 0


def summarize(pairs, k, width):
    by_endpoint, by_time = defaultdict(Counter), Counter()
    for (y, t), value in pairs.items():
        if t > k:
            by_endpoint[y][t] = value
            by_time[t] += value
    peak_sum = 0
    max_exact = max_endpoint = max_block = max_narrow = (0, 0, 0)
    for y, counts in by_endpoint.items():
        peak = max((w, y, t) for t, w in counts.items())
        peak_sum += peak[0]
        max_exact = max(max_exact, peak)
        max_endpoint = max(max_endpoint, (sum(counts.values()), y, 0))

        def best(gap):
            events = sorted(counts.items())
            left = total = 0
            top = (0, 0, 0)
            for t, weight in events:
                total += weight
                while t - events[left][0] > gap:
                    total -= events[left][1]
                    left += 1
                top = max(top, (total, y, events[left][0]))
            return top
        max_block = max(max_block, best(27*k))
        max_narrow = max(max_narrow, best(width))
    late = sum(by_time.values())
    assert max_exact[0] <= max_narrow[0] <= max_block[0] <= max_endpoint[0] <= late
    assert max_narrow[0] <= (width+1)*max_exact[0]
    assert max_block[0] <= (27*k+1)*max_exact[0]
    assert max(by_time.values(), default=0) <= peak_sum <= late
    return dict(late=late, after_6k=sum(w for t, w in by_time.items() if t > 6*k),
                endpoints=len(by_endpoint), occupied=sum(map(len, by_endpoint.values())),
                max_exact=max_exact, max_endpoint=max_endpoint[:2], peak_sum=peak_sum,
                width=width, narrow=max_narrow, block=max_block,
                largest_time_mass=max(by_time.values(), default=0))


def case(k, add, factor, ray, ref):
    X = 1 << k
    N, L = X//32, factor*X
    step, exit_pair, edits, ray_exit = follow(L, add, ray)
    pairs = Counter()
    for i in range(X+N-1):
        y, t = exit_pair(X+i)
        assert (y == t == 0) or (L < y <= 2*L and 1 <= t <= L)
        pairs[y, t] += min(i+1, N, X+N-1-i)
    assert sum(pairs.values()) == X*N
    if k == 10:
        def direct(n):
            seen = set()
            while n <= L:
                if n in seen:
                    return 0, 0
                seen.add(n)
                n = step(n)
            return n, len(seen)
        assert pairs == Counter(direct(X+i+j) for i in range(X) for j in range(N))
    result = summarize(pairs, k, isqrt(k))
    if not ray:
        test = next(r for r in ref if (r["k"], r["odd_add"], r["absorb"], r["cap_X"])
                    == (k, add, 0, factor))
        assert result["late"] == test["late"]["1"]
        assert result["after_6k"] == test["late"]["6"]
    else:
        assert exit_pair(5)[0] == ray_exit > L
    return dict(k=k, X=X, cells=X*N, odd_add=add, cap_X=factor,
                ray=ray, edits=edits, ray_exit=ray_exit, **result)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions must be enabled")
    reference = json.loads((ROOT / "evidence" / "late.json").read_text())
    rows = [case(k, add, c, ray, reference) for k in (10, 12, 14, 16, 18)
            for add, c, ray in [(1, 3, False), (1, 64, False), (-1, 3, False),
                                (5, 3, False), (1, 3, True)]]
    if args.check:
        assert json.loads(OUT.read_text()) == json.loads(json.dumps(rows))
        print("25 tables, 5 entrywise checks, 20 histogram comparisons and 5 planted rays passed")
    else:
        OUT.write_text(json.dumps(rows, indent=2)+"\n")
        for row in rows[-5:]:
            print(row)


if __name__ == "__main__":
    main()
