"""Exact controls for intersections of aligned recurrence kernels."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from hankel import labels, shortcut


def planted(cap, m):
    cache = {1: 1, 2: 1, m: 0}
    top = m
    for x in range(1, cap+1):
        cur = x
        seen = set()
        while cur not in cache:
            assert cur not in seen
            seen.add(cur)
            cur = shortcut(cur, 1)
            top = max(top, cur)
        for y in seen:
            cache[y] = cache[cur]
    assert [x for x in range(1, cap+1)
            if cache[x] != cache[shortcut(x, 1)]] == [m]
    return [0] + [cache[i] for i in range(1, cap+1)], top


def rank(rows, piv=None):
    if piv is None:
        piv = {}
    for u in rows:
        while u:
            j = u.bit_length()
            if j in piv:
                u ^= piv[j]
            else:
                piv[j] = u
                break
    return len(piv)


def profile(d, kind, f, top=None):
    x = 64*d
    mask = 2**d - 1
    code = sum(int(f[x+i]) << i for i in range(d))
    phases = [[] for _ in range(d)]
    for i in range(x):
        phases[i % d].append(code)
        code = (code >> 1) | (int(f[x+i+d]) << (d-1))
    if kind == "avoid3":
        for h, rows in enumerate(phases):
            assert sorted(rows) == [mask ^ (1 << ((-h) % d))] + [mask]*63
        if d <= 8:
            for t in range(1, d+1):
                for hs in combinations(range(d), t):
                    assert rank(row for h in hs for row in phases[h]) == min(d, 1+t)
    stack = {}
    path = [rank(rows, stack) for rows in phases]
    ranks = [rank(rows) for rows in phases]
    if kind == "avoid3":
        assert path == [min(d, i+2) for i in range(d)]
    if kind in ("avoid3", "avoid5", "minus1_cycle", "escape_3X"):
        assert path[-1] == d
    elif kind == "plus5_multiple":
        assert path[-1] == 5
    elif kind == "plus1_cycle":
        assert path[-1] == 1
    witnesses = {}
    for i in range(x+2*d-1, 2*x):
        if i % 3:
            witnesses.setdefault(str(int(f[i])), i)
    return {"d": d, "kind": kind, "unit_witness": witnesses,
            "phase_rank_distribution": {str(k): v for k, v in sorted(Counter(ranks).items())},
            "full_rank_after_first_phases": path.index(d)+1 if d in path else None,
            "rank_stacked": path[-1], "largest_planted_state_visited": top}


def test(d):
    x = 64*d
    cap = 3*x
    plus = labels(cap, 1)
    neg = labels(cap, -1)
    a3, top3 = planted(cap, 3)
    a5, top5 = planted(cap, 5)
    div = [i % 5 == 0 for i in range(cap+1)]
    assert all(div[x] == div[shortcut(x, 5)] for x in range(1, cap+1)
               if shortcut(x, 5) <= cap)
    return [profile(d, "avoid3", a3, top3), profile(d, "avoid5", a5, top5),
            profile(d, "escape_3X", [c != 0 for c in plus]),
            profile(d, "plus1_cycle", [c != 2 for c in plus]),
            profile(d, "minus1_cycle", [c != 2 for c in neg]),
            profile(d, "plus5_multiple", div)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    out = [row for d in (8, 32, 128, 256) for row in test(d)]
    if args.check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "overlap.json"
        assert out == json.loads(path.read_text(encoding="utf-8"))
        print(f"OK: {len(out)} phase controls and 255 nonempty subsets at d=8")
    else:
        print(json.dumps(out, indent=2))
