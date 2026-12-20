"""Exact caps, launch identities and binary ranks for the local Hankel lemma."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def shortcut(n, odd_add):
    return (3 * n + odd_add) // 2 if n % 2 else n // 2


def labels(cap, odd_add):
    # Code 0 for leaving the box, 1 for reaching 1, 2 for any other cycle.
    mark = [-1] * (cap + 1)
    mark[1] = 1
    for x in range(2, cap + 1):
        if mark[x] >= 0:
            continue
        seen = set()
        y = x
        while y <= cap and mark[y] < 0 and y not in seen:
            seen.add(y)
            y = shortcut(y, odd_add)
        result = 0 if y > cap else 2 if y in seen else mark[y]
        for t in seen:
            mark[t] = result
    assert all(mark[t] == (mark[shortcut(t, odd_add)] if shortcut(t, odd_add) <= cap else 0)
               for t in range(1, cap + 1))
    return mark


def bit_rank(stream, n):
    """Rank of overlapping length-n rows over F_2, with independent pivots."""
    bases = {}
    pivots = []
    mask = (1 << n) - 1
    row = 0
    for k, x in enumerate(stream):
        row = (row * 2 + int(x)) & mask
        if k < n - 1:
            continue
        t = row
        while t:
            j = t.bit_length() - 1
            if j in bases:
                t ^= bases[j]
            else:
                bases[j] = t
                pivots.append(k - n + 1)
                break
    return len(bases), pivots


def local_test(x, add, mode, b):
    n = x // 32
    if mode == "multiple_5":
        assert add == 5
        f = [i % 5 == 0 for i in range(b + 1)]
    else:
        codes = labels(b, add)
        f = [u != (0 if mode == "stays" else 2) for u in codes]
    assert all(f[i] == f[shortcut(i, add)] for i in range(1, b + 1)
               if shortcut(i, add) <= b)
    rank, pivots = bit_rank(f[x:2*x+n-1], n)
    witnesses = {}
    for i in range(x+n-1, 2*x):
        if i % 3:
            witnesses.setdefault(str(int(f[i])), i)
    if add == 1 and len(witnesses) == 2:
        assert rank == n
    if add == 1 and mode == "stays" and b == 3*x:
        assert f[5*x//4] and not f[3*x//2 - 1]
    if mode == "multiple_5":
        assert rank == 5
    return {
        "x": x, "n": n, "cap": b, "odd_add": add, "mode": mode,
        "rank_mod_2": rank, "witnesses": witnesses, "pivot_offsets": pivots
    }


IDENTITIES = [
    ((2, 1), (3, 2)),
    ((3, 1), (4, 1)),
    ((4, 1), (6, 2)),
    ((3, 2), (4, 2)),
    ((4, 2), (6, 4)),
]


def identity_checks(x):
    n = x // 32
    sizes = []
    for (p, a), (q, b) in IDENTITIES:
        lo = (x+n-1-a+p-1)//p
        hi = (2*x-1-b)//q
        assert hi - lo + 1 >= 2*n
        for t in range(lo, hi + 1):
            y, z = p*t+a, q*t+b
            assert x+n-1 <= y < z < 2*x
            left, right = {y}, {z}
            for _ in range(3):
                y, z = shortcut(y, 1), shortcut(z, 1)
                if y <= 3*x:
                    left.add(y)
                if z <= 3*x:
                    right.add(z)
                if left & right:
                    break
            assert left & right
        sizes.append(hi - lo + 1)
    return sizes


def exhaustive_tiny(x):
    # All binary labels satisfying just the edges in [1,3x] for tiny x.
    # The general theorem has a larger threshold. Here the aim is to
    # challenge low-dimensional versions of the proof in small examples.
    cap = 3*x
    parent = list(range(cap + 1))

    def root(a):
        while a != parent[a]:
            a = parent[a]
        return a

    for i in range(1, cap + 1):
        j = shortcut(i, 1)
        if j <= cap:
            parent[root(i)] = root(j)
    bits = list({root(i) for i in range(x, 2*x+1)})
    slots = [bits.index(root(i)) for i in range(x, 2*x+1)]
    assert len(bits) <= 16
    count = mixed = deficient = 0
    for z in range(1 << len(bits)):
        word = [(z >> j) & 1 for j in slots]
        count += 1
        if len({word[k] for k in range(1, x) if (k+x) % 3}) == 2:
            mixed += 1
            rank, _ = bit_rank(word, 2)
            deficient += rank < 2
    return {"x": x, "relevant_components": len(bits), "assignments": count,
            "nonconstant_units": mixed, "rank_defects_on_these": deficient}


def suite():
    xs = [512, 1024, 2048, 4096]
    return {
        "method": "finite edge graph, exact cap recursion and GF(2) bit elimination",
        "identity_sample_sizes": {str(x): identity_checks(x) for x in xs},
        "cases": [local_test(x, a, mode, b*x) for x in xs
                  for a, mode, b in [(1, "stays", 3), (1, "stays", 20),
                                     (1, "no_bad_cycle", 3), (-1, "no_bad_cycle", 3),
                                     (5, "multiple_5", 3)]],
        "tiny_two_column": [exhaustive_tiny(x) for x in (8, 12, 16, 24, 32, 40)],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with Python assertions enabled")
    evidence = suite()
    if args.check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "hankel.json"
        if evidence != json.loads(path.read_text(encoding="utf-8")):
            raise SystemExit("Hankel evidence differs")
        print(f'OK: {len(evidence["cases"])} cap/control cases, '
              f'{sum(t["assignments"] for t in evidence["tiny_two_column"])} local labelings')
    else:
        print(json.dumps(evidence, indent=2))


if __name__ == "__main__":
    main()
