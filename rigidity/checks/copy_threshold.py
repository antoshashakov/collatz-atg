"""Integer replay for the width-16 threshold, including missed-merger counts."""

import argparse
import json
from pathlib import Path

from hankel import labels, shortcut
from overlap import planted

WIDTH = 16


def prefix(x, steps, add, cap, plant):
    ones = 0
    hit = False
    for _ in range(steps):
        hit |= x == plant
        ones += x & 1
        x = shortcut(x, add)
        hit |= cap is not None and x > cap
    return x, ones, hit


def test_row(k, add, mode, factor):
    x = 1 << k
    n = x // 32
    cap = factor * x if factor is not None else None
    plant = int(mode[5:]) if mode.startswith("avoid") else None
    high = 2*x+n-2
    if plant:
        f, _ = planted(3*x, plant)
    else:
        codes = labels(cap, add)
        f = [int(z != (0 if mode == "stay" else 2)) for z in codes]
    d = sum(f[v] != f[v+1] for v in range(x, 2*x-1))
    d_wide = sum(f[v] != f[v+1] for v in range(x, high))
    # The first rotation preserves each cell [i/(3X),(i+1)/(3X)) as
    # far as both floor addresses are concerned.
    rot = sum(f[i//3] != f[i//(2 if i < 4*x else 4)]
              for i in range(3*x, 6*x))
    assert rot <= 3*64*(d+1)
    data = {v: prefix(v, k, add, cap, plant) for v in range(x, high+1)}
    eta2 = missed = inside = diff_inside = diff_hit = hit = full = 0
    for a in range(WIDTH):
        for v in range(x, high-a+1):
            hi = min((v-x)//WIDTH, n//WIDTH - 1)
            lo = max(0, (v-2*x)//WIDTH + 1)
            mult = max(0, hi-lo+1)
            full += mult
            u, count_u, hit_u = data[v]
            w, count_w, hit_w = data[v+a]
            bad = hit_u or hit_w
            miss = (u, count_u) != (w, count_w)
            different = f[v] != f[v+a]
            if not bad and not miss:
                assert not different
            eta2 += mult * different
            missed += mult * miss
            inside += mult * (miss and not bad)
            hit += mult * bad
            diff_inside += mult * (different and not bad)
            diff_hit += mult * (different and bad)
    assert full == n*x and eta2 == diff_inside + diff_hit
    assert d*n <= 64*eta2 and WIDTH*eta2 <= 120*n*d_wide
    if x <= 4096:
        assert eta2 == sum(f[v+j] != f[v+j-j%WIDTH] for v in range(x, 2*x)
                           for j in range(n))
    return dict(k=k, x=x, n=n, rank_budget=n//WIDTH, mode=mode, add=add, cap=cap,
                eta_squared=eta2, adjacent=d, adjacent_wide=d_wide,
                rotation_unequal_cells_of_3x=rot, missed_mergers=missed,
                cap_or_plant_prefix=hit, unequal_after_cap_or_plant=diff_hit,
                missed_internal=inside, unequal_internal=diff_inside,
                passes_precision_error=64*eta2**3 <= n**2)


def report():
    cases = [(1, "stay", 3), (1, "stay", 64), (1, "cycle", 3),
             (1, "avoid3", None), (1, "avoid5", None),
             (-1, "cycle", 64), (5, "cycle", 64)]
    return [test_row(k, *case) for k in [11, 12, 13] for case in cases]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "copy_threshold.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("width-16 error and missed-merger replay passed")
    else:
        print(json.dumps(report(), indent=2))
