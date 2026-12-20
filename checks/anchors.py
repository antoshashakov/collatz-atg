"""Full overlapping-column approximations and all-odd reference starts."""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "evidence" / "anchors.json"


def step(x, d):
    return (3*x+d)//2 if x % 2 else x//2


@cache
def follow(x, d, t):
    odds = 0
    low = high = x
    for _ in range(t):
        odds += x % 2
        x = step(x, d)
        low = min(low, x)
        high = max(high, x)
    return x, odds, low, high


@cache
def failures(d, t, c):
    """Terminal equality with equal odd counts includes every earlier balanced merger."""
    return sum(follow(z, d, t)[:2] != follow(z+c, d, t)[:2]
               for z in range(1 << t))


def label(cap, d, mode):
    # Only traverse paths needed for the test. The plant changes the label at one site.
    solved = {1: 1}
    if mode == "avoids5":
        assert d == 1
        solved[5] = 0

    def bit(x):
        order = set()
        while 0 < x and (x <= cap or mode == "avoids5") and x not in order and x not in solved:
            order.add(x)
            x = step(x, d)
        if x > cap and mode != "avoids5":
            value = int(mode == "cycle")
            assert mode != "avoids5"
        elif x in order:
            value = int(mode in ("stay", "avoids5"))
        else:
            value = solved[x]
        for y in order:
            solved[y] = value
        return value
    return bit


def anchors(k, h, m, d, cap, f):
    X = 1 << k
    assert X >= 512 and 2 <= h <= m <= k//2
    misses = mismatch = fail = covered = 0
    rows = []
    for t in range(h, m+1):
        R = X >> t
        centers = [f(2**h*a-d) for a in range(R, 2*R)]
        assert all(follow(2**h*a-d, d, h)[0] == 3**h*a-d for a in range(R, 2*R))
        for a in range(R, 2*R):
            low, high = follow(2**h*a-d, d, h+k-t)[2:]
            assert low > 5 and high <= cap
        cells = 0
        fail_t = mismatch_t = 0
        for u in range(1 << t):
            b, total = follow(u, d, t)[:2]
            if total != h or follow(u, d, t-1)[1] != h-1:
                continue
            cells += 1
            assert b >= 0 and (d != 1 or b < 2*3**h)
            actual_bad = pairs = 0
            for j, a in enumerate(range(R, 2*R)):
                x = (a << t) + u
                assert follow(x, d, t)[0] == 3**h*a+b
                end, odds, low, high = follow(x, d, k)
                assert low > 5 and high <= cap
                other, other_odds = follow(3**h*a-d, d, k-t)[:2]
                failed = (end, odds-h) != (other, other_odds)
                pairs += failed
                actual_bad += (f(x) != centers[j])
            assert pairs == failures(d, k-t, b+d)
            assert actual_bad <= pairs
            mismatch_t += actual_bad
            fail_t += pairs
        assert cells == comb(t-1,h-1)
        covered += cells*R
        fail += fail_t
        mismatch += mismatch_t
        misses += cells*(R-sum(centers))
        rows.append([t, cells, R, R-sum(centers), mismatch_t, fail_t])
    discarded = X-covered
    assert discarded == (X >> m)*sum(comb(m,j) for j in range(h))
    zeros = sum(1-f(i) for i in range(X, 2*X))
    assert abs(zeros-misses) <= discarded + mismatch <= discarded + fail
    return dict(k=k, h=h, m=m, per_time=rows, actual_zeros=zeros,
                reference_zeros_weighted=misses, uncovered=discarded,
                merge_failures=fail, differing_labels=mismatch)


def block_errors(k, d, cap, mode, f, w):
    X = 1 << k
    N = X//32
    values = [f(x) for x in range(X, 2*X+N-1)]
    actual = upper = ones_error = 0
    for j in range(N):
        ref = j - j%w
        loss = sum(a != b for a,b in zip(values[j:j+X],values[ref:ref+X]))
        # Check every phase, even when the current labels are all ones.
        potential = failures(d, k, j-ref)
        if j != ref:
            for off in [j, ref]:
                potential += sum(hi > cap or (mode == "avoids5" and lo <= 5)
                                 for _,_,lo,hi in
                                 (follow(x+off, d, k) for x in range(X,2*X)))
        assert loss <= potential
        actual += loss
        upper += potential
        ones_error += X-sum(values[j:j+X])
    if d == 1 and mode != "avoids5":
        p = min(Q(1),Q(2*X+N)/(cap-Q(3,2)**k))
        assert upper <= sum(failures(1,k,j%w)+int(j%w != 0)*2*X*p for j in range(N))
    return dict(rank_budget=(N+w-1)//w, squared_error=actual,
                certified_upper=upper, all_ones_squared_error=ones_error)


def record(k,d,mode):
    X = 1 << k
    cap = 8*3**(k+1)
    f = label(cap,d,mode)
    block = block_errors(k,d,cap,mode,f,16)
    refs = [anchors(i, h, i//2, d, cap, f) for h in [2,3] for i in [k,k+1]]
    for j in (0,2):
        bound = (X//32)*sum(o["reference_zeros_weighted"]+o["uncovered"]+
                            o["merge_failures"] for o in refs[j:j+2])
        assert block["all_ones_squared_error"] <= bound
    return dict(k=k,d=d,label=mode,cap=cap,block=block,references=refs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    data = []
    for k in (9, 10, 12):
        for d, mode in [(1,"cycle"),(1,"stay"),(1,"avoids5"),(-1,"cycle"),(5,"cycle")]:
            data.append(record(k,d,mode))
        follow.cache_clear()
    small = []
    for k in (9,10,12):
        cap = 3*(1 << k)
        small.append(dict(k=k,cap=cap,**block_errors(k,1,cap,"stay",label(cap,1,"stay"),16)))
    results = dict(columns=["t","cells","high_inputs","bad_references","different_labels",
                            "failed_balanced_mergers"],
                   large_caps=data,small_stay_caps=small)
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == results
    else:
        OUT.write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
    print("OK: 15 high-cap matrices, 60 stopped comparisons, 3 low-cap corrections")


if __name__ == "__main__":
    main()
