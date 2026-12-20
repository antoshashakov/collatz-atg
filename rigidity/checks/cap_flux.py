"""Exact delayed cut comparisons and first descending ladder counts."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path

from cut_flow import edges
from hankel import labels, shortcut
from overlap import planted


def ladder(max_clock):
    # Counts indexed by the number of upward choices. A path that first
    # passes below the origin at i contributes its entire remaining cylinder.
    active = {0: 1}
    rows = []
    absorbed = Fraction(0)
    for i in range(1, max_clock+1):
        survivors = Counter()
        hit = Counter()
        for j, mult in active.items():
            for a in (j, j+1):
                if 3**a < 2**i:
                    assert 2*3**a >= 2**i
                    hit[a] += mult
                else:
                    survivors[a] += mult
        absorbed += Fraction(sum(hit.values()), 2**i)
        assert absorbed + Fraction(sum(survivors.values()), 2**i) == 1
        # (1+sqrt(3))/(2*sqrt(2)) < 97/100
        assert 100**i * sum(survivors.values()) <= 97**i * 2**i
        rows.append(dict(i=i, first_below_by_odd={str(j): n for j, n in hit.items()},
                         survivors=sum(survivors.values())))
        active = survivors
    assert rows[0]["first_below_by_odd"] == {"0": 1}
    return rows


def iterate(x, add, clock):
    for _ in range(clock):
        x = shortcut(x, add)
    return x


def project_delayed(x, k, add, cap):
    d, d1, max_t = k//4, (k+1)//4, k//2
    for z in range(2*x, 4*x+x//16-1):
        v, first, unsafe, delayed = z, None, False, None
        for i in range(d1+max_t+1):
            if d <= i and cap is not None:
                unsafe |= v > cap
            if first is None and i <= max_t and v < 2*x:
                first = v
                assert x <= first < 2*x
            if i == d1:
                delayed = v
            v = shortcut(v, add)
        yield first, unsafe, delayed


def sample(k, add, mode, code_low, code_high):
    x, n = 1 << k, 1 << (k-5)
    hole = int(mode[5:]) if mode.startswith("avoid") else None
    cap = None if hole else 3*x
    projected = list(project_delayed(x, k, add, cap))
    starts = [iterate(i, add, k//4) for i in range(x, 2*x+n-1)]
    if hole:
        lookup, _ = planted(max(max(starts), max(u[2] for u in projected)), hole)

        def bit(v, upper=False):
            return lookup[v]
    else:
        false_code = 0 if mode == "stay" else 2

        def bit(v, upper=False):
            c = code_high if upper else code_low
            return int((c[v] if v < len(c) else 0) != false_code)

    low = [bit(v) for v in starts]
    upper = [bit(v, True) for _, _, v in projected]
    routed = []
    exceptional = timeouts = forced = changes = mismatch = 0
    low_changes = sum(a != bit(v, True) for a, v in zip(low[:x], starts))
    for value, (to, bad, v) in zip(upper, projected):
        changed = bit(v) != value
        timeouts += to is None
        forced += bad
        changes += changed
        exceptional += to is None or bad or changed
        routed.append(None if to is None else low[to-x])
        if to is not None:
            mismatch += low[to-x] != value
            if not bad and not changed:
                assert low[to-x] == value
    lower_count = sum(edges(x, low)[0].values())
    upper_count = sum(edges(2*x, upper)[0].values())
    route, dropped = edges(2*x, routed)
    projected_count = sum(route.values())
    assert dropped <= 4*n*timeouts
    assert abs(upper_count-projected_count) <= 4*n*exceptional
    assert mismatch <= exceptional
    a = isqrt(k-1)+1
    extra = max(0, a*projected_count - (a-1)*4*lower_count)
    assert a*upper_count <= (a-1)*4*lower_count + extra + a*4*n*exceptional
    d_low = sum(low[i] != low[i-1] for i in range(1, x))
    # If the low-end dyadic doubling fails, the edge count bound needs
    # the number of actual exceptional endpoints, charged twice.
    doubling_errors = sum(low[v-x] != low[2*v-x]
                          for v in range(x, x+n//4+1))
    assert n*d_low <= 64*lower_count + 2*n*doubling_errors
    return dict(k=k, add=add, mode=mode, lower_cap=cap, lower_starts=x,
                upper_starts=len(projected), normalizer=4*n*x,
                lower_error_times_four=4*lower_count, upper_error=upper_count,
                projected_error=projected_count, high_timeouts=timeouts,
                late_outside=forced, high_cap_changes=changes,
                exceptional_union=exceptional, actual_projection_mismatch=mismatch,
                lower_cap_changes=low_changes, lower_adjacent_changes=d_low,
                lower_doubling_errors=doubling_errors, contraction_denominator=a,
                excess_times_denominator=extra)


def report():
    rows = []
    for k in (11, 12, 13):
        cap = 3 << k
        for add in (1, -1, 5):
            lower, higher = labels(cap, add), labels(2*cap, add)
            modes = ("stay", "cycle", "avoid3", "avoid5") if add == 1 else ("cycle",)
            for mode in modes:
                rows.append(sample(k, add, mode, lower, higher))
    return dict(first_descents=ladder(24), comparisons=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "cap_flux.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("delayed cut and ladder checks passed")
    else:
        print(json.dumps(report(), indent=2))
