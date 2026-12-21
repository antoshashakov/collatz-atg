"""Exit values, compact positive source, exact reaggregation and p-charge checks."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import argparse
import json

from cap_flux import ladder
from hankel import shortcut


@lru_cache(maxsize=None)
def source(v):
    y = 1 << v
    grid = 1 << (4*v)
    bars = []
    for row in ladder(v):
        for up, paths in row["first_below_by_odd"].items():
            time = 1 << row["i"]
            bars.append((y*3**int(up)//time, F(paths, time)))
    out = []
    for x in range(y//2, 2*y):
        w = sum(prob * max(0, F(2, max(2*lo, x))-F(1, min(y, x)))
                for lo, prob in bars)
        m = int(grid*w)
        assert 0 <= grid*w-m < 1
        if m:
            out.append((x, m))
    assert sum(count for _, count in out)*8 > grid
    return tuple(out)


def outcome(cap, add, plant):
    labels = {plant: -1} if plant else {}

    def get(x):
        if x <= 0:
            return x  # 0 stays, -1 is the persistent artificial outcome.
        seen = set()
        y = x
        while y <= cap and y not in seen and y not in labels:
            seen.add(y)
            y = shortcut(y, add)
        z = y if y > cap else labels.get(y, 0)
        for u in seen:
            labels[u] = z
        return z
    return get


def project(src, label):
    result = Counter()
    for x, amount in src:
        result[label(x)] += amount
    return result


def late_atoms(k, cap, add, plant, label):
    x = 1 << k
    n = x//32
    out = Counter()
    for a in range(x, 2*x+n-1):
        y = label(a)
        if not y:
            continue
        z = a
        for _ in range(k):
            z = shortcut(z, add)
            if z > cap or z == plant:
                break
        else:
            assert label(z) == y
            out[y] += min(a-x+1, n, 2*x+n-1-a)
    return out


def p_floor(amount, total, digits=12):
    # Exact floor of 10^digits times (amount/total)^(19/20).
    lo, hi = 0, 10**digits+1
    target = amount**19*10**(20*digits)
    den = total**19
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**20*den <= target:
            lo = mid
        else:
            hi = mid
    assert lo**20*den <= target < (lo+1)**20*den
    return lo


def run(case):
    k, add, plant = case["k"], case["odd_add"], case["absorb"]
    x, n = 1 << k, 1 << (k-5)
    cap = x*case["cap_X"]
    old, new = outcome(cap, add, plant), outcome(2*cap, add, plant)
    late = late_atoms(k, cap, add, plant, old)
    assert sum(late.values()) == case["late"]["1"]
    v, w = 9*k//10, 9*(k+1)//10
    src, dst = source(v), source(w)
    a, b = project(src, old), project(dst, new)
    transported = project(a.items(), new)
    assert all(new(old(z)) == new(z) for z, amount in src)
    assert transported == project(src, new)
    total, future = sum(a.values()), sum(b.values())
    tv = sum(abs(transported[y]*future-b[y]*total)
             for y in set(transported) | set(b))
    assert tv % 2 == 0
    groups = defaultdict(list)
    for y, m in a.items():
        if y:
            groups[new(y)].append(m)
    lost = groups.pop(0, [])
    merged = [m for vals in groups.values() for m in sorted(vals)[:-1]]
    charged = lost+merged
    raw = [m for y, m in a.items() if y]
    post = [m for y, m in transported.items() if y]
    assert sum(raw) == sum(post)+sum(lost)
    assert len(raw) == len(post)+len(charged)
    # The p-cost per charged atom is at least 1/16 since 2^p < 31/16.
    assert 2**19*16**20 < 31**20
    p = lambda vals: sum(p_floor(m, total) for m in vals)
    before, after, charge = p(raw), p(post), p(charged)
    if charge:
        assert 16*(before-after-len(post)) >= charge+len(charged)
    else:
        assert sorted(raw) == sorted(post)
    return dict(k=k, add=add, plant=plant, cap=cap, cells=x*n,
                late_cells=sum(late.values()), late_atoms=len(late),
                largest_late=max(late.values(), default=0),
                late_at_most_one_over_x=sum(m for m in late.values() if m <= n),
                source_denominator=total, source_exits=sum(raw),
                source_atoms=len(raw), largest_source=max(raw, default=0),
                absorbed_atoms=len(lost), merged_atoms=len(merged),
                absorbed_mass=sum(lost), merged_mass=sum(merged),
                p_cost_before=before, p_cost_propagated=after, p_charge=charge,
                tv_numerator=tv//2, tv_denominator=total*future)


def report():
    root = Path(__file__).resolve().parents[2]
    inputs = json.loads((root / "evidence" / "late.json").read_text(encoding="utf-8"))
    data = [run(case) for case in inputs if case["k"] in (10, 12, 14)]
    assert len(data) == 15
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "exit_atoms.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("exit atom checks passed")
    else:
        print(json.dumps(report(), indent=2))
