"""Fixed-clock guards, first visits, and the one-step error on a whole clock window."""
from collections import Counter
import argparse
import json
from math import isqrt
from pathlib import Path

from hankel import shortcut


def central_clock(k):
    j = 0
    while 4**(j+1) <= 4**k * 3**(j+1):
        j += 1
    assert 4**j <= 4**k * 3**j and 4**(j+1) > 4**k * 3**(j+1)
    return j


def step(a, add, plant):
    return a if a == plant else shortcut(a, add)


def no_return(y, span, add, plant):
    a = y
    for _ in range(span):
        a = step(a, add, plant)
        if a == y:
            return False
    return True


def snapshot(k, add, plant):
    x, n, j = 1 << k, 1 << (k-5), central_clock(k)
    guards = (1, 4, 16, 64)
    all_counts = Counter()
    first = {b: Counter() for b in guards}
    raw = {b: Counter() for b in guards}
    clock_paths = Counter()
    multiplicity = 0
    for a in range(x, 2*x+n-1):
        mass = min(a-x+1, n, 2*x+n-1-a)
        multiplicity += mass
        seen, s = set(), 0
        y = low = a
        for _ in range(j):
            seen.add(y)
            s += y % 2
            y = step(y, add, plant)
            low = min(low, y)
        all_counts[y] += mass
        # Exact numerator and product guard check along unmodified high paths.
        if low >= 64:
            assert 3**s*a*(3*low+min(add, 0))**j <= (1 << j)*y*(3*low)**j
            assert (1 << j)*y*(3*low)**j <= 3**s*a*(3*low+max(add, 0))**j
            clock_paths[y, s] += 1
        for b in guards:
            if low >= b:
                raw[b][y] += mass
                if y not in seen:
                    first[b][y] += mass
    assert multiplicity == sum(all_counts.values()) == x*n
    nonperiodic = {y for y in all_counts if no_return(y, isqrt(k), add, plant)}

    def top(values, allowed):
        size, y = max(((count, -a) for a, count in values.items() if a in allowed),
                      default=(0, 0))
        return [-y, size]

    rows = []
    for b in guards:
        for (y, s), count in clock_paths.items():
            num = (1 << j)*y*(3*b)**j
            den = 3**s*(3*b+max(0, add))**j
            lo = (num+den-1)//den
            hi = num//(3**s*(3*b+min(0, add))**j)
            assert count <= hi-lo+1
        assert all(first[b][a] <= mass for a, mass in raw[b].items())
        rows.append(dict(guard=b, raw_mass=sum(raw[b].values()),
                         first_mass=sum(first[b].values()),
                         largest_first=top(first[b], all_counts),
                         largest_nonreturn=top(raw[b], nonperiodic),
                         largest_nonreturn_5_to_16=top(raw[b], nonperiodic & set(range(5, 17)))))
    return dict(k=k, add=add, plant=plant, clock=j, denominator=x*n, guards=rows)


def vector_window(k, add, plant, target):
    # Exact integer counts. D_t uses [Y,5Y), 4Y sites. The even and odd
    # preimages each have 2Y sites. The full outgoing odd interval has 6Y.
    y = 1 << k
    q, m, b = (k-2)//2, isqrt(k), 8
    assert (y >> q) >= b > plant
    end = 2*k
    assert no_return(target, m, add, plant)

    def table(starts, steps):
        hits = [0]*(steps+1)
        terminal = Counter()
        for z in starts:
            a = z
            for t in range(steps+1):
                if a < b:
                    assert t > q
                    break
                if t == q:
                    terminal[a] += 1
                hits[t] += (a == target)
                a = step(a, add, plant)
        return hits, terminal

    original, _ = table(range(y, 5*y), end)
    even, _ = table(range(y//2, 5*y//2), end-1)
    c = (3+add)//2
    odd, marked = table(range(3*y//2+c, 15*y//2+c, 3), end-1)
    full, reference = table(range(3*y//2, 15*y//2), end-1)
    assert sum(marked.values()) == 2*y and sum(reference.values()) == 6*y
    # Multiplying e_t by 12Y gives 3*odd[t-1]-full[t-1].
    diffs = [0]
    for t in range(1, end+1):
        assert original[t] == even[t-1]+odd[t-1]
        err = 3*original[t]-3*even[t-1]-full[t-1]
        assert err == 3*odd[t-1]-full[t-1]
        diffs.append(abs(err))
    coupling = sum(abs(3*marked[a]-reference[a]) for a in marked.keys() | reference.keys())
    maximum = max(sum(diffs[t:t+m+1]) for t in range(q+1, end-m+1))
    assert maximum <= coupling
    return dict(k=k, add=add, plant=plant, target=target, guard=b, q=q,
                length=m+1, last=end, common_denominator=12*y,
                maximal_window_error=maximum, common_coupling_charge=coupling)


def report():
    cases = [(1, 0), (-1, 0), (5, 0), (1, 5)]
    samples = [snapshot(k, add, plant) for k in (10, 12, 14) for add, plant in cases]
    windows = [vector_window(10, add, plant, a) for add, plant in cases
               for a in (13, 17, 25, 31, 41)
               if no_return(a, isqrt(10), add, plant)]
    return dict(snapshots=samples, clock_windows=windows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "guarded_snapshot.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("guarded snapshot checks passed")
    else:
        print(json.dumps(report(), indent=2))
