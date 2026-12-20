"""Integer cut-flow tests. Every reported count is deterministic."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from hankel import shortcut


def project(x, add, steps):
    out = []
    peaks = 0
    for z in range(x, 2*x+x//32-1):
        for _ in range(steps):
            if z < x:
                break
            z = shortcut(z, add)
            peaks = max(peaks, z)
        assert z >= x//2
        out.append(z if z < x else None)
    return out, peaks


def terminal_classes(x, add, holes):
    # Full shortcut traversal in this finite experiment. Each hole
    # suppresses just its own outgoing edge. Retain cycles separately.
    done = {p: p for p in holes}
    top = 0
    roots = {}
    for start in range(x//2, x+x//64-1):
        v, path = start, set()
        while v not in done and v not in path:
            assert v < 1 << 48 and len(path) < 10000
            path.add(v)
            top = max(top, v)
            v = shortcut(v, add)
        if v in done:
            r = done[v]
        else:
            w = shortcut(v, add)
            r = v
            while w != v:
                r = min(r, w)
                w = shortcut(w, add)
        for t in path:
            done[t] = r
        roots[start] = r
    return roots, top


def prefix_classes(x, add, t, max_states=15):
    # The first t edges from each lower start identify real vertices.
    # Add one layer at a time until the tiny exact cut enumerator fits.
    starts = list(range(x//2, x+x//64-1))
    current = starts[:]
    parent = {}
    peak = 0

    def find(n):
        if n not in parent:
            parent[n] = n
        while parent[n] != n:
            parent[n] = parent[parent[n]]
            n = parent[n]
        return n

    for i in range(1, 1001):
        for j, v in enumerate(current):
            w = shortcut(v, add)
            peak = max(peak, w)
            av, aw = find(v), find(w)
            parent[max(av, aw)] = min(av, aw)
            current[j] = w
        if i >= t:
            roots = {y: find(y) for y in starts}
            if len(set(roots.values())) <= max_states:
                return roots, peak, i
    raise ArithmeticError("no small quotient")


def edges(x, values):
    n = x//32
    graph = Counter()
    dropped = kept = 0
    assert len(values) == x+n-1
    for index, a in enumerate(values[:x+n-16]):
        mult = min(index//16, n//16-1) - max(0, (index-x)//16+1) + 1
        assert mult > 0
        for b in values[index:index+16]:
            if a is None or b is None:
                dropped += mult
            else:
                kept += mult
                if a != b:
                    graph[min(a, b), max(a, b)] += mult
    assert dropped + kept == n*x
    return graph, dropped


def cuts(hi, lo, roots):
    # Common normalization XN. Each lower count has weight four.
    all_nodes = sorted(set(roots.values()))
    bit = {a: 1 << i for i, a in enumerate(all_nodes)}
    pair_weights = [(bit[u] | bit[v], hi[u, v], 4*lo[u, v])
                    for u, v in hi.keys() | lo.keys()]
    worst = excess = Fraction(0)
    witness = 0
    for s in range(1, 1 << (len(bit)-1)):
        w, p = 0, 0
        for flags, high, low in pair_weights:
            if 0 < s & flags < flags:
                w += high
                p += low
        assert p > 0
        if w*worst.denominator > p*worst.numerator:
            worst = Fraction(w, p)
            witness = s
        excess = max(excess, 100*w-99*p)
    return str(worst), int(excess), [n for n in all_nodes if witness & bit[n]]


def rows(k, clock):
    x, y, n = 1 << k, 1 << (k-1), 1 << (k-5)
    result = []
    for add in (1, -1, 5):
        out, top = project(x, add, clock)
        choices = [("all_components", ())]
        if add == 1:
            choices += [("avoid3", (3,)), ("avoid5", (5,)),
                        ("avoid5_and_21", (5, 21)), ("short_prefix", None)]
        if add == 5:
            choices.append(("multiple5", ()))
        for name, holes in choices:
            low_steps = None
            if name == "multiple5":
                roots = {a: int(a % 5 == 0) for a in range(y, x+y//32-1)}
                peak = 0
            elif holes is None:
                roots, peak, low_steps = prefix_classes(x, add, 1, 11)
            else:
                roots, peak = terminal_classes(x, add, holes)
            gl, dl = edges(y, [roots[j] for j in range(y, x+y//32-1)])
            gh, dh = edges(x, [roots.get(j) for j in out])
            u = out.count(None)
            assert dl == 0 and dh <= 2*n*u
            count = len(set(roots.values()))
            assert count <= 15
            ratio, extra, test = cuts(gh, gl, roots)
            if name != "short_prefix":
                # Direct high comparison from the actual trajectory verifies
                # the projection for every retained start, even on holes.
                if name == "multiple5":
                    actual = [int(z % 5 == 0) for z in range(x, 2*x+n-1)]
                else:
                    extended, hi_peak = terminal_classes(2*x, add, holes)
                    actual = [extended[z] for z in range(x, 2*x+n-1)]
                    peak = max(peak, hi_peak)
                assert all(z is None or roots[z] == v for z, v in zip(out, actual))
                all_edges, none = edges(x, actual)
                assert none == 0 and 0 <= sum(all_edges.values())-sum(gh.values()) <= dh
            result.append(dict(x=x, y=y, add=add, quotient=name, vertices=count,
                               lower_clock=low_steps, high_clock=clock, max_seen=max(top, peak),
                               total=x*n, omitted_starts=u, omitted_comparisons=dh,
                               lower_nonloops_scaled=4*sum(gl.values()),
                               high_retained_nonloops=sum(gh.values()), max_ratio=ratio,
                               witness=test, max_excess_times_100=extra))
    return result


def report():
    return [item for k in (12, 13) for clock in (k, 256) for item in rows(k, clock)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "cut_flow.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("finite cut-flow replay passed")
    else:
        print(json.dumps(report(), indent=2))
