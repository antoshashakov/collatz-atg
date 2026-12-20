"""Exact parity and squared norms of paired multilayer residuals."""

import argparse
import json
from math import comb
from pathlib import Path

from hankel import shortcut


def bits(values):
    out = bytearray((len(values)+7)//8)
    for j, v in enumerate(values):
        if v:
            out[j//8] |= 1 << (j % 8)
    return int.from_bytes(out, "little")


def data(case):
    k = case["k"]
    x = 1 << k
    n = x//32
    add, limit, plant = case["shift"], case["cap_X"]*x, case["plant"]
    label = {1: 1}
    if plant:
        label[plant] = 2

    def outcome(v):
        path = set()
        while v <= limit and v not in label and v not in path:
            path.add(v)
            v = shortcut(v, add)
        ans = 0 if v > limit else label.get(v, 2)
        for w in path:
            label[w] = ans
        return ans

    original, delayed, masks = [], [], []
    for z in range(x, 2*x+n-1):
        original.append(outcome(z))
        first = 0
        for clock in range(1, k+1):
            z = shortcut(z, add)
            if not first and z > limit:
                first = clock
        delayed.append(outcome(z))
        masks.append(first)
    return original, delayed, masks


def residual(live, base, shifts, full):
    # Store 1+B in nonnegative bitplanes. Before the corrections the
    # possible values are 0, 1, 2 from 1 + live - base.
    planes = [(live ^ base) ^ full, live & ~base]
    for value in shifts:
        for i, plane in enumerate(planes):
            planes[i] ^= value
            value &= plane
        if value:
            planes.append(value)
    # Square (sum 2^i plane_i - 1) and count the intersections.
    norm = full.bit_count()
    for i, plane in enumerate(planes):
        norm += ((1 << (2*i)) - (2 << i))*plane.bit_count()
        for j in range(i):
            norm += (2 << (i+j)) * (plane & planes[j]).bit_count()
    return planes[0] ^ full, norm


def check(k, test, arrays):
    x = 1 << k
    n = x//32
    live, delayed, first = arrays
    widths = test["widths"]
    predicate = ((lambda r: r != 0) if test["label"] == "stay"
                 else (lambda r: r == 2))
    f = bits(list(map(predicate, live)))
    # The cycle test uses its complement, with the same squared errors.
    g = bits(list(map(predicate, delayed)))
    layers = [g] + [g & bits([v == t for v in first])
                    for t in range(1, len(widths))]
    full = (1 << x)-1

    def col(j):
        vals = []
        for t, w in enumerate(widths):
            off = j & ~((w-1) << t)
            vals.append((layers[t] >> off) & full)
        return residual((f >> j) & full, vals[0], vals[1:], full)

    paired = odd = eta = 0
    for j in range(0, n, 2):
        a, ca = col(j)
        b, cb = col(j+1)
        eta += ca+cb
        odd += a.bit_count()+b.bit_count()
        base = (g >> (32*(j//32))) & full
        agree = (a >> 1) ^ (b & (full >> 1))
        assert agree == ((base >> 1) ^ (base & (full >> 1)))
        paired += agree.bit_count()
    adjacent = ((g ^ (g >> 1)) & (full >> 1)).bit_count()
    wide = ((g ^ (g >> 1)) & ((1 << (x+n-2))-1)).bit_count()
    assert test['phase_changes'][0] <= n*31*wide
    for t, w in enumerate(widths[1:], 1):
        possible = sum(comb(t, a) for a in range(t+1) if 3**a > 2**t)
        assert test['phase_changes'][t] <= n*possible*min(x >> t, w*wide)
    doubled = sum(((g >> i) ^ (g >> (x+2*i))) & 1 for i in range(n//4+1))
    assert n*adjacent <= 8*paired + 2*n*doubled
    assert paired <= odd <= eta == test["layered_sq"]
    return dict(label=test["label"], eta_squared=eta, paired_changes=paired,
                odd_residuals=odd, delayed_changes=adjacent, wide_changes=wide, doubling_faults=doubled)


def report():
    root = Path(__file__).resolve().parents[2]
    inputs = json.loads((root / "evidence" / "layers.json").read_text(encoding="utf-8"))
    out = []
    for case in inputs:
        if case["k"] != 16:
            continue
        arrays = data(case)
        values = [check(case["k"], test, arrays) for test in case["cases"]
                  if test["rule"] == "series"]
        out.append(dict(k=case["k"], add=case["shift"], cap_factor=case["cap_X"],
                        plant=case["plant"], tests=values))
    assert len(out) == 5 and all(len(row["tests"]) == 2 for row in out)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "layer_pairs.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("paired multilayer checks passed")
    else:
        print(json.dumps(report(), indent=2))
