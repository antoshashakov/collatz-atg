"""Count dyadic decimation charges for the first-exit terminal shifts."""
import argparse
import json
from math import comb
from pathlib import Path

from layer_pairs import bits, data


def replay(k, test, arrays):
    x = 1 << k
    n = x // 32
    width = test["widths"]
    d = len(width)-1
    original, delayed, first = arrays
    assert len(original) == x+n-1
    predicate = (lambda v: v != 0) if test["label"] == "stay" else (lambda v: v == 2)
    zero = list(map(predicate, delayed))
    g = bits(zero)
    masks = [0]+[bits([m == t for m in first]) for t in range(1, d+1)]
    full = (1 << x)-1

    # Each list is lifted to raw addresses for simultaneous checking in a column.
    level, changes, odd = [], [], []
    for i in range(d+1):
        short = zero[::1 << i]
        assert len(short) == ((x+n-2) >> i)+1
        level.append(bits([short[a >> i] for a in range(len(zero))]))
        edges = [v for v in range(1, len(short)) if short[v] != short[v-1]]
        changes.append(len(edges))
        odd.append(sum(v % 2 for v in edges))
    assert level[0] == g
    step = [level[i] ^ level[i+1] for i in range(d)]
    possible = [1]+[sum(comb(t, s) for s in range(t+1) if 3**s > 2**t)
                   for t in range(1, d+1)]
    for t in range(1, d+1):
        assert len({a % (1 << t) for a, m in enumerate(first) if m == t}) <= possible[t]

    terminal, drift, discarded = [[0]*(d+1) for _ in range(3)]
    quotient, arms = [0]*(d+1), [0]*d
    for j in range(n):
        base = ((g >> j) ^ (g >> (j & ~31))) & full
        terminal[0] += base.bit_count()
        assert base.bit_count() <= (j % 32)*changes[0]
        left_union = right_union = 0
        charges = [0]*d
        for t in range(1, d+1):
            a = (j >> t) % width[t]
            jt = j-(a << t)
            left = (masks[t] >> j) & full
            right = (masks[t] >> jt) & full
            delta = ((g >> j) ^ (g >> jt)) & left
            terminal[t] += delta.bit_count()
            drift[t] += (left ^ right).bit_count()
            discarded[t] += (delta & ~right).bit_count()
            assert left.bit_count() <= (x >> t)*possible[t]

            both = left & right
            assert ((both << j) & left_union) == ((both << jt) & right_union) == 0
            left_union |= both << j
            right_union |= both << jt
            # The two chains and the final segment are an exact XOR identity.
            lifted = ((level[t] >> j) ^ (level[t] >> jt)) & both
            assert lifted.bit_count() <= a*possible[t]*changes[t]
            quotient[t] += lifted.bit_count()
            for i in range(t):
                first_arm = (step[i] >> j) & both
                other_arm = (step[i] >> jt) & both
                charges[i] += first_arm.bit_count()+other_arm.bit_count()
                lifted ^= first_arm ^ other_arm
            assert lifted == (delta & right)
        for i, count in enumerate(charges):
            assert count <= 2*(1 << i)*odd[i]
            arms[i] += count
    assert terminal == test["phase_changes"]
    assert drift == test["mask_drift"]
    assert sum(terminal[1:]) <= sum(discarded)+sum(arms)+sum(quotient)
    upper = []
    for h in range(d+1):
        # All denominators cancelled against XN.
        tail = sum(n*(x >> t)*possible[t] for t in range(h+1, d+1))
        peel = n*sum(2*(1 << i)*odd[i] for i in range(h))
        final = n*sum((width[t]-1)*possible[t]*changes[t] for t in range(1, h+1))
        upper.append(tail+sum(drift[:h+1])+peel+final)
        assert sum(terminal[1:]) <= upper[-1]
    return dict(label=test["label"], changes=changes, odd_changes=odd,
                terminal_changes=terminal, discarded=discarded,
                level_charges=arms, quotient_charges=quotient,
                correction_bounds=upper)


def report():
    root = Path(__file__).resolve().parents[2]
    inputs = json.loads((root / "evidence" / "layers.json").read_text(encoding="utf-8"))
    out = []
    for case in inputs:
        if case["k"] != 16:
            continue
        arrays = data(case)
        tests = [replay(case["k"], t, arrays) for t in case["cases"]
                 if t["rule"] == "series"]
        out.append(dict(k=case["k"], add=case["shift"], cap_factor=case["cap_X"],
                        plant=case["plant"], tests=tests))
    assert len(out) == 5 and all(len(row["tests"]) == 2 for row in out)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "dyadic_terminal.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("dyadic terminal checks passed")
    else:
        print(json.dumps(report(), indent=2))
