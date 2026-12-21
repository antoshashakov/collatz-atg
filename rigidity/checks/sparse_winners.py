"""Exact sparse-prefix rival tests. Python 3.9+, standard library only."""

import argparse
import json
from collections import Counter, deque
from fractions import Fraction as F
from pathlib import Path

U = F(8, 9)


def step(x, q=1, plant=False):
    if plant and x == 1:
        return 7
    return (3*x + q)//2 if x % 2 else x//2


def path(x, t, q=1, plant=False):
    xs = [x]
    for _ in range(t):
        xs.append(step(xs[-1], q, plant))
    word = "".join(str(z % 2) for z in xs[:-1])
    return xs, word


def separated(word):
    return (word.startswith("1") and not word.startswith("10")
            and "00" not in word and "010" not in word)


def search_offset(lag, offset):
    """Reachability to zero lag from the terminal state. No cutoff in lag."""
    root = (1, lag, offset)
    todo = deque([root])
    seen = {root}
    while todo:
        e, h, c = todo.popleft()
        n = 3*c + 1 - (1 << h)
        if n == 0:
            return True, seen
        if n < 0:
            continue
        f = (n & -n).bit_length() - 1
        old_lag, old_offset = h + e - f, n >> f
        if f < 1 or old_lag <= 0:
            continue
        for old_e, bound in ((1, 5), (2, 7)):
            if old_e == e == 2:
                continue
            if old_offset + 1 >= (bound << old_lag):
                continue
            candidate = old_e, old_lag, old_offset
            if candidate not in seen:
                seen.add(candidate)
                todo.append(candidate)
        assert len(seen) <= 200
    return False, seen


def finite_offsets():
    rows = [[0]]
    total_examined, largest_rejection = 0, 0
    negative_graph = set()
    for lag in range(1, 5):
        accepted = []
        for offset in range(1, (5 << lag) - 1, 2):
            ok, seen = search_offset(lag, offset)
            total_examined += 1
            if ok:
                accepted.append(offset)
            else:
                largest_rejection = max(largest_rejection, len(seen))
                negative_graph.update(seen)
        rows.append(accepted)
    assert rows == [[0], [1], [1], [5], [5, 17, 23]]
    return {
        "root_lists_including_zero": rows,
        "positive_lag_roots_examined": total_examined,
        "max_nodes_per_rejected_root": largest_rejection,
        "rejection_graph_nodes": len(negative_graph),
        "max_lag_on_rejection_graph": max(h for _, h, _ in negative_graph),
    }


def measure(rows):
    b = [F(0), F(3, 5), F(12, 5)]
    costs = [sum(b[((1 << lag) + c) % 3] for c in row)/4**lag
             for lag, row in enumerate(rows)]
    tail = F(5, 32) + F(1, 3 * 4**4)
    raw = sum(costs) + tail
    assert raw == F(3521, 3840)
    saved = (F(9, 8)**2 - U**2)/3
    success = 1 - (raw - saved)/U**2
    assert success == F(9859, 245760)
    assert success/3 > F(1, 75)
    assert 3**63 < 2**100 and 3**500 < 2**793
    # H_2(0.63) < .951
    assert 100**1000 < 2**951 * 63**630 * 37**370
    assert 951 * (100000 + 586*3) < 970 * 100000
    return {"first_costs": list(map(str, costs)), "tail": str(tail),
            "first_crossing_saving": str(saved),
            "conditional_success": str(success),
            "unconditional_success": str(success/3)}


def keep(table, y, num, den, origin, time):
    row = table.setdefault(y, [])
    entry = (num, den, origin, time)
    if not row or num*row[0][1] > row[0][0]*den:
        row.insert(0, entry)
        if len(row) > 2:
            row.pop()
    elif len(row) == 1:
        row.append(entry)
    elif num*row[1][1] > row[1][0]*den:
        row[1] = entry


def arrivals(max_z, lower):
    """All contenders until first repeat. No simulated transient omitted."""
    table = {}
    steps = 0
    for z in range(1, max_z + 1):
        y, t, num, den = z, 0, 1, 1
        seen = set()
        while y not in seen:
            seen.add(y)
            steps += 1
            if y >= lower:
                keep(table, y, num, den, z, t)
            num *= 3 if y % 2 else 1
            den *= 2
            t += 1
            y = step(y)
            assert t < 2000
        assert y in (1, 2)
    return table, steps


def shells(k):
    # The correction of every separated prefix is at most
    # (1 + 2/3 + 4/9) / (3 (1 - 8/9)) = 19/3 < 7.
    lower = 1 << k
    max_z = ((2*lower + 7)*9)//8
    table, visits = arrivals(max_z, lower)
    counts, passed, units = Counter(), Counter(), Counter()
    edge = None
    for x in range(lower, 2*lower):
        y, w, num, den = x, "", 1, 1
        for t in range(1, min(k, 10)+1):
            w += str(y % 2)
            if not separated(w):
                break
            num *= 3 if y % 2 else 1
            den *= 2
            y = step(y)
            assert y >= lower and 3*(y*den - x*num) <= 19*num
            row = table[y]
            counts[w] += 1
            if row[0][2:] != (x, t):
                rival = row[0]
            elif len(row) == 2:
                rival = row[1]
            else:
                rival = None
            if rival:
                n, d, z, v = rival
                # The first assertion of the paper may be checked
                # whenever this best different path uses <= t dates.
                if v <= t:
                    assert 9*n*den <= 8*d*num
                if 9*n*den > 8*d*num:
                    continue
                if 9*n*den == 8*d*num:
                    edge = {"start": x, "word": w, "end": y,
                            "rival_start": z, "rival_time": v}
            passed[w] += 1
            if x % 3 == 1:
                units[w] += 1
    assert all(n == 1 << (k - len(w)) for w, n in counts.items())
    return {"k": k, "starts_through": max_z, "first_visits": visits,
            "tests": sum(counts.values()), "passed": sum(passed.values()),
            "passed_in_one_mod_three": sum(units.values()),
            "words": len(counts), "gap_equality": edge,
            "least_passing_share": str(min(F(passed[w], n) for w,n in counts.items())),
            "least_one_mod_three_share": str(min(F(units[w], n) for w,n in counts.items()))}


def controls():
    ans = []
    for q, plant, z in ((-1, False, 5), (5, False, 3), (1, True, 1)):
        first, w = path(7, 1, q, plant)
        other, v = path(z, 2, q, plant)
        assert w == "1" and v == "11" and first[-1] == other[-1]
        ans.append({"q": q, "plant_1_to_7": plant, "prescribed": first,
                    "rival": other, "relative_gain": "3/2"})
    # The factor can fail if a zero follows only one initial one.
    a,w = path(5, 2)
    assert w == "10" and a[-1] == 4 and F(3, 4) < 1
    ans.append({"q": 1, "prescribed": a, "rival": [4], "relative_gain": "4/3"})
    return ans


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    finite = finite_offsets()
    data = {"finite": finite, "bounds": measure(finite["root_lists_including_zero"]),
            "shells": [shells(k) for k in (8, 12, 14)], "controls": controls()}
    target = Path(__file__).resolve().parents[1] / "evidence" / "sparse_winners.json"
    if args.check:
        assert json.loads(target.read_text(encoding="utf-8")) == data
        print("sparse winners PASS")
    else:
        print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
