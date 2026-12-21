"""Exact late integer/clock peaks with a varying minimum, including low-source replay."""
import argparse
from collections import Counter, defaultdict
import json

from pathlib import Path

from hankel import shortcut


def measure(test):
    k, shift, mark = test["k"], test["shift"], test["plant"]
    x, n = 1 << k, 1 << (k-5)
    cap = x*test["cap_X"]
    memo = {mark: (mark, 0, mark)} if mark else {}

    def path(y):
        initial = {}
        z = y
        while z <= cap and z not in initial and z not in memo:
            initial[z] = None
            z = shortcut(z, shift)
        if z > cap:
            value, time, low = z, 0, z
        else:
            value, time, low = memo.get(z, (0, -1, 0))
        for a in reversed(initial):
            if value:
                time += 1
                low = min(low, a)
            memo[a] = (value, time, low)
        return memo.get(y, (value, time, low))

    addresses = []
    for a in range(x, 2*x+n-1):
        z, d, low = path(a)
        if d > k:
            mass = min(n, a-x+1, 2*x+n-1-a)
            addresses.append((a, z, d, low, mass))
    assert sum(row[-1] for row in addresses) == test["late"]

    rows = []
    last = test["peak_sum"]
    for b in sorted({1, 4, 16, 64, 256, x//4, x}):
        high, low, original = Counter(), Counter(), Counter()
        for a, z, d, minimum, mass in addresses:
            original[z, d] += mass
            if minimum >= b:
                high[z, d] += mass
            else:
                # Verify that stepping from the first smaller state preserves
                # the full exit and the remaining clock at this address.
                t, w = 0, a
                while w >= b:
                    assert t < d
                    w = shortcut(w, shift)
                    t += 1
                w_exit, w_time, _ = path(w)
                assert (w_exit, t+w_time) == (z, d)
                low[w_exit, t+w_time] += mass
        assert original == high+low
        chosen, high_peaks = defaultdict(tuple), Counter()
        for (z, d), cnt in original.items():
            chosen[z] = max(chosen[z], (cnt, -d))
            high_peaks[z] = max(high_peaks[z], high[z, d])
        # A maximum over dates need not use the same date for the high part.
        charge = sum(high[z, -v[1]] for z, v in chosen.items())
        retained = sum(low[z, -v[1]] for z, v in chosen.items())
        assert sum(v[0] for v in chosen.values()) == charge+retained == test["peak_sum"]
        total = sum(high_peaks.values())
        assert charge <= total <= last
        last = total
        small = sum(v[0] for v in chosen.values() if k*v[0]**2 <= n**2)
        rows.append(dict(B=b, high_late=sum(high.values()), high_peak_sum=total,
                         high_at_original_dates=charge, low_at_original_dates=retained,
                         original_best_small=small, largest_high=max(high_peaks.values(), default=0)))
    assert rows[0]["largest_high"] == test["peak"]
    assert rows[0]["high_peak_sum"] == test["peak_sum"]
    return dict(k=k, shift=shift, plant=mark, cap_X=test["cap_X"],
                denominator=x*n, rows=rows)


def report():
    parent = Path(__file__).resolve().parents[2] / "inverse" / "exit_clock.json"
    inputs = json.loads(parent.read_text(encoding="utf-8"))["windows"]
    return [measure(test) for test in inputs if test["k"] in (8, 12, 14, 16)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        path = Path(__file__).resolve().parents[1] / "evidence" / "guarded_exit_clock.json"
        assert report() == json.loads(path.read_text(encoding="utf-8"))
        print("guarded exit-clock checks passed")
    else:
        print(json.dumps(report(), indent=2))
