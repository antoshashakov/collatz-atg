"""Exact finite tests for first-mark splitting and the descending ladder identity."""
import argparse
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12


def shortcut(x):
    return (3*x+1)//2 if x & 1 else x//2


@lru_cache(None)
def odd_step(x):
    y = 3*x+1
    return y//(y & -y)


@lru_cache(None)
def marked(x):
    assert x > 0 and x & 1
    if x == 1:
        return True
    y = x
    for _ in range(x.bit_length()-1):
        y = shortcut(y)
    return y**50 > x**49


def approach(x):
    """First mark and weight telescope, independently of the marks after it."""
    y, t, prod, losses = x, 0, Fraction(1), Fraction(0)
    h = x.bit_length()-1
    while not marked(y):
        loss = prod/(3*y+1)
        losses += loss
        prod -= loss
        t += 1
        y = odd_step(y)
        assert t <= 50*h and y*2**h < (x+1)*3**h
    assert prod + losses == 1
    return t, y, prod


def enclosure(terms):
    lo = hi = 0
    for x in terms:
        assert x >= 0
        lo += x*SCALE//1
        hi -= (-x*SCALE)//1
    return [lo, hi]


def split(limit, last):
    """Use a common finite source set at all depths and compare every site."""
    direct = [defaultdict(Fraction) for _ in range(last+1)]
    loss = [defaultdict(Fraction) for _ in range(last+1)]
    marks = [defaultdict(Fraction) for _ in range(last+1)]
    longest = 0
    for x in range(1, limit, 2):
        d, a, w = approach(x)
        longest = max(longest, d)
        y, value = x, Fraction(1, x)
        for j in range(last+1):
            r = value/(3*y+1)
            direct[j][y] += r
            if j < d:
                loss[j][y] += r
            elif j == d:
                assert a == y and w/x == value
                marks[j][y] += value
            y = odd_step(y)
            value -= r
    resumed = [defaultdict(Fraction, row) for row in loss]
    for t, row in enumerate(marks):
        for a, mass in row.items():
            y, value = a, mass
            for j in range(t, last+1):
                r = value/(3*y+1)
                resumed[j][y] += r
                y = odd_step(y)
                value -= r
    assert direct == resumed and longest <= last
    return {"source_exclusive": limit, "last_depth": last,
            "longest_approach": longest, "checked_pairs": sum(map(len, direct)),
            "marks_by_time": [len(row) for row in marks[:longest+1]],
            "restored_loss": {str(j): enclosure(direct[j].values())
                              for j in (0, 1, 2, 4, 8, 16, last)}}


def finite(t, times):
    losses, arrivals = defaultdict(Fraction), defaultdict(Fraction)
    for x in range(1, 1 << (8*t), 2):
        y, value = x, Fraction(1, x)
        for i in range(t+1):
            if marked(y):
                if i == t:
                    arrivals[y] += value
                break
            r = value/(3*y+1)
            if i == t:
                losses[y] += r
            value -= r
            y = odd_step(y)
    out = {}
    for j in times:
        def absorbed():
            yield from losses.values()
            for a, mass in arrivals.items():
                y, den = a, 1
                for _ in range(j+1):
                    z = 3*y+1
                    den *= z & -z
                    y = z//(z & -z)
                yield mass*(1-Fraction(3**(j+1)*a, den*y))
        out[str(j)] = enclosure(absorbed())
    for i, j in zip(times, times[1:]):
        assert out[str(i)][1] <= out[str(j)][0]
    return {"t": t, "source_exclusive": 1 << (8*t), "marks": len(arrivals),
            "loss": enclosure(losses.values()), "arrivals": enclosure(arrivals.values()),
            "absorbed": out}


def prefixes(lo, hi):
    rows = []
    for h in range(lo, hi+1):
        counts = [0, 0, 0]
        for x in range(2**h, 2**(h+1)):
            y = x
            for t in range(h//2+1):
                if y & 1 and marked(y):
                    counts[0] += t == 0
                    counts[1] += 1
                    break
                y = shortcut(y)
            counts[2] += sum_word_odds(x, h//2) <= h//8
        rows.append({"h": h, "initial_mark": counts[0],
                     "short_visit": counts[1], "few_odd_steps": counts[2]})
    return rows


def sum_word_odds(x, n):
    count = 0
    for _ in range(n):
        count += x & 1
        x = shortcut(x)
    return count


def ladder(last):
    # B(1+Z_i)=1-2^i/(2*3^s). Stop by time last even if no descent.
    def value(i, s):
        return 1-Fraction(2**i, 2*3**s)

    actual, cost = Fraction(0), Fraction(0)
    current, stopped = {0: 1}, 0
    for i in range(last):
        nxt = defaultdict(int)
        for s, count in current.items():
            prob = Fraction(count, 2**i)
            cost += prob*(value(i, s)-(value(i+1, s)+value(i+1, s+1))/2)
            for t in (s, s+1):
                if 3**t < 2**(i+1) or i+1 == last:
                    actual += prob/2*(value(0, 0)-value(i+1, t))
                    if 3**t < 2**(i+1):
                        stopped += count*2**(last-i-1)
                else:
                    nxt[t] += count
        current = nxt
    assert cost == actual and cost > 0 and not current
    return {"cutoff": last, "descended_words": stopped, "total_words": 2**last,
            "expected_difference": str(actual)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    body = {"scale": SCALE, "split": split(8192, 32),
            "two_clocks": [finite(t, (0, 8, 32, 128)) for t in (1, 2)],
            "prefixes": prefixes(8, 14), "ladder": ladder(24)}
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified first-mark disintegration, two-clock traces and ladder identity.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
