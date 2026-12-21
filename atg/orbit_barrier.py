"""Integer checks for orbit-barrier.md and arrival-power.md. No file writes."""
import argparse
import json
from fractions import Fraction
from pathlib import Path


def step(x, sign=1):
    return (3*x+sign)//2 if x & 1 else x//2


def path(x, d, sign=1):
    states = [x]
    for _ in range(d):
        states.append(step(states[-1], sign))
    return "".join(str(y % 2) for y in states[:-1]), states


def rows(target, d, sign=1):
    row = [(target, 0)]
    for j in range(d+1):
        yield j, row
        if j == d:
            break
        prev = []
        for z, e in row:
            prev.append((2*z, e+1))
            p, r = divmod(2*z-sign, 3)
            if r == 0 and p > 0:
                assert p % 2 == 1 and step(p, sign) == z
                prev.append((p, e))
        row = prev


def controls():
    # Compare the four-bit and longer suffixes under other odd laws.
    data = {}
    for sign, x in [(-1, 5), (5, 103)]:
        w, states = path(x, 7, sign)
        assert w == "1101101"
        _, row = list(rows(states[-1], 5, sign))[-1]
        partners = sorted(y for y, e in row if e == 2)
        actual = states[2]
        assert partners == sorted([actual, actual+sign])
        assert actual+1 not in partners
        data[str(sign)] = {"start": x, "word": w, "suffix_date": 2,
                           "equal_clock_starts": partners}
    # T'(5) = T(7) is one artificial odd edge. It creates a second 11
    # start at the same positive target and breaks odd-date uniqueness.
    def planted(x):
        return 11 if x == 5 else step(x)
    assert planted(planted(5)) == planted(planted(7)) == 17
    data["one_edge"] = {"T_prime_5": 11, "tied_starts": [5, 7], "target": 17}
    return data


def power_constants():
    assert 2**397 * 1000**10000 < 1028**10000
    assert 10000**10000 < 3**513 * 9453**10000
    assert 1028*(10000+9453) < 2*1000*10000
    # s log_2(9/8)/3 > 0.0514, allowing delta = 1/10000.
    assert 9**9090 > 8**9090 * 2**(514*3)
    return {"s": "909/1000", "u": "91/1000", "c": "513/10000",
            "delta": "1/10000", "verified_by_integer_powers": True}


def compute(max_d=15):
    words = starts = suffixes = pairs = paths = 0
    largest = (Fraction(0), 0, 0, 0)
    for d in range(2, max_d+1):
        seen = set()
        for x in range(3, 2**d, 4):
            w, _ = path(x, d)
            if "00" in w or "010" in w:
                continue
            assert w.startswith("11") and w not in seen
            seen.add(w)
            words += 1
            for n in range(3):
                start = x+n*2**d
                check_word, a = path(start, d)
                assert w == check_word
                starts += 1
                for j, row in rows(a[d], d):
                    suffixes += 1
                    paths += len(row)
                    i = d-j
                    v = w[i:]
                    o = v.count("0")
                    assert min(e for _, e in row) == o
                    expected = {a[i]}
                    if v.startswith("0") and "01" in v[1:]:
                        expected.add(a[i]+1)
                        pairs += 1
                    assert {y for y, e in row if e == o} == expected
                    mass = Fraction(sum(3**(j-e) for _, e in row), 3**(j-o))
                    assert mass >= len(expected)
                    largest = max(largest, (mass, start, d, i))
    return {"depth_range": [2, max_d], "distinct_words": words,
            "realizations": starts, "suffix_rows": suffixes,
            "path_entries": paths, "two_site_rows": pairs,
            "largest_observed_normalized_mass": {
                "value": str(largest[0]), "start": largest[1],
                "length": largest[2], "suffix_date": largest[3]},
            "power_constants": power_constants(), "controls": controls()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = compute()
    if args.check:
        assert result == json.loads(Path(__file__).with_name(
            "orbit-barrier.json").read_text(encoding="utf8"))
        print("orbit-barrier.json matches")
    else:
        print(json.dumps(result, indent=2))
