"""Replay exact affine-repeat controls. Run with Python 3.10+ and no packages."""
from itertools import product
from math import gcd
from pathlib import Path
import json


def affine(word):
    gsum = offset = 0
    for gap in word:
        offset = 3 * offset + (1 << gsum)
        gsum += gap
    return 3**len(word), 1 << gsum, offset


def orbit(word):
    a, b, offset = affine(word)
    common = gcd(a - b, offset)
    d = (a - b) // common
    x = offset // common
    phases = []
    for gap in word:
        phases.append(x)
        x, rem = divmod(3 * x - d, 1 << gap)
        assert not rem and x % 2
    assert phases[0] == x and x > 0 and gcd(d, 6) == 1
    return d, phases


def starts(word, h):
    d, phases = orbit(word)
    modulus = 3 ** (len(word) - h)
    lookup = {}
    for i, x in enumerate(phases):
        if x <= 400 * d:
            lookup.setdefault(x % modulus, []).append(i)
    hits, zero = set(), set()
    for s in (2, 3, 4):
        for short in product(range(1, 6), repeat=s):
            a, b, offset = affine(short)
            inv = pow(b, -1, modulus)
            for i, x in enumerate(phases):
                if x > 400 * d:
                    continue
                for j in lookup.get((a * x - offset * d) * inv % modulus, []):
                    if j != (i + s) % len(word):
                        hits.add(i)
                        if a * x - offset * d == b * phases[j]:
                            zero.add(i)
    return dict(h=h, starts=len(hits), exact_starts=len(zero),
                distinct_residues=len(lookup))


def visits(k):
    word = [3, 2, 6, 1] + [2, 1] * k
    d, phases = orbit(word)
    d_raw = 3**len(word) - 2**sum(word)
    numerator = 16913 * 64 * d_raw + 281 * 8**k
    x, rem = divmod(numerator, 15552 * (d_raw // d))
    assert not rem and 6 * x <= 3 * phases[-4] + d
    assert max(phases) <= 400 * d
    period = len(word)
    path, gaps = [], []
    phase_set = set(phases)
    while x not in phase_set:
        assert x % 2 and x > d and len(path) < 10 * k + 28
        path.append(x)
        raw = 3 * x - d
        g = (raw & -raw).bit_length() - 1
        gaps.append(g)
        x = raw >> g
    assert len(path) == len(set(path)) == 10 * k + 28
    assert phases[(len(path) - 4) % period] == x == phases[4]
    samples = []
    for h in (5, 10, 20, period // 2):
        A = period - h
        m = 3**A
        lookup = {}
        for i, y in enumerate(phases):
            lookup.setdefault(y % m, []).append(i)
        marks = [r for r, z in enumerate(path)
                 if z <= 400 * d and z % m in lookup]
        bad = [r for r in marks if r and
               any(gaps[r-1] != word[i-1] for i in lookup[path[r] % m])]
        samples.append(dict(h=h, visits=len(marks), mismatched=len(bad)))
    return dict(k=k, period=period, pre_hit_steps=len(path), samples=samples)


def compute():
    starts_table = {}
    for family, word in (("3261", [3, 2, 6, 1] + [2, 1] * 80),
                         ("1113", [1, 1, 1, 3] + [2, 1] * 80),
                         ("repeated", [1, 1, 2] * 40)):
        starts_table[family] = [starts(word, h) for h in (5, 10, 20)]
    collision = [affine(w) for w in
                 ([1, 3, 1, 1, 1, 1, 3], [2, 3, 1, 1, 1, 2, 1])]
    residues = [(c % a, c * pow(b, -1, a) % a) for a, b, c in collision]
    assert residues[0] == residues[1]
    return dict(raw_graph=starts_table, offset_and_encoding=residues[0],
                first_hit=[visits(k) for k in (65, 80, 100)])


if __name__ == "__main__":
    output = json.dumps(compute(), indent=2) + "\n"
    target = Path(__file__).with_suffix(".json")
    if target.is_file():
        assert output == target.read_text(encoding="utf-8")
    else:
        target.write_text(output, encoding="utf-8")
    print(output, end="")
