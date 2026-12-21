"""Exact shortcut endpoint, clock alignment, and ballot checks."""
import argparse
from collections import Counter
import json
from math import comb, isqrt
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "evidence" / "snapshot.json"


def center(k):
    # J=floor(2k/log_2(4/3)); no floating-point decisions.
    j = 0
    while 4**(j+1) <= (1 << (2*k))*3**(j+1):
        j += 1
    return j


def at_most(k, i, j, v, q):
    # k-i+j log2(3) <= v-q/10
    a = 10*(k-i-v)+q
    return 3**(10*j) * (1 << max(0, a)) <= (1 << max(0, -a))


def passage(k, v):
    # Exact first crossing of b=v-1/5. Record the mass for the levels
    # in [v-9/10,v-1/5]. The realized levels do not require rounding.
    n = center(k)
    live = {0: 1}
    hits = {}
    for i in range(1, n+1):
        after = Counter()
        for j, a in live.items():
            after[j] += a
            after[j+1] += a
        live = {}
        for j, a in after.items():
            if not at_most(k, i, j, v, 2):
                live[j] = a
            elif not at_most(k, i, j, v, 9):
                assert i not in hits
                # Given binomial count j, there are comb(i-1,j) reversed
                # words with initial drop +1. Apply the ballot lower
                # bound to the remaining i-1 positions.
                D = 5*(i-1)-8*j  # 5 times a lower bound via log2 3 < 8/5
                if D > 0:
                    assert 5*(i-1)*a >= D*comb(i-1, j)
                hits[i] = (j, a)
    tests = []
    # Offset includes the time of arrival at the anchor. Here we check
    # a finite range of offsets and the entire three-phase selection.
    for offset in range(isqrt(k)+2*v):
        entries = [(i, *hits[i]) for i in range(n-offset-2, n-offset+1) if i in hits]
        assert entries
        i, j, count = max(entries, key=lambda e: e[2] << (n-e[0]))
        tests.append((offset, i, j, count))
    w, i, j, count = min(tests, key=lambda e: e[3] << (n-e[1]))
    return dict(k=k, v=v, J=n, triples=len(tests), weakest=dict(offset=w, i=i, j=j,
                        first=count, binomial=comb(i, j), denominator=2**i))


def snapshot(k, c, planted):
    J = center(k)
    X, N = 2**k, 2**(k-5)
    M = isqrt(k)
    edges = {}
    if planted:
        x = 5
        for _ in range(3*J):
            raw = (3*x+1)//2
            edges[x] = raw-(raw % 2 == 0)
            x = edges[x]
        assert (x+1)*2**(J+M) > (2*X+N+1)*3**(J+M)

    def step(x):
        return edges.get(x, (3*x+c)//2) if x & 1 else x//2

    table = {X+i: min(i+1, N, X+N-1-i) for i in range(X+N-1)}
    for _ in range(J):
        dest = Counter()
        for x, count in table.items():
            dest[step(x)] += count
        table = dest
    assert sum(table.values()) == X*N
    if k == 10:
        def direct(n):
            for _ in range(J):
                n = step(n)
            return n
        assert table == Counter(direct(X+i+j) for i in range(X) for j in range(N))

    def allowed(y):
        x = y
        for _ in range(isqrt(k)):
            x = step(x)
            if x == y:
                return False
        return True

    bands = []
    for m in (M, 2*M, 4*M, 16*M, 64*M):
        counts = [(w, y) for y, w in table.items() if m < y <= 4*m and allowed(y)]
        highest = max(counts, default=(0, None))
        bands.append(dict(M=m, total=sum(w for w, _ in counts),
                          peak=highest[0], target=highest[1], distinct=len(counts)))
    return dict(k=k, J=J, odd_add=c, planted=planted, cells=X*N, bands=bands)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    if not __debug__:
        p.error("Assertions are required.")
    args = p.parse_args()
    assert 2**3 < 3**2 and 3**5 < 2**8
    assert 9**320 < 8**320 * 2**59
    assert 15**10 > 8**10 * 2**9
    data = dict(passage=[passage(k, 8) for k in (24, 32, 48, 64, 96, 128)],
                tables=[snapshot(k, c, plant) for k in (10, 12, 14, 16, 18)
                        for c, plant in ((1, False), (-1, False), (5, False), (1, True))])
    if args.check:
        assert json.loads(OUT.read_text()) == data
        print(len(data["tables"]), "snapshots, 4 entrywise comparisons,",
              sum(a["triples"] for a in data["passage"]), "three-clock alignments passed")
    else:
        OUT.write_text(json.dumps(data, indent=2)+"\n")
        for row in data["tables"][-4:]:
            print(row)


if __name__ == "__main__":
    main()
