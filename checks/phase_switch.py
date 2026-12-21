"""Exact tests for high-precision jumps. No external packages are needed."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "evidence" / "phase-switch.json"


def v3(a):
    assert a != 0
    p = 0
    while a % 3 == 0:
        p += 1
        a //= 3
    return p


def odd_path(x, steps, plus=1):
    path = [x]
    gaps = []
    for _ in range(steps):
        z = 3*x + plus
        g = (z & -z).bit_length() - 1
        x = z >> g
        assert g > 0 and x % 2
        gaps.append(g)
        path.append(x)
    return path, gaps


def periodic(w):
    g = b = 0
    for j in w:
        b = 3*b + (1 << g)
        g += j
    return Fraction(b, 3**len(w) - 2**g)


def phases(w):
    z = periodic(w)
    p = []
    for g in w:
        p.append(z)
        z = (3*z-1) / (1 << g)
        assert z.denominator % 2 and z.numerator % 2
    assert z == p[0]
    return p


def pullback(w, y, j, gamma, A):
    z = periodic(w)
    D = z.denominator
    assert (z-y[j]).numerator % (3**A) == 0
    assert w[-1] != gamma[j-1]
    C = max(y)
    bound = C * (D + abs(z.numerator))
    seen = set()
    for h in range(A+1):
        assert (z-y[(j-h) % len(y)]).numerator % (3**(A-h)) == 0
        p = D*z
        assert p.denominator == 1 and p % 2 and abs(p) <= bound
        assert p not in seen
        seen.add(p)
        z = ((1 << gamma[(j-h-1) % len(y)])*z + 1)/3
    assert A <= bound <= 2*C*3**sum(w)

def repetitions(limit=512):
    count = hist = 0
    by_ref = []
    best = None
    for gamma in [[1], [1, 2], [1, 2, 1, 1, 2], [3, 1, 1, 1, 1]]:
        y = phases(gamma)
        assert min(y) >= 1
        here = 0
        for start in range(1, limit, 2):
            path, gaps = odd_path(start, 35)
            for j, z in enumerate(y):
                marks = [(i, v3(u*z.denominator+z.numerator))
                         for i, u in enumerate(path) if i and gaps[i-1] != gamma[j-1]]
                count += len(marks)
                for i, (r, a) in enumerate(marks):
                    for t, b in marks[i+1:]:
                        A = min(a, b)
                        if not A:
                            continue
                        w = gaps[r:t]
                        pullback(w, y, j, gamma, A)
                        if gamma == [1]:
                            assert sum(w) > A
                        cand = [A, -sum(w), start, r, t, gamma, j]
                        if best is None or cand > best:
                            best = cand
                        here += 1
            hist += 1
        by_ref.append(dict(word=gamma, pairs=here))
    return dict(tested_orbit_reference_pairs=hist, mismatched_marks=count,
                pairs=by_ref, highest_A_example=best)


def prescribed(A):
    # Make a genuine high match to 5, using a different final gap.
    gamma = [2, 1]
    y = phases(gamma)
    j = y.index(5)
    z, rev = 5, []
    for h in range(A):
        g = 6 if h == 0 else 1
        while (2**g*z+1) % 3 or ((2**g*z+1)//3) % 3 == 0:
            g += 1
        z = (2**g*z+1)//3
        rev.append(g)
    w = rev[::-1]
    pullback(w, y, j, gamma, A)
    # Force three copies on a positive orbit. For x=-u the chart has sign -1.
    D = 1 << (1+3*sum(w))
    z = periodic(w)
    u = (-z.numerator * pow(z.denominator, -1, D)) % D
    path, gaps = odd_path(u, 3*A)
    assert gaps == 3*w
    records = []
    for r in (A, 2*A, 3*A):
        assert gaps[r-1] != gamma[j-1] and (path[r]+5) % 3**A == 0
        records.append(v3(path[r]+5))
    return dict(A=A, G=sum(w), period=w, start=str(u), valuation=records)


def five_laps(k):
    gamma = [3, 2, 6, 1] + [2, 1]*k
    y = phases(gamma)
    o = len(y)
    d = y[0].denominator
    ys = [int(v*d) for v in y]
    assert all(a == b*d for a, b in zip(ys, y))
    den = 3**o - 2**sum(gamma)
    x, rem = divmod(16913*64*den+281*8**k, 15552*(den//d))
    assert not rem and 6*x <= 3*ys[-4] + d
    orbit, gaps = odd_path(x, 10*k+28, -d)
    assert not set(orbit[:-1]).intersection(ys)
    assert orbit[-1] == ys[4] and (len(gaps)-4) % o == 4
    assert max(ys) <= 400*d
    exponents = []
    bad = []
    for r, u in enumerate(orbit[:-1]):
        precision = [v3(u-z) for z in ys]
        exponents.append(max(precision))
        m = max((a for i, a in enumerate(precision)
                 if r and gaps[r-1] != gamma[i-1]), default=0)
        bad.append(m)
        if r and exponents[-1] > exponents[-2]+1:
            assert m == exponents[-1]
    return dict(k=k, o=o, n=len(gaps), max_precision=max(exponents),
                max_mismatch=max(bad), visits_at_half=sum(2*i >= o for i in exponents),
                mismatches_at_half=sum(2*i >= o for i in bad))


def controls():
    A = 12
    # In 3u-1, the gap-2 chart fixes -1, breaking the separation.
    path, gaps = odd_path(32*3**A-1, 2, -1)
    assert gaps == [2, 2] and all((u+1) % 3**A == 0 for u in path)
    # At 3u+5 the next state is (3u+5)/2^g, so scaling by 5 restores
    # the original formula only on the matching reference -5.
    u = 2**(A+1)-1
    p, g = odd_path(u, A)
    p5, g5 = odd_path(5*u, A, 5)
    assert g5 == g == [1]*A
    assert all(a*5 == b and (a+1) % 3**r == 0 and (b+5) % 3**r == 0
               for r, (a, b) in enumerate(zip(p, p5)))
    assert all((b+1) % 3 for b in p5[1:])
    # Plant one change at the gap-1 fixed phase. A fabricated alternation
    # of references can mimic jumps; it is not a reference cycle.
    fake = [Fraction(1), Fraction(1)]
    assert (3*fake[0]-1)/4 != fake[1]
    return dict(minus_one_path=path, minus_one_gaps=gaps, A=A,
                plus_five_ordinary_matches=sum((u+1) % 3 == 0 for u in p5[1:]),
                plus_five_rescaled_matches=len(g5), planted_cycle_rejected=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    a = parser.parse_args()
    data = dict(repeats=repetitions(), crafted=[prescribed(t) for t in [3, 10, 32, 64]],
                examples=[five_laps(k) for k in (65, 80, 100)], controls=controls())
    text = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if a.check:
        assert OUT.read_text(encoding="utf-8") == text
        print("phase switches verified")
    else:
        OUT.write_text(text, encoding="utf-8")
        print(data["repeats"], data["examples"])


if __name__ == "__main__":
    main()
