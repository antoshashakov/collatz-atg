"""Integer filters, first-mark comparisons and finite positive representatives."""
import argparse
import json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from harmonic_trace import row

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12


def step(x, shift=1):
    return (3*x+shift)//2 if x & 1 else x//2


def elementary(y, h):
    if y & 1:
        return (1 << h)-1
    return -(1 << h) if y % (2 << h) else 0


@lru_cache(None)
def test(y, h, D, gate=0, shift=1):
    """Signed numerator at common denominator 2**h. Gate zero means unbounded."""
    for _ in range(D):
        y = step(y, shift)
    odd, j = None, None
    for i in range(h):
        if y & 1:
            odd, j = y, h-i
        y = step(y, shift)
    if not odd or gate and odd > gate:
        return 0
    return ((1 << h)-(1 << (j-1)))*(1 if y & 1 else -1)


def gap(x, shift=1):
    a = 3*x+shift
    e = (a & -a).bit_length()-1
    return e, a >> e


def charge(e, h):
    return ((2-min(e, h+1)) << h)-1


def filters():
    checks = 0
    for h in range(2, 5):
        assert sum(elementary(x, h) for x in range(1, (2 << h)+1)) == 0
        for D in range(6):
            m = 1 << (D+h)
            for y in range(1, m+1):
                assert test(y+m, h, D) == -test(y, h, D)
                assert test(y+2*m, h, D) == test(y, h, D)
                checks += 1
            for y in range(1, m+1):
                assert not test(2*m*y, h, D)
    return checks


def attached(path, l, h, gate):
    for j in range(1, min(l, h)+1):
        if path[l-j] & 1:
            if gate and path[l-j] > gate:
                return 0
            return ((1 << h)-(1 << (j-1)))*(1 if path[l] & 1 else -1)
    return 0


def shifts(x, h, D, gate, shift=1):
    a = x
    path = [x]
    data = []
    for _ in range(30):
        e, b = gap(a, shift)
        assert sum(elementary(b << j, h) for j in range(e)) == charge(e, h)
        for _ in range(e):
            path.append(step(path[-1], shift))
        assert path[-1] == b
        data.append((a, len(path)-e, len(path), charge(e, h) if not gate or a <= gate else 0))
        a = b
    for _ in range(D+h):
        path.append(step(path[-1], shift))
    # Direct filtered sum and the relabelled times agree after the shift.
    W = Fraction(1)
    disc, plain, largest = Fraction(0), 0, 0
    for a, lo, hi, expected in data:
        assert sum(attached(path, l, h, gate) for l in range(lo, hi)) == expected
        total = 0
        for l in range(lo, hi):
            value = test(path[l], h, D, gate, shift)
            assert value == attached(path, l+D+h, h, gate)
            total += value
        plain += total-expected
        largest = max(largest, abs(plain))
        W *= Fraction(3*a, 3*a+shift)
        disc += W*(total-expected)
    assert largest <= (2*(D+h) << h)
    if shift > 0:
        assert abs(disc) <= (2*(D+h) << h)
    return largest, disc


def verify_paths():
    records = []
    for shift in (1, -1, 5):
        count = 0
        max_ratio = Fraction(0)
        for x in (1, 3, 5, 7, 27, 97, 703, 871, 1023):
            for h in (2, 3, 5):
                for D in (0, 1, 4, 9):
                    for gate in (0, 1, 20, 250):
                        largest, disc = shifts(x, h, D, gate, shift)
                        count += 1
                        max_ratio = max(max_ratio, Fraction(largest, 2*(D+h) << h))
        records.append({"shift": shift, "paths": count,
                        "largest_unweighted_error_over_bound": str(max_ratio)})
    # The negative shift expands weights, defeating unsigned Abel bounds.
    assert Fraction(3, 2)**12 > 100
    # A true gap from marked 7 ends on the path to 5.
    x = 7
    for i in range(7):
        x = step(x)
    assert x == 5
    return records


def signed(table, den, h, D, gate, limit, simple=False):
    total = 0
    count = 0
    for y in range(1, limit+1):
        s = elementary(y, h) if simple else test(y, h, D, gate)
        a = s*table[y % len(table)]
        q, r = divmod(SCALE*a, y*den*(1 << h))
        total += q
        count += bool(r)
    return [total, total+count]


def samples():
    table, den = [1], 1
    result = []
    for depth in range(1, 9):
        table, den = row(table, den)
        n = depth-1
        if n == 0:
            continue
        x = (3**n) >> n
        # ceil((3/2)**d) is an admissible integer gate.
        d = (n+1)//2
        Y = (3**d + (1 << d)-1) >> d
        result.append({"n": n, "first_trit_period": len(table),
                       "growth_cutoff": x, "d": d, "gate": Y,
                       "elementary_h2": signed(table, den, 2, 0, 0, len(table), True),
                       "h2_D1": signed(table, den, 2, 1, 0, len(table)),
                       "h2_D1_cut": signed(table, den, 2, 1, 0, x),
                       "h2_D1_gate": signed(table, den, 2, 1, Y, 8*Y)})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    body = {"scale": SCALE, "filter_tests": filters(), "path_tests": verify_paths(),
            "samples": samples()}
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified dyadic signs, clipped gaps, shifted gates and finite trit tests.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
