"""Check the all-lifts alternating harmonic trace with integer certificates."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve()
OUT = HERE.parents[1] / "evidence" / "alternating_trace.json"
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parents[2] / "inverse"))
from harmonic_trace import row

SCALE = 10**12


def sign(y):
    return 1 if y & 1 else -1


def ulift(x):
    a = 3*x + 1
    e = (a & -a).bit_length()-1
    return a >> e, e


def endpoints(tab, den):
    # Exact integer floor enclosure of the first period.
    m = len(tab)
    partial = sum(SCALE*sign(y)*tab[y % m]//(y*den) for y in range(1, m+1))
    # Group positive representatives by residue.  Use Euler transformation
    # of their alternating tails. For s=y/m, 1/(s+i) has nonnegative
    # alternating differences with magnitude bounded by 1/s.
    lo = 0
    terms = 46 if m <= 729 else 28
    for y in range(1, m+1):
        a, b = tab[y % m]*SCALE, den*y
        for i in range(terms):
            b *= 2
            lo += sign(y)*a//b
            a *= m*(i+1)
            b *= y+m*(i+1)
    # The omitted geometric proportion is <= 2^-terms times
    # sum_y tab[y]/(den*y), which is at most m.
    err = m*terms + (m*SCALE >> terms)+1
    return {"first_period": [partial, partial+m],
            "full_series": [lo-err, lo+err]}


def shifts(old, den, new, new_den):
    # Sum the branch law at every 1 <= y <= M, including evens.
    # Truncation at b=64 gives an explicit one-sided bound, since
    # sum_{b>64}3*2^-b=3*2^-64.
    m = len(new)
    assert new_den % den == 0
    for y in range(1, m+1):
        total = 0
        for b in range(1, 65):
            x, rem = divmod((y << b)-1, 3)
            if rem:
                continue
            assert x > 0 and x & 1
            u, e = ulift(x)
            assert b <= e and u << (e-b) == y
            total += 3*old[x % len(old)] << (64-b)
        difference = (new[y % m] << 64)-total*(new_den//den)
        assert 0 <= difference <= 3*max(old)*(new_den//den)
    # Pair trit translates, and verify that multiple dyadic lifts
    # of the same input end on exactly one odd output.
    for x in range(1, 2*m, 2):
        u, e = ulift(x)
        assert sum(sign(u << j) for j in range(e)) == 2-e
        assert u << (e-1) <= 3*m
    return m


def extra_row(old, den):
    # Two reverse circuits with Q = SCALE arithmetic. The rounded
    # predecessor row loses <= 1 unit, each recurrence rounds down,
    # and the initial error from replacing the start by zero is
    # <= 2^9*SCALE, geometrically attenuated by the first circuit.
    m = 3*len(old)
    period = 2*len(old)
    assert 2**9 * SCALE < 2**period
    low = [v*SCALE//den for v in old]
    z, val = 1, 0
    out = [0]*m
    for _ in range(2*period):
        y = (z + m*(z & 1))//2
        add = 3*low[((2*y-1)//3) % len(low)] if y % 3 == 2 else 0
        val = (val + add)//2
        out[y], z = val, y
    # <= 3 + 2 + 1 units. The alternating series in each residue
    # has magnitude at most the first reciprocal.
    err = 6*(1+m.bit_length())
    assert z == 1 and sum(out) <= m*SCALE <= sum(out)+6*m
    e = endpoints(out, SCALE)
    for enclosure in e.values():
        enclosure[0] -= err
        enclosure[1] += err
        assert enclosure[0] > 0
    return {"n": 9, **e}


def path_sums():
    out = {}
    for x in (1, 3, 5, 27, 703, 871):
        u = x
        w = Q(1)
        v = Q(0)
        for i in range(120):
            t, e = ulift(u)
            w *= Q(3*u, 3*u+1)
            v += (2-e)*w
            u = t
        out[str(x)] = {"vertex_120": u, "W_120": str(w), "signed_sum": str(v)}
    assert ulift(1) == (1, 2)
    # a positive state that hits the fixed point still contributes a
    # strictly positive initial charge
    assert ulift(3) == (5, 1) and Q(9, 10) > 0
    assert ulift(5) == (1, 4)
    return out


def certificate():
    old, den = [1], 1
    traces = []
    checks = 0
    for n in range(9):
        if n:
            new, d = row(old, den)
            checks += shifts(old, den, new, d)
            old, den = new, d
        traces.append({"n": n, **endpoints(old, den)})
    traces.append(extra_row(old, den))
    assert 3*1-1 == 2 and 3*(-1)+5 == 2
    return {"scale": SCALE, "rows": traces, "rows_with_branch_checks": checks,
            "finite_sign_controls": path_sums(),
            "other_odd_rules": {"3x-1_at_1": "3/2", "3x+5_source_of_2": -1,
                                "plant_5_deleted_list": [1, 2, 4, 8]}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    data = certificate()
    if args.check:
        assert data == json.loads(OUT.read_text(encoding="utf-8"))
        print("alternating_trace checked 9 exact rows, a tenth enclosure, and 9840 lift sums")
    else:
        print(json.dumps(data, indent=2))
