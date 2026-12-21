"""Directed integer enclosures and exact mass checks for positive ternary traces."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12


def logs():
    # c = ln(4/3)/2 = atanh(1/7).
    lower = sum(F(1, i*7**i) for i in range(1, 25, 2))
    upper = lower + F(49, 25*48*7**25)
    return lower*SCALE//1, upper*SCALE//1+1


def row(old, den):
    """Geometric trit atoms using the doubling permutation of the units."""
    M = 3*len(old)
    period = 2*(M//3)
    divisor = 2**period - 1
    q = [0]*M

    def term(y):
        return 3*old[((2*y-1)//3) % len(old)] if y % 3 == 2 else 0

    # p(y) = p(2y mod M)/2 + term(y)/(2 den)
    f, y = 0, 1
    for i in range(period):
        f = 2*f + term(y)
        y = (2*y) % M
    assert y == 1
    y, current = 1, f
    for i in range(period):
        assert current > 0 and q[y] == 0
        q[y] = current
        current = 2*current - divisor*term(y)
        y = 2*y % M
    assert y == 1 and current == f
    new_den = den*divisor
    assert sum(q) == M*new_den
    for z, s in enumerate(old):
        assert sum(q[z::M//3]) == 3*s*divisor
    if M <= 243:
        # Direct gap classes, including e = period.
        for y in range(M):
            exact = 0
            for e in range(1, period+1):
                u = (pow(2, e, M)*y-1) % M
                if u % 3 == 0:
                    exact += (3*old[u//3]) << (period-e)
            assert q[y] == exact
    return q, new_den


def enclosure(q, den, cutoff):
    # Values are integer lower/upper numerators with common denominator SCALE.
    total = 0
    for y in range(1, cutoff+1, 2):
        total += (SCALE*q[y % len(q)]) // (den*y*(3*y+1))
    return [total, total+(cutoff+1)//2]


def moment(q, den):
    M = len(q)
    # First period and enough further periods to make the remaining sum small.
    periods = max(1, (10**4+M-1)//M)
    lo, hi = enclosure(q, den, 2*M*periods-1)
    # For a>=periods, total density M and y>=2Ma.
    # Sum ≤ (1+1/periods)/(12*M*periods).
    tail = F(periods+1, 12*M*periods*periods)*SCALE
    return [lo, hi+tail//1+1]


def period_test(q, den, count):
    M = len(q)
    value = sum((SCALE*(q[y % M]-den)) // (y*den) for y in range(1, 2*M*count, 2))
    return [value, value+count*M]


def column(q, den, n, delta):
    M = len(q)
    # The omitted signed periods have absolute mass discrepancy <= 1/a².
    count = max(2, (10**4+M-1)//M)
    lo, hi = period_test(q, den, count)
    remainder = F(count+1, count*count)*SCALE
    lo -= remainder//1+1
    hi += remainder//1+1
    assert max(lo, delta[0]) <= min(hi, delta[1])
    return {"n": n, "modulus": M, "denominator_bits": den.bit_length(),
            "density_at_one": [SCALE*q[1 % M]//den, SCALE*q[1 % M]//den+1],
            "low_K_31": enclosure(q, den, 31), "K": moment(q, den),
            "I_via_difference": delta, "I_direct": [lo, hi],
            "first_signed_period": period_test(q, den, 1)}


def enclose_deeper(q, den, last):
    # Use Q units, rounded down at each inverse of a doubling step.
    from array import array
    Q = 1 << 44
    old = array("Q", ((v*Q)//den for v in q))
    error = 1
    assert len(old) == 3**8
    rows = []
    for n in range(9, last+1):
        M = len(old)*3
        period = 2*(M//3)
        assert 3**n * Q < 2**period
        p = array("Q", [0])*M
        z, f = 1, 0
        # p(1) <= M. First circuit loses <1 Q-unit of initial error.
        for _ in range(period):
            assert z % 3
            y = (z+M)//2 if z & 1 else z//2
            f = (f + (3*old[((2*y-1)//3) % len(old)] if y % 3 == 2 else 0))//2
            z = y
        assert z == 1
        for _ in range(period):
            y = (z+M)//2 if z & 1 else z//2
            f = (f + (3*old[((2*y-1)//3) % len(old)] if y % 3 == 2 else 0))//2
            p[y] = f
            z = y
        # The accumulated transfer and rounding lose <=3 error + 2.
        error = 3*error+3
        assert z == 1 and sum(p) <= M*Q <= sum(p)+M*error
        lo, hi = moment(p, Q)
        hi += SCALE*error//Q+1  # sum over y of 1/[y(3y+1)] < 1
        il, ih = period_test(p, Q, 1)
        # sum_{y<2M} 1/y <= 1 + ceil(log_2(2M))
        ih += SCALE*error*((2*M).bit_length()+1)//Q+1
        rows.append({"n": n, "Q": Q, "max_error_units": error,
                     "K": [lo, hi], "first_signed_period": [il, ih]})
        old = p
    return rows


def controls():
    # Positive inverse at y=1, e=1 for the +5 law would require x=-1.
    assert 3*(-1)+5 == 2
    # In the -1 dynamics, the same gap gives the expanding weight 3/2 at 1.
    assert 3*1-1 == 2
    # A terminal planted at 5 erases the genuine positive branch into 1.
    assert 3*5+1 == 2**4
    return {"shift_plus_5_at_y_1_gap_1": -1, "minus_1_weight_at_depth_13":
            str(F(3, 2)**13), "plant_5_missing_mass_in_rho_1_at_1": str(F(3, 16))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required.")
    c0, c1 = logs()
    q, den = [1], 1
    delta = [0, 0]
    rows = []
    for n in range(9):
        if n:
            q, den = row(q, den)
        item = column(q, den, n, delta)
        rows.append(item)
        lo, hi = item["K"]
        delta = [delta[0]+c0-hi, delta[1]+c1-lo]
    body = {"scale": SCALE, "half_log_4_over_3": [c0, c1], "traces": rows,
            "enclosures": enclose_deeper(q, den, 13), "controls": controls()}
    if args.check:
        assert json.loads(OUT.read_text(encoding="utf-8")) == body
        print("Verified 14 reciprocal traces, 8 exact trit laws and 5 direct gap replays.")
    else:
        OUT.write_text(json.dumps(body, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
