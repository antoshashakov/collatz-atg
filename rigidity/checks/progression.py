"""Integer branch tests for the arbitrary-progression Hankel argument."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def move(x):
    return (3*x+1)//2 if x % 2 else x//2


def power_move(x, clock):
    for _ in range(clock):
        x = move(x)
    return x


def order_unit(r, d):
    if d == 1:
        return 1
    for k in range(1, d+1):
        if pow(r, k, d) == 1:
            return k
    raise ValueError("multiplier must be invertible")


def charts(a, step):
    u = s = 0
    c = a
    d = step
    while d % 2 == 0:
        u += 1
        d //= 2
        s += c % 2
        c = move(c)
    while d % 3 == 0:
        s += 1
        d //= 3
    h = order_unit(3*pow(4, -1, d), d)
    blocks = 0 if d == 1 else 1+(d-2)*h
    table = {}
    for changes in range(d):
        start, stride, check, base = 0, 1, c, 3**s*d
        for j in reversed(range(blocks)):
            pair = (0, 1) if j % h == 0 and j//h < changes else (1, 0)
            for bit in pair:
                branch = (bit-check) % 2
                start += stride*branch
                stride *= 2
                check += base*branch
                assert check % 2 == bit
                check = move(check)
                base *= 3**bit
        assert stride == 2**(2*blocks)
        assert base == 3**(s+blocks)*d
        for t in [0, 1, 17]:
            assert power_move(a+step*(start+stride*t), u+2*blocks) == check+base*t
        table[check % d] = (start, check)
    assert len(table) == d
    return u, d, blocks, s+blocks, table


def case(a, step, copies, exhaustive):
    u, d, k, s, table = charts(a, step)
    m = copies*order_unit(3*pow(2, -1, d), d)
    v = 3**(s+m)
    period = 2*(v//3)
    ell = m+(period if exhaustive else 43)
    count = 0
    sample = None
    seen = set()
    for residue, (r, c) in table.items():
        for h in range(ell-m):
            # Construct a representative with this trailing halving count.
            x0 = (pow(2, -h, v)*(3**m*pow(2, -m, v)-1)+3**m*pow(2, -ell, v)*c) % v
            x1 = (pow(2, -ell, d)*3**m*c) % d
            x = x0+v*((x1-x0)*pow(v, -1, d) % d)
            assert x % 3 and x not in seen
            seen.add(x)
            assert (pow(2, ell, d)*pow(3, -m, d)*x) % d == residue
            x += d*v*(max(a, step)+2)
            p = 2**(ell-m-h)*(2**m*((2**h*x+1)//3**m)-1)
            assert (p-c) % (3**s*d) == 0 and p > c
            assert power_move(p, ell) == x
            n = r+2**(2*k)*((p-c)//(3**s*d))
            assert power_move(a+step*n, u+2*k+ell) == x
            next_x = x+d*v
            assert power_move(a+step*(n+2**(2*k+ell)), u+2*k+ell) == next_x
            if sample is None:
                sample = {"target_x": str(x), "sample_index": str(n),
                          "clock": u+2*k+ell, "trailing_half_steps": h}
            count += 1
    if exhaustive:
        assert count == 2*v//3*d
    return {"start": a, "step": step, "coprime_factor": d, "blocks": k,
            "s": s, "m": m, "ell": ell, "unit_residues": period*d,
            "checks": count, "all_unit_residues": exhaustive, "example": sample}


def suite():
    return {
        "method": "forced binary prefix, modular swap, ordinary integer inverse and paired endpoints",
        "examples": [case(a, d, m, full) for a, d, m, full in [
            (1, 1, 1, True), (5, 2, 2, True), (13, 6, 2, True),
            (7, 9, 2, True), (4, 5, 1, False), (35, 84, 1, False),
            (111, 11, 1, False)]]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with Python assertions enabled")
    data = suite()
    if args.check:
        file = Path(__file__).resolve().parents[1] / "evidence" / "progression.json"
        if data != json.loads(file.read_text(encoding="utf-8")):
            raise SystemExit("Progression evidence differs")
        print("OK:", sum(t["checks"] for t in data["examples"]), "paired progression lifts")
    else:
        print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
