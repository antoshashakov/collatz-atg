"""Verify moving-filter certificates by an independent linear solve over F_2."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from hankel import labels


def powers(d):
    x = 1
    while x <= d:
        yield x
        x *= 2


def bits(p):
    while p:
        v = p & -p
        yield v.bit_length() - 1
        p ^= v


def multiply(a, b):
    out = 0
    for i in bits(a):
        out ^= b << i
    return out


def solve_basis(polys):
    basis = {}
    for i, h in enumerate(polys):
        v = 1 << i
        while h:
            j = h.bit_length()-1
            if j not in basis:
                basis[j] = (h, v)
                break
            h ^= basis[j][0]
            v ^= basis[j][1]
    return basis


def represent(basis, target):
    mask = 0
    while target:
        j = target.bit_length()-1
        assert j in basis
        target ^= basis[j][0]
        mask ^= basis[j][1]
    return mask


def certificate(p, d):
    assert d > 0 and d & (d-1) == 0 and p & 1 and p.bit_length() <= d
    augmented = p ^ (p << 1)
    offsets = [(a, j) for a in powers(d)
               for j in range(2*d//a)
               if (8*j+5)*a < 16*d]
    merges = [(1 << ((8*j+4)*a)) | (1 << ((8*j+5)*a)) for a, j in offsets]
    shifts = 16*d - (augmented.bit_length()-1)
    cols = [augmented << i for i in range(shifts)] + merges
    basis = solve_basis(cols)
    out = []
    for r in range(8):
        target = (1 << (r*d)) | (1 << ((r+1)*d))
        mask = represent(basis, target)
        q = mask & ((1 << shifts)-1)
        mask >>= shifts
        w = q ^ (q << 1)
        assert w.bit_count() % 2 == 0 and w.bit_length() <= 16*d
        check = multiply(p, w)
        selected = []
        for i in bits(mask):
            check ^= merges[i]
            selected.append(offsets[i])
        assert check == target
        if r == 4:
            # The collision itself suffices. Do not charge any residuals.
            w = 0
            selected = [(d, 0)]
        out.append((w, selected))
    return out


def dot(p, row, offset):
    return sum(row[offset + i] for i in bits(p)) % 2


def trajectory_check(full_mask, d, x, detail):
    lead = (full_mask & -full_mask).bit_length() - 1
    p = full_mask >> lead
    rule = certificate(p, d)
    # All queried edges are internal at this cap. No timeout is called escape.
    cap = 4*d*(x+16)
    f = [int(code != 0) for code in labels(cap, 1)]
    adjacent = sum(f[t] != f[t+1] for t in range(x, 2*x))
    lo, hi = d*x-d, 2*d*x+8*d
    assert lo >= 1 and hi + d < cap
    residuals = []
    for constant in (0, 1):
        e = [0]*lo + [dot(full_mask, f, i) ^ constant for i in range(lo, hi)]
        residuals.append(sum(e))
        for j in range(x//8, x//4):
            for r, (w, _) in enumerate(rule):
                left = f[8*j+r] ^ f[8*j+r+1]
                assert dot(w, e, 8*j*d-lead) == left
        assert adjacent <= 14*sum(e)
    out = {"D": d, "X": x, "input_taps": list(bits(full_mask)),
           "adjacent_changes": adjacent, "residuals_by_constant": residuals}
    if detail:
        out["identities"] = [
            {"r": r, "W_taps": list(bits(w)),
             "merges_a_j": [list(pair) for pair in selected]}
            for r, (w, selected) in enumerate(rule)]
    return out


def suite():
    counts = {}
    for d in [1, 2, 4, 8]:
        count = 0
        for p in range(1, 1 << d, 2):
            count += len(certificate(p, d))
        counts[str(d)] = count
    # A dense example with high multiplicity at 1 and a second primary factor.
    z = 1
    for _ in range(9):
        z = multiply(z, 3)
    z = multiply(z, 0b10011)
    return {
        "method": "binary elimination on the proposed tap set, then direct polynomial identity checks",
        "identities_all_odd_masks_by_D": counts,
        "trajectories": [trajectory_check(p, d, 64, detail) for p, d, detail in [
            (0b1, 1, False), (0b10, 2, False), (0b1110, 4, False),
            (0b10110111, 8, True), (z << 1, 16, True), ((1 << 31) | 1, 32, False)
        ]]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with Python assertions enabled")
    data = suite()
    if args.check:
        file = Path(__file__).resolve().parents[1] / "evidence" / "moving_filter.json"
        if data != json.loads(file.read_text(encoding="utf-8")):
            raise SystemExit("Moving-filter evidence differs")
        print("OK:", sum(data["identities_all_odd_masks_by_D"].values()),
              "binary polynomial identities and", len(data["trajectories"]), "cap examples")
    else:
        print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
