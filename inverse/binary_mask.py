"""Exact stay-bit, first-exit, and masked-fit checks using integer bitsets."""

from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import json

from volume import binary_rank, T


def pack(flags):
    bits = bytearray((len(flags)+7)//8)
    for i, x in enumerate(flags):
        if x:
            bits[i//8] |= 1 << (i % 8)
    return int.from_bytes(bits, "little")


def stay_table(L, shift, plant):
    status = bytearray(L+1)  # 0 unknown, 1 exits, 2 stays
    if plant:
        status[plant] = 1
    for n in range(1, L+1):
        if status[n]:
            continue
        x = n
        path = []
        while x <= L and not status[x]:
            path.append(x)
            status[x] = 3
            x = T(x, shift)
        ans = 1 if x > L or status[x] == 1 else 2
        for x in path:
            status[x] = ans
    return status


def make_table(k, shift, plant):
    X, N = 1 << k, 1 << (k-5)
    L = 3*X
    status = stay_table(L, shift, plant)
    size = X+N-1
    delayed = bytearray(size)
    stay = bytearray(size)
    exits = bytearray(size)
    active = [set() for _ in range(k+1)]
    late = beyond = defects = 0
    for i in range(size):
        n = X+i
        v, odd, old = n, 0, []
        stay[i] = int(status[n] == 2)
        for t in range(1, k+1):
            odd += v % 2
            v = T(v, shift)
            if not exits[i] and v > L:
                exits[i] = t
                active[t].add(n % (1 << t))
                if shift == 1:
                    # h=log2(3). First crossing imposes log2 slopes in (h−2,h+1).
                    assert 3*2**t < 4*3**odd < 24*2**t
                    assert all(3**s <= 3*2**j for j, s in enumerate(old, 1))
            if not exits[i]:
                old.append(odd)
        delayed[i] = int(v <= L and status[v] == 2)
        defects += (int(stay[i]) != delayed[i]*(not exits[i]))
        if not stay[i] and not exits[i]:
            weight = min(i+1, N, X+N-1-i)
            late += weight
            for _ in range(5*k):
                if v > L:
                    break
                v = T(v, shift)
            beyond += weight*(v <= L)
    masks = [pack([z == t for z in exits]) for t in range(1, k+1)]
    return X, N, L, status, masks, [len(s) for s in active[1:]], pack(delayed), pack(stay), late, beyond, defects


def rank_terms(N, m, p=None):
    for t in range(1, m+1):
        r = 1 << ((m+t)//2)
        if p is not None:
            r = max(r, 1 << max(0, p-(4*t*(t+1)-1).bit_length()))
        assert r <= N and r % (1 << t) == 0
        yield t, r, N//r


def trial(k, data, m, p=None):
    X, N, L, _, masks, active, g, f, late, beyond, defects = data
    rowmask = (1 << X)-1
    layers = list(rank_terms(N, m, p))
    missing_bound = sum(F(2*(w-1)*active[t-1], X) for t, _, w in layers)
    missing_bound += sum(F(active[t-1], 2**t) for t in range(m+1, k+1))
    rank = sum(r for _, r, _ in layers)
    r0 = (1 << p) if p is not None else 1
    width = N//r0
    rank += r0
    assert rank <= (3*2**m if p is None else 2*r0)
    true_exit = sum(masks)
    mask_error = z_error = base_error = terminal = late_count = 0
    for j in range(N):
        seen = masked_g = 0
        truth = rowmask & (f >> j)
        full_g = rowmask & (g >> j)
        for t, r, w in layers:
            lo = j - (((j >> t) % w) << t)
            hi = lo + ((w-1) << t)
            M = masks[t-1]
            C = (M >> lo) & (M >> hi) & rowmask
            assert 0 <= lo <= j <= hi < N and not (C & seen)
            assert not (C & ~(M >> j))
            seen |= C
            masked_g |= C & (g >> lo)
            if p is not None:
                terminal += ((M >> j) & (full_g ^ (g >> lo)) & rowmask).bit_count()
        P = rowmask ^ ((true_exit >> j) & rowmask)
        U = rowmask ^ seen
        assert not (P & ~U)
        mask_error += (P ^ U).bit_count()
        late_count += (P ^ truth).bit_count()
        if p is None:
            z_error += (U ^ truth).bit_count()
        else:
            base = (g >> ((j//width)*width)) & rowmask
            base_error += (full_g ^ base).bit_count()
            # Square (truth − base + masked_g), using the signed cross term.
            z_error += (truth ^ base).bit_count() + masked_g.bit_count()
            z_error += 2*((truth & masked_g).bit_count()-(base & masked_g).bit_count())
    assert F(mask_error,X*N) <= missing_bound and late_count == late
    if p is None:
        assert z_error == mask_error + late_count
    elif defects == 0:
        assert z_error <= 2*(base_error + terminal + mask_error)
    return {"rank_budget": rank, "m": m, "base_width": width if p is not None else None,
            "mask_squared_error": mask_error, "active_bound_for_fraction": str(missing_bound),
            "actual_squared_error": z_error, "base_cost": base_error,
            "terminal_cost_sum": terminal}


def sample(k, data, shift):
    X, N, L, status = data[:4]
    B, d, u = 4, 5, 1
    Y = X//B
    offsets = list(range(u, Y//32, 1 << d))
    groups = {}
    rows = 0
    for n in range(5*Y//4, 5*Y//4+256):
        a, s = n+u, 0
        for _ in range(d):
            s += a % 2
            a = T(a, shift)
        word = 0
        survives = True
        for i, j in enumerate(offsets):
            x = B*(n+j)
            for _ in range(2+d):
                if x > L:
                    survives = False
                    break
                x = T(x, shift)
            if not survives:
                break
            assert x == a+3**s*i
            for _ in range(k-2-d):
                if x > L:
                    survives = False
                    break
                x = T(x, shift)
            if x > L or not survives:
                survives = False
                break
            assert status[B*(n+j)] == status[x]
            word |= int(status[x] == 2) << i
        if survives:
            rows += 1
            groups.setdefault(s,[]).append(word)
    return {"B": B, "d": d, "common_residue": u, "columns": len(offsets),
            "surviving_rows": rows,
            "ranks_by_odd_count": {str(s): binary_rank(gr) for s, gr in sorted(groups.items())}}


def report():
    out = []
    for k, shift, plant in ((17, 1, None), (16, -1, None), (16, 5, None), (16, 1, 5)):
        data = make_table(k, shift, plant)
        X, N, L, _, _, active, _, _, late, beyond, defects = data
        if plant is None:
            assert defects == 0
        p = k-10
        item = {"X": X, "N": N, "L": L, "shift": shift, "planted_terminal": plant,
                "active_residues": active, "late_cells": late,
                "late_surviving_six_k": beyond, "delay_defects": defects,
                "binary": [trial(k, data, m) for m in (2, 4, 6, 8)],
                "layers": [trial(k, data, a-4, a) for a in (p, p-1)]}
        if not plant:
            item["sample"] = sample(k, data, shift)
        out.append(item)
    return out


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    path = Path(__file__).with_suffix(".json")
    result = json.dumps(report(), indent=2) + "\n"
    if parser.parse_args().check:
        if path.read_text(encoding="utf-8") != result:
            raise SystemExit("binary_mask.json differs")
        print("binary mask checks passed")
    else:
        path.write_text(result, encoding="utf-8")
