"""Rank-budgeted phase copies for an arbitrary common finite cap.

Bitsets store entire columns exactly. A second direct implementation checks
the integral squared errors at the smallest window.
"""
from __future__ import annotations
import argparse
from math import comb
from pathlib import Path
import json

OUTPUT = Path(__file__).resolve().parents[1] / "evidence" / "layers.json"


def step(x, add):
    return (3*x+add)//2 if x & 1 else x//2


def make_oracle(limit, add, plant):
    # live=0 represents exit. Live outcomes 1 and 2 record hitting 1 and
    # entering some other cycle respectively.
    solved = {1: 1}
    if plant:
        solved[plant] = 2

    def end(x):
        path = set()
        while x <= limit and x not in solved and x not in path:
            path.add(x)
            x = step(x, add)
        code = 0 if x > limit else solved.get(x, 2)
        for y in path:
            solved[y] = code
        return code
    return end


def integer_bits(seq):
    buf = bytearray((len(seq)+7)//8)
    for i, v in enumerate(seq):
        if v:
            buf[i >> 3] |= 1 << (i & 7)
    return int.from_bytes(buf, "little")


def ref(j, t, w):
    return j - ((j >> t) % w << t)


def weights(n, mode):
    if mode == "uniform":
        # Finite optimization. The bound for general k uses "series".
        d = max((t for t in range(1, n.bit_length())
                 if (32 << (t-1).bit_length()) << t <= n), default=0)
        return [32] + [32 << (d-1).bit_length()] * d
    out = [32]
    k = n.bit_length()+4
    for t in range(1,k-12):
        w = min(64 << (t*(t+1)-1).bit_length(), 256 << ((k-t-13)//2))
        out.append(w)
    return out


def live_error(k, widths, live, future, stopped, mask_list, check_marks, faults):
    X = 1 << k
    n = X//32
    d = len(widths)-1
    full = (1 << X)-1
    layer = [future]+[future & mask_list[t] for t in range(1, d+1)]
    rank_cost = 0
    for t, w in enumerate(widths):
        assert n % (w << t) == 0
        count = len({ref(j,t,w) for j in range(n)})
        assert count == n//w
        rank_cost += count
    assert rank_cost <= n//16
    sse = baseline = oracle = prefix_err = omitted = upper_tail = premature = 0
    drift, phase_diff = [0]*(d+1), [0]*(d+1)
    for j in range(n):
        a = (live >> j) & full
        base = (future >> ref(j,0,widths[0])) & full
        g = (future >> j) & full
        phase_diff[0] += (g ^ base).bit_count()
        # Evaluate (a - base + sum of corrections)^2 by all cross terms.
        total = (a ^ base).bit_count()
        corrections = []
        masks = []
        for t, w in enumerate(widths[1:],1):
            jj = ref(j,t,w)
            v = (layer[t] >> jj) & full
            m = (mask_list[t] >> j) & full
            m2 = (mask_list[t] >> jj) & full
            drift[t] += (m ^ m2).bit_count()
            phase_diff[t] += (m & (g ^ (future >> jj))).bit_count()
            total += v.bit_count() + 2*((a & v).bit_count()-(base & v).bit_count())
            total += 2*sum((v & u).bit_count() for u in corrections)
            corrections.append(v)
            masks.append(m2)
        assert total >= 0
        sse += total
        baseline += (a ^ ((live >> (j//16*16)) & full)).bit_count()
        oracle += (full ^ a).bit_count()
        dropped = (stopped >> j) & full
        # Approximation to the short survival indicator alone.
        pe = dropped.bit_count()
        for t, mm in enumerate(masks):
            pe += mm.bit_count() - 2*(dropped & mm).bit_count()
            pe += 2*sum((mm & u).bit_count() for u in masks[:t])
        prefix_err += pe
        later = dropped
        for t in range(1,d+1):
            later &= ~(mask_list[t] >> j)
        omitted += (later & g).bit_count()
        upper_tail += later.bit_count()
        if check_marks:
            # Direct entry sum of the signed corrections for all rows.
            assert total == sum((((a >> i) & 1) - ((base >> i) & 1)
                                + sum((v >> i) & 1 for v in corrections))**2
                               for i in range(X))
            assert pe == sum((((dropped >> i) & 1)
                             - sum((mm >> i) & 1 for mm in masks))**2
                            for i in range(X))
    # Uniform combinatorial bounds, without asymptotics or floating point.
    words = [sum(comb(t,s) for s in range(t+1) if 3**s > 2**t)
             for t in range(k+1)]
    assert all(drift[t] <= n*2*widths[t]*words[t] for t in range(1,d+1))
    assert upper_tail <= n*sum((X >> t)*words[t] for t in range(d+1,k+1))
    assert prefix_err <= (d+1)*(upper_tail+sum(drift))
    assert sse <= (2*d+3)*(omitted+sum(drift)+sum(phase_diff)+n*faults)
    return {"rank_upper":rank_cost, "copied_16_sq":baseline,
            "layered_sq":sse, "constant_one_live_sq":oracle,
            "prefix_only_sq":prefix_err, "late_prefix_exits":upper_tail,
            "omitted_live":omitted, "mask_drift":drift, "phase_changes":phase_diff}

def case(k, add, scale, plant=0):
    X, n, L = 1 << k, 1 << (k-5), scale << k
    end = make_oracle(L,add,plant)
    # Read the actual cap outcome starting at each address, then again after
    # k steps with all intermediate exits ignored for the second query.
    codes, future, phase = [], [], []
    early_plant = 0
    for x in range(X, 2*X+n-1):
        y = x
        first = 0
        planted = False
        for t in range(1,k+1):
            planted |= y == plant
            y = step(y,add)
            if not first and y > L:
                first = t
        codes.append(end(x))
        future.append(end(y))
        phase.append(first)
        early_plant += int(planted)
        if not planted:
            assert codes[-1] == (0 if first else future[-1])
    stopped = integer_bits(phase)
    masks = [0]+[integer_bits([p == t for p in phase]) for t in range(1,k+1)]
    assert sum(masks) == stopped
    out = {"k":k, "shift":add,"cap_X":scale,"plant":plant,"early_plants":early_plant,
           "cases":[]}
    for name in ("stay","cycle"):
        code = (lambda c: c > 0) if name=="stay" else (lambda c: c==2)
        actual = integer_bits(list(map(code,codes)))
        g = integer_bits(list(map(code,future)))
        faults = (actual ^ (g & ~stopped)).bit_count()
        assert faults <= early_plant and (plant or not faults)
        for rule in ("series","uniform"):
            widths = weights(n,rule)
            test = live_error(k,widths,actual,g,stopped,masks,k==12,faults)
            out["cases"].append({"label":name, "widths":widths, "rule":rule,
                                 "failed_identity_addresses":faults, **test})
    return out


def run():
    for k in range(10,257):
        n = 1 << (k-5)
        ww = weights(n,"series")
        assert sum(n//w for w in ww) <= n//16
        assert all(n % (w<<t) == 0 for t,w in enumerate(ww))
    # Verify ((1+sqrt(3))/(2sqrt(2)))^20 < 1/2 by integer arithmetic.
    a,b = 1,0
    for _ in range(20):
        a,b = a+3*b,a+b
    assert 2**29 > a and 3*b*b < (2**29-a)**2
    return [case(k,add,scale,p) for k in (12,16)
            for add,scale,p in ((1,3,0),(1,64,0),(-1,3,0),(5,3,0),(1,3,5))]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    data = run()
    if args.check:
        assert data == json.loads(OUTPUT.read_text(encoding="utf-8"))
        print("Checked 40 multilayer estimates including every offset.")
    else:
        OUTPUT.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
