"""Rational lower and upper bounds for the linear-cap coefficient. Python 3.10+."""
from fractions import Fraction as F
from itertools import product
import json

from aligned_network import require, step
from linear_anchors import label_oracle


def moments(cut):
    """Integrals of w(t) and t*w(t) below cut, with the matrix ramp weights."""
    lo, hi = F(1), F(65, 32)
    left, right = F(33, 32), F(2)
    mass = moment = F(0)
    for lower, upper, a, b in ((lo, left, 32, -32),
                               (left, right, 0, 1),
                               (right, hi, -32, 65)):
        x = min(upper, max(lower, cut))
        mass += a*(x*x-lower*lower)/2+b*(x-lower)
        moment += a*(x**3-lower**3)/3+b*(x*x-lower*lower)/2
    return mass, moment


def bounds(r, ratios):
    """Split each prefix at its unique slope maximum. Keep exact path counts."""
    ratios = [F(z) for z in ratios]
    powers = [3**a for a in range(r+1)]
    positive = [1]
    negative = [1]
    candidates = [(0, 0, 1)]
    neg_counts = [1]
    neg_moments = [F(1)]
    max_seen = max(ratios)
    for j in range(1, r+1):
        pos, neg = [0]*(j+1), [0]*(j+1)
        for a in range(j+1):
            if powers[a] > 1 << j:
                pos[a] = (positive[a-1] if a else 0)+(positive[a] if a<j else 0)
                if pos[a] and powers[a] <= max_seen*(1 << j):
                    candidates.append((j, a, pos[a]))
            else:
                require(powers[a] != 1 << j)
                neg[a] = (negative[a-1] if a else 0)+(negative[a] if a<j else 0)
        positive, negative = pos, neg
        neg_counts.append(sum(neg))
        neg_moments.append(F(sum(count*powers[a] for a, count in enumerate(neg)),
                             1 << j))
    result = {}
    for ratio in ratios:
        upper = loss = F()
        for j, a, count in candidates:
            peak = F(powers[a], 1 << j)
            if peak > ratio:
                continue
            mass, moment = moments(ratio/peak)
            upper += count*mass*neg_counts[r-j]
            loss += count*peak*moment*neg_moments[r-j]/ratio
        require(0 <= loss <= upper <= 1 << r)
        result[ratio] = ((upper-loss)/(1 << r), upper/(1 << r))
    return result


def brute(r, ratio):
    upper = loss = F()
    for bits in product((0, 1), repeat=r):
        peak = slope = F(1)
        for bit in bits:
            slope *= F(3**bit, 2)
            peak = max(peak, slope)
        mass, moment = moments(ratio/peak)
        upper += mass
        loss += slope*moment/ratio
    return (upper-loss)/(1 << r), upper/(1 << r)


def decimal_interval(lower, upper, digits=15):
    mul = 10**digits
    lo, hi = (lower*mul)//1, -((-upper*mul)//1)
    require(F(lo,mul)<=lower<=upper<=F(hi,mul))
    return {"lower_numerator":lo, "upper_numerator":hi, "denominator":mul}


def finite(k, ratio, add, plant, r):
    X = 1 << k
    cap = (X*ratio)//1
    N = X//32
    query = label_oracle(cap, add, plant)
    cycle = exits = early = total = 0
    for x in range(X, 2*X+N-1):
        weight = min(2*X-1,x)-max(X,x-N+1)+1
        c, e = query(x)
        total += weight
        cycle += weight*c
        exits += weight*e
        y = x
        for t in range(r+1):
            if y>cap:
                require(e==1 and c==0)
                early += weight
                break
            if y==1 or (plant and y==5):
                break
            y = step(y,add)
    require(total==X*N and early<=exits and cycle+exits<=total)
    return {"X":X, "N":N, "L":cap, "add":add, "plant5":plant, "r":r,
            "cycle_or_plant_J_error_squared":cycle, "stay_J_error_squared":exits,
            "early_exit_weight":early, "late_exit_weight":exits-early}


def run():
    ratios = [F(3,2), F(2), F(3), F(4), F(8)]
    require(moments(F(3))==(F(1), F(97,64)))
    checked = 0
    for r in range(10):
        for ratio, pair in bounds(r,ratios).items():
            require(pair==brute(r,ratio))
            checked += 1
    levels = [32, 128, 512, 1024]
    values = {}
    previous = {ratio:(F(0),F(1)) for ratio in ratios}
    for r in levels:
        current = bounds(r, ratios)
        for ratio, (lo,hi) in current.items():
            oldlo,oldhi = previous[ratio]
            require(oldlo<=lo<=hi<=oldhi)
        values[r] = {str(ratio):decimal_interval(*pair) for ratio,pair in current.items()}
        previous = current
    return {"brute_checks":checked, "q":values,
            "outcomes":[finite(12, F(3), add, plant, 12)
                        for add,plant in ((1,False), (1,True), (-1,False), (5,False))]}


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
