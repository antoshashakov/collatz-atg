"""Check individual signed merger contributions and early record counts."""
import json

from aligned_network import require
from cap_growth import advance, sweep


def record_counts(L,add,plant,depth):
    counts = [0]*(L+1)
    for start in range(1,L+1):
        record = 0
        y = start
        for _ in range(depth+1):
            if y>L:
                break
            if y>record:
                counts[y] += 1
                record = y
            y = advance(y,add,plant)
    return counts


def transfer(k,add,plant=0,r=22):
    X = 1 << k
    short = record_counts(2*X,add,plant,r)
    short_mass = [0,0]
    late_mass = [0,0]
    base = [0,0]
    sum_small = sum_closed = 0
    max_close = 0
    records = closed = 0
    def observe(y,a,b,typ,absorbed,delta):
        nonlocal sum_small, sum_closed, max_close, records, closed
        require(1<=short[y]<=a+1)
        if y<=X:
            return
        if absorbed:
            max_close = max(max_close,a+1)
            closed += a+1
            sum_closed += (a+1)**2
        sum_small += 2*a+1
        records += a+1
        for i in range(2):
            old = b if typ==i else 0
            short_mass[i] += 2*short[y]*old
            late_mass[i] += 2*(a+1-short[y])*old
            residual = delta[i]-2*(a+1)*old
            base[i] += residual
            if i==0:
                require(residual==(-a*a if absorbed else 2*a+1))
            else:
                require(residual in (0,(a+1)**2))
                if residual:
                    require(absorbed)
    data = sweep(k,add,plant,check=0,observer=observe)["rows"][-1]
    require(closed<=2*X and sum_closed<=closed*max_close)
    out = {"X":X, "add":add, "plant":plant, "r":r, "records":records,
           "absorbed_vertices":closed, "largest_absorption":max_close,
           "absorption_squares":sum_closed, "R":sum_small+sum_closed}
    for i,typ in enumerate(("exit","nontrivial_cycle")):
        require(abs(base[i])<=out["R"])
        require(data[typ]["I"]==short_mass[i]+late_mass[i]+base[i])
        out[typ] = {"I":data[typ]["I"], "L":short_mass[i],
                    "late":late_mass[i], "signed_residual":base[i],
                    "L_minus_6U":short_mass[i]-6*data[typ]["U"]}
    return out


def run():
    return [transfer(14,add,plant) for add,plant in ((1,0),(1,5),(-1,0),(5,0))]


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
