"""Neighboring-cap energy increments and ballot bounds, Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
import json

from aligned_network import require, step
from cap_profile import decimal_interval


def ballot(depth=1024):
    counts, value = [1], F(1)
    powers = [3**i for i in range(depth+1)]
    partial = {}
    for j in range(1, depth+1):
        row = [0]*(j+1)
        for a in range(j+1):
            if powers[a]>1<<j:
                row[a] = (counts[a-1] if a else 0)+(counts[a] if a<j else 0)
        counts = row
        value += F(sum(c*powers[j-a] for a,c in enumerate(row) if c), powers[j])
        if j in (21,22,32):
            partial[str(j)] = str(value)
    require(F(partial["21"])<2<F(partial["22"]))
    # rho^2=(2+sqrt(3))/4. This exact upper bound suffices for the tail.
    b = F(966,1000)
    require(4*b*b>2 and (4*b*b-2)**2>3)
    upper = value+b**(depth+1)/(1-b)
    return {"depth":depth, "partial":partial,
            "A":decimal_interval(value,upper,13),
            "three_A":decimal_interval(3*value,3*upper,13)}


def advance(x,add,plant):
    if x==plant:
        return x
    return step(x,add)


def direct(y,add,plant):
    """Independent reclassification through the first exit or repeat."""
    exits, cycles = Counter(), Counter()
    for start in range(1,y+1):
        seen = {}
        x = start
        while x<=y and x not in seen:
            seen[x] = len(seen)
            x = advance(x,add,plant)
        if x>y:
            exits[x] += 1
        else:
            root = min(v for v,i in seen.items() if i>=seen[x])
            if root!=1:
                cycles[root] += 1
    return [sum(c*c for c in counter.values()) for counter in (exits,cycles)]


def sweep(k,add,plant=0,check=150,observer=None):
    """Add vertices in order and maintain energy for each allocation type."""
    L = 1<<(k+1)
    parent = list(range(L+1))
    size = [1]*(L+1)
    includes_one = [False]*(L+1)
    includes_one[1] = True
    code = [0]*(L+1)    # 0 open, 1 nontrivial cycle, 2 cycle of one
    energy = [0,0,0]
    total_free = [0,0,0]
    total_free2 = [0,0,0]
    snapshots = {}
    def find(v):
        while v!=parent[v]:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    for y in range(1,L+1):
        prev = energy[:]
        z = advance(y,add,plant)
        v = (2*y-add)//3
        incoming = find(v) if (1<=v<y and advance(v,add,plant)==y) else 0
        outgoing = find(z) if z<y else 0
        old = {incoming, outgoing}-{0}
        if observer is not None:
            a = size[incoming] if incoming else 0
            receiver = outgoing if outgoing!=incoming else 0
            b = size[receiver] if receiver else 0
            typ = code[receiver] if receiver else None
            absorbed = y%2==0 and (not receiver or typ!=0)
        for component in old:
            energy[code[component]] -= size[component]**2
        cycle = z==y or (outgoing and incoming==outgoing)
        kind = 2 if cycle and (y==1 or any(includes_one[c] for c in old)) else (
            1 if cycle else (code[outgoing] if outgoing else 0))
        root = max(old|{y},key=lambda c:(size[c],c))
        merged = 1+sum(size[c] for c in old)
        one = y==1 or any(includes_one[c] for c in old)
        for vertex in old|{y}:
            parent[vertex] = root
        code[root] = kind
        size[root] = merged
        includes_one[root] = one
        energy[kind] += merged**2
        if observer is not None:
            observer(y,a,b,typ,absorbed,[energy[i]-prev[i] for i in range(2)])
        if y<=check:
            require(energy[:2]==direct(y,add,plant))
        if y%2==0 and (2*y-add)%3:
            require(incoming==0 and outgoing>0 and not cycle)
            for i in range(3):
                delta = energy[i]-prev[i]
                require(delta==(2*merged-1 if i==kind else 0))
                total_free2[i] += delta
                if y%6==0:
                    total_free[i] += delta
        if y&(y-1)==0:
            snapshots[y] = [energy[:],total_free[:],total_free2[:]]
    rows = []
    for j in (10,12,14,k):
        x = 1<<j
        data = {"X":x}
        for i,kind in enumerate(("exit","nontrivial_cycle")):
            I,U,W = (snapshots[2*x][z][i]-snapshots[x][z][i] for z in range(3))
            data[kind]={"I":I,"U":U,"W":W,"I_minus_6U":I-6*U,"I_minus_3W":I-3*W}
        rows.append(data)
    return {"add":add,"plant":plant,"checked_caps":check,"rows":rows}


def run():
    return {"ballot":ballot(), "controls":[sweep(16,add,plant)
            for add,plant in ((1,0),(1,5),(-1,0),(5,0))]}


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
