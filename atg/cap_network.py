"""Exact compression of two finite shortcut labels. Python 3.10+, no packages."""

from hashlib import sha256
import json

from aligned_network import bitrow, gf2_rank, labels, require, step


def asymptotic_width(r):
    j = 0
    while (16*(j+1))**3 <= r:
        j += 1
    return j


def horizon(r):
    return r * (1+(r-1).bit_length())


def block(x, cap, add, r):
    """None if the block leaves the box or touches the small set."""
    low, s = x, 0
    for i in range(r+1):
        if x<=4*r or x>cap:
            return None
        low = min(low,x)
        if i<r:
            s += x%2
            x = step(x,add)
    return low,s


def tests(x, cap, add, r, j):
    result = block(x,cap,add,r)
    if result is None:
        return False,False
    low,s = result
    return 2*3**s >= x << j, low << (j+1) >= 1 << r


def parity_nodes(m, add, accept):
    """Generate precisely the starts below 2^m satisfying all prefix checks."""
    stack = [(0,0,0,0)]
    while stack:
        i,x,z,s = stack.pop()
        if i==m:
            yield x
            continue
        for parity in (0,1):
            if not accept(i+1,s+parity):
                continue
            bit = parity ^ (z%2)
            stack.append((i+1, x+(bit<<i), step(z+3**s*bit,add), s+parity))


def anchors(cap, add, j):
    r = cap.bit_length()
    small = set(range(1,min(cap,4*r)+1))
    high,strip = set(),set()
    for m in range(1,r+1):
        threshold = 1 << (j+m-1)

        def high_prefix(i,s):
            return 2*3**(s+r-i) >= threshold

        for x in parity_nodes(m,add,high_prefix):
            if x.bit_length()==m and tests(x,cap,add,r,j)[0]:
                high.add(x)

    def strip_prefix(i,s):
        return (3**s << (j+2)) >= (1<<i) and 3**s <= 1<<(i+j+2)

    for x in parity_nodes(r,add,strip_prefix):
        if tests(x,cap,add,r,j)[1]:
            strip.add(x)
    return small | high | strip, [len(small),len(high),len(strip),len(high & strip)]


def advance(x, cap, add, points, force_step=False):
    k = horizon(cap.bit_length())
    for delay in range(k+1+int(force_step)):
        if x>cap:
            return 0,delay
        if (not force_step or delay>0) and x in points:
            return x,delay
        x = step(x,add)
    raise ArithmeticError("missed anchor")


def classify(edges,plant=False):
    """Values are (b,c). Zero denotes exit."""
    values = {0:(0,1),1:(1,1)}
    if plant:
        values[5]=(1,0)  # artificial stopping state in this control
    for x in edges:
        todo = set()
        while x not in values and x not in todo:
            todo.add(x)
            x = edges[x][0]
        value = values.get(x,(1,0))
        for y in todo:
            values[y] = value
    return values


def compile_cap(cap, add, j):
    points,counts = anchors(cap,add,j)
    edges = {a:advance(a,cap,add,points,True) for a in points}
    return counts,edges,classify(edges)


def rank(data,X):
    n = X//32
    return gf2_rank(bitrow(data[x:x+n]) for x in range(X,2*X))


def run_one(X,add,widths):
    cap = 3*X
    r = cap.bit_length()
    k = horizon(r)
    brute = {m:labels(cap,add,m) for m in (["b","c","p"] if add==1 else ["b","c"])}
    stats = []
    starts = range(1,cap+1)
    endpoints = set()
    for x in starts:
        for _ in range(k):
            if x>cap:
                break
            x = step(x,add)
        if x<=cap:
            endpoints.add(x)
    for j in widths:
        counts,edges,values = compile_cap(cap,add,j)
        expected = {x for x in starts if x<=4*r or any(tests(x,cap,add,r,j))}
        require(set(edges)==expected)
        pool = set()
        for a in edges:
            y = a
            for i in range(k+1):
                if y>cap:
                    break
                pool.add(y)
                y = step(y,add)
        require(endpoints<=pool)
        if add==1:
            planted = classify(edges,True)
        max_delay = 0
        for x in starts:
            y,t = advance(x,cap,add,edges)
            max_delay = max(max_delay,t)
            require(values[y]==(brute["b"][x],brute["c"][x]))
            if add==1:
                require(planted[y][1]==brute["p"][x])
        digest = sha256()
        for a in sorted(edges):
            b,t = edges[a]
            digest.update(f"{a},{b},{t}\n".encode("ascii"))
        stats.append({
            "width":j, "small_high_strip_overlap":counts,
            "anchors":len(edges), "largest_delay":max_delay,
            "largest_return":max(t for y,t in edges.values()),
            "forward_pool":len(pool), "edges_sha256":digest.hexdigest()
        })
    return {
        "X":X, "cap":cap, "addend":add, "r":r, "horizon":k,
        "default_width":asymptotic_width(r), "survivor_image_rank":len(endpoints),
        "hankel_width":X//32, "hankel_rank":{m:rank(v,X) for m,v in brute.items()},
        "width_tests":stats
    }


def run():
    for r in (1,2,3,13,4095,4096,32767,32768,1000000):
        j = asymptotic_width(r)
        require((16*j)**3<=r<(16*(j+1))**3)
    return {"cases":[run_one(X,add,(0,1,3))
                     for X in (512,4096) for add in (1,-1,5)]}


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
