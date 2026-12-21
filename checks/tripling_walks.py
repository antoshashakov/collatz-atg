"""Replay the published one-profile tree as paths inside a single finite box."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import json
import subprocess
import urllib.error
import re
import urllib.request

REV = "ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1"
PREFIX = "Collatz/Community/Ledger/"
BASE = "https://raw.githubusercontent.com/PrincipiaMathOrg/collatz-low-clocks/" + REV + "/"
PIN = {
    "OneFamilyReduction.lean":
        "1cd0767d6773fa3317fb73856eafef0014076dfed2e2038b7b744ffd40062124",
    "OneFamilyReductionCore.lean":
        "5f5fb54935191609b96c9aa6773b690e5b9b0627996f19aa4df6c4a2dce8f080",
}
OUTPUT = Path(__file__).resolve().parents[1] / "evidence" / "tripling-walks.json"


def sources(directory):
    for f, digest in PIN.items():
        if directory:
            data = (directory / PREFIX / f).read_bytes()
        else:
            url = BASE + PREFIX + f
            try:
                with urllib.request.urlopen(url, timeout=45) as resp:
                    data = resp.read()
            except urllib.error.URLError:
                # Python and the operating system may use different trust stores.
                data = subprocess.check_output(["curl", "-fsSL", "--max-time", "45", url])
        data = data.replace(b"\r\n", b"\n")
        assert sha256(data).hexdigest() == digest, f
        yield data.decode("utf-8")


def literals(source, name):
    entry = next(s for s in source.splitlines() if s.startswith("def " + name + " "))
    return [int(token, 16) for token in re.findall("0x[a-fA-F0-9]+", entry.split(":=")[1])]


def words(directory):
    front, core = sources(directory)
    rules, = literals(core, "grammar")
    trees, stream = literals(core, "treeStream"), literals(front, "wordStream")
    table = [()] + [(i,) for i in range(1, 9)]
    for i in range(9, 1024):
        a, b = rules & 1023, (rules >> 10) & 1023
        assert 0 < a < i and 0 < b < i
        table.append(table[a] + table[b])
        rules >>= 65
    assert rules == 0

    rows = []

    def visit(addr, a, s):
        code = trees[addr // 8192] >> (addr % 8192)
        op = code & 3
        if op >= 2:
            ptr = addr + 2
            for i in range(op):
                ptr = visit(ptr, a + i * s, op * s)
            return ptr
        if op == 1:
            visit((code >> 2) & 262143, a, s)
            return addr + 20
        off = (code >> 2) & 32767
        w = (stream[off // 2048] >> (10 * (off % 2048))) & ((1 << 280) - 1)
        out = ()
        while w & 1023:
            out += table[w & 1023]
            w >>= 10
        rows.append(((4 * a + 3, 4 * s), out))
        return addr + 17

    roots = [(49062, 0, 2), (138258, 15, 24), (178724, 7, 12),
             (16365, 11, 12), (81758, 1, 4), (89992, 3, 24)]
    assert sorted(r for _, a, s in roots for r in range(a, 24, s)) == list(range(24))
    for addr, a, s in roots:
        visit(addr, a, s)
    assert len(rows) == 12188
    assert sum(Fraction(4, s) for (a, s), _ in rows) == 1
    return rows


def apply(x, op):
    # Return (new form, signed profile crossing). Expand the 4x+1 law.
    # Positive sign means the walk goes from B to 9B-1.
    a, s = x
    m, d, M, D = [None, (2, 0, 1, 0), (1, 0, 2, 0),
                  (2, 1, 3, 2), (3, 2, 2, 1), (144, 10, 1296, 89),
                  (1296, 89, 144, 10), (2, 1, 8, 5), (8, 5, 2, 1)][op]
    assert a % m == d and s % m == 0
    y = D + (a // m) * M, (s // m) * M
    assert min(y) > 0
    if op in (5, 6):
        yield y, 1 if op == 5 else -1
    elif op in (7, 8):
        steps = [3, 2, 2, 4] if op == 7 else [3, 1, 1, 4]
        for step in steps:
            x, sign = next(apply(x, step))
            assert sign == 0
            yield x, 0
        assert x == y
    else:
        yield y, 0


def unfold(word):
    (a, s), letters = word
    x = (a, s)
    for op in letters:
        for y, sign in apply(x, op):
            yield x, y, sign
            x = y
    assert 0 < x[0] < a and 0 < x[1] <= s


def ceiling(rows):
    counts = Counter()
    ratios = {}

    def add(tag, n, z):
        # Test the zero cofactor and the limiting ratio separately.
        for i in (0, 1):
            if tag not in ratios or ratios[tag][0] * n[i] < z[i] * ratios[tag][1]:
                ratios[tag] = (z[i], n[i], n, z, i)

    profile = []
    for row in rows:
        n, _ = row
        gates = []
        clipped = False
        last = 0
        ng = 0
        assert n[0] <= n[1]
        for x, y, sign in unfold(row):
            add("vertex", n, y)
            counts["steps"] += 1
            if sign:
                p = x if sign == 1 else y
                assert p[0] < 196609 * n[0] and p[1] <= 196609 * n[1]
                add("gate", n, p)
                counts["gates"] += 1
                ng += 1
                if not clipped:
                    gates.append((p, sign))
                    last = sign
                    add("clipped_gate", n, p)
            if not clipped:
                add("clipped_vertex", n, y)
                counts["kept_steps"] += 1
                if y[0] < n[0] and y[1] <= n[1]:
                    clipped = True
        assert clipped and ng <= 6 and len(gates) == ng
        assert 123*y[0] <= 118*n[0] and 256*y[1] <= 243*n[1]
        add("terminal", n, y)
        counts["max_degree"] = max(counts["max_degree"], ng)
        counts["rows"] += 1
        counts["kept_gates"] += len(gates)
        counts["last_sign_" + str(last)] += 1
        counts["first_sign_" + str(gates[0][1] if gates else 0)] += 1
        profile.append((n, y, gates))
    return {"pinned_commit": REV, "counts": dict(counts),
            "maximum": {tag: {"ratio": str(Fraction(a, b)), "ceiling": (a+b-1)//b,
                              "source": n, "value": z, "coordinate": i}
                        for tag, (a, b, n, z, i) in ratios.items()}}, profile


def strict(a):
    if not (a > 1 and a % 2 and a % 3):
        return False
    score = 0
    for _ in range((5*(a.bit_length()-1))//3):
        score += 317*(a % 2)-200
        a = (3*a+1)//2 if a % 2 else a//2
        if score <= 0:
            return False
    return True


def traces(rows, H):
    index = {}
    for row in rows:
        (a, s), _ = row
        for i in range(a, H+1, s):
            assert i not in index
            index[i] = row
    assert set(index) == set(range(3, H+1, 4))

    def trace(a):
        n = a
        while n > 1:
            if n % 2 == 0:
                yield n, n//2, 0
                n //= 2
            elif n % 4 == 1:
                m = (3*n+1)//2
                yield n, m, 0
                yield m, m//2, 0
                n = m//2
            else:
                row = index[n]
                t = n // row[0][1]
                z = n
                for x, y, sign in unfold(row):
                    assert z == x[0]+t*x[1]
                    w = y[0]+t*y[1]
                    yield z, w, sign
                    z = w
                assert 123*z <= 118*n
                n = z
    return trace


def first_exit(a, L, add=1, plant=None):
    seen = set()
    while a not in seen:
        if a == plant or a > L:
            return 1
        seen.add(a)
        a = (3*a+add)//2 if a % 2 else a//2
    return 0


def price(rows):
    trace = traces(rows, 159487)

    def crosses(a):
        return [(x if sign == 1 else y, sign) for x, y, sign in trace(a) if sign]

    out = {}
    for H in [64, 1024, 16384, 65536]:
        weights = Counter()
        mass = norm = Fraction(0)
        cases = 0
        for a in range(2, H+1):
            if not strict(a):
                continue
            cases += 1
            mass += Fraction(1, a)
            for B, sign in crosses(a):
                assert B % 144 == 10 and B < 196609*a
                weights[B] += Fraction(sign, a)
                norm += Fraction(1, a)
        reduced = sum(map(abs, weights.values()))
        assert 0 < reduced <= norm
        out[H] = {"sources": cases, "gate_support": sum(v != 0 for v in weights.values()),
                  "left_price_micro_floor": int(mass*10**6),
                  "variation_raw_micro_floor": int(norm*10**6),
                  "variation_micro_floor": int(reduced*10**6),
                  "negative_micro_floor": int(-sum(v for v in weights.values() if v < 0)*10**6)}
    probes = []
    for a in (113383, 159487):
        budget = max(max(x, y) for x, y, _ in trace(a))
        assert strict(a)
        d = lambda n: first_exit(n, budget)
        terms = [(B, sign, d(B)-d(9*B-1)) for B, sign in crosses(a)]
        assert d(a)-d(1) == sum(s*g for _, s, g in terms) == 1
        probes.append({"source": a, "cap": budget, "terms": terms})
    controls = {}
    for name, f in [
            ("minus", lambda n: first_exit(n, 10**9, -1, 1)),
            ("plus5", lambda n: int(n % 5 == 0)),
            ("planted", lambda n: first_exit(n, 10**9, 1, 5))]:
        for a in range(2, 10000):
            if not strict(a):
                continue
            terms = [(B, s, f(B)-f(9*B-1)) for B, s in crosses(a)]
            if f(a)-f(1) != sum(s*d for _, s, d in terms):
                x, y, _ = next((x, y, s) for x, y, s in trace(a) if not s and f(x) != f(y))
                controls[name] = {"source": a, "lhs": f(a)-f(1), "terms": terms,
                                  "ordinary_defect": [x, y]}
                break
        assert name in controls
    return {"prices": out, "nonzero": probes, "controls": controls}


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--sources", type=Path, help="pinned collatz-low-clocks checkout")
    arg.add_argument("--check", action="store_true")
    a = arg.parse_args()
    rows = words(a.sources)
    data, profile = ceiling(rows)
    data.update(price(rows))
    raw = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if a.check:
        assert OUTPUT.read_text(encoding="utf-8") == raw
        print(f"verified {len(rows)} rows")
    else:
        OUTPUT.write_text(raw, encoding="utf-8")
        print(raw)


if __name__ == "__main__":
    main()
