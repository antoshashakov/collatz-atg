"""Compute positive first-exit winners in two exact ways."""
import argparse
import json
from collections import deque
from fractions import Fraction
from pathlib import Path


def step(x):
    return (3*x+1)//2 if x & 1 else x//2


def value(x, kind):
    if kind == "class":
        return 4 if x % 3 else 1
    return 1


def gain(x, kind):
    ratio = Fraction(3 if x & 1 else 1, 2)
    if kind == "discount":
        ratio *= Fraction(x, x+1)
    return ratio


def update(v, x, kind):
    return v[0]*gain(x, kind), v[1]-1, v[2]


def forest(cap, kind):
    # Kahn peeling leaves every eventual cycle untouched, and retains the exits.
    degree = [0]*(cap+1)
    best = {x: (Fraction(value(x, kind)), 0, -x) for x in range(1, cap+1)}
    for x in range(1, cap+1):
        y = step(x)
        if y <= cap:
            degree[y] += 1
    todo = deque(x for x in range(1, cap+1) if not degree[x])
    while todo:
        x = todo.popleft()
        y = step(x)
        proposal = update(best[x], x, kind)
        best[y] = max(best[y], proposal) if y in best else proposal
        if y <= cap:
            degree[y] -= 1
            if not degree[y]:
                todo.append(y)
    return {y: v for y, v in best.items() if y > cap}


def direct(cap, kind):
    exits = {}
    for x in range(1, cap+1):
        seen, y = set(), x
        trial = (Fraction(value(x, kind)), 0, -x)
        while y <= cap and y not in seen:
            seen.add(y)
            trial, y = update(trial, y, kind), step(y)
        if y > cap:
            exits[y] = max(exits.get(y, trial), trial)
    return exits


def check(cap):
    systems = {}
    for kind in ("plain", "class", "discount"):
        trial = forest(cap, kind)
        assert trial == direct(cap, kind)
        systems[kind] = {y: -v[2] for y, v in trial.items()}
    plain = systems["plain"]
    for a in plain.values():
        assert a % 3 != 2
        if 2*a <= cap:
            assert a % 9 != 4
        if a*a <= cap and cap >= 4096:
            n = ((a+1) & -(a+1)).bit_length()-1
            v = (a+1) >> n
            assert n >= 2 and (3**n*v) % 4 == 3
    return {"L": cap, "exit_values": len(plain),
            "cutoffs": {name: min(d.values()) for name, d in systems.items()},
            "best_combined": min(max(d[y] for d in systems.values()) for y in plain),
            "changed_class": sum(systems["class"][y] != x for y, x in plain.items()),
            "changed_discount": sum(systems["discount"][y] != x for y, x in plain.items())}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    results = [check(n) for n in (64, 128, 256, 512, 1024, 4096)]
    output = json.dumps(results, indent=2) + "\n"
    if args.check:
        assert Path(__file__).with_name("maximal-arrivals.json").read_text(encoding="utf8") == output
        print("maximal arrivals OK")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
