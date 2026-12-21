"""Exact finite trit identities from spectral-test.md."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

FILE = Path(__file__).resolve().parents[1] / 'evidence' / 'spectral_test.json'


def project(row, k):
    q = 3**k
    if len(row) < q:
        return row * (q // len(row))
    return tuple(sum(row[i::q]) / (len(row)//q) for i in range(q))


def energy(row):
    return sum(x*x for x in row) / len(row)


@lru_cache(None)
def advance(row):
    # 2^(2*3^k) equals one modulo 3^(k+1). Sum the geometric tail.
    q, period = 3*len(row), 2*len(row)
    assert pow(2, period, q) == 1
    den = (1 << period) - 1
    out = []
    for y in range(q):
        z, num = y, F(0)
        for _ in range(period):
            z = (2*z) % q
            num = 2*num
            if z % 3 == 1:
                num += 3*row[z//3]
        out.append(num/den)
    assert sum(out) == 3*sum(row)
    return tuple(out)


def raised(row, j):
    for _ in range(j):
        row = advance(row)
    return row


def signed(n):
    base = 3**(n-1)
    g = tuple(1 + F((i*5 + 2) % base - (base-1)//2) * 2
              for i in range(base))
    assert min(g) < 0 and sum(g) == base
    h = tuple(y-x for x, y in zip(g*3, advance(g)))
    for r in (n, n+1):
        rho = raised((F(1),), r)
        terms = [raised(project(h, k), r-k) for k in range(1, r+1)]
        assert tuple(y-sum(a) for y, *a in zip(rho, *terms)) == project(g, r)
        assert project(rho, r-1) == raised((F(1),), r-1)
    q = 3**n
    pulse = tuple(F(q * (i == q-1) - 1, 2**n) for i in range(q))
    assert all(x <= 0 for x in pulse[1::2])
    assert energy(pulse) == F(q-1, 4**n)
    press = sum(F(2, 3)**k * max(map(abs, project(pulse, k)))
                for k in range(1, n+1))
    press += 2 * F(2, 3)**n * max(pulse)
    assert press == 4*(1-F(1,2**n))
    return {'n': n, 'cells': 4*q, 'energy_h': str(energy(h)),
            'pulse_energy': str(energy(pulse)), 'pulse_pressure': str(press)}


def truncated(r, B):
    # Prepend one letter. The numerator N=2^p V is an integer.
    words = [(0, 0)]
    for i in range(1, r+1):
        words = [(p+e, (1 << p) + 3*a) for p, a in words
                 for e in range(1, (7*i)//5 + B - p + 1)]
    assert len(words) == len(set(words))
    q = 3**r
    row = [F(0)] * q
    diag = F(0)
    for p, a in words:
        y = (a * pow(2,-p,q)) % q
        row[y] += F(q, 2**p)
        diag += F(q, 4**p)
    levels = [energy(project(row, r-t)) for t in range(r+1)]
    assert levels[0] >= diag
    assert all(x >= y for x, y in zip(levels, levels[1:]))
    return {'r': r, 'word_count': len(words), 'equal_word_mass': str(diag),
            'projection_energies': list(map(str, levels))}


def certificate():
    # Elementary constants from (4)-(5).
    assert 2**7 < F(5, 3)**10 and 2**3 > F(14, 5)**2
    assert F(9, 7)**5 < F(6, 5)**7
    # Ratio at most .999, hence B=100 suffices in the union bound.
    assert F(9, 7)**5 < F(6, 5)**7 * F(999,1000)**5
    assert 1000*F(5, 6)**100 < F(1, 2)
    return {'projection': [signed(n) for n in range(2,5)], 'sample_B': 2,
            'truncated': [truncated(r, 2) for r in range(1,8)]}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions required')
    result = certificate()
    if args.check:
        assert result == json.loads(FILE.read_text(encoding='utf-8'))
        print('checked signed residuals at 3 depths, 3 pulses and 7 subdensities')
    else:
        print(json.dumps(result, indent=2))
