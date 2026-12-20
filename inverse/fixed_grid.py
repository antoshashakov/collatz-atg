"""Exact certificates for fixed-grid-sharpness.md. Standard library only."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import json

from volume import design, eye, mat, mul, norm2, trans

A = [[-2, 0, 1, 1], [0, 0, -1, 1], [0, 1, 0, -1], [-1, 1, 1, -1]]


def recurrence():
    P = eye(16)
    for i in range(16):
        u = (i+7) % 16
        P[u][i] = -1
        for t, x in enumerate(A[i % 4], 1):
            P[u][(i+t) % 16] = -x
    V = eye(7)
    for i in range(16):
        V.append([V[i][j] + sum(x*V[i+t][j] for t, x in enumerate(A[i % 4], 1))
                  for j in range(7)])
    assert V[16:] == eye(7)
    assert norm2(mul(P, V[:16])) == 0
    assert all(P[i][j] == int(i == j) for i in range(7, 16) for j in range(i, 16))
    assert all(i == j or 3 <= i-j <= 7 or 9 <= j-i <= 13
               for i in range(16) for j in range(16) if P[i][j])
    B = V[4:11]
    assert mul(mul(B, B), mul(B, B)) == eye(7)
    return P, B


def basis(ell):
    h = 1 << ell
    p = h-1
    W, _ = design(h)
    Z = mat(p, p, lambda i, j: int((j+1) & (i+1) == j+1))
    Y = mat(p, p, lambda i, j: (-1)**((i+1).bit_count()-(j+1).bit_count())
            if Z[i][j] else 0)
    D = mat(p, p, lambda i, j: (-2)**((i+1).bit_count()-1) if i == j else 0)
    assert mul(Y, Z) == eye(p)
    assert mul(mul(Z, D), trans(Z)) == W
    R = mul(Y, W)
    assert R == mul(D, trans(Z))
    for j, (u, v) in enumerate(zip(trans(Z), Y), 1):
        t = j.bit_count()
        assert sum(x*x for x in u) == 2**(ell-t)
        assert sum(x*x for x in v) == 2**t-1
        assert Q(2**t-1, 4**(t-1)) <= 2**(ell-t)
        assert sum(x*x for x in R[j-1]) == 2**(ell+t-2)


def counts(ells):
    c = [1]
    for ell in ells:
        t = [0]*(len(c)+ell-2)
        for i, n in enumerate(c):
            for j in range(ell-1):
                t[i+j] += n*comb(ell, j+1)
        c = t
    return c


def chunk(P, K, s):
    w, q, mu = K//2, 4*K+4, s//2-8
    ells = [s//8+int(i < s % 8) for i in range(8)]
    n = 1
    clean = 1
    for ell in ells:
        n *= (1 << ell)-1
        clean *= (1 << ell)-2
    delta = 2**s-n
    c = counts(ells)
    assert len(c) == 2*mu+1 and c == c[::-1] and sum(c) == clean
    assert c[mu] % 2 == 0
    groups = 0
    min_surplus, max_den = q, s-8
    for d in range(mu+1):
        count = c[d]//(2 if d == mu else 1)
        groups += count//8
        den = [d, 2*mu-d]*8
        z = [i*w+(den[0]-v)//2 for i, v in enumerate(den)]
        assert all(2*z[i] == 2*i*w+den[0]-den[i] for i in range(16))
        for i in range(16):
            for j in range(16):
                if not P[i][j]:
                    continue
                if j > i:
                    remaining = z[j]-z[i]-den[i]-q
                    assert remaining >= 0
                    min_surplus = min(min_surplus, remaining)
                else:
                    b = z[i]-z[j]+den[i]
                    assert b <= q
                    max_den = max(max_den, b)
                    if j < i:
                        assert den[j]-den[i]+2*(z[j]-z[i]) == -2*(i-j)*w <= -6*w
    u = n-16*groups
    assert n-clean <= delta and u <= delta+16*(s+1) and 7*u <= 9*delta
    assert n+delta == 2**s
    rank = 9*groups+u
    kept = (9*delta-7*u)//16
    assert 0 <= kept <= 9*delta and rank+kept == 9*2**s//16
    perturb = 16*n*18**2*Q(2)**(2*s-16-6*w)
    assert perturb <= 1
    rho = [Q(4*(2**ell-1), 2**(2*ell)) for ell in ells]
    cost = 0
    for i in range(8):
        t = 1
        for j in range(i, 8):
            t *= rho[j]
            cost += n*t
    assert cost <= 288*2**(s-s//8)
    return {"s": s, "n": n, "groups": groups, "ungrouped": u,
            "rank": rank+kept, "min_q_surplus": min_surplus, "max_b": max_den,
            "padding": 9*delta, "kept_padding": kept, "completion_squared": str(cost),
            "expected_perturbation_squared_upper": str(perturb),
            "residual_squared_upper": str(2*cost+2*perturb+9*delta-kept)}


def full(K, P):
    N = 1 << K
    chunks = []
    size = rank = err2 = 0
    for s in range(32, K+1, 2):
        t = (N//9 >> s) % 4
        if t:
            c = chunk(P, K, s)
            chunks.append({"multiplicity": t, **c})
            size += t*9*2**s
            rank += t*c["rank"]
            err2 += t*Q(c["residual_squared_upper"])
    left = N-size
    assert 0 <= left <= 9*2**32+8 and left % 16 == 0
    rank += left//16
    err2 += left*15//16
    assert rank == N//16
    assert err2**8 <= 4096**8 * N**7
    return {"K": K, "N": N, "q_equals_b": 4*K+4, "rank": rank,
            "identity_remainder": left, "eta_squared_upper": str(err2), "chunks": chunks}


def check():
    P, B = recurrence()
    for ell in (2, 3, 4, 5):
        basis(ell)
    return {"four_steps": B, "rank_P": 9, "slot_bits_checked": [2, 3, 4, 5],
            "cases": [full(k, P) for k in (36, 40, 48)]}


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    data = check()
    path = Path(__file__).with_name("fixed_grid.json")
    if parser.parse_args().check:
        assert data == json.loads(path.read_text(encoding="utf8"))
        print("Fixed-grid recurrence, denominator and tensor-cost checks passed.")
    else:
        path.write_text(json.dumps(data, indent=2)+"\n", encoding="utf8")
