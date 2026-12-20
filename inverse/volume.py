"""Exact examples for mixed-volume.md, two-kernels.md and volume-controls.md.

Small integer matrix operations and rational arithmetic only. Running without
--check refreshes volume.json. No large tensor arrays are materialized.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path
import json


def mat(m, n, f):
    return [[f(i, j) for j in range(n)] for i in range(m)]


def eye(n):
    return mat(n, n, lambda i, j: int(i == j))


def trans(a):
    return [list(x) for x in zip(*a)]


def block(rows):
    return [sum(line, []) for row in rows for line in zip(*row)]


def direct(a, b):
    return block([[a, [[0]*len(b[0]) for _ in a]],
                  [[[0]*len(a[0]) for _ in b], b]])


def mul(a, b):
    assert len(a[0]) == len(b)
    bt = trans(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def scale(a, c):
    return [[x*c for x in row] for row in a]


def add(a, b):
    return mat(len(a), len(a[0]), lambda i, j: a[i][j] + b[i][j])


def norm2(a):
    return sum(x*x for row in a for x in row)


def det(a):
    """Exact determinant on the small examples."""
    a = [list(map(Q, row)) for row in a]
    d = Q(1)
    for j in range(len(a)):
        i = next((i for i in range(j, len(a)) if a[i][j]), None)
        if i is None:
            return Q(0)
        if i != j:
            a[i], a[j] = a[j], a[i]
            d *= -1
        d *= a[j][j]
        for i in range(j+1, len(a)):
            t = a[i][j]/a[j][j]
            a[i] = [x-t*y for x, y in zip(a[i], a[j])]
    return d


def minor_table(a, k):
    idx = list(combinations(range(len(a)), k))
    return [[det([[a[i][j] for j in cols] for i in rows])
             for cols in idx] for rows in idx]


def minor_data(a):
    tables = [minor_table(a, j) for j in range(len(a)+1)]
    rank = max(j for j, t in enumerate(tables) if norm2(t))
    denominator = lcm(*(x.denominator for t in tables for row in t for x in row))
    return rank, denominator, tables


def primitive(v):
    d = lcm(*(x.denominator for x in v))
    u = [int(x*d) for x in v]
    h = gcd(*u)
    return [x//h for x in u]


def dyadic_power(j):
    return Q(2)**j


def square_example(name, H, Z, G, q):
    """Check all minors, the truncated coefficients and both kernel heights."""
    N = len(H)
    U = add(Z, G)
    E = add(H, scale(U, -1))
    assert det(H).denominator == 1 and int(det(H)) % 2 == 1
    assert all(Q(x, 2**q).denominator == 1 for row in G for x in row)
    r, C, _ = minor_data(Z)
    k, CE, ET = minor_data(E)
    s, _, UT = minor_data(U)
    assert k >= N-r and C % CE == 0
    eta2 = Q(norm2(E))
    d = N-r
    assert eta2**d * C**2 >= d**d
    if C & (C-1) == 0:
        assert eta2 >= d - (C.bit_length()-1)
    # Coefficients of C² det(tI−EᵀE) in descending powers.
    chi = [C*C*(-1)**j*norm2(t) for j, t in enumerate(ET)]
    assert all(Q(c).denominator == 1 for c in chi)
    while not chi[-1]:
        chi.pop()
    while sum(chi) == 0:
        chi = [sum(chi[:j]) for j in range(1, len(chi))]
    assert abs(chi[-1]) >= 1 and abs(sum(chi)) >= 1
    beta = (C & -C).bit_length()-1
    D = C >> beta
    J = min(N, r + beta//q)
    coeff = []
    for j in range(N+1):
        total = Q(0)
        for subset in combinations(range(N), j):
            z = det([u if i in subset else e for i, (u, e) in enumerate(zip(U, E))])
            assert (C*z / 2**(q*max(0, j-r))).denominator == 1
            total += z
        coeff.append(total)
    assert sum(coeff) == det(H)
    low = D*sum(coeff[:J+1])
    assert low.denominator == 1 and int(low) % 2 == 1
    # Primitive exterior vectors give squared heights via the Hodge star.
    ext = UT[s]
    x = primitive(next(v for v in trans(ext) if any(v)))
    y = primitive(next(v for v in ext if any(v)))
    left2, right2 = sum(v*v for v in x), sum(v*v for v in y)
    delta = Q(2**(q*max(0, s-r)), C)
    assert norm2(ext) >= delta**2*left2*right2
    if s < N:
        for v2 in (left2, right2):
            assert v2*eta2**(N-s) >= (N-s)**(N-s)
    if s:
        assert norm2(ext)*s**s <= norm2(U)**s
    return {"case": name, "N": N, "r": r, "q": q, "C": C, "rank_E": k,
            "rank_U": s, "eta_squared": str(eta2), "J": J,
            "coefficients": list(map(str, coeff)), "odd_low_sum": int(low),
            "cleared_polynomial_at_0_abs": int(abs(chi[-1])),
            "cleared_polynomial_at_1_abs": int(abs(sum(chi))),
            "left_height_squared": left2, "right_height_squared": right2}


def small():
    u = [[1], [1], [2]]
    Z = scale(mul(u, trans(u)), Q(1, 2))
    G = [[0, 0, 0], [0, 0, 0], [0, 0, -2]]
    E = scale([[1, 1, 0], [1, -1, 0], [0, 0, 0]], Q(1, 2))
    H = add(add(Z, G), E)
    assert all(x in (0, 1) for row in H for x in row)
    out = [square_example("trace_equality", H, Z, G, 1)]
    A = mul([[1], [2], [1], [0]], [[1, 0, 2, 1]])
    out.append(square_example("two_heights", eye(4), scale(A, 2**40+Q(1, 4)),
                              scale(A, -2**40), 40))
    for f in (Q(1, 2), Q(1, 3)):
        Z = mat(4, 4, lambda i, j: f if i == j == 0 else 0)
        G = mat(4, 4, lambda i, j: 16 if i == j == 1 else 0)
        out.append(square_example("tail_" + str(f), eye(4), Z, G, 4))
    Z = mat(4, 4, lambda i, j: dyadic_power(40*(j-i)) if max(i, j) < 2 else 0)
    G = mat(4, 4, lambda i, j: -2**40 if (i, j) == (0, 1) else 0)
    out.append(square_example("mixed_rank_cancellation", eye(4), Z, G, 40))
    return out


def T(x, d=1):
    return (3*x+d)//2 if x % 2 else x//2


def finite(x, kind, cap, shift):
    if kind == "mod5":
        return int(x % 5 == 0)
    seen = set()
    while x not in seen:
        if kind == "avoid5":
            if x == 5:
                return 0
        elif x > cap:
            return int(kind == "cycle")
        if x == 1:
            return 1
        seen.add(x)
        x = T(x, shift)
    return int(kind != "cycle")


def binary_rank(words):
    piv = {}
    for w in words:
        while w:
            j = w.bit_length()-1
            if j not in piv:
                piv[j] = w
                break
            w ^= piv[j]
    return len(piv)


def analyze(series, X, representatives):
    N = X//32
    assert len(series) == X+N-1
    packed = sum(v << i for i, v in enumerate(series))
    columns = [(packed >> j) & ((1 << X)-1) for j in range(N)]
    err2 = sum((v ^ columns[representatives[j]]).bit_count()
               for j, v in enumerate(columns))
    return {"rank_mod2": binary_rank(columns), "representatives": len(set(representatives)),
            "copy_squared_error": err2, "ones_squared_error": X*N-sum(v.bit_count() for v in columns),
            "central_unit_values": sorted(set(series[i] for i in range(N-1, X)
                                             if (X+i) % 3))}


def finite_controls():
    out = []
    for X in (512, 4096):
        N = X//32
        high = isqrt(X**3)
        assert 3*X <= high < 3**(X.bit_length()-1)-1
        for kind, shift, cap in (("stay", 1, high), ("cycle", 1, 3*X),
                                 ("avoid5", 1, None), ("cycle", -1, 3*X),
                                 ("mod5", 5, None)):
            data = [finite(m, kind, cap, shift) for m in range(X, 2*X+N-1)]
            info = analyze(data, X, [j//16*16 for j in range(N)])
            if kind in ("stay", "avoid5"):
                assert info["rank_mod2"] == N and info["central_unit_values"] == [0, 1]
            out.append({"X": X, "N": N, "kind": kind, "shift": shift, "L": cap, **info})
    return out


def local_controls():
    X = 8192
    N = X//32
    candidates = [u for u in range(3*X//2+1, 2*X) if u % 12 == 7]
    out = []
    for S in (candidates[:1], candidates):
        zero = {v for u in S for v in (u, T(u), T(T(u)))}
        assert all((y in zero) == (T(y) in zero) for y in range(1, 3*X+1))
        data = [int(m not in zero) for m in range(X, 2*X+N-1)]
        assert len(S) == data.count(0)
        reps = [j//768*768+j % 12 for j in range(N)]
        info = analyze(data, X, reps)
        assert info["rank_mod2"] == N and info["central_unit_values"] == [0, 1]
        assert info["copy_squared_error"] <= 126*N and info["representatives"] <= N//16
        if len(S) == 1:
            assert info["ones_squared_error"] == N
            # Check exact block means by column support counts, row by row.
            cost = 0
            for i in range(X):
                for j in range(0, N, 16):
                    t = sum(data[i+j:i+j+16])
                    cost += t*(16-t)
            assert Q(cost, 16) == N-N//16
            info["mean_squared_error"] = cost//16
        out.append({"X": X, "N": N, "planted_units": len(S), **info})
    return out


def design(h):
    p = h-1
    W = mat(p, p, lambda i, j: ((i+1) & (j+1)).bit_count() % 2)
    inv_num = [[2*x-1 for x in row] for row in W]
    assert mul(W, inv_num) == scale(eye(p), h//2)
    return W, inv_num


def cyclic(n):
    """Compute the dual basis functional by cutting the tree."""
    s = 2*n-1
    edges = [(i, n) for i in range(n)] + [(i, i+1) for i in range(n-1)]
    P = []
    for j in range(s):
        root = {edges[j][0]}
        used = [edges[(j-a) % s] for a in range(1, n)]
        for _ in range(n):
            for a, b in used:
                if a in root or b in root:
                    root.update((a, b))
        row = [int(a in root)-int(b in root) for a, b in edges]
        assert row[j] == 1 and all(row[(j-a) % s] == 0 for a in range(1, n))
        P.append(row)
    P = trans(P)
    assert all(i == j or 1 <= i-j < n or j-i >= n
               for i in range(s) for j in range(s) if P[i][j])
    # All columns come from evaluation on one list of n-dimensional vectors.
    assert all(P[n+i] == [x-y for x, y in zip(P[i], P[i+1])] for i in range(n-1))
    return P


def kron(a, b):
    return block([[scale(b, x) for x in row] for row in a])


def small_tensor():
    h, slots = 4, 2
    p, c = h-1, slots
    n, w = p**slots, 2*c
    W, Y = design(h)
    V = [kron(W, eye(p)), kron(eye(p), W)]
    Vinv = [kron(Y, eye(p)), kron(eye(p), Y)]
    R, L = [eye(n)], [scale(eye(n), 2**c)]
    for v, z in zip(V, Vinv):
        R.append(mul(R[-1], v))
        a = mul(L[-1], z)
        assert all(x % 2 == 0 for row in a for x in row)
        L.append([[x//2 for x in row] for row in a])
    for x, y in zip(L, R):
        assert mul(x, y) == scale(eye(n), 2**c)
    L0, R0 = block([[v] for v in L]), block([R])
    U = mul(L0, R0)
    H0 = mat(3*n, 3*n, lambda i, j: int(i//n <= j//n)*U[i][j]//2**c)
    assert all(x in (0, 1) for row in H0 for x in row)
    assert all(H0[i][j] == int(i == j) for i in range(3*n) for j in range(i+1))
    err0 = Q(norm2(add(scale(H0, 2**c), scale(U, -1))), 2**(2*c))
    assert err0 == completion_cost(h, slots)
    LL, RR, H = direct(L0, L0), direct(R0, R0), direct(H0, H0)
    P = cyclic(n)
    s, q = 2*n-1, (2*n-1)*c
    M = mat(s, s, lambda i, j: P[i][j] << ((j-i+n-1)*w) if P[i][j] else 0)
    A = mat(s, s, lambda i, j: P[i][j] << ((j-i-n)*w) if i < j and P[i][j] else 0)
    B = mat(s, s, lambda i, j: M[i][j] if i > j else 0)
    Zscaled = mul(mul(LL, direct(M, [[2**((n-1)*w)]])), RR)
    Gdiv = scale(mul(mul(LL, direct(A, [[0]])), RR), -1)
    Escaled = add(add(scale(H, 2**q), scale(Zscaled, -1)), scale(Gdiv, -2**(2*q)))
    error0 = add(scale(H, 2**q), scale(mul(LL, RR), -2**(q-c)))
    assert Escaled == add(error0, scale(mul(mul(LL, direct(B, [[0]])), RR), -1))
    assert norm2(Gdiv) > 0
    return {"slots": slots, "h": h, "N": len(H), "latent_rank_before": 2*n,
            "latent_rank_after": n+1, "q_equals_b": q, "one_copy_cost": str(err0),
            "eta_squared": str(Q(norm2(Escaled), 2**(2*q))),
            "max_abs_G": max(abs(x) for row in Gdiv for x in row)*2**q}


def completion_cost(h, slots):
    rho = Q(4*(h-1), h*h)
    return (h-1)**slots * sum((slots+1-i)*rho**i for i in range(1, slots+1))


def large_tensors():
    results = []
    for ell in (2, 3, 4, 6, 10):
        h = 1 << ell
        for slots in (7, 15):
            n, N, c = (h-1)**slots, 16*h**slots, slots*(ell-1)
            a = completion_cost(h, slots)
            if slots == 7:
                pad_cost = 15*(h**7-n)+1
                q = b = (2*n-1)*c
                assert q >= 4*(N.bit_length()-1)+4
                perturb2 = Q(32**2*n**3, 2**(4*c))
                assert 0 <= pad_cost <= N-16*n
                assert n+1+(N-16*n-pad_cost) == N//16
                # Disjoint padding. Use (u+v)^2 ≤ 2u²+2v² on the tensor part.
                bound = pad_cost + 4*a + 2*perturb2
            else:
                pad_cost = 15*(h**15-n)
                assert 0 <= pad_cost <= N-16*n
                assert n+(N-16*n-pad_cost) == N//16
                q, b = c*c, c
                bound = pad_cost+a
            assert N & (N-1) == 0 and b <= q
            assert bound <= 10**10 * h**(slots-1)
            results.append({"slots": slots, "h": h, "N": N, "rank_Z": N//16,
                            "q": q, "b": b, "one_copy_cost": str(a),
                            "padding_cost": pad_cost, "eta_squared_upper": str(bound)})
    return results


def check():
    assert 7**7 > 10*5**7
    assert Q(7, 8)**448 * Q(1, 8)**64 / 2**7 > Q(4, 5)**896
    for h in (4, 8, 16, 32):
        design(h)
    for n in range(2, 17):
        cyclic(n)
    return {"square": small(), "actual_and_signed": finite_controls(),
            "internal": local_controls(), "explicit_tensor": small_tensor(),
            "formula_tensors": large_tensors()}


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    data = check()
    path = Path(__file__).with_suffix(".json")
    if parser.parse_args().check:
        assert data == json.loads(path.read_text(encoding="utf8"))
        print("Arithmetic volume, overlapping controls and tensor checks passed.")
    else:
        path.write_text(json.dumps(data, indent=2)+"\n", encoding="utf8")
