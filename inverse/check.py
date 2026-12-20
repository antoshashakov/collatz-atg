"""Exact small checks for inverse-tree estimates. Python 3.10+, standard library."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
from math import isqrt, lcm, prod
from pathlib import Path
import argparse
import json

HERE = Path(__file__).resolve().parent
ZERO = Q(0)


def valuation(x, p):
    if not x:
        return float('inf')

    def exponent(a):
        count = 0
        while a % p == 0:
            a //= p
            count += 1
        return count

    return exponent(x.numerator) - exponent(x.denominator)


def trit_units(q):
    orbit = [1]
    for _ in range(2 * (q // 3) - 1):
        orbit.append(2 * orbit[-1] % q)
    assert len(set(orbit)) == 2 * (q // 3) and 2 * orbit[-1] % q == 1
    return orbit


def tilted_rows(k):
    previous = [Q(1)]
    yield previous
    for m in range(1, k + 1):
        q = 3**m
        ys = trit_units(q)
        rhs = [9 * previous[((2*y-1)//3) % (q//3)] if y % 3 == 2 else ZERO
               for y in ys]
        # Solve a cyclic affine recurrence by one pass, then propagate.
        a = ZERO
        for term in rhs:
            a = 4*a + term
        a /= 4**len(ys) - 1
        row = [ZERO] * q
        for y, term in zip(ys, rhs):
            row[y] = a
            a = 4*a - term
        assert a == row[1] and sum(row) == q
        assert all(sum(row[j::q//3]) == 3*previous[j] for j in range(q//3))
        previous = row
        yield row


def reverse_terms(m, cutoff):
    """Modulo 4**cutoff in the backwards formula, and minimal exponent seen."""
    q = 3**m
    sums = [0] * q
    first = [cutoff] * q
    for word in combinations_with_replacement(range(cutoff), m):
        j = word[-1] if word else 0
        y = sum(3**i * 2**a for i, a in enumerate(word)) % q
        sums[y] += (-9)**m * 4**j
        first[y] = min(j, first[y])
    return sums, first


def check_tilted():
    out = []
    previous = None
    for m, row in enumerate(tilted_rows(6)):
        modulus = 4**7
        sums, first = reverse_terms(m, 7)
        for i, a in enumerate(row):
            assert a.denominator % 2 == 1
            assert (a.numerator - a.denominator * sums[i]) % modulus == 0
            assert valuation(a, 2) >= 2*first[i]
        item = {'depth': m, 'ring': len(row),
                'rho_at_one_denominator_bits': row[1 % len(row)].denominator.bit_length()}
        if previous is not None:
            diff = [a - previous[i % len(previous)] for i, a in enumerate(row)]
            assert min(valuation(x, 3) for x in diff) == 2*(m-1)
            item['v3_min_previous_difference'] = 2*(m-1)
            if m > 1:
                assert valuation(diff[-1], 2) == 3
                item['v2_previous_difference_at_minus_one'] = 3
                item['v2_min_previous_difference_positive_cut'] = min(
                    valuation(diff[y], 2) for y in range(1, 2**(m-1)+1))
        out.append(item)
        previous = row
    assert out[-1]['rho_at_one_denominator_bits'] == 952
    return out


# Elements of Q(sqrt(2)) are pairs. The recurrence below omits the common
# factor (3 sqrt(3))**depth. Multiplication by 2 sqrt(2) sends (a,b) to (4b,2a).
def multiplier(r):
    d = 89 + 6 * max(0, (3*r - 89)//6)
    assert d % 6 == 5 and (d+2) % 6 == 1
    return Q(d+2, d)


def adaptive_rows(n, M, initial=None):
    previous = initial or [(Q(1), ZERO)] * 3**M
    cs = [multiplier(r if r else 3**M) for r in range(3**M)]
    for j in range(1, n+1):
        q = 3**(M+j)
        orbit = trit_units(q)
        rhs = []
        for y in orbit:
            if y % 3 != 2:
                rhs.append((ZERO, ZERO))
                continue
            x = (2*y-1)//3
            c = cs[x % len(cs)]
            a, b = previous[x % len(previous)]
            rhs.append((c*a, c*b))
        a, b = ZERO, ZERO
        for u, v in rhs:
            a, b = 4*b + u, 2*a + v
        pole = 8**(len(orbit)//2)-1
        assert pole % 3 == 1 and pole % 2 == 1
        a, b = a/pole, b/pole
        row = [(ZERO, ZERO)] * q
        for y, (u,v) in zip(orbit, rhs):
            assert a >= 0 and b >= 0
            row[y] = a, b
            a, b = 4*b - u, 2*a - v
        assert (a,b) == row[1]
        # Exact trit average of the field recursion.
        total_a = sum(x[0] for x in row)
        total_b = sum(x[1] for x in row)
        assert 4*total_b - total_a == sum(x[0] for x in rhs)
        assert 2*total_a - total_b == sum(x[1] for x in rhs)
        previous = row
    return previous


def two_v2(pair):
    a,b = pair
    return min(2*valuation(a, 2), 2*valuation(b, 2)+1)


def check_adaptive():
    assert Q(91,89)**2 > Q(70,69)**3
    assert Q(91,89)**2 < Q(4,3)**3
    assert 3*Q(91,89)**2 < 9 - 4*Q(99,70)
    assert Q(99,70)**2 > 2
    assert Q(381,125)**3 < 81 - 36*Q(99,70)
    assert Q(381,125) > 3 + Q(1,21)
    out = []
    for n in [1,2,3]:
        M = n+1
        q = 3**M
        for x in range(23, 1000, 2):
            assert multiplier(x % q or q)**2 > Q(3*x+1, 3*x)**3
        row = adaptive_rows(n,M)
        _, first = reverse_terms(n,7)
        for r, (a,b) in enumerate(row):
            assert a.denominator % 3 and b.denominator % 3
            assert two_v2((a,b)) >= 3*first[r % 3**n]
            if r % 3 == 0:
                assert a == b == 0
        out.append({
            'depth': n, 'M': M, 'ring': len(row),
            'twice_v2_min_positive_through_2pow_n': min(map(two_v2,row[1:2**n+1])),
            'twice_v3_lower_all_after_restoring_scale': 3*n,
            'denominator_bits_at_1_before_restoring_scale': [
                z.denominator.bit_length() for z in row[1]],
        })
    # Also check a sparse initial mask used in the moving-filter transfer.
    initial = [(ZERO, ZERO)]*27
    initial[23] = (Q(111), ZERO)
    masked = adaptive_rows(2,3,initial)
    assert all(a.denominator % 3 and b.denominator % 3 for a,b in masked)
    return out


def shortcut(n, d=1):
    return (3*n+d)//2 if n % 2 else n//2


def odd_step(x,d=1):
    y = 3*x+d
    a = (y & -y).bit_length()-1
    return y >> a, a


def cycle(x,d):
    y, states, gaps = x, [], []
    while y not in states:
        states.append(y)
        y,g = odd_step(y,d)
        gaps.append(g)
        assert len(states) < 100
    assert y == x
    return {'offset':d, 'states': states, 'gaps': gaps, 'sum': sum(gaps)}


def controls():
    minus = cycle(25,-1)
    plus = cycle(187,5)
    assert (len(minus['states']), minus['sum']) == (7,11)
    assert (len(plus['states']), plus['sum']) == (17,27)
    assert 3**7 > 2**11
    assert 3**17 < 2**27 < Q(381,125)**17
    plus['constant_square_lap_factor'] = str((Q(381,125)**17 / 2**27)**3)
    plus['adaptive_square_lap_factor_limit'] = str(Q(3**17, 2**27)**3)
    for n in range(1,20):
        x = 2**n-1
        gaps = []
        for _ in range(n):
            x,e = odd_step(x)
            gaps.append(e)
        v = valuation(3**n-1,2)
        assert x*2**v == 3**n-1 and sum(gaps) == n+v
    plants = []
    for i in range(2,16):
        if i % 3:
            m = (4**i-1)//3
            assert m % 2 and m % 3 and shortcut(m) == 2**(2*i-1)
            plants.append(m)
    return {'minus_one_cycle':minus, 'plus_five_cycle':plus,
            'plants':plants, 'initial_odd_run_depths':19}


def bits(x,L,d=1):
    seen = set()
    while 1 < x <= L and x not in seen:
        seen.add(x)
        x = shortcut(x,d)
    if x == 1:
        return (1,1)
    return (1,0) if x > L else (0,1)


def hankel_case():
    X = 512
    N = X//32
    L = 3*X
    assert all(bits(x,L) == (1,1) for x in range(1,22))
    weights = {}
    for m in range(X,2*X):
        for j in range(N):
            z = m+j
            odd = z//(z & -z)
            weights[odd] = weights.get(odd,0)+1
    assert sum(weights.values()) == X*N and max(weights.values()) <= N
    # Compute a rigorous upper bound using outward rounding on a binary grid.
    n = 2
    row = adaptive_rows(n,n+1)
    scale = 2**48
    high2 = Q(isqrt(2*scale**2)+1,scale)
    low2 = Q(isqrt(2*scale**2),scale)
    theta = Q(1,2)
    p_high, p_low = 0,0
    for y in range(23,L+1,2):
        a,b = row[y % len(row)]
        root = isqrt(y*scale**2)
        upper = max(ZERO, 27*(a+b*high2)-theta) * scale**2/(y*root)
        lower = max(ZERO, 27*(a+b*low2)-theta) * scale**2/(y*(root+1))
        p_high += -((-upper)//1)
        p_low += lower//1
    p_high = Q(p_high,scale)
    p_low = Q(p_low,scale)
    R = (2**n*(L+1))//3**n
    tail_upper = Q(2*scale,isqrt((R-1)*scale**2))
    Y = 2*X+N
    power = Q(Y*(isqrt(Y*scale**2)+1),scale)
    results = {'X':X,'N':N,'cap':L,'depth':n,'theta':str(theta),
               'pressure_interval':[str(p_low),str(p_high)]}
    for name,idx,tail in [('cycle',0,0),('exit',1,tail_upper)]:
        actual = sum(w*(1-bits(x,L)[idx]) for x,w in weights.items())
        upper = N*power*(p_high+tail)/(1-theta)
        assert actual <= upper
        results[name] = {'actual_error_squared':actual,
                         'round_up_of_upper_error_squared':-((-upper)//1)}
    return results


def masked_hankel_cases():
    records = []
    for X in (512, 1024, 2048, 4096, 8192):
        N, Y = X//32, 2*X+X//32
        weights = {}
        for m in range(X, Y-1):
            w = min(N, m-X+1, Y-1-m)
            u = m//(m & -m)
            weights[u] = weights.get(u,0)+w
        assert max(weights.values()) <= N and sum(weights.values()) == X*N
        # Compute the finite seed list only. All later aliases are bounded analytically.
        mask = {}
        dates = []
        for u,w in weights.items():
            if u <= 21:
                continue
            mask[u] = w*(isqrt(u**3-1)+1)
            v,date = u,0
            while v != 1 and date < 200:
                v,_ = odd_step(v)
                date += 1
            assert v == 1
            dates.append(date)
        n = max(dates)
        M = n+1
        assert 3**M > Y and 2**n >= 3*X
        assert Q(3,2)**n*(Y+1) <= 2**n + 1
        alias = Q(2*max(mask.values()),isqrt(3**M-1))*Q(91,89)**n
        assert alias < 1
        records.append({'X':X, 'N':N, 'support_size':len(mask), 'depth':n, 'M':M,
                        'max_coefficient':max(mask.values()),
                        'alias_bound_ceiling_in_units_of_1e_minus_18':-((-alias*10**18)//1),
                        'cycle_and_adaptive_exit_error_squared':0})
    return records


def det(matrix):
    n = len(matrix)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               *prod(row[p[i]] for i,row in enumerate(matrix))
               for p in permutations(range(n)))


def saturation():
    b = [9**(2+i)*4**2 for i in range(3)]
    d = prod(b)-1
    v = [[Q(b[1]*b[2],d),Q(b[2],d),Q(1,d)],
         [Q(1,d),Q(b[2]*b[0],d),Q(b[0],d)],
         [Q(b[1],d),Q(1,d),Q(b[0]*b[1],d)]]
    p = [[b[i]*x for x in row] for i,row in enumerate(v)]
    for i in range(3):
        for j in range(3):
            assert b[i]*v[i][j] - v[(i+1)%3][j] == int(i==j)
    masks = range(3)
    for matrix in [v,p]:
        common = 1
        for k in range(1,4):
            for rows in combinations(masks,k):
                for cols in combinations(masks,k):
                    m = det([[matrix[i][j] for j in cols] for i in rows])
                    common = lcm(common,m.denominator)
        assert common == d
    assert det(p) == Q(d+1,d)
    for m in range(1,9):
        for t in range(1,6):
            a = Q(9,16)**m*(1-Q(9,16)**t)
            assert (valuation(a,2),valuation(a,3)) == (-4*(m+t),2*m)
    return {'row_divisors':b,'denominator_of_all_minors':d,
            'nonempty_minors_tested':38,'truncation_tests':40}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Checks must run with assertions enabled.')
    data = {'scope':'Small exact examples only',
            'tilted':check_tilted(), 'adaptive':check_adaptive(),
            'controls':controls(), 'hankel':hankel_case(), 'poles':saturation(),
            'masked_hankel':masked_hankel_cases()}
    encoded = (json.dumps(data,indent=2,allow_nan=False)+'\n').encode()
    target = HERE/'certificate.json'
    if args.check:
        assert target.read_text(encoding='utf-8').encode() == encoded
    else:
        target.write_bytes(encoded)
    print('Checked inverse-tree examples. SHA-256',sha256(encoded).hexdigest())


if __name__ == '__main__':
    main()
