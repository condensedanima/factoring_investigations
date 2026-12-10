"""Exact controls for the two-evaluation CM sieve; Python 3, standard library.

Run: python3 checks/cm_cayley_mark.py
Expected: ranks 26/27 and 29/29, |det|=204120, order multiple 1632960,
proper factor 109. The last control constructs two degree-four base fields.
"""

from fractions import Fraction as F
from math import gcd, lcm, prod
from platform import python_version


def primes_to(n):
    ps = []
    for x in range(2, n + 1):
        if all(x % p for p in ps if p * p <= x):
            ps.append(x)
    return ps


def split_data(c, h, bound):
    # c*theta = w*sqrt(delta); the check only needs to factor small c*h.
    t, w, delta = c * h, 1, -1
    ramified = []
    for p in primes_to(t):
        v = 0
        while t % p == 0:
            t //= p
            v += 1
        w *= p ** (v // 2)
        if v % 2:
            delta *= p
            ramified.append(p)
        if t == 1:
            break
    assert w * w * delta == -c * h
    # In both test fields 2 is nonsplit, so it has zero signed valuation.
    assert delta % 8 != 1
    fixed = set(ramified) | {2}
    roots = {}
    for p in primes_to(bound):
        if p not in fixed:
            for r in range(1, (p + 1) // 2):
                if (r * r - delta) % p == 0:
                    roots[p] = r
                    break
    return c, w, delta, fixed, roots


def signed_column(a, b, data):
    c, w, delta, fixed, roots = data
    x, y = c * a, w * b
    common = gcd(x, y)
    x, y = x // common, y // common
    norm = x * x - delta * y * y
    for p in fixed:
        while norm % p == 0:
            norm //= p
    col = {}
    for p, r in roots.items():
        if norm % p:
            continue
        assert (x * y) % p != 0
        exp = 0
        while norm % p == 0:
            norm //= p
            exp += 1
        col[p] = exp if (x - r * y) % p == 0 else -exp
    return col if norm == 1 else None


def eliminate(rows, target):
    # RREF with one augmented right side. Also take the signed determinant
    # for a square full-rank coefficient matrix (columns keep their order).
    mat = [list(map(F, row)) + [F(rhs)] for row, rhs in zip(rows, target, strict=True)]
    n, rank, det, pivots = len(rows[0]), 0, F(1), []
    for j in range(n):
        pivot = next((i for i in range(rank, len(mat)) if mat[i][j]), None)
        if pivot is None:
            continue
        if pivot != rank:
            mat[rank], mat[pivot] = mat[pivot], mat[rank]
            det = -det
        lead = mat[rank][j]
        det *= lead
        row = [v / lead for v in mat[rank]]
        mat[rank] = row
        for i, cur in enumerate(mat):
            if i != rank and cur[j]:
                scale = cur[j]
                mat[i] = [v - scale * t for v, t in zip(cur, row, strict=True)]
        pivots.append(j)
        rank += 1
    aug_rank = rank + int(any(cur[-1] for cur in mat[rank:]))
    solution = [F(0)] * n
    for i, j in enumerate(pivots):
        solution[j] = mat[i][-1]
    return rank, aug_rank, det if rank == n == len(mat) else None, solution


def sieve_fixture():
    N, ell, e, pi, B = 13843, 3, 4, 17, 97
    t = ell**e
    m = (1 - t) * pow(1 + t, -1, N) % N
    c1 = pi * pow(1 - m * m, -1, N) % N
    fields = ((c1, pi - c1), (1, -m * m % N))
    assert m == 3713 and fields == ((11, 6), (1, 1259))
    assert all((c * m * m + h) % N == 0 and gcd(c, N) == 1 for c, h in fields)
    data = [split_data(*field, B) for field in fields]
    assert [d[2] for d in data] == [-66, -1259]  # both torsion groups are {+1,-1}
    mark = {(0, p): v for p, v in signed_column(1, 1, data[0]).items()}
    assert mark == {(0, pi): -1}

    samples, cols = [], []
    for b in range(1, 8):
        for a in range(1, 74):
            if a == b or gcd(a, b) != 1:
                continue
            parts = [signed_column(a, b, d) for d in data]
            if any(part is None for part in parts):
                continue
            assert gcd((a - b * m) * (a + b * m), N) == 1
            assert 420 % b == 0
            assert ((a - b * m) * pow(a + b * m, -1, N) -
                    (420 * a // b - 420 * m) * pow(420 * a // b + 420 * m, -1, N)) % N == 0
            samples.append((a, b))
            cols.append({(i, p): v for i, part in enumerate(parts) for p, v in part.items()})
        if b not in (6, 7):
            continue
        keys = sorted(set(mark).union(*(col.keys() for col in cols)))
        rows = [[col.get(k, 0) for col in cols] for k in keys]
        target = [mark.get(k, 0) for k in keys]
        r, ra, det, sol = eliminate(rows, target)
        print(f'b<={b}: {len(keys)} rows, {len(cols)} columns, ranks {r}/{ra}')
        if b == 6:
            assert (len(keys), len(cols), r, ra) == (29, 26, 26, 27)
            marginal = []
            for i in (0, 1):
                block = [row for key, row in zip(keys, rows, strict=True) if key[0] == i]
                marginal.append(eliminate(block, [0] * len(block))[0])
            assert marginal == [14, 15]
            continue
        assert (len(keys), len(cols), r, ra, abs(det)) == (29, 29, 29, 29, 204120)
        den = lcm(*(x.denominator for x in sol))
        assert den == 189
        for multiplier in (int(abs(det)), den):
            coeff = [int(multiplier * x) for x in sol]
            assert all(x * multiplier == v for x, v in zip(sol, coeff, strict=True))
            assert [sum(v * z for v, z in zip(row, coeff, strict=True)) for row in rows] == [multiplier * v for v in target]
            powprod = prod(pow((a - b * m) * pow(a + b * m, -1, N), z, N)
                           for (a, b), z in zip(samples, coeff, strict=True)) % N
            assert pow(powprod, 2, N) == 1
            assert pow(t, 2 * multiplier, N) == pow(powprod, 2, N)
            E = 2 * e * multiplier
            odd = E // (E & -E)
            factor = gcd(pow(ell, odd, N) - 1, N)
            assert pow(ell, E, N) == 1 and 1 < factor < N and N % factor == 0
            print(f'multiple={multiplier}, E={E}, factor={factor}')


def mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def at(p, x):
    y = 0
    for c in reversed(p):
        y = x * y + c
    return y


def quotient_x_plus_one(f, s):
    # Quotient of f-s by X+1, with remainder allowed modulo the CRT modulus.
    q = [0] * (len(f) - 1)
    tail = 0
    for j in range(len(f) - 1, 0, -1):
        q[j - 1] = f[j] - tail
        tail = q[j - 1]
    return q, f[0] - s - tail


def nearest(x):
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


def prescribe_mark(N, ell, d, A, p, other):
    t = ell
    while t ** (2 * d) < N:
        t *= ell
    assert gcd(t * (t * t - 1), N) == 1
    g = gcd(t - 1, t + 1)
    u, v = (t - 1) // g, (t + 1) // g
    C, D = -(u * u), v * v
    w = [C**j * D ** (d - 1 - j) for j in range(d)]
    Q = 4 * p * other
    step = Q * (abs(C) + D + (N + max(map(abs, w)) - 1) // max(map(abs, w)))
    rad = A * A
    end = (2 * d + 1) * rad + 1
    S = 1
    while S < 4 * d * (step + 1) * (9 * d * end) ** d:
        S *= p
    s = (-1) ** d * S
    roots = [(d + j) * rad for j in range(1, d + 1)]
    fstar = [F(s)]
    for r in roots:
        fstar = mul(fstar, [F(r, r + 1), F(-1, r + 1)])
    hstar, rem = quotient_x_plus_one(fstar, s)
    assert rem == 0

    local = [(4, [2] + [0] * (d - 1) + [(-1) ** d * (s - 2) % 4])]
    for prime in (p, other):
        nu = next(z for z in range(1, prime) if pow(-z, (prime - 1) // 2, prime) == prime - 1)
        f = [1, 1] if prime == p else [1]
        for _ in range(d - 1 if prime == p else d):
            f = mul(f, [-nu, 1])
        if prime == other:
            scale = s * pow(at(f, -1), -1, prime) % prime
            f = [scale * c for c in f]
        local.append((prime, f))
    h0 = [0] * d
    for mod, f in local:
        h, rem = quotient_x_plus_one(f, s)
        assert rem % mod == 0
        lift = (Q // mod) * pow(Q // mod, -1, mod)
        h0 = [(x + lift * y) % Q for x, y in zip(h0, h, strict=True)]

    def prod_sum(x, y):
        return sum(a * b for a, b in zip(x, y, strict=True))

    residue = (-(D**d) * s * pow(C + D, -1, N) - prod_sum(w, h0)) * pow(Q, -1, N) % N
    zstar = [(h - x) / Q for h, x in zip(hstar, h0, strict=True)]
    k = residue + N * nearest((prod_sum(w, zstar) - residue) / N)
    z = [0] * d
    z[-1] = k * pow(w[-1], -1, w[0]) % w[0]
    z[0] = (k - w[-1] * z[-1]) // w[0]
    assert prod_sum(w, z) == k
    disp = (k - prod_sum(w, zstar)) / prod_sum(w, w)
    correction = [a + disp * b - c for a, b, c in zip(zstar, w, z, strict=True)]
    last = F(0)
    for j in range(d - 1):
        last = (D * last - correction[j]) / C
        kstep = nearest(last)
        z[j] -= C * kstep
        z[j + 1] += D * kstep
    assert abs(disp) * max(map(abs, w)) <= F(N, 2 * max(map(abs, w)))
    h = [x + Q * y for x, y in zip(h0, z, strict=True)]
    assert max(abs(a - b) for a, b in zip(h, hstar, strict=True)) <= step
    f = mul([1, 1], h)
    f[0] += s
    m = -u * pow(v, -1, N) % N
    assert at(f, -1) == s and at(f, -m * m) % N == 0
    assert f[-1] % 2 == 1 and f[0] % 4 == 2 and all(c % 2 == 0 for c in f[1:-1])
    assert f[-1] % p and gcd(*f) == 1 and gcd(f[-1], N) == 1
    derivative = [i * f[i] for i in range(1, d + 1)]
    assert at(derivative, -1) % p and all((at(f, -(a * a)) % p == 0) == (a % p in (1, p - 1)) for a in range(p))
    assert all(at(f, -(a * a)) % other for a in range(other))
    assert all(at(f, r - F(rad, 3)) * at(f, r + F(rad, 3)) < 0 for r in roots)
    assert (1 - m) * pow(1 + m, -1, N) % N == t % N
    return f, m, S


if __name__ == '__main__':
    print('CPython', python_version())
    sieve_fixture()
    # A bound-driven mark with pure smooth support, twice, on the same input.
    f1, m1, s1 = prescribe_mark(1009 * 1013, 3, 4, 3, 17, 19)
    f2, m2, s2 = prescribe_mark(1009 * 1013, 3, 4, 3, 19, 17)
    assert m1 == m2 and f1 != f2
    print(f'base construction: m={m1}, mark bit lengths {s1.bit_length()}, {s2.bit_length()}')
