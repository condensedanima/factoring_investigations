"""Exact controls for the eight-variable frame note; run with python3 and SymPy.

Fixtures lie in the prime sampler's support, selected deterministically, not
sampled from its law. Expected: both orientations pass for (77,1), (539,2).
No oracle or factorization of a pencil determinant is used.
"""
from itertools import combinations
from math import gcd, lcm
from platform import python_version

import sympy as sp


def crt(x, m, y, n):
    x %= m
    if n == 1:
        return x
    return x + m * (((y - x) * pow(m, -1, n)) % n)


def fixture(N, k, v):
    a = k * N
    B = N**3
    start = 8 * N * B
    for p in sp.primerange(start, start + 10000):
        p = int(p)
        if p % 8 != 3 or pow(-a, (p - 1) // 2, p) != 1:
            continue
        c = crt(v * v * pow(p, -1, N), N, 3, 8)
        for j in range(B, B + 512):
            t = c + 8 * N * j
            if t == p or not sp.isprime(t) or pow(-a, (t - 1) // 2, t) != 1:
                continue
            b = p * t
            h = crt(pow(-a, (p + 1) // 4, p), p, pow(-a, (t + 1) // 4, t), t)
            assert v * v % N == b % N and h * h % b == (-a) % b
            return b, h
    raise AssertionError('fixture search exhausted')


def three_content(H):
    triples = tuple(combinations(range(4), 3))
    return gcd(*(int(H.extract(i, j).det()) for i in triples for j in triples))


def normal_matrix(V):
    W = V * lcm(*(int(x.q) for x in V))
    return W / gcd(*(int(x) for x in W))


def plane_exit(V, H, F, G, N, k, b, block):
    U = normal_matrix(V)
    H = normal_matrix(H)
    assert gcd(N, three_content(H)) == 1
    for x in U:
        g = gcd(N, int(x))
        if 1 < g < N:
            return 'factor', g
    gram = U.T * (F if block == 0 else G) * U
    d = next(x / y for x, y in zip(gram, H) if y)
    assert d.q == 1 and gram == d * H
    d = int(d)
    rows = U[4 * block:4 * block + 4, :]
    assert any(gcd(N, int(x)) == 1 for x in rows)
    for first, scalar in ((0, 1), (2, k)):
        g = gcd(N, d)
        if 1 < g < N:
            return 'factor', g
        assert g == N
        L, J = rows.row(first), rows.row(first + 1)
        assert all(int(x) % N == 0 for x in d * H - scalar * (L.T * L - b * J.T * J))
        for x, y in zip(L, J):
            if gcd(N, int(y)) == 1:
                r = int(x) * pow(int(y), -1, N) % N
                assert all(int(z) % N == 0 for z in L - r * J) and r * r % N == b % N
                return ('leading' if first == 0 else 'tail'), r
        assert all(int(z) % N == 0 for z in (*L, *J))
        d //= N
    raise AssertionError('unit block did not give a root')


def check(N, k):
    v = 29
    a = k * N
    b, h = fixture(N, k, v)
    c = (1, -b, a, -a * b)
    lead = [z * (1 - i * N * N) for i, z in enumerate(c, 1)]
    other = [z * i * N * N for i, z in enumerate(c, 1)]
    F = sp.diag(*lead, *other)
    G = sp.diag(*other, *lead)
    A = F - G
    D = A[:4, :4]
    skew = sp.Matrix([[0, 1, 2, 3], [-1, 0, 4, 5], [-2, -4, 0, 6], [-3, -5, -6, 0]])
    for s0, t0 in ((1, 1), (1, -1), (1, 2), (2, 1)):
        odd_rank = sum(int(z) % 2 for z in (s0 * F + t0 * G).diagonal())
        assert odd_rank == (8 if k == 1 else 4) // (1 if s0 % 2 and t0 % 2 else 2)
    for m, n, expected in ((k, b, N), (7 * k, b, N // 7), (a, 1, b), (a, b, 1)):
        d, s = m * n, a * b // (m * n)
        r = crt(v, m // k, 1, k)
        alpha, beta = crt(r, m, 0, n), crt(0, m, h, n)
        P = sp.eye(4)
        P[0, :] = sp.Matrix([[d, alpha, beta, 0]])
        H = P.T * sp.diag(*c) * P / d
        assert all(x.q == 1 for x in H)
        assert H[:3, :3].det() == -s and H.det() == s * s
        assert three_content(H) == s == expected
        R = D.inv() * P.inv().T / 2
        Bform = (F + G) / (2 * d)
        for sign in (1, -1):
            S = sp.diag(1, 1, 1, sign)
            e, f = P.col_join(S * P), R.col_join(-S * R)
            assert e.T * A * f == sp.eye(4)
            assert e.T * A * e == f.T * A * f == sp.zeros(4)
            assert e.T * Bform * e == H and e.T * Bform * f == sp.zeros(4)
            opp = f.T * Bform * f
            T = lcm(s, *(int(x.q) for x in opp))
            assert all(x.q == 1 and int(x) % s == 0 for x in T**4 * opp)
            K = skew if s != 1 else N * skew
            W = e / T + T * f * K.T
            J = T**2 * W.T * Bform * W
            assert W.T * A * W == sp.zeros(4) and J == H + T**4 * K * opp * K.T
            assert all(int(x) % s == 0 for x in J - H)
            if s == 1:
                assert plane_exit(e, H, F, G, N, k, b, 0) == ('leading', v)
                branch, result = plane_exit(W, J, F, G, N, k, b, 0)
                assert (1 < result < N and N % result == 0) if branch == 'factor' else result**2 % N == b % N
                tail = (a * P[2:, :]).col_join(P[:2, :])
                V = tail.col_join(S * tail)
                assert plane_exit(V, H, F, G, N, k, b, 0) == ('tail', v)
                assert plane_exit(V, H, F, G, N, k, b, 1) == ('tail', sign * v % N)
    print(f'N={N}, k={k}: exact contents N, N/7, M, 1; both components and tail exits passed')


if __name__ == '__main__':
    print(f'Python {python_version()}, SymPy {sp.__version__}')
    check(77, 1)
    check(539, 2)
