"""Finite arithmetic checks for the varied-degree log; Python 3, standard library.

Uses X^3+2X+1 in the lift tests.  The CRT product and exact truth values fit
in memory in these examples; this is not the asymptotic bitwise simulation.
Expected last line: all finite checks passed.
"""

from fractions import Fraction
from math import comb, gcd, isqrt
from sys import version


F = (1, 2, 0)  # X^3 = -1-2X.
ONE = (1, 0, 0)
ZERO = (0, 0, 0)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def reduce_at(x, m):
    return tuple(a % m for a in x) if m is not None else x


def mul(x, y, m=None):
    c = [0] * 5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            c[i + j] += a * b
    for i in (4, 3):
        for j, a in enumerate(F):
            c[i - 3 + j] -= c[i] * a
    return reduce_at(tuple(c[:3]), m)


def power(x, e, m):
    out = ONE
    while e:
        if e & 1:
            out = mul(out, x, m)
        x = mul(x, x, m)
        e >>= 1
    return out


def product(factors, m=None):
    a = ONE
    for factor in factors:
        a = mul(a, factor, m)
    return a


def prime(m):
    return m >= 2 and all(m % i for i in range(2, isqrt(m) + 1))


def center(a, m):
    a %= m
    return a - m if a > m // 2 else a


def certified_lift(factors, K):
    # Construct the exact integer expression only modulo small primes. Input to
    # each prime scan is the individual factors, not an oracle for their root.
    gamma3 = product(factors, 3)
    if gamma3 == ZERO or power(gamma3, 13, 3) != ONE:
        return None, 'initial'
    r = power(power(gamma3, 7, 3), 25, 3)  # sqrt, inverse in F_27
    assert mul(mul(r, r, 3), gamma3, 3) == ONE
    E = K + K % 2

    # |X*Y|_inf <= 16 |X|_inf |Y|_inf for the specified monic cubic.
    lg = sum(4 + max(abs(z) for z in x).bit_length() for x in factors)
    # For each summand in (9): a bound for binomial, c, U, ring products,
    # and the final Gamma*r. Deliberately overestimates to include signs.
    bound = (K + 2) * (lg + 2 * E + 32) + 2 * K + 10
    mod, residues = 1, [0, 0, 0]
    ell = max(2 * K + 1, 101)
    while mod.bit_length() <= bound + 2:
        if prime(ell):
            gamma = product(factors, ell)
            c = (1 - pow(3, E, ell)) * pow(4, -1, ell) % ell
            U = mul(gamma, mul(r, r, ell), ell)
            base = reduce_at(scale(c, add(ONE, scale(-1, U))), ell)
            total, term, choose = ZERO, ONE, 1
            for j in range(K):
                assert choose == comb(2 * j, j) % ell
                total = reduce_at(add(total, scale(choose, term)), ell)
                term = mul(term, base, ell)
                choose = choose * 2 * (2 * j + 1) * pow(j + 1, -1, ell) % ell
            values = mul(mul(gamma, r, ell), total, ell)
            inv = pow(mod, -1, ell)
            for i, value in enumerate(values):
                residues[i] += mod * ((value - residues[i]) * inv % ell)
            mod *= ell
        ell += 1
    candidate = tuple(center(center(z, mod), 3**K) for z in residues)
    if mul(candidate, candidate) != product(factors):
        return None, 'exact'
    return candidate, 'accepted'


def eval_poly(coeff, a, b):
    return sum(c * a**i * b ** (len(coeff) - 1 - i) for i, c in enumerate(coeff))


def base_form(N, g0, g1):
    d = 3
    c0 = [*F, 1]
    assert gcd(g0, g1) == 1
    t = eval_poly(c0, g0, g1) % 3
    k = N * pow(t, -1, 3) % 3
    c = [(v * k) % 3 for v in c0]
    S, rem = divmod(N - eval_poly(c, g0, g1), 3)
    assert not rem
    for i in range(d, 0, -1):
        e = S * pow(g0**i, -1, g1) % g1
        S, rem = divmod(S - e * g0**i, g1)
        assert not rem
        c[i] += 3 * e
    c[0] += 3 * S
    assert eval_poly(c, g0, g1) == N
    return c


def check_public_pivots():
    n0, n1, N = 22, 26, 35
    l = gcd(n0, n1)
    g0, g1 = n0 // l, n1 // l
    c = base_form(N, g0, g1)
    u, v, q = 7, 11, 17
    a0 = n0 * pow(n1, -1, q) % q
    for j in range(3, 27):
        a = a0 + q * j
        U, rem = divmod(n1 * a - n0, q)
        assert not rem and not U % l
        t = 3 * (g1 * a - g0)
        val = eval_poly(c, a, 1) + t * (u + a * v)
        assert val % 3 and N % gcd(t // 3, val) == 0
        assert (U // l) * q == g1 * a - g0
        if gcd(g1 * a - g0, N) != 1:
            continue
        assert gcd(t, val) == 1
        # For content in every paired phase, the large t in the modulus is free.
        for h in range(1, j):
            D = q * (j - h)
            for z in (0, 1, 2, 14):
                assert D % gcd(eval_poly(c, a, 1) + t * z, t * D) == 0
        m = g0 * pow(g1, -1, N) % N
        gamma = c[-1] * (a - m)
        # Cross multiplication also checks the noninvertible-constant branch.
        assert (q * c[-1] * (U // l) - g1 * gamma) % N == 0


def main():
    print('Python', version.split()[0])
    b, t, nu, a, lam, k = map(Fraction, ['.30', '.48', '.53', '.23', '.475', '.26'])
    assert (2 - 2 * b) / 3 < t < Fraction(1, 2)
    assert 1 - t < nu < 2 * b and t < nu
    assert 1 - b - t < a < (1 - nu) / 2
    assert max(1 - a - b, 1 - nu, b) < lam < t and nu - b < k < b
    check_public_pivots()
    derivative = (2, 0, 3)
    for A in ([], [2, 3], [5, 1, 5, 1]):
        factors = [(i, -1, 0) for i in A]
        root = product([derivative, *factors])
        K = max(abs(z).bit_length() for z in root) + 4
        result, stage = certified_lift([derivative, derivative, *factors, *factors], K)
        assert stage == 'accepted' and result in (root, scale(-1, root))
        # X=8 gives F(8)=529=23^2; this evaluation also covers a repeated prime.
        eval_ring = lambda x: (x[0] + 8 * x[1] + 64 * x[2]) % 529
        assert eval_ring(result) ** 2 % 529 == eval_ring(mul(root, root))
    # The norm of 2-X is 13, nonsquare in Q. Mod 3 it has a square root;
    # the final global test, not the initial residue test, must reject it.
    assert certified_lift([derivative, derivative, (2, -1, 0)], 9) == (None, 'exact')
    assert certified_lift([scale(-1, ONE)], 8) == (None, 'initial')
    print('all finite checks passed')


if __name__ == '__main__':
    main()
