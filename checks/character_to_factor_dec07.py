#!/usr/bin/env python3
"""CPython 3.10+, standard library. Run: python3 checks/character_to_factor_dec07.py
Inputs: explicit rings at t=3,5,7; cyclic degrees 2,3,4,5,8,9; factors
997,1009 for the CRT decoder; N=15,35,77 for direct DFTs. The decoder
uses a factor-backed square-probability fixture, not an algorithm for QR.
Expected last line: PASS: etale squares, anchor decoder, coherent sign bound
"""
from cmath import exp, pi
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt


def prime_powers(n):
    h = 2
    while h * h <= n:
        d = 1
        while n % h == 0:
            d *= h
            n //= h
        if d > 1:
            yield h, d
        h += 1
    if n > 1:
        yield n, n


def primes(limit):
    for t in range(3, limit + 1, 2):
        if all(t % u for u in range(3, isqrt(t) + 1, 2)):
            yield t


@cache
def log_table(t):
    divisors = [h for h, _ in prime_powers(t - 1)]
    g = next(g for g in range(2, t) if all(pow(g, (t-1)//h, t) != 1 for h in divisors))
    table = [None] * t
    x = 1
    for a in range(t-1):
        table[x] = a
        x = x*g % t
    return g, table


def legendre(a, s):
    x = pow(a % s, (s-1)//2, s)
    return -1 if x == s-1 else x


def crt_step(x, m, a, d):
    return x + m*((a-x)*pow(m, -1, d) % d), m*d


def cycles(permutation):
    remaining = set(range(len(permutation)))
    partition = []
    while remaining:
        x = next(iter(remaining))
        orbit = []
        while x in remaining:
            remaining.remove(x)
            orbit.append(x)
            x = permutation[x]
        partition.append(orbit)
    return partition


def independent_equalities(s, h, d, characters, D):
    # Frobenius partitions geometric points; sigma permutes that partition.
    a = sum(coeff * log_table(t)[1][s % t] for t, coeff in characters) % d
    fields = cycles([(i+a) % d for i in range(d)])
    if D and legendre(D, s) < 0 and len(fields[0]) % 2:
        return 0  # Every scalar from an odd-degree field is square after this extension.
    place = {x: j for j, orbit in enumerate(fields) for x in orbit}
    action = [place[(orbit[0] + d//h) % d] for orbit in fields]
    return len(fields) - len(cycles(action))


class SquareProbeFixture:
    def __init__(self, p, q):
        self.factors = p, q

    def nonsquare_possible(self, h, d, characters, D=0):
        # In production repeat random unit products and test them in the stated algebra.
        # Here 2^(-k) is the exact chance of a square, computed only by the fixture.
        k = sum(independent_equalities(s, h, d, characters, D) for s in self.factors)
        return k != 0


def decode(N, D, probe):
    value, modulus = 0, 1
    for ell in primes(100):
        assert N % ell  # Inputs here deliberately exercise reconstruction rather than trial division.
        log_value, log_modulus = 0, 1
        primitive, target = log_table(ell)
        for h, d in prime_powers(ell-1):
            for t in primes(2000):
                if (t-1) % d or N % t == 0:
                    continue
                c = log_table(t)[1][N % t] % d
                if gcd(c, d) == 1 and probe(h, d, [(t, 1)]):
                    break
            else:
                raise AssertionError(('missing finite fixture anchor', d))
            split_anchor_is_r = probe(h, d, [(t, 1)], D)
            total = target[N % ell] % d
            if t == ell:
                a0, a1 = 0, c
            else:
                hits = [j for j in range(d) if probe(h, d, [(ell, 1), (t, -j)])]
                if len(hits) == d:
                    a0, a1 = 0, total
                else:
                    assert len(hits) == 1
                    a1 = hits[0]*c % d
                    a0 = (total-a1) % d
            a = a0 if split_anchor_is_r else a1
            log_value, log_modulus = crt_step(log_value, log_modulus, a, d)
        assert log_modulus == ell-1
        value, modulus = crt_step(value, modulus, pow(primitive, log_value, ell), ell)
        if modulus > N:
            assert 1 < value < N and N % value == 0
            return value
    raise AssertionError('insufficient finite fixture targets')


class Ring:
    def __init__(self, s, lower):
        self.s, self.lower = s, lower  # monic modulus x^d + sum lower[i]*x^i
        self.d = len(lower)
        self.one = (1,) + (0,)*(self.d-1)

    def mul(self, a, b):
        v = [0] * (2*self.d-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                v[i+j] += x*y
        for k in range(2*self.d-2, self.d-1, -1):
            for j, c in enumerate(self.lower):
                v[k-self.d+j] -= v[k]*c
        return tuple(c % self.s for c in v[:self.d])

    def power(self, a, n):
        v = self.one
        while n:
            if n & 1:
                v = self.mul(v, a)
            a = self.mul(a, a)
            n //= 2
        return v


def check_rings():
    # d=3: Q(zeta_7+zeta_7^-1); d=4: Q(zeta_5), with order-two sigma.
    rings = [(3, 2, (1, 1), (-1, -1), (5, 7)),
             (7, 3, (-1, -2, 1), (-2, 0, 1), (5, 13)),
             (5, 2, (1, 1, 1, 1), (-1, -1, -1, -1), (3, 11))]
    for t, h, lower, sigma_x, characteristics in rings:
        for s in characteristics:
            R = Ring(s, lower)
            d = R.d
            elts = list(product(range(s), repeat=d))
            sq = {R.mul(z, z) for z in elts}
            sigma_basis = [R.power(sigma_x, k) for k in range(d)]
            # Determine the common field degree by applying actual finite-field Frobenius.
            x = (0, 1) + (0,)*(d-2)
            f = next(i for i in range(1, d+1) if R.power(x, s**i) == x)
            ys = []
            for z in elts:
                if R.power(z, s**f-1) != R.one:
                    continue
                image = tuple(sum(v*w for v, w in zip(z, col)) % s for col in zip(*sigma_basis))
                ys.append(R.mul(z, image))
            rank = independent_equalities(s, h, d, [(t, 1)], 0)
            assert Fraction(sum(y in sq for y in ys), len(ys)) == Fraction(1, 2**rank)
            if d == 2:
                masks = [R.mul(w, w) for w in elts if R.power(w, s**f-1) == R.one]
                reference = {u: masks.count(u)*len(ys) for u in set(masks)}
                observed = {}
                for u, y in product(masks, ys):
                    x = R.mul(u, y)
                    observed[x] = observed.get(x, 0) + 1
                difference = sum(abs(reference.get(x, 0)-observed.get(x, 0))
                                 for x in reference.keys() | observed.keys())
                assert Fraction(difference, 2*len(masks)*len(ys)) == 1-Fraction(1, 2**rank)
                for D in (1, next(k for k in range(2, s) if legendre(k, s) < 0)):
                    # Enumerate the scalar squares in R[T]/(T^2-D) itself.
                    scalar_sq = set()
                    for u, v in product(elts, repeat=2):
                        if not any(R.mul(u, v)):
                            scalar_sq.add(tuple((i+D*j) % s for i, j in zip(R.mul(u, u), R.mul(v, v))))
                    rank = independent_equalities(s, h, d, [(t, 1)], D)
                    assert Fraction(sum(y in scalar_sq for y in ys), len(ys)) == Fraction(1, 2**rank)


def check_decoder():
    p, q = 997, 1009
    oracle = SquareProbeFixture(p, q)
    for r, b in ((p, q), (q, p)):
        D = next(x for x in range(2, p*q) if legendre(x, r) == 1 and legendre(x, b) == -1)
        assert decode(p*q, D, oracle.nonsquare_possible) == r
    # All possible anchor/target logs, including a nonprimitive nonzero target.
    for h, d in ((2, 2), (2, 4), (2, 8), (3, 3), (3, 9), (5, 5)):
        for a, b, c in product(range(d), repeat=3):
            if c % h == 0:
                continue
            hits = [j for j in range(d) if a == 0 or (b-j*c) % d == 0]
            if len(hits) == d:
                assert a == 0
            else:
                assert len(hits) == 1 and b == hits[0]*c % d


def check_fourier():
    for p, q in ((3, 5), (5, 7), (7, 11)):
        N = p*q
        U = [x for x in range(N) if legendre(x, p)*legendre(x, q) == 1]
        for flip in (set(), {0}, set(range(0, len(U), 3))):
            signs = [legendre(x, p)*(-1 if i in flip else 1) for i, x in enumerate(U)]
            c = sum(a*legendre(x, p) for x, a in zip(U, signs))/len(U)
            mass = sum(abs(sum(a*exp(2j*pi*k*x/N) for a, x in zip(signs, U)))**2
                       for k in range(1, N) if gcd(k, N) != 1)/(N*len(U))
            bound = (1-1/(2*p)-1/(2*q))*c*c
            assert mass + 1e-12 >= bound
            if not flip:
                assert abs(mass-bound) < 1e-12


if __name__ == '__main__':
    check_rings()
    check_decoder()
    check_fourier()
    print('PASS: etale squares, anchor decoder, coherent sign bound')
