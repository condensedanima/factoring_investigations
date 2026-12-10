"""Finite checks for the smooth-ideal winding sampler; CPython + SymPy.

The small direct lattice boxes independently expand generators. Big inputs need
binary recentering as in the note, not this finite reference implementation.
"""

from functools import lru_cache
from fractions import Fraction
from math import gcd, lcm, prod
from platform import python_version
from random import Random

import sympy
from sympy import Matrix, primerange
from compact_infrastructure_power import qfloor, wgauss
from paired_winding_windows import reference_unit


def mul(a, b, d):
    x, y = a
    z, t = b
    return x * z + d * y * t, x * t + y * z


def power(a, n, d):
    if n < 0:
        x, y = a
        norm = x*x - d*y*y
        a, n = (Fraction(x, norm), Fraction(-y, norm)), -n
    b = (1, 0)
    while n:
        if n & 1:
            b = mul(a, b, d)
        a, n = mul(a, a, d), n >> 1
    return b


@lru_cache(maxsize=None)
def box(d, z, k):
    s = 4**k
    b1, b2 = wgauss(d, 1, 0, 1, s)

    def radius(b):
        x, y = b
        a, c = (1+s*s) * (x*x+d*y*y), 2*(1-s*s)*x*y

        def enough(r):
            return qfloor(r*r*a - (16*z)**2*s, r*r*c, d) >= 0

        lo, hi = 0, 1
        while not enough(hi):
            hi *= 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if enough(mid):
                hi = mid
            else:
                lo = mid
        return hi

    return b1, b2, radius(b1), radius(b2)


def fixed_ideal_mass():
    # A generator and its epsilon-translates have exactly the same ideal (19).
    d, z, kmax = 77, 24, 64
    epsilon = reference_unit(d)
    parity = [Fraction(0), Fraction(0)]
    for j in range(-2, 12):  # covers every translate meeting this finite box union
        a = mul((19, 0), power(epsilon, j, d), d)
        x, y = a
        assert x*x - d*y*y == 19**2
        for k in range(1, kmax + 1):
            (a, b), (c, f), r, s = box(d, z, k)
            assert abs(a*f-b*c) == 1
            if abs(f*x-c*y) <= r and abs(-b*x+a*y) <= s:
                parity[j % 2] += Fraction(2, kmax*(2*r+1)*(2*s+1))
    assert all(parity)
    return round(float(parity[1] / sum(parity)), 6)


def valuations(x, y, d, base):
    n = abs(x*x - d*y*y)
    row = []
    for r, root in base:
        a, mod = 0, 1
        while n % r == 0:
            n //= r
            a += 1
            root += ((d-root*root)//mod * pow(2*root, -1, r) % r) * mod
            mod *= r
        v, at = 0, x + y*root
        while v < a and at % r == 0:
            v, at = v+1, at//r
        row.extend((v, a-v))
    return row if n == 1 else None


def relation_check():
    d, z, cutoff, kmax = 77, 24, 31, 64
    rng = Random(713)
    base = [(r, min(i for i in range(1, r) if (i*i-d) % r == 0))
            for r in primerange(3, cutoff+1) if pow(d, (r-1)//2, r) == 1]
    count = tries = 0
    while tries < 200000:
        cols, generators = [], []
        while len(cols) <= 2*len(base) and tries < 200000:
            tries += 1
            k = rng.randrange(1, kmax+1)
            (a, b), (c, e), r, s = box(d, z, k)
            v, w = rng.randint(-r, r), rng.randint(-s, s)
            x, y = v*a + w*c, v*b + w*e
            if z*z//4 <= abs(x*x - d*y*y) <= z*z:
                col = valuations(x, y, d, base)
                if col is not None:
                    cols.append(col)
                    generators.append((x, y))
        if len(cols) <= 2*len(base):
            break
        count += 1
        ker = Matrix(cols).T.nullspace()[0]
        den = lcm(*(int(v.q) for v in ker))
        c = [int(v*den) for v in ker]
        g = gcd(*c)
        c = [v//g for v in c]
        u, mask = (1, 0), 1
        for a, e in zip(generators, c):
            u, mask = mul(u, power(a, e, d), d), mask * pow(a[0], e, d) % d
        x, y = u
        assert x.denominator == y.denominator == 1 and x*x - d*y*y == 1
        assert int(x) % d == mask
        g = gcd(mask-1, d)
        assert (1 < g < d) == (abs(x) % 4 == 3)
        if 1 < g < d:
            return tries, count, g
    raise AssertionError('finite control was exhausted')


def correlated_twist_check():
    band = list(primerange(16, 33))
    p = 3
    q = next(q for q in primerange(37, 50000) if q % 4 == 3 and
             all(pow(p*q, (r-1)//2, r) == r-1 for r in band))
    n = p*q
    v = [r for r in band if r % 4 == 1]
    ell = max(v, key=lambda ell: sum(pow(ell, (r-1)//2, r) == r-1 for r in v))
    gain = [r for r in v if pow(n*ell, (r-1)//2, r) == 1]
    assert gain
    x, _ = reference_unit(n*ell)
    divisor = gcd(x-1, n)
    assert 1 < divisor < n
    return n, ell, gain, divisor


def auxiliary_obstruction(p, q):
    n = p*q
    pool = [a for a in primerange(3, 100) if n % a]

    def bit(a, r):
        return int(pow(a, (r-1)//2, r) == r-1)

    def vector(a):
        return bit(a, p) + 2*bit(a, q)

    z = vector(-1)
    for a in pool:
        if a % 4 != 3 or (z == 0 and not vector(a)) or (z and vector(a) not in (0, z)):
            continue
        for b in ([1] if z else pool):
            if not z and (b <= a or b % 4 != 3 or vector(b) != vector(a)):
                continue
            for s in pool:
                if s % 4 != 1 or vector(s) in (0, z or vector(a)) or not bit(a*b, s):
                    continue
                primes = [a, s] if z else [a, b, s]
                for subset in range(1, 1 << len(primes)):
                    d = prod(v for i, v in enumerate(primes) if subset & (1 << i))
                    assert vector(d) not in (0, z) or (s % 4 == 1 and d % s and bit(d, s))
                x, _ = reference_unit(n*prod(primes))
                divisor = gcd(x-1, n)
                assert 1 < divisor < n
                return n, primes, divisor
    raise AssertionError('no finite template fixture')


def mask_check():
    n, t = 77, 97
    d = n*t
    x, y = reference_unit(d)

    def label(x, y):
        e, den = 0, 1
        while (g := gcd(x, n)) == n:
            x, y, den = t*y, x//n, t*den
            e += 1
        return (e, x*pow(den, -1, n) % n) if g == 1 else g

    assert label(7, 1) == 7
    # theta*epsilon has zero scalar but its quotient by theta is mixed.
    assert label(d*y, x) == (1, x % n)
    assert label(n*x, n*y) == (2, x*pow(t, -1, n) % n)
    divisor = gcd(x-1, n)
    assert 1 < divisor < n
    return n, t, divisor


if __name__ == '__main__':
    print(f'Python {python_version()}, SymPy {sympy.__version__}')
    print('odd mass conditional on ideal (19) in the direct finite boxes:', fixed_ideal_mass())
    print('unplanted proposals, relation batches, divisor:', relation_check())
    print('native empty split band, twist, regained primes, Pell divisor:', correlated_twist_check())
    print('auxiliary obstruction at the last prime, both templates:',
          auxiliary_obstruction(5, 13), auxiliary_obstruction(3, 5))
    print('noninvertible atom cancellation:', mask_check())
