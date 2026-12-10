"""Prescribed-square prime-pair compression, exact finite checks (stdlib).

Run: python3 checks/prescribed_square_compression.py. CPython 3.14.8.
Inputs: 15, 45, 77, 143, target 4, fixed seeds below. Expected: exact
conditional independence for all square targets on the first three moduli;
both forms, a proper gcd, a global comparison and a mixed comparison occur.
The small prime window is scaled for exhaustive/fast checks, not a timing
or density estimate. Trial division certifies the small fixture primes.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt
from random import Random


@cache
def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n) + 1))


def coset_check(n):
    units = tuple(x for x in range(n) if gcd(x, n) == 1)
    sq = {x*x % n for x in units}
    expected = {(x, y) for x in units for y in units if (x*y) % n in sq}
    fiber = len(units) // len(sq)
    for target in sq:
        counts = Counter((s, target*v*v*pow(s, -1, n) % n)
                         for s, v in product(units, repeat=2))
        assert counts.keys() == expected and set(counts.values()) == {fiber}


def shortest_weighted(mod, root, weight):
    # Integral two-dimensional Gauss reduction of (mod,0), (root,1).
    def dot(a, b):
        return a[0]*b[0] + weight*a[1]*b[1]
    a, b = (mod, 0), (root, 1)
    while True:
        if dot(a, a) > dot(b, b):
            a, b = b, a
        norm, cross = dot(a, a), dot(a, b)
        if 2*abs(cross) <= norm:
            return a
        q = (2*cross + norm) // (2*norm)
        b = (b[0]-q*a[0], b[1]-q*a[1])


def crt(x, p, y, q):
    return x + p*(((y-x)*pow(p, -1, q)) % q)


def make_row(n, t, v, p, q, k, sign):
    """Public row constructor: no private square root parameter."""
    assert p != q and p % 8 == q % 8 == 3 and (p*q-t*v*v) % n == 0
    d = k*n
    r, s = pow(-d, (p+1)//4, p), pow(-d, (q+1)//4, q)
    assert (r*r+d) % p == (s*s+d) % q == 0
    m = p*q
    h = crt(r, p, sign*s, q)
    x, y = shortest_weighted(m, h, d)
    a, rem = divmod(x*x+d*y*y, m)
    w = x*pow(v, -1, n) % n
    assert rem == 0 and (x-h*y) % m == 0 and gcd(x, y) == 1
    assert a > 0 and 3*a*a <= 4*d and (w*w-t*a) % n == 0
    return a, w


def exercise(n, seed, rounds):
    t, rng = 4, Random(seed)
    # PNT asymptotics are not tested: draw from [8n^2,16n^2) in these fixtures.
    units = tuple(x for x in range(n) if gcd(x, n) == 1)
    forms, outcomes = set(), set()
    for _ in range(rounds):
        s, v = rng.choice(units), rng.choice(units)
        b = t*v*v*pow(s, -1, n) % n
        p, q = (crt(z, n, 3, 8) + 8*n*rng.randrange(n, 2*n) for z in (s, b))
        if p == q or not prime(p) or not prime(q):
            continue
        for k in (1, 2):
            if any(pow(-k*n, (l-1)//2, l) != 1 for l in (p, q)):
                continue
            forms.add(k)
            for sign in (-1, 1):
                a, w = make_row(n, t, v, p, q, k, sign)
                g = gcd(a, n)
                if g == 1:
                    masks = (z for z in units if (t*z*z-p*q) % n == 0)
                    roots = {w*v*pow(z, -1, n) % n for z in masks}
                    assert roots == {z for z in units if (z*z-t*a) % n == 0}
                if g > 1:
                    assert 1 < g < n and 1 < gcd(w, n) < n
                    outcomes.add('gcd')
                elif (h := isqrt(a))**2 == a:
                    r = w*pow(h, -1, n) % n
                    assert r*r % n == t
                    g = gcd(r-2, n)
                    outcomes.add('mixed' if 1 < g < n else 'global')
                    if g in (1, n):
                        assert r in (2, n-2)
    return forms, outcomes


if __name__ == '__main__':
    for modulus in (15, 45, 77):
        coset_check(modulus)
    forms, outcomes = set(), set()
    for modulus in (15, 45, 77, 143):
        ks, cases = exercise(modulus, 7121 + modulus, 5000)
        assert ks == {1, 2}
        forms.update(ks)
        outcomes.update(cases)
    assert forms == {1, 2} and outcomes == {'gcd', 'global', 'mixed'}
    print('Every square target: exact coset coupling on 15, 45, 77.')
    print('Both CRT orientations and both forms checked on 15, 45, 77, 143; gcd, global and mixed outcomes verified.')
