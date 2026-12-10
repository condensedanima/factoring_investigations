"""Exact random HNF and four-square shells given the index, never its factors.

Run: python3 checks/uniform_hecke_shell.py  (Sage's proven primality test).
Controls exhaust every HNF, unit and signed integral point for the listed
indices, including noncyclic and ramified ideals. No frequency fit is used.
"""
from itertools import product
from math import gcd, isqrt, prod
from platform import python_version
from random import Random, SystemRandom

from sage.all import ZZ
from sage.version import version


# Hamilton coordinates doubled for H: all integers even or all odd.
ONE = (2, 0, 0, 0)
ZERO = (0, 0, 0, 0)
UNITS = tuple(tuple((s if i == j else 0) for i in range(4))
              for j in range(4) for s in (2, -2)) + tuple(product((-1, 1), repeat=4))


def raw(x, y):
    a, b, c, d = x
    w, i, j, k = y
    return (a*w-b*i-c*j-d*k, a*i+b*w+c*k-d*j,
            a*j-b*k+c*w+d*i, a*k+b*j-c*i+d*w)


def mul(x, y):
    return tuple(t//2 for t in raw(x, y))


def ramified(e):
    # (1+i)^2 = 2i; all output coordinates still doubled.
    t = e//2
    u = ((2, 0), (0, 2), (-2, 0), (0, -2))[t % 4]
    z = (u[0] << t, u[1] << t, 0, 0)
    return mul(z, (2, 2, 0, 0)) if e % 2 else z


def right_gcd(a, b):
    while b != ZERO:
        den = sum(t*t for t in b)
        num = raw(a, (b[0], -b[1], -b[2], -b[3]))
        candidates = (tuple(2*((2*x+(1-e)*den)//(2*den))+e for x in num) for e in (0, 1))
        q = min(candidates, key=lambda v: sum((2*x-y*den)**2 for x, y in zip(num, v)))
        r = tuple(x-y for x, y in zip(a, mul(q, b)))
        a, b = b, r
    return a


def minus_one(m, rng):
    """Solve a²+b²=-1 mod odd m; primes are sampled at fixed modulus 4 on average."""
    y0 = (4*m)**2
    while True:
        x, y = rng.randrange(m), rng.randrange(m)
        t = (x*x+y*y) % m
        if gcd(t, m) != 1:
            continue
        r = (-t) % m
        r += m*((1-r)*pow(m, -1, 4) % 4)
        p = y0+r+4*m*rng.randrange(y0//(4*m))
        if not ZZ(p).is_prime(proof=True):
            continue
        while True:
            s = pow(rng.randrange(1, p), (p-1)//4, p)
            if s*s % p == p-1:
                break
        c, d = p, min(s, p-s)
        while d*d > p:
            c, d = d, c % d
        c, d = d, isqrt(p-d*d)
        assert c*c+d*d == p
        inv = pow(t, -1, m)
        return (inv*(c*x+d*y) % m, inv*(d*x-c*y) % m)


def ideal_generator(m, a, b, d, split):
    """Rows land in span((a,0),(b,d)); ad=m. Return a generator, up to a left unit."""
    if m == 1:
        return ONE
    x, y = split
    half = (m+1)//2

    def lift(u, v):
        # Lift [[u,v],[0,0]] by the reduced trace pairing with 1,I,J,IJ.
        return tuple(2*(half*w % m) for w in (u, -v, -x*u-y*v, y*u-x*v))

    return right_gcd(right_gcd((2*m, 0, 0, 0), lift(a, 0)), lift(b, d))


def inverse_power(n, exponent, rng):
    """Sample d in [1,n] with exact probabilities proportional to d^(-exponent)."""
    while True:
        h = 1 << rng.randrange(n.bit_length())
        d = h+rng.randrange(h)
        if d <= n and rng.randrange(d**exponent) < h:
            return d


def sample_hnf(n, rank, rng):
    if n < 1 or rank < 1:
        raise ValueError('positive index and rank required')
    while True:
        left, diag = n, [1]*rank
        for i in range(1, rank):
            d = inverse_power(n, i, rng)
            if left % d:
                break
            diag[i], left = d, left//d
        else:
            diag[0] = left
            return tuple(tuple(0 if j < i else d if j == i else rng.randrange(d)
                               for j in range(rank)) for i, d in enumerate(diag))


def integral_point(m, pi, a, b, d, split, rng):
    alpha = ideal_generator(m, a, b, d, split)
    z = mul(mul(rng.choice(UNITS), alpha), pi)
    if z[0] % 2 == 0:
        return tuple(t//2 for t in z)
    return None


def raw_four(n, bound, rng):
    """One trial: each ordered integral point of norm n has mass 1/(24 L bound)."""
    if bound < 1 or not 0 <= n <= bound:
        raise ValueError('expected bound >= 1 and 0 <= n <= bound')
    L = bound.bit_length()
    if n == 0:
        return ZERO if rng.randrange(24*L*bound) == 0 else None
    e = (n & -n).bit_length()-1
    m = n >> e
    if rng.randrange(bound) >= m:
        return None
    h = 1 << rng.randrange(L)
    d = h+rng.randrange(h)
    if m % d or rng.randrange(d) >= h:
        return None
    a = m//d
    split = minus_one(m, rng) if m > 1 else None
    return integral_point(m, ramified(e), a, rng.randrange(a), d, split, rng)


def sample_four(n, rng=None):
    if n < 0:
        raise ValueError('nonnegative norm required')
    if n == 0:
        return ZERO
    if rng is None:
        rng = SystemRandom()
    e = (n & -n).bit_length()-1
    m, pi = n >> e, ramified(e)
    split = minus_one(m, rng) if m > 1 else None
    while True:
        (a, b), (_, d) = sample_hnf(m, 2, rng)
        point = integral_point(m, pi, a, b, d, split, rng)
        if point is not None:
            return point


def signed_shell(n):
    h = isqrt(n)
    out = set()
    for x in range(-h, h+1):
        for y in range(-isqrt(n-x*x), isqrt(n-x*x)+1):
            rem = n-x*x-y*y
            for z in range(-isqrt(rem), isqrt(rem)+1):
                w = isqrt(rem-z*z)
                if w*w == rem-z*z:
                    out.update(((x, y, z, w), (x, y, z, -w)))
    return out


def controls():
    rng = Random(123925)
    print('Python', python_version(), 'SageMath', version)
    assert sample_four(0, rng) == ZERO
    for n in (1, 2, 4, 8, 9, 18, 25, 27, 45, 49, 64, 75, 77, 81, 108, 225):
        e = (n & -n).bit_length()-1
        m, pi = n >> e, ramified(e)
        split = minus_one(m, rng) if m > 1 else None
        if split:
            assert (sum(x*x for x in split)+1) % m == 0
        out, hcount = set(), 0
        for d in range(1, m+1):  # enumerate only in the independent finite control
            if m % d:
                continue
            a = m//d
            for b in range(a):
                alpha = ideal_generator(m, a, b, d, split)
                assert sum(t*t for t in alpha) == 4*m
                hcount += 1
                for u in UNITS:
                    z = mul(mul(u, alpha), pi)
                    if z[0] % 2 == 0:
                        row = tuple(t//2 for t in z)
                        assert row not in out
                        out.add(row)
        assert out == signed_shell(n) and sample_four(n, rng) in out
        assert len(out) == (8 if e == 0 else 24)*hcount
        print('N=%d ideals=%d signed_points=%d' % (n, hcount, len(out)))
    for n in (0, 1, 2, 9, 45):
        pt = None
        while pt is None:
            pt = raw_four(n, 50, rng)
        assert pt in signed_shell(n)
    print('common-scale proposals at 0, 1, 2, 9 and 45 passed')
    for r, m in ((1, 1), (1, 101), (3, 36), (10, 1), (12, (1 << 131)+1)):
        H = sample_hnf(m, r, rng)
        assert prod(H[i][i] for i in range(r)) == m
        assert all(0 <= H[i][j] < H[i][i] for i in range(r) for j in range(i+1, r))
        assert all(H[i][j] == 0 for i in range(r) for j in range(i))
    print('rank/index endpoints passed, including rank 12 at a 132-bit index')


if __name__ == '__main__':
    controls()
