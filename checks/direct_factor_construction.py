"""Factor a balanced product using only N and public, fallible residue predictions.

Usage: python3 checks/direct_factor_construction.py [N [degree u v]]
Without N, run the fixed controls. Requires cypari2, fpylll and their native libraries.
See log/direct-factor-construction.md for the determinant bound and source comparison.
"""
from itertools import count
from math import comb, gcd, isqrt, log2, prod
from sys import argv

from cypari2 import Pari
from fpylll import IntegerMatrix, LLL


PARI = Pari()


def blocks_for(n, numerator=3, denominator=8):
    """Shortest prefix of complete triples with M^denominator >= n^numerator."""
    blocks, pending, m = [], [], 1
    target = n**numerator
    for ell in count(3, 4):
        if any(ell % d == 0 for d in range(3, isqrt(ell) + 1, 2)):
            continue
        pending.append(ell)
        m *= ell
        if len(pending) == 3:
            blocks.append(tuple(pending))
            pending.clear()
            if m**denominator >= target:
                return tuple(blocks), m


def xtime(s):
    """Multiply by t in F_2[t]/(t^3+t+1)."""
    return (s << 1) ^ (0b1011 if s & 4 else 0)


def rotate(s, j):
    for _ in range(j):
        s = xtime(s)
    return s


def signs_and_odd(x, block):
    s, h = 0, []
    for i, ell in enumerate(block):
        minus = pow(x, (ell - 1) // 2, ell) == ell - 1
        s |= int(minus) << i
        h.append((-x if minus else x) % ell)
    return s, h


def encode_block(s, h, block):
    return tuple((-y if s >> i & 1 else y) % ell
                 for i, (y, ell) in enumerate(zip(h, block)))


def inverse_product_residues(n, blocks, j):
    """r mod ell such that r * tau^j(r) = n on every entire triple."""
    inverse_sign = [0] * 8
    for s in range(8):
        inverse_sign[s ^ rotate(s, j)] = s
    for block in blocks:
        s, h = signs_and_odd(n, block)
        odd_roots = (pow(y, (ell + 1) // 4, ell) for y, ell in zip(h, block))
        yield from encode_block(inverse_sign[s], odd_roots, block)


def crt(residues, primes):
    a, m = 0, 1
    for r, ell in zip(residues, primes, strict=True):
        a += m * ((r - a) * pow(m, -1, ell) % ell)
        m *= ell
    return a


def balance_window(n):
    lo, hi = isqrt(n // 2), isqrt(2 * n)
    center = (lo + hi) // 2
    return center, max(1, hi - center)


def interpolate(n, m, a, degree, u, v):
    """One exact integer polynomial for the joint N,M interpolation lattice."""
    center, radius = balance_window(n)
    c = center - n * (a * pow(n, -1, m) % m)
    total = n**u * m**v
    scales = [radius**i for i in range(degree + 1)]
    basis = IntegerMatrix(degree + 1, degree + 1)
    for i in range(degree + 1):
        lead = n**max(u - i, 0) * m**max(v - i, 0)
        # Multiples of total * x^k vanish modulo the required p^u G^v.
        mod = total // lead
        power = 1
        basis[i, i] = lead * scales[i]
        for k in reversed(range(i)):
            power = power * c % mod
            r = comb(i, k) * power % mod
            if 2 * r > mod:
                r -= mod
            basis[i, k] = lead * r * scales[k]
    LLL.reduction(basis, delta=0.99, eta=0.501, method='proved',
                  float_type='mpfr', precision=max(150, 8 * (degree + 1)))
    # The column scales divide every row even after reduction.
    return [int(basis[0, j]) // scales[j] for j in range(degree + 1)]


def integer_roots(coeffs, radius):
    """Exact closed-interval root counts; never factor a polynomial coefficient."""
    h = PARI.Polrev(coeffs)
    pending = [(-radius, radius)]
    while pending:
        lo, hi = pending.pop()
        if lo == hi:
            if h(lo) == 0:
                yield lo
        elif h.polsturm([lo, hi]):
            mid = (lo + hi) // 2
            pending.extend(((lo, mid), (mid + 1, hi)))


def split(n, degree=9, u=5, v=8, *, modulus_power=(3, 8)):
    """Return (proper divisor, witness j) or (None, None); j=0 means trial gcd."""
    if n < 3 or not (0 <= u <= degree and 0 <= v <= degree and degree >= 1):
        raise ValueError('need N >= 3 and multiplicities between 0 and degree')
    if n % 2 == 0:
        return 2, 0
    blocks, m = blocks_for(n, *modulus_power)
    primes = tuple(ell for block in blocks for ell in block)
    if gcd(m, n) != 1:
        return next(((ell, 0) for ell in primes if ell < n and n % ell == 0), (None, None))
    center, radius = balance_window(n)
    for j in range(1, 7):
        a = crt(inverse_product_residues(n, blocks, j), primes)
        coeffs = interpolate(n, m, a, degree, u, v)
        for z in integer_roots(coeffs, radius):
            p = z + center
            if 1 < p < n and n % p == 0:
                return p, j
    return None, None


def certified(n, p, m, g, d=9, u=5, v=8):
    """Integer-only comparison of the LLL sufficient inequality; audit only."""
    h = d + 1
    _, radius = balance_window(n)
    return (2**(h*d) * h**(2*h) * radius**(2*d*h)
            * n**(2*u*(u+1)) * m**(2*v*(v+1)) < (p**u * g**v)**(4*h))


def check_local():
    block = (3, 7, 11)
    m = prod(block)
    for j in range(1, 7):
        for x in range(1, m):
            if gcd(x, m) != 1:
                continue
            s, h = signs_and_odd(x, block)
            y = crt(encode_block(rotate(s, j), h, block), block)
            r = crt(inverse_product_residues(x*y, (block,), j), block)
            assert r == x


def check():
    from importlib.metadata import version
    from platform import python_version

    print('CPython', python_version(), 'fpylll', version('fpylll'),
          'cypari2', version('cypari2'), 'PARI', PARI.version())
    # Missing profiles, a prime that is itself a sieve prime, and gcd(M,N)=N.
    p0, q0 = 1324595842117342423358549857, 2017842265182967257116389057
    assert PARI.isprime(p0) and PARI.isprime(q0)
    assert split(p0*q0) == (None, None)
    assert split(7) == (None, None) and split(21) == (3, 0)
    assert split(14) == (2, 0)
    # Endpoint and repeated roots: (x^2-25)^2*x over the closed window.
    assert sorted(integer_roots([0, 625, 0, -50, 0, 1], 5)) == [-5, 0, 5]
    check_local()
    print('hostile 181-bit product: no split; small gcd, endpoint and six local permutations passed')

    # Fixed factors label results *after* each N-only call. No good-prime mask
    # or residue is fed to split. The last input distinguishes the two degrees.
    fixtures = (
        (p0, 2017842820848503201829406783, (9, 5, 8)),
        (91025533151351038976534693017214483551,
         138665064520437135244239566601629291203, (9, 5, 8)),
        (819885114363250539221715659525415413318010959584714073,
         1248983865805699423015261196194713914092286154705231271, (18, 9, 15)),
    )
    for p, q, schedule in fixtures:
        n = p*q
        assert PARI.isprime(p) and PARI.isprime(q) and p < q < 2*p
        if schedule[0] == 18:
            assert split(n) == (None, None)
        r, j = split(n, *schedule)
        assert r in (p, q) and j
        blocks, m = blocks_for(n)
        primes = tuple(ell for block in blocks for ell in block)
        a = crt(inverse_product_residues(n, blocks, j), primes)
        g = gcd(r-a, m)
        assert certified(n, r, m, g, *schedule)
        assert gcd((q-p)*(q+p), m) < m and g < m
        # Same public residues, ordinary CRT interpolation only.
        assert split(n, schedule[0], 0, schedule[2]) == (None, None)
        print(f'{n.bit_length()} bits, d={schedule[0]}, j={j}, divisor={r}, '
              f'log2(G)/log2(M)={log2(g)/log2(m):.4f}, certified; '
              f'CRT-only missed; ordinary Fermat checks={(p+q)//2-isqrt(n)}')


if __name__ == '__main__':
    if len(argv) in (2, 5):
        print(split(*(int(arg) for arg in argv[1:])))
    elif len(argv) == 1:
        check()
    else:
        raise SystemExit('usage: direct_factor_construction.py [N [degree u v]]')
