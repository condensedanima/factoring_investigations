"""Exact finite witnesses for log/2026-12-05-relative-norm-recursion.md.

Inputs: N=2881; reciprocal example (N,d,z)=(2623,-5,568). CPython 3.14.8, stdlib.
Run: python3 checks/relative_norm_recursion_dec05.py
Expect C=35, target=5, Q=-56, independent row=-72, and gcds (43, 67).
The trial factorizations are of 35, 56 and 72, each less than N^(2/3).
The reciprocal example has shortest quotient 2 and zero second-order root slopes.
"""

from collections import Counter
from math import gcd, isqrt, prod


def factor_small(h):
    """Return the prime multiplicities of a positive finite auxiliary."""
    exponents = Counter()
    p = 2
    while p * p <= h:
        while h % p == 0:
            exponents[p] += 1
            h //= p
        p = 3 if p == 2 else p + 2
    if h > 1:
        exponents[h] += 1
    return exponents


def square_parts(exponents, sign):
    kernel = sign * prod(p for p, e in exponents.items() if e & 1)
    root = prod(p ** (e // 2) for p, e in exponents.items())
    return kernel, root


def main():
    n = 2881
    m = isqrt(n) + 1
    c = m * m - n
    factors = factor_small(c)
    b = min(factors)
    # Choose the opposite root at the factored target b, and the largest
    # representative in this residue class no greater than m.
    x = m - (2 * m % b)
    q, rem = divmod(x * x - n, b)
    assert rem == 0
    # m^2 = C and x^2 = bQ mod n; do not assign roots individually to b or Q.
    merged = factors + Counter({b: 1}) + factor_small(abs(q))
    d, den = square_parts(merged, -1 if q < 0 else 1)
    num = m * x
    x2 = m - 1
    q2 = x2 * x2 - n
    d2, den2 = square_parts(factor_small(abs(q2)), -1 if q2 < 0 else 1)
    assert (c, b, q, q2, d, d2, den, den2) == (35, 5, -56, -72, -2, -2, 70, 6)
    assert max(c, abs(q), abs(q2)) ** 3 < n * n
    assert gcd(den * den2, n) == 1
    r1, r2 = num * pow(den, -1, n) % n, x2 * pow(den2, -1, n) % n
    assert r1 * r1 % n == r2 * r2 % n == d % n
    g, h = gcd(num * den2 - x2 * den, n), gcd(num * den2 + x2 * den, n)
    assert (g, h) == (43, 67) and g * h == n
    # Only after the public split: both auxiliary primes of C are nonsquares
    # at BOTH original primes, despite their product coming with the root m.
    assert all(pow(l, (p - 1) // 2, p) == p - 1 for l in factors for p in (g, h))
    print(f'N={n}; m={m}; C={c}={b}*{c // b}; x={x}; Q={q}; independent row={q2}')
    print(f'roots of {d}: {num}/{den}={r1} and {x2}/{den2}={r2} mod {n}')
    print(f'cross gcds=({g}, {h}); neither 5 nor 7 has a root at either prime')


def reciprocal_witness():
    n, d, z = 2623, -5, 568
    u, v = -51, 23
    e, rem = divmod(u * u - d * v * v, n)
    assert (z * z - d) % n == (u - z * v) % n == rem == 0 and e == 2
    # All old-lattice vectors have positive norm divisible by N. Norm N
    # would require a square congruent to N mod 5, which is impossible.
    assert n % 5 not in {i * i % 5 for i in range(5)}
    prime_pair = (43, 61)
    assert prod(prime_pair) == n
    assert all(pow(e, (p - 1) // 2, p) == p - 1 for p in prime_pair)
    lift = z - n * (((z * z - d) // n) * pow(2 * z, -1, n) % n)
    assert (lift * lift - d) % (n * n) == 0
    k = (u - lift * v) // n
    assert (e - 2 * z * v * k) % n == 0
    count = sum((u - (lift + 2 * n * z * h * h) * v) % (n * n) == 0 for h in range(n))
    assert count == 0
    print(f'N={n}; d={d}; z={z}; shortest cofactor={e}; second-order slopes={count}')


if __name__ == '__main__':
    main()
    reciprocal_witness()
