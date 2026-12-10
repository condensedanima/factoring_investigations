"""Exact small controls for the near-prime bridge, CPython 3.14 (standard library).

Input for both constructions: N=77, no factors. Expected: both find factor 7;
the first repeats the oriented ideal of norm 23, the second represents -73 twice.
The first search expands small coefficients, not the compact large-center routine.
"""
from math import gcd, isqrt


def mul(z, w, d):
    a, b = z
    c, e = w
    return a * c + d * b * e, a * e + b * c


def norm(z, d):
    a, b = z
    return a * a - d * b * b


def prime(n):
    return n > 1 and all(n % a for a in range(2, isqrt(n) + 1))


def same_ideal(n):
    x = isqrt(n) + 1
    kappa = x, 1
    v = norm(kappa, n)
    while not prime(x * x - n):
        x += 1
    first = x, 1
    # Find another generator of (kappa) without supplying a Pell unit.
    for b in range(1, 4097):
        s = n * b * b + v
        a = isqrt(s)
        if a * a != s:
            continue
        c, e = mul((a, b), (kappa[0], -kappa[1]), n)
        if c % v or e % v:
            continue
        u = c // v, e // v
        assert norm(u, n) == 1
        factor = gcd(u[0] - 1, n)
        if 1 < factor < n:
            second = mul((a, b), first, n)
            assert second == mul(mul(kappa, u, n), first, n)
            assert norm(second, n) == v * norm(first, n)
            return norm(first, n), (a, b), u, factor
    raise AssertionError('fixture search exhausted')


def two_fields(n):
    # Secant through (1,1) in Q(sqrt(n)), Q(sqrt(2n)). Primitive A,B,C.
    a, b, c = isqrt(n) - 1, 1, 1
    u, v = a * a, n * (b * b - 2 * c * c)
    xx, xy, yx, yy = -(u + v), -2 * a * b, u - v, -2 * a * c
    g = gcd(xx, xy, yx, yy)
    z, w = (xx // g, xy // g), (yx // g, yy // g)
    h = norm(z, n)
    assert h == norm(w, 2 * n) and prime(abs(h)) and gcd(h, n) == 1
    # The new-to-old scalar-root ratio is +1 exactly at primes dividing A.
    factor = gcd(z[0] - w[0], n)
    assert factor == gcd(a, n) and 1 < factor < n
    return z, w, h, factor


if __name__ == '__main__':
    print('oriented prime norm, second transporter, unit, gcd:', same_ideal(77))
    print('two field elements, common norm, gcd:', two_fields(77))
