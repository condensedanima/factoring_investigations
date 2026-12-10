"""Direct finite DFT and continued fractions; CPython 3, stdlib. A labeled
order-12 orbit and an order-15 orbit have nonprimitive low harmonics on a
nondivisible dyadic clock. The tests are small truth tables, not scalable tests.
"""
from cmath import exp, pi
from fractions import Fraction
from math import cos, gcd
from platform import python_version


def coefficient(values, j):
    return sum(y * exp(-2j*pi*j*x/len(values)) for x, y in enumerate(values)) / len(values)


def denominators(k, q):
    p0, p1 = 1, 0
    while q:
        a, rem = divmod(k, q)
        p0, p1 = p1, a*p1+p0
        yield p1
        k, q = q, rem


def check(modulus, g, r, j, h, clock):
    work = [pow(g, x, modulus) for x in range(r)]
    assert len(set(work)) == r and pow(g, r, modulus) == 1
    test = {w: (1+cos(2*pi*j*x/r))/2 for x,w in enumerate(work)}
    values = [test[w] for w in work]
    gap = abs(sum(values[:h])-sum(values[h:2*h]))/h
    assert gap > .06 and 1 < gcd(j, r) <= j
    k = round(Fraction(j*clock, r))
    lifted = [test[pow(g, x, modulus)] for x in range(clock)]
    full = coefficient(lifted, k)
    peak = coefficient(values, j) * sum(exp(2j*pi*x*(j/r-k/clock)) for x in range(clock))/clock
    assert abs(full-peak) <= 2*r/clock and abs(full) > .15
    ds = set(denominators(k, clock))
    assert r//gcd(j,r) in ds and r//gcd(j,r) < r
    verified = [u*d for d in ds for u in range(1, j+1) if u*d <= modulus and pow(g, u*d, modulus) == 1]
    assert min(verified) == r
    print(f'r={r}, j={j}, Q={clock}, k={k}, interval gap={gap:.6f}, finite weight={abs(full)**2:.6f}, recovered={min(verified)}')


if __name__ == '__main__':
    print('CPython', python_version())
    check(13, 2, 12, 2, 2, 1024)
    check(31, 9, 15, 3, 2, 4096)
