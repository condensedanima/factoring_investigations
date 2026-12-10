"""Exact controls for ../log/2026-12-08-scarce-splits.md. Python 3, stdlib.

Run: python3 checks/scarce_splits.py
The two 19-bit examples agree through 13 and have disjoint L(1) intervals.
The smoothness example leaves 149,29,47,127; the last CM prime is 151.
Prime factors are supplied only to verify these finite examples.
"""

from fractions import Fraction
from itertools import combinations
from math import isqrt, prod


SMALL = (2, 3, 5, 7, 11, 13, 17)


def prime(x):
    return x > 1 and all(x % d for d in range(2, isqrt(x) + 1))


def character(p):
    values = [-1] * p
    values[0] = 0
    for x in range(1, (p + 1) // 2):
        values[x * x % p] = 1
    return values


def l_interval(p, q):
    a, b = character(p), character(q)
    n, scale = p * q, 1 << 40
    position = maximum = scaled_sum = 0
    for j in range(1, n + 1):
        sign = a[j % p] * b[j % q]
        position += sign
        maximum = max(maximum, abs(position))
        scaled_sum += sign * (scale // j)
    assert position == 0
    # Each rounded term costs <=1/scale. Partial summation after a full
    # period bounds the infinite tail by maximum/n.
    error = Fraction(n, scale) + Fraction(maximum, n)
    center = Fraction(scaled_sum, scale)
    return center - error, center + error


def remove_factors(x, primes):
    for r in primes:
        while x % r == 0:
            x //= r
    return x


def phi2(x, y):
    # The classical modular polynomial for a cyclic 2-isogeny.
    return (x**3 + y**3 - x*x*y*y + 1488*x*y*(x+y)
            - 162000*(x*x+y*y) + 40773375*x*y
            + 8748000000*(x+y) - 157464000000000)


def main():
    intervals = []
    for p, q in ((563, 631), (647, 739)):
        assert prime(p) and prime(q) and p % 4 == q % 4 == 3
        assert 4*q <= 5*p and (p*q).bit_length() == 19
        a, b = character(p), character(q)
        assert all(a[r] == -b[r] for r in SMALL[:-1])
        lo, hi = l_interval(p, q)
        intervals.append((lo, hi))
        # Outward rounding, in millionths.
        print(f"N={p*q}: {lo*10**6//1} <= 10^6 L(1) <= {-((-hi*10**6)//1)}")
    assert intervals[1][0] - intervals[0][1] > Fraction(1, 20)
    assert prod(Fraction(r, r + 1) for r in SMALL[:-1]) == Fraction(715, 2304)

    p, q = 2087, 2539
    assert prime(p) and prime(q) and 4*q <= 5*p and p % 4 == q % 4 == 3
    a, b = character(p), character(q)
    assert all(a[r] == -b[r] for r in SMALL)
    cofactor = tuple(remove_factors(x, SMALL) for x in (p-1, p+1, q-1, q+1))
    assert cofactor == (149, 29, 47, 127)
    print(f"N={p*q}: 17-rough neighbor parts {cofactor}")

    # Rational CM j-invariants, one per imaginary quadratic field.
    cm = ((-3, 0), (-4, 1728), (-7, -3375), (-8, 8000),
          (-11, -32768), (-19, -884736))
    for (d, x), (e, y) in combinations(cm, 2):
        for m, value in ((1, x-y), (2, phi2(x, y))):
            assert value
            limit = m*m*d*e//4
            assert remove_factors(abs(value), (r for r in range(2, limit+1) if prime(r))) == 1
    assert (1728 + 3375) % 7 == 0  # 4*7 = abs((-4)*(-7)), equality at m=1.
    assert phi2(8000, -884736) % 151 == 0  # 4*151 <= 2^2*8*19.
    print("15 CM pairs at degrees 1,2: equality at 7; a 2-isogeny collision at 151")


if __name__ == "__main__":
    main()
