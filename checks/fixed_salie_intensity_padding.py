"""Run python3 checks/fixed_salie_intensity_padding.py (stdlib).

Compare direct Salié amplitudes on 45, 77 and their prime-padded moduli
with exact CRT frequencies. Check near-zero padding without division. Compare
quadratic Gauss correlation with dense DFTs, then check a factor-bearing
coefficient at 1048583^2*1048589, above the proof's cutoff. The final control
uses known prime powers to compute a reference coefficient; it does not
implement a factor-free intensity evaluator or Fourier learner.
"""

from cmath import exp
from itertools import product
from math import cos, gcd, isqrt, pi, sqrt
from platform import python_version


def e(m, x):
    return exp(2j * pi * (x % m) / m)


def jacobi(a, n):
    r = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        if a % 4 == n % 4 == 3:
            r = -r
        a, n = n % a, a
    return r if n == 1 else 0


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def direct(m, t):
    return abs(sum(jacobi(x, m) * e(m, t * (x + pow(x, -1, m)))
                   for x in range(1, m) if gcd(x, m) == 1))**2 / m


def frequencies(p, q):
    n = p*q
    f, g = 4*q*pow(q, -1, p) % n, 4*p*pow(p, -1, q) % n
    c = {}
    for a, b, d in product((-1, 0, 1), repeat=3):
        r = (a*f+b*g+d*4) % n
        c[r] = c.get(r, 0) + 2**((a == 0) + (b == 0) + (d == 0))
    return f, g, c


def gauss(n, a, b):
    d = gcd(a, n)
    if b % d:
        return 0
    m = n // d
    if m == 1:
        return 1
    a, b = a // d, b // d
    phase = -b*b*pow(4*a, -1, m)
    return (1 if m % 4 == 1 else 1j) * jacobi(a, m) * e(m, phase) / sqrt(m)


def correlation(n, c, k):
    return sum(cr*cs*e(n, r)*gauss(n, r-s, 2*r-k)
               for r, cr in c.items() for s, cs in c.items())


def main():
    print(f"Python {python_version()}")
    for p, q in ((9, 5), (7, 11)):
        n = p*q
        y = min((z for z in range(1, n) if gcd(z, n) == 1),
                key=lambda z: abs(cos(4*pi*(z*z % n)/n)))
        t = y*y % n
        residue = pow(t, -1, n)
        ell = next(r for r in range(n+residue, 64*n, n) if prime(r))
        inv = pow(n, -1, ell)
        ratio = 2 + 2*cos(8*pi*inv/ell)
        expected = direct(n, t)*ratio
        assert abs(direct(n*ell, 1) - expected) < 1e-8
        b = direct(n, t)*(2 + 2*cos(8*pi*t/n))
        assert abs(expected - b) <= 256*pi/(n*ell)
        f, g, c = frequencies(p, q)
        assert abs(b - sum(weight*e(n, r*t) for r, weight in c.items())) < 1e-8
        a = [sum(weight*e(n, r*x*x) for r, weight in c.items()).real for x in range(n)]
        perturb = [min(64, max(0, v + (-1)**x/64)) for x, v in enumerate(a)]
        for k in (0, 4, 2*f, 2*g):
            dense = sum(a[(x+1) % n]*a[x]*e(n, -k*x) for x in range(n))/n
            noisy = sum(perturb[(x+1) % n]*perturb[x]*e(n, -k*x) for x in range(n))/n
            assert abs(dense - correlation(n, c, k)) < 1e-8
            assert abs(noisy - dense) <= 2 + 1e-8
        print(f"N={n}, prime padding={ell}, smallest tested padding factor={ratio:.5f}")
    p = next(i for i in range(2**20+1, 2**20+512) if prime(i))
    q = next(i for i in range(p+1, p+512) if prime(i))
    n = p*p*q
    f, g, c = frequencies(p*p, q)
    for k, expected_divisor in ((f, q), (g, p*p)):
        coeff = correlation(n, c, 2*k)
        assert abs(coeff - c[k]**2*e(n, k)) < 4 and abs(coeff) > 12
        assert gcd(2*k, n) == expected_divisor
    print(f"Primary chirp controls passed at N={p}^2*{q}.")


if __name__ == "__main__":
    main()
