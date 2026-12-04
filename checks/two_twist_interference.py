"""Direct finite check of two-twist-gauss-split. Standard library only.

Run: python3 checks/two_twist_interference.py. The first three fixed inputs
must give an integer to within 1e-8 and a proper gcd. The last two must give
zero global amplitude to within 1e-8 for both twists. No asymptotic inference.
"""

from math import cos, fsum, gcd, sin, sqrt, tau
from sys import version

from quartic_trace_ratio import trace


def legendre(x, p):
    residue = pow(x, (p - 1) // 2, p)
    return -1 if residue == p - 1 else residue


def observe(p, q):
    n = p * q
    jacobi = [legendre(x, p) * legendre(x, q) for x in range(n)]
    a = jacobi.index(-1)

    def amplitude(v):
        angles = [tau * ((v * x * x) % n) / n for x in range(n)]
        return complex(fsum(j * cos(t) for j, t in zip(jacobi, angles)),
                       fsum(j * sin(t) for j, t in zip(jacobi, angles)))

    m, twisted = amplitude(1), amplitude(a)
    if 3 in (p % 4, q % 4):
        assert max(abs(m), abs(twisted)) < 1e-8
        return n, a, 'vanish', '-'
    cp = legendre(q, p)*trace(p, 1)//2
    cq = legendre(p, q)*trace(q, 1)//2
    signed_z = (p + cp*sqrt(p)) * (q + cq*sqrt(q))
    assert abs(abs(m)**2/4 - signed_z) < 1e-8
    s = (abs(m)**2 + abs(twisted)**2) / 4 - 2 * n
    k = s * s / (4 * n)
    nearest = round(k)
    assert abs(k - nearest) < 1e-8
    divisor = gcd(nearest, n)
    assert divisor in (p, q)
    return n, a, nearest, divisor


if __name__ == '__main__':
    print('Python', version.split()[0])
    print('N twist rounded_K verified_divisor')
    for pair in ((5, 13), (5, 17), (13, 17), (3, 7), (5, 7)):
        print(*observe(*pair))
