"""Run: python3 checks/small_norm_torus.py. CPython/SymPy, deterministic.
Test the proposed squared bit-length bound at all 7-mod-8 primes below 100000.
On four 3,7-mod-8 semiprimes separately cover each signed neighbor, then
multiply by 6 to test simultaneous coverage. Each chain sees only N,M.
"""
from math import gcd
from importlib.metadata import version as pkg_version
from sys import version
from sympy import primerange


def least_t(p):
    return next((t for t in range(1, p.bit_length()**2 + 1)
                 if pow(t*t+1, (p-1)//2, p) == p-1), None)


def split(n, M):
    odd = M
    while not odd & 1:
        odd //= 2
    h = (M//odd).bit_length() - 1
    # Ordinary multiplicative Miller chain.
    u = pow(2, odd, n)
    for _ in range(h + 1):
        g = gcd(u-1, n)
        if 1 < g < n:
            return g
        u = u*u % n
    # Norm of t + sqrt(t^2+1) is -1, so z = -(t+sqrt(D))^2.
    for t in range(1, n.bit_length()**2 + 1):
        D = t*t + 1
        g = gcd(D, n)
        if 1 < g < n:
            return g
        if g != 1:
            continue
        def mul(x, y):
            return ((x[0]*y[0] + D*x[1]*y[1]) % n,
                    (x[0]*y[1]+x[1]*y[0]) % n)
        b, z = ((-t*t-D) % n, -2*t % n), (1, 0)
        e = odd
        while e:
            if e & 1:
                z = mul(z, b)
            b, e = mul(b, b), e//2
        for _ in range(h + 1):
            g = gcd(n, z[0]-1, z[1])
            if 1 < g < n:
                return g
            z = mul(z, z)
    return None


if __name__ == '__main__':
    print('Python', version.split()[0], 'SymPy', pkg_version('sympy'))
    worst, count = (0, 0), 0
    for p in primerange(2, 100000):
        if p % 8 != 7:
            continue
        t = least_t(p)
        assert t is not None, p
        count += 1
        if t > worst[0]:
            worst = t, p
    print(f'q<100000: checked={count} max least t={worst[0]} first at q={worst[1]}')
    for p, q in ((11, 7), (19, 23), (59, 47), (43, 71)):
        n = p*q
        neighbors = (p-1,p+1,q-1,q+1)
        found = [split(n, s*m) for s in (1,6) for m in neighbors]
        assert all(g in {p,q} for g in found)
        print(f'N={n} eight signed-order cases: {found}')
