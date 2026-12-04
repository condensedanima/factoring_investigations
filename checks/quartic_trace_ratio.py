"""Finite check of quartic-trace-ratio; CPython standard library, no randomness.

Run: python3 checks/quartic_trace_ratio.py. Four fixed prime pairs include an
unbalanced pair. Each must recover both primes (one per negative-Jacobi twist)
and distinguish a positive-Jacobi nonsquare from 1 using the trace mod 8.
"""

from math import gcd
from sys import version


def jacobi(a, n):
    a %= n
    sign = 1
    while a:
        while not a & 1:
            a >>= 1
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def trace(n, b):
    return sum(jacobi(x * (x * x - b), n) for x in range(n))


def shortest_norm(modulus, m):
    a, b = (1, m), (0, modulus)
    while True:
        norm = a[0]**2 + a[1]**2
        dot = a[0] * b[0] + a[1] * b[1]
        t = (2 * dot + norm) // (2 * norm)
        b = b[0] - t * a[0], b[1] - t * a[1]
        if b[0]**2 + b[1]**2 >= norm:
            return norm
        a, b = b, a


def check(p, q):
    n = p * q
    twists = {}
    for a in range(1, n):
        signs = jacobi(a, p), jacobi(a, q)
        if 0 not in signs:
            twists.setdefault(signs, a)
        if len(twists) == 4:
            break
    base = trace(n, 1)
    assert base % 8 == 4 and trace(n, twists[-1, -1]) % 8 == 0
    modulus = 1 << (n // 5).bit_length()  # exceeds both possible flipped primes
    found = []
    for signs, expected in (((-1, 1), p), ((1, -1), q)):
        twisted = trace(n, twists[signs])
        assert twisted % 8 == 0
        assert twisted % 16 == (8 if expected % 8 == 5 else 0)
        g = gcd(base, twisted)
        assert (base**2 + twisted**2) == expected * g**2
        ratio = (twisted // 4) * pow(base // 4, -1, modulus) % modulus
        recovered = shortest_norm(modulus, ratio)
        assert recovered == expected and n % recovered == 0
        found.append(recovered)
    return found


if __name__ == '__main__':
    print('Python', version.split()[0])
    for pair in ((5, 13), (5, 17), (13, 17), (5, 229)):
        print(f'N={pair[0] * pair[1]} recovered={check(*pair)}')
    h = {1: 1, 5: 7, 9: 5, 13: 3}
    for p, q in ((5, 13), (41, 89), (5, 17), (13, 17), (5, 41)):
        predicted = (h[p*q % 16] + 4*(p % 8 == q % 8 == 5)) % 8
        assert trace(p*q, 1) % 32 == 4*predicted
    assert 65 % 512 == 3649 % 512 and (trace(65, 1) % 32, trace(3649, 1) % 32) == (20, 4)
    print('untwisted trace: mixed classes pass; same N mod 512 gives 20 and 4 mod 32')
