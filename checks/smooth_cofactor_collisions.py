"""Finite checks for smooth-cofactor-collision-family; CPython 3, standard library.
Scaled prime band {5,7,11,13,17,19}, two distinct cofactor primes, d even <=800.
Expected: at least one balanced, disjoint-cofactor collision; exact unique buckets;
all negative unit witnesses split; equal-sign and missing-prime-power controls.
These are arithmetic checks, not measurements of the asymptotic lower counts.
"""
from collections import defaultdict
from itertools import combinations
from math import gcd, prod
from sys import version


def primes_to(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[:2] = b'\x00\x00'
    for i in range(2, n + 1):
        if sieve[i]:
            yield i
            if i * i <= n:
                sieve[i*i::i] = bytes((n - i*i)//i + 1)


def jacobi(a, n):
    sign = 1
    while a := a % n:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): sign = -sign
        if (a % 4, n % 4) == (3, 3): sign = -sign
        a, n = n, a
    return sign if n == 1 else 0


def chain(n, m, a):
    odd = m // (m & -m)
    x = pow(a, odd, n)
    for _ in range((m & -m).bit_length()):
        g = gcd(x - 1, n)
        if 1 < g < n: return g
        x = x * x % n
    return None


def main():
    band = (5, 7, 11, 13, 17, 19)
    public_primes = tuple(primes_to(19))
    primes = set(primes_to(800 * 17 * 19 + 1))
    by_d = defaultdict(list)
    seen_primes = set()
    for d in range(2, 801, 2):
        for u, v in combinations(band, 2):
            a = u * v
            p = d * a + 1
            if p not in primes or any((p-1) % s == 0 for s in band if s not in (u, v)): continue
            assert p not in seen_primes
            seen_primes.add(p)
            by_d[d].append((p, a))
    seen = set()
    for d, bucket in by_d.items():
        for (p, a), (q, b) in combinations(sorted(bucket), 2):
            if 8*q > 9*p or gcd(a, b) != 1: continue
            n = p * q
            signs = [s for s in (13, 17, 29, 37, 41) if jacobi(s, n) == -1]
            if not signs: continue
            assert n not in seen and gcd(p-1, q-1) == d
            seen.add(n)
            m = (n-1) * prod(public_primes)
            assert m % (p-1) == m % (q-1) == 0
            for s in signs:
                assert jacobi(s, n) == jacobi(s, p) * jacobi(s, q)
                assert chain(n, m, s) in (p, q)
            for i in range(1, min(8, a, b)):
                for j in range(1, min(8, a, b)):
                    assert abs(i*p-j*q) >= d-abs(i-j)
    assert seen
    assert jacobi(1, 7*31) == 1 and chain(7*31, 30, 1) is None
    assert ((3*19-1)*2*3) % (19-1) != 0  # a single 3 is not interchangeable with 3^2
    print('CPython', version.split()[0], ':', len(seen), 'distinct balanced disjoint-cofactor products; negative witnesses, ratio and power controls pass')


if __name__ == '__main__':
    main()
