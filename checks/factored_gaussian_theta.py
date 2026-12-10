"""Toy checks of the unconditional diagonal-theta reduction (no order oracle).

Run: python3 checks/factored_gaussian_theta.py. Fixed seed, integer arithmetic.
Samples use LLP Algorithms 2 and 4 (Theorem 2, the slower polynomial sampler).
The explicit mod-2 coefficient support is for verification, not a polytime predictor.
"""
from collections import Counter
from math import gcd, isqrt, lcm, prod
from platform import python_version
from random import Random

import sympy


def mul(z, w, N=None):
    a, b = z
    c, d = w
    x, y = a*c-b*d, a*d+b*c
    return (x, y) if N is None else (x % N, y % N)


def power(z, n, N=None):
    y = (1, 0)
    while n:
        if n & 1:
            y = mul(y, z, N)
        z = mul(z, z, N)
        n >>= 1
    return y


def gaussian_prime(p, rng):
    while True:
        r = rng.randrange(2, p-1)
        if pow(r, (p-1)//2, p) == p-1:
            break
    r = pow(r, (p-1)//4, p)
    a, b = p, min(r, p-r)
    while b*b > p:
        a, b = b, a % b
    t = isqrt(p-b*b)
    assert b*b+t*t == p
    return b, t


def factored_gaussian(bound, rng):
    # Odd descending list, accepting a rational norm with its correct weight.
    while True:
        M = bound if bound & 1 else bound-1
        fac = Counter()
        while M > 1:
            draw = rng.randrange(M)
            M = 1 if draw == 0 else 3+2*((draw-1)//2)
            if sympy.isprime(M):
                fac[M] += 1
        while rng.randrange(2):
            fac[2] += 1
        norm = prod(p**a for p, a in fac.items())
        if norm > bound or any(a & 1 for p, a in fac.items() if p % 4 == 3):
            continue
        weight = prod(a+1 for p, a in fac.items() if p % 4 == 1)
        if rng.randrange(bound << sum(a for p, a in fac.items() if p != 2)) < norm*weight:
            break
    z = power((1, 1), fac[2])
    split = {}
    for p, a in fac.items():
        if p % 4 == 3:
            z = mul(z, (p**(a//2), 0))
        elif p % 4 == 1:
            pi = split[p] = gaussian_prime(p, rng)
            j = rng.randrange(a+1)
            z = mul(mul(z, power(pi, j)), power((pi[0], -pi[1]), a-j))
    while z[0] <= 0 or z[1] < 0:
        z = -z[1], z[0]
    assert z[0]*z[0]+z[1]*z[1] == norm
    return z, split


def bit_from_support(N, pi, m):
    # H modulo <i> embeds via [z] -> z/conj(z) modulo simultaneous sign.
    def key(z):
        return min(z, ((-z[0]) % N, (-z[1]) % N))
    def times(x, y):
        return key(mul(x, y, N))
    ell = pi[0]**2 + pi[1]**2
    r = mul(mul(pi, pi, N), (pow(ell, -1, N), 0), N)
    B = times(r, r)
    one = end = (1, 0)
    support = set()
    for bit in bin(m)[2:]:
        support ^= {times(end, x) for x in support}
        end = times(end, end)
        if bit == '1':
            end = times(end, B)
            support ^= {end}
    return int(one in support)


def diagonal_count(N, M):
    ymax = isqrt(M)//N
    count = 0
    for y in range(-ymax, ymax+1):
        t = M-N*N*y*y
        x = isqrt(t)
        if x*x == t:
            count += 1+(x != 0)
    return count


def certify(N, pi):
    jmax = 2*(N*N).bit_length()+1
    q = 0
    for j in range(jmax+1):
        q = 2*q + bit_from_support(N, pi, 1 << j)
    e = (1 << jmax)//q
    assert e >= 1 and 0 in power(pi, 2*e, N)
    return e


def split_word(N, z, primes):
    M = 4*lcm(*(certify(N, pi) for pi in primes.values()))
    assert power(z, M, N)[1] == 0
    w = power(z, M//(M & -M), N)
    while True:
        g = gcd(w[1], N)
        if 1 < g < N:
            return g
        if g == N:
            return None
        w = mul(w, w, N)


def prime_list_test(N, rng):
    def quotient(z):
        norm = sum(t*t for t in z)
        return mul(mul(z, z, N), (pow(norm, -1, N), 0), N)
    full = {quotient((a, b)) for a in range(N) for b in range(N) if gcd(a*a+b*b, N) == 1}
    letters = {quotient((0, 1))}
    count = 0
    while count < 2*N.bit_length()+8:
        (a, b), primes = factored_gaussian(8*N*N, rng)
        if 1 <= a <= 2*N and 1 <= b <= 2*N and (a+b) % 2 and gcd(a*a+b*b, N) == 1:
            letters.update(quotient(pi) for pi in primes.values())
            count += 1
    group, todo = {(1, 0)}, [(1, 0)]
    while todo:
        w = todo.pop()
        for h in letters:
            t = mul(w, h, N)
            if t not in group:
                group.add(t)
                todo.append(t)
    assert group == full
    return len(group)


def odd_part_control():
    # Reject words (and prime letters) that already split by a coordinate or
    # by a pure power of two. Only the checker knows why this fixture was chosen.
    N, rng = 43*173, Random(113)
    def no_dyadic_hit(w):
        for _ in range(N.bit_length()+1):
            if gcd(w[0], N) != 1 or gcd(w[1], N) != 1:
                return False
            w = mul(w, w, N)
        return True
    for _ in range(1000):
        (a, b), primes = factored_gaussian(8*N*N, rng)
        if not (1 <= a <= 2*N and 1 <= b <= 2*N and (a+b) % 2 and gcd(a*a+b*b, N) == 1):
            continue
        if not all(no_dyadic_hit(w) for w in [(a, b), *primes.values()]):
            continue
        factor = split_word(N, (a, b), primes)
        if factor:
            assert 1 < factor < N and N % factor == 0 and primes
            return N, (a, b), sorted(primes), factor
    raise AssertionError('no nontrivial odd-part example')


def main():
    rng = Random(20261204)
    direct = 0
    for N in (15, 21, 45, 65, 77, 105):
        for p in (5, 13, 17, 29):
            if N % p == 0:
                continue
            pi = gaussian_prime(p, rng)
            for m in range(4):
                assert diagonal_count(N, p**(2*m)) % 8 == 2+4*bit_from_support(N, pi, m)
                direct += 1
    assert gcd(6*6+10*10, 15) == 1 and 0 not in (6, 10)
    assert all(0 in (6 % p, 10 % p) for p in (3, 5))  # local scalar/i-scalar does not suffice globally
    print('Python', python_version(), 'SymPy', sympy.__version__, 'direct diagonal coefficient checks:', direct)
    for N in (15, 21, 45, 65, 77, 105, 143, 175):
        attempts = 0
        for _ in range(500):
            z, primes = factored_gaussian(8*N*N, rng)
            a, b = z
            if not (1 <= a <= 2*N and 1 <= b <= 2*N and (a+b) % 2 and gcd(a*a+b*b, N) == 1):
                continue   # discard even direct factors to exercise the theta path
            attempts += 1
            factor = split_word(N, z, primes)
            if factor:
                assert N % factor == 0
                print(f'N={N} z={z} split-primes={sorted(primes)} unit attempts={attempts} factor={factor}')
                break
        else:
            raise AssertionError(('no word split', N))
    print('full torus sizes recovered from prime lists:', [(N, prime_list_test(N, rng)) for N in (15, 21, 45)])
    print('word and all prime letters pass the negative dyadic control:', odd_part_control())


if __name__ == '__main__':
    main()
