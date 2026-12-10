"""Prime-power theta coefficients and the smooth odd-order splitter at 2.

Run: python3 checks/salie_analytic_construction.py
Optional: python3 checks/salie_analytic_construction.py N [B [unit_scale]]
Standard library only; deterministic. See the linked 2026-12-04 research note
for the input promise, proofs, detailed benchmark inputs and expected output.
"""

from collections import Counter
from math import gcd, isqrt
from platform import python_version
import sys


def reduce_form(N, a, b):
    """Canonical positive definite [a,b,c] of discriminant -N."""
    while True:
        b += 2 * a * ((a - b) // (2 * a))
        c = (b * b + N) // (4 * a)
        if a <= c:
            return a, abs(b) if a == c else b, c
        a, b = c, -b


def xgcd(a, b):
    u, v, s, t = 1, 0, 0, 1
    while b:
        q, r = divmod(a, b)
        a, b, u, s, v, t = b, r, s, u - q * s, t, v - q * t
    return (a, u, v) if a >= 0 else (-a, -u, -v)


def product(N, F, G):
    """Multiply the two ideals in the basis (1, w), w^2 = w-(N+1)/4."""
    a, b, _ = F
    A, B, _ = G
    u, v = (b - 1) // 2, (B - 1) // 2
    cols = ((a * A, 0), (a * v, a), (A * u, A),
            (u * v - (N + 1) // 4, u + v + 1))
    s = g = 0
    for x, y in cols:
        g, alpha, beta = xgcd(g, y)
        s = alpha * s + beta * x
    h = gcd(*(x - (y // g) * s for x, y in cols))
    # (h,0), (s,g) are a basis; multiplication by w forces g | h,s.
    return reduce_form(N, h // g, 2 * ((s % h) // g) + 1)


def power(N, F, k):
    if k == 0:
        return 1, 1, (N + 1) // 4
    G = F
    for bit in bin(k)[3:]:
        G = product(N, G, G)
        if bit == '1':
            G = product(N, G, F)
    return G


def primes_to(B):
    sieve = bytearray(b'\1') * (B + 1)
    for p in range(2, isqrt(B) + 1):
        if sieve[p]:
            sieve[p*p:B+1:p] = bytes((B - p*p) // p + 1)
    return [p for p in range(2, B + 1) if sieve[p]]


def ambiguous_factor(F):
    a, b, c = F
    if a == 1:
        return None
    if a == b:
        return a
    if a == c:
        return 2 * a - b
    return None


def split_at_two(N, B):
    """Input only N and a public smoothness bound. None denotes a miss."""
    if N <= 4 or N % 8 != 7 or B < 1:
        raise ValueError('expected N > 4 congruent to 7 mod 8, B >= 1')
    n = N.bit_length()
    F = reduce_form(N, 2, 1)
    for p in primes_to(min(B, N)):
        if p == 2:
            continue
        pk = p
        while pk <= N // p:
            pk *= p
        F = power(N, F, pk)
    for _ in range(n + 1):
        if F[0] == 1:
            break
        divisor = ambiguous_factor(F)
        if divisor is not None:
            assert 1 < divisor < N and N % divisor == 0
            return divisor
        F = product(N, F, F)
    return None


def exact_intensity(N, factor, t):
    """Coefficients of exp(2*pi*i*a/N) in I_N(t), for the semiprime promise."""
    if gcd(t, N) != 1:
        raise ValueError('the intensity formula requires a unit scale')
    q = N // factor
    u = 2 * q * pow(q, -1, factor) - 1
    roots = tuple(2*t*v % N for v in (1, -1, u, -u))
    return dict(sorted(Counter((x-y) % N for x in roots for y in roots).items()))


def coefficient_direct(N, M):
    """Count elements of norm M by the equation x^2+Ny^2=4M."""
    total = 0
    for y in range(isqrt((4 * M) // N) + 1):
        d = 4 * M - N * y * y
        x = isqrt(d)
        if x*x == d and (x-y) % 2 == 0:
            total += (1 + (x != 0)) * (1 + (y != 0))
    return total


def small_prime_class(N, ell):
    """Tiny-prime diagnostic only; for large odd ell use modular square roots."""
    if N % ell == 0:
        raise ValueError('ramified prime')
    for b in range(1, 2 * ell + 1, 2):
        if (b*b + N) % (4 * ell) == 0:
            return reduce_form(N, ell, b)
    return None


def small_class_order(N, F):
    G = F
    for d in range(1, N + 1):
        if G[0] == 1:
            return d
        G = product(N, G, F)
    raise ArithmeticError('exceeded the reduced-form count bound')


def prime_square_tests():
    # These factorizations are used only to diagnose the coefficient / hit test.
    pairs = ((3, 5), (3, 13), (5, 7), (7, 17), (11, 29), (13, 23))
    shells = trials = hits = rounds = 0
    for p, q in pairs:
        N = p * q
        for ell in primes_to(41):
            if ell in (p, q):
                continue
            F = small_prime_class(N, ell)
            d = small_class_order(N, F) if F is not None else None
            for k in range(5):
                expected = (2 if k % 2 == 0 else 0) if d is None else (
                    2 * sum((2*j-k) % d == 0 for j in range(k + 1)))
                assert coefficient_direct(N, ell**k) == expected
                shells += 1
            # Test the order reconstruction using a literal lattice coefficient
            # for all modest indices admitting a distinct compressed quotient.
            if d is not None:
                e = d // gcd(d, 2)
                m = 2*e*e
                if ell**(2*m) <= 10**7:
                    count = (coefficient_direct(N, ell**(2*m)) - 2) // 4
                    restored = m // count
                    assert restored == e
                    assert (e if power(N, F, e)[0] == 1 else 2*e) == d
                    rounds += 1
            # Independent test for representation by the ambiguous class.
            represented = any(p*u*u + q*v*v == 4*ell and (u-v) % 2 == 0
                              for u in range(1, isqrt(4*ell//p) + 1)
                              for v in range(1, isqrt(4*ell//q) + 1))
            hit = F is not None and ambiguous_factor(F) is not None
            assert represented == hit == (d == 2)
            if hit:
                assert N % ambiguous_factor(F) == 0 and 4*ell >= p+q
            trials += 1
            hits += hit
    assert tuple(coefficient_direct(39, M) for M in (2, 5, 10)) == (0, 0, 4)
    print(f'direct_shells={shells} ambiguous_tests={trials} hits={hits} '
          f'direct_inverse_checks={rounds} theta39_(2,5,10)=(0,0,4)')


def demo():
    print(f'Python {python_version()} (standard library; no randomness)')
    prime_square_tests()
    # Positive and negative order controls, then balanced larger semiprimes.
    # Prime generation below is for public fixed test inputs, not the splitter.
    def first_prime(a, r):
        p = a + (r-a) % 8
        while any(p % d == 0 for d in range(3, isqrt(p) + 1, 2)):
            p += 8
        return p

    cases = [(15, 3), (39, 3), (119, 31)]
    p = first_prime(2**24, 3)
    for j in (0, 1, 2, 3):
        q = first_prime(3 * 2**23 + 4096*j, 5)
        cases.append((p*q, (p*q).bit_length()**2))
    for N, B in cases:
        f = split_at_two(N, B)
        print(f'N={N} B={B} factor={f}')


if __name__ == '__main__':
    if len(sys.argv) == 1:
        demo()
    else:
        modulus = int(sys.argv[1])
        bound = int(sys.argv[2]) if len(sys.argv) > 2 else modulus.bit_length()**2
        divisor = split_at_two(modulus, bound)
        print(divisor)
        if divisor is not None and len(sys.argv) > 3:
            print(exact_intensity(modulus, divisor, int(sys.argv[3])))
