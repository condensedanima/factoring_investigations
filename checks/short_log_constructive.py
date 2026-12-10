"""Factor from overlapping smooth information on the short log and the half-gap.

Run: python3 checks/short_log_constructive.py
Split one integer: python3 checks/short_log_constructive.py N
Dependencies: fpylll, cypari2. The splitter takes no primes, smooth parts, or root hints.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from itertools import count, takewhile
from math import gcd, isqrt
from random import Random

import fpylll
from cypari2 import Pari
from fpylll import IntegerMatrix, LLL


PARI = Pari()
DIM, LINEAR, QUADRATIC = 12, 10, 5


def prime_stream():
    primes = []
    for n in count(3, 2):
        if all(n % p for p in takewhile(lambda p: p * p <= n, primes)):
            primes.append(n)
            yield n


@dataclass(frozen=True)
class Schedule:
    b: int
    left: tuple
    right: tuple
    P: int
    Q: int
    B: int


def schedule(n, wide=False):
    b = (n.bit_length() - 1) // 2
    z = 1 << b
    ad, qd = (3, 3) if wide else (10, 5)
    qtarget = z * z if wide else z
    left, right = [], []
    a = q = 1
    for i, r in enumerate(prime_stream()):
        if i % 2 == 0 and a**ad < z:
            a *= r
            left.append(r)
        if i % 2 == 1 and q**qd < qtarget:
            q *= r
            right.append(r)
        if a**ad >= z and q**qd >= qtarget:
            break
    B = max(1, z // 8) if wide else 1 << ((b + 3) // 4)
    return Schedule(b, tuple(left), tuple(right), a * a, q, B)


def polys(f, maximum, modulus):
    powers = [[1]]
    for _ in range(maximum):
        a = powers[-1]
        b = [0] * (len(a) + len(f) - 1)
        for i, v in enumerate(a):
            for j, w in enumerate(f):
                b[i + j] += v * w
        powers.append([c % modulus for c in b])
    return powers


def short_row(n, c, s, t, u):
    k, P, Q, B = DIM, s.P, s.Q, s.B
    # All basis rows are triangular. Each row normalises its lower coefficients
    # modulo just the modulus still needed after taking out the leading factor.
    linear = polys([c - (n + 1) // 2, 1], t, P**t)
    quad = polys([c * c - n, 2 * c, 1], u, Q**(2 * u))
    scales = [B**j for j in range(k)]
    basis = IntegerMatrix(k, k)
    for i in range(k):
        e, h = min(i, t), min(i // 2, u)
        M, V = P**e, Q**(2 * h)
        mod = M * V
        inv = pow(M, -1, V)
        lead = P**(t - e) * Q**(2 * (u - h))
        for j in range(i):
            a = linear[e][j - i + e] if j >= i - e else 0
            b = quad[h][j - i + 2 * h] if j >= i - 2 * h else 0
            v = (a % M + M * ((b - a % M) * inv % V)) % mod
            if v > mod // 2:
                v -= mod
            basis[i, j] = lead * v * scales[j]
        basis[i, i] = lead * scales[i]
    LLL.reduction(basis, delta=0.99, eta=0.501, method="proved")
    return [int(basis[0, j]) // scales[j] for j in range(k)]


def at_midpoint(n, c):
    d = c * c - n
    if d >= 0:
        h = isqrt(d)
        if h * h == d and 1 < c - h < n and (c - h) * (c + h) == n:
            return c - h
    return None


def integer_roots(row, B):
    while row[-1] == 0:
        row.pop()
    if len(row) == 1:
        return
    derivatives = [row]
    while len(derivatives[-1]) > 1:
        derivatives.append([i * v for i, v in enumerate(derivatives[-1]) if i])

    def value(poly, x):
        z = 0
        for v in reversed(poly):
            z = z * x + v
        return z

    def variation(x):
        last = changes = 0
        for poly in derivatives:
            v = value(poly, x)
            if v:
                sign = 1 if v > 0 else -1
                changes += last == -sign
                last = sign
        return changes

    # Budan-Fourier: V(a)-V(b) bounds the roots in (a,b]. At most deg(row)
    # intervals have a positive difference at a given bisection depth.
    if row[0] == 0:
        yield 0
    start, end = variation(0), variation(B)
    pending = [(0, B, start, end)] if start > end else []
    while pending:
        a, b, va, vb = pending.pop()
        if b - a == 1:
            if value(row, b) == 0:
                yield b
        else:
            mid = (a + b) // 2
            vm = variation(mid)
            if vm > vb:
                pending.append((mid, b, vm, vb))
            if va > vm:
                pending.append((a, mid, va, vm))


def split(n, t=LINEAR, u=QUADRATIC, *, windows=(False, True)):
    if n <= 1 or n % 2 == 0:
        raise ValueError("expected an odd integer greater than one")
    c = isqrt(n - 1) + 1
    factor = at_midpoint(n, c)
    if factor is not None:
        return factor
    for wide in windows:
        s = schedule(n, wide)
        for r in (*s.left, *s.right):
            if n % r == 0 and r < n:
                return r
        for y in integer_roots(short_row(n, c, s, t, u), s.B):
            factor = at_midpoint(n, c + y)
            if factor is not None:
                return factor
    return None


def guaranteed(s, j, h, t=LINEAR, u=QUADRATIC):
    k = DIM
    det = (s.B**(k * (k - 1) // 2) * s.P**(t * (t + 1) // 2)
           * s.Q**(2 * u * (u + 1)))
    return (j**t * h**(2 * u))**(4 * k) > k**(2 * k) * 2**(k * (k - 1)) * det**4


def crt(congruences):
    a, m = 0, 1
    for b, r in congruences:
        a += m * ((b - a) * pow(m, -1, r) % r)
        m *= r
    return a, m


def next_prime_in_class(start, congruences):
    a, m = crt(congruences)
    n = start + (a - start) % m
    while not PARI.isprime(n):
        n += m
    return n


def fixture(b, seed, omit_l, omit_r):
    # This routine builds test data. Only the product goes to split().
    X = 1 << b
    s = schedule(X * X + 1)
    rng = Random(seed)
    pc, qc = [(3, 4)], [(3, 4)]
    for i, r in enumerate(s.left):
        def other():
            return rng.randrange(2, r) + r * rng.randrange(r)
        if i in omit_l:
            a, z = other(), other()
        elif i & 1:
            a, z = other(), 1
        else:
            a, z = 1, other()
        pc.append((a, r * r))
        qc.append((z, r * r))
    for i, r in enumerate(s.right):
        a = rng.randrange(1, r)
        z = a * 4 % r if i in omit_r else a
        pc.append((a, r))
        qc.append((z, r))
    p = next_prime_in_class(X + X // 32, pc)
    q = next_prime_in_class(p + 2 * (1 << (5 * b // 8)), qc)
    assert schedule(p * q) == s
    return p, q


def wide_fixture(b):
    X = 1 << b
    s = schedule(X * X + 1, True)
    pc, qc = [(3, 4)], [(3, 4)]
    for i, r in enumerate(s.left):
        if i == 0:
            pc.append((2, r * r))
            qc.append((2, r * r))
        elif i % 3:
            pc.append((1, r * r))
        else:
            qc.append((1, r * r))
    p = next_prime_in_class(X + X // 32, pc)
    for i, r in enumerate(s.right):
        qc.append((p * (4 if i == 0 else 1), r))
    q = next_prime_in_class(3 * X // 2, qc)
    assert schedule(p * q, True) == s and 7 * p <= 5 * q <= 10 * p
    return p, q


def stage_one(n, bound):
    exponent = 1
    for r in (2, *sieve_odd(bound)):
        power = r
        while power <= bound // r:
            power *= r
        exponent *= power
    bases = (2, 3, 5, 7, 11)
    return [[gcd(pow(a, mult * exponent, n) - 1, n) for a in bases]
            for mult in (1, n * n - 1)]


def sieve_odd(bound):
    for r in prime_stream():
        if r > bound:
            return
        yield r


def check():
    print("fpylll", fpylll.__version__, "PARI", PARI('version()'))
    poly = PARI('x^2*(x-2)^2*(2*x-1)^3*(x-8)*(x^2+1)')
    assert list(integer_roots([int(v) for v in poly.Vecrev()], 8)) == [0, 2, 8]
    # No guarantee away from the window; no factor may be returned on a prime.
    assert split(101 * 103) == 101    # true offset zero
    assert split(101) is None
    assert split(3 * 1009) == 3      # public auxiliary prime divides the input
    far = 1000000007 * 1000000000039
    assert PARI.isprime(1000000000039) and split(far) is None
    print("hostile: origin, prime, pool divisor, outside window PASS")
    for wide, p, q in ((False, *fixture(112, 41, {0}, {0})),
                       (False, *fixture(208, 42, {1}, {2})),
                       (False, *fixture(320, 43, {0, 2}, {0, 3})),
                       (True, *wide_fixture(192))):
        n = p * q
        s = schedule(n, wide)
        c0 = isqrt(n - 1) + 1
        w = (p + q) // 2 - c0
        j = gcd((p - 1) * (q - 1) // 2, s.P)
        h = gcd((q - p) // 2, s.Q)
        cert = guaranteed(s, j, h)
        assert 0 < w <= s.B and w > max(s.P, s.Q)
        assert 1 < j < s.P and 1 < h < s.Q and cert
        assert all(pow(n, (r - 1) // 2, r) == 1 for r in s.right)
        assert split(n, LINEAR, 0, windows=(wide,)) is None
        assert split(n, 0, QUADRATIC, windows=(wide,)) is None
        if wide:
            assert split(n, windows=(False,)) is None
        ans = split(n)
        assert ans == p
        hits = stage_one(n, 4096)
        assert hits == [[1] * 5] * 2
        assert all(at_midpoint(n, c0 + i) is None for i in range(4096))
        print(f"bits={n.bit_length()} N={n}\np={ans} q={q}")
        print(f"P={s.P} Q={s.Q} B={s.B} J={j} H={h} w={w}")
        print(f"Fermat={w + 1} progression={1 + w // j} LLL={DIM}x{DIM} bound={cert}"
              f" ablations=miss,miss p-1={hits[0]} augmented={hits[1]}")
    print("ALL PASS")


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('N', nargs='?', type=int)
    args = parser.parse_args()
    if args.N is None:
        check()
    else:
        print(split(args.N))
