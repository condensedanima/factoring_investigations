"""Rational-reconstruction scores on disjoint modular-power windows.

CPython 3, standard library only. No fitted signs, discarded bases, or
conditioning on a successful reconstruction. The smallest cases are exact
populations; on the two larger cases each window has 2,048 distinct draws.
Inputs, seed, and expected outputs are in log/nonlinear-orbit-power-windows.md.
"""

from math import gcd, isqrt
from platform import python_version
from random import Random


EXACT_BITS = (6, 8, 9)
SAMPLE_BITS = (16, 22)
DRAWS = 2048
SEED = 0x4641524559


def reconstruct(y, n, bound):
    """Return the unique primitive (a,b), |a|,b <= bound, b>0, or None."""
    old_r, r = n, y
    old_t, t = 0, 1
    while r and abs(t) <= bound:
        if r <= bound and gcd(r, t) == 1:
            return (r if t > 0 else -r), abs(t)
        q, new_r = divmod(old_r, r)
        old_r, r = r, new_r
        old_t, t = t, old_t - q * t
    return None


def scores(y, g, n, bound):
    """Return box hit, adaptive row carry, signed two-power comparison."""
    lift = reconstruct(y, n, bound)
    if lift is None:
        return 0, 0, 0
    a, b = lift
    u = pow(g, abs(a), n)
    v = pow(g, b, n)
    return 1, int(n * b + bound * u >= n * bound), (v > u) - (v < u)


def reconstruction_controls():
    for n in (15, 35, 77, 143, 221):
        bound = isqrt((n - 1) // 2)
        expected = {}
        for b in range(1, bound + 1):
            if gcd(b, n) > 1:
                continue
            inverse = pow(b, -1, n)
            for a in range(-bound, bound + 1):
                if gcd(a, b) == 1 and gcd(a, n) == 1:
                    y = a * inverse % n
                    assert y not in expected
                    expected[y] = a, b
        for y in range(1, n):
            if gcd(y, n) == 1:
                assert reconstruct(y, n, bound) == expected.get(y)
                assert scores(y, 2, n, bound)[2] == -scores(pow(y, -1, n), 2, n, bound)[2]


def prime_divisors(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        yield n


def first_prime(start, residue, allowed):
    n = start + (residue - start) % 4
    while next(prime_divisors(n)) != n or not allowed(n):
        n += 4
    return n


def primitive_root(p):
    tests = [(p - 1) // l for l in prime_divisors(p - 1)]
    return next(u for u in range(2, p) if all(pow(u, e, p) != 1 for e in tests))


def cases(bits):
    # Proof/experiment fixtures only. The scores receive none of p,q,r.
    p = first_prime(1 << bits, 1, lambda _: True)
    q = first_prime(3 << (bits - 1), 3, lambda t: gcd(p - 1, t - 1) == 2)
    u, v = primitive_root(p), primitive_root(q)
    n, r = p * q, (p - 1) * (q - 1) // 2
    for t in (1, 2):
        g = u + p * ((pow(v, t, q) - u) * pow(p, -1, q) % q)
        assert pow(g, r, n) == 1 and all(pow(g, r // l, n) != 1 for l in prime_divisors(r))
        assert gcd(pow(g, r // 2, n) - 1, n) == q
        yield p, q, g, r, t


def counts(bits, p, q, g, r, t):
    n = p * q
    bound = isqrt((n - 1) // 2)
    h = 1 << ((r // 4).bit_length() - 1)
    assert r < 8 * h and 4 * h <= r
    exact = bits in EXACT_BITS
    m = h if exact else DRAWS
    windows = []
    for i in range(4):
        hits = carries = race = 0
        if exact:
            y = pow(g, i * h, n)
            for _ in range(h):
                hit, carry, sign = scores(y, g, n, bound)
                hits += hit
                carries += carry
                race += sign
                y = y * g % n
        else:
            rng = Random(SEED + (bits * 3 + t) * 4 + i)
            for x in rng.sample(range(i * h, (i + 1) * h), m):
                hit, carry, sign = scores(pow(g, x, n), g, n, bound)
                hits += hit
                carries += carry
                race += sign
        windows.append((hits, carries, race))
    # For the race classifier T=(1+sign)/2 the gap denominator is 2m.
    def diffs(i):
        return tuple(windows[i][k] - windows[i + 1][k] for k in range(3))
    return h, m, sum(w[0] for w in windows), diffs(0), diffs(2)


def main():
    print('CPython', python_version(), 'seed', SEED)
    reconstruction_controls()
    print('b p q t g r H m hits/(4m) | first numerators | fresh numerators')
    for bits in (*EXACT_BITS, *SAMPLE_BITS):
        for p, q, g, r, t in cases(bits):
            h, m, hits, first, fresh = counts(bits, p, q, g, r, t)
            print(bits, p, q, t, g, r, h, m, hits, '|', *first, '|', *fresh)


if __name__ == '__main__':
    main()
