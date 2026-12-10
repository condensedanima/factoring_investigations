"""Run with CPython 3.14: python3 checks/cubic_torus_orders.py (standard library).

Build the actual degree-three L_7-L_13 orbit algebra. The public routines take
N, not its factors. Known local factors in the fixtures check the arithmetic,
not the asymptotic prime count or the small-generator estimate.
Expected: each of the three constructed semiprimes splits, and balanced inputs
in the separate linear Adams check never have a full inert kernel.
"""
from itertools import product
from math import gcd, isqrt


def log_table(p, g):
    return {pow(g, i, p): i % 3 for i in range(p - 1)}


L7, L13 = log_table(7, 3), log_table(13, 2)
ONE = (1, 1, 1)  # sum of all three double cyclotomic periods


def phase(a):
    return (L7[a % 7] - L13[a % 13]) % 3


def table():
    orbits = [[], [], []]
    for a, b in product(range(1, 7), range(1, 13)):
        orbits[(L7[a] - L13[b]) % 3].append((a, b))

    def coefficient(x, target, p):
        # zeta**0 = -sum_{i=1}^{p-1} zeta**i in the integral power basis.
        return -1 if x % p == 0 else int(x % p == target)

    return tuple(tuple(tuple(
        sum(coefficient(a + c, u, 7) * coefficient(b + d, v, 13)
            for a, b in left for c, d in right)
        for u, v in (orbit[0] for orbit in orbits))
        for right in orbits) for left in orbits)


MUL = table()


def multiply(x, y, modulus):
    v = [0, 0, 0]
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            ab = a * b
            for k, c in enumerate(MUL[i][j]):
                v[k] += ab * c
    return tuple(h % modulus for h in v)


def power(x, e, modulus):
    a = ONE
    while e:
        if e & 1:
            a = multiply(a, x, modulus)
        e >>= 1
        if e:
            x = multiply(x, x, modulus)
    return a


def deck(x):
    return (x[2], x[0], x[1])


def fixed_gcd(n, x):
    t = power(x, n - 1, n)
    return gcd(n, *(a - b for a, b in zip(t, deck(t))))


def torus_factor(n):
    # Order the coefficient cube by radius so successful small points come first.
    if 1 < (d := gcd(n, 91)) < n:
        return d
    h = n.bit_length() ** 4
    for radius in range(1, h + 1):
        inside = range(1 - radius, radius)
        closed = range(-radius, radius + 1)
        for i in range(3):
            axes = (inside,) * i + ((-radius, radius),) + (closed,) * (2 - i)
            for x in product(*axes):
                if 1 < (d := fixed_gcd(n, x)) < n:
                    return d
    return None


def prime(n):
    return n >= 2 and all(n % a for a in range(2, isqrt(n) + 1))


def partner(p):
    # This constructs fixtures only, not candidates for the public algorithm.
    m = p * p + p + 1
    a = p * p + m * ((80 - p * p) * pow(m, -1, 91) % 91)
    while not prime(a):
        a += 91 * m
    return a


def main():
    for p in (17, 199, 563):
        assert prime(p) and p % 91 == 17
        q = partner(p)
        n = p * q
        assert [L7[p % 7], L13[p % 13], L7[q % 7], L13[q % 13]] == [1, 2, 1, 1]
        assert (phase(p), phase(q)) == (2, 0)
        assert (n - 1) % (p * p + p + 1) == 0 and q > p * p
        for z in ((1, 0, 0), (1, 3, -2), (-3, 2, 1), (1, 1, 1)):
            assert multiply(ONE, z, p) == tuple(h % p for h in z)
            assert power(z, p, p) == deck(deck(tuple(h % p for h in z)))
            assert power(z, q, q) == tuple(h % q for h in z)
            assert fixed_gcd(n, z) % p == 0
        assert torus_factor(n) == p and fixed_gcd(n, ONE) == n
        print(f'joint cubic factor: {n} -> {p} (q={q})')

    pairs = 0
    primes = [r for r in range(5, 500) if prime(r)]
    for p, q in product(primes, repeat=2):
        if not p < q < 2 * p:
            continue
        for r, s in ((p, q), (q, p)):
            m = r * r + r + 1
            for j in range(3):
                # Deck powers are the three powers of r in either inert orientation.
                d = gcd(m, p * q - r ** j)
                assert d == gcd(m, s - pow(r, (j - 1) % 3, m))
                assert d <= s + r + 1 < m
        pairs += 1
    print(f'linear Adams kernel bounds: {pairs} balanced prime pairs')


if __name__ == '__main__':
    main()
