"""Finite checks for log/2026-12-08-blind-relations.md. Standard-library Python 3.

Run: python3 checks/blind_relations_dec08.py
Deterministic, no arguments. The final line should be 'all checks passed'.
The small modulus permits exhaustive root fibers; these are controls, not a factorer.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt, prod
from platform import python_version


N = 77


@cache
def odd_primes_in_value(value):
    """Primes of odd valuation; the prime 2 is allowed."""
    value = abs(value)
    assert value
    result = set()
    p = 2
    while p * p <= value:
        odd = False
        while value % p == 0:
            value //= p
            odd = not odd
        if odd:
            result.add(p)
        p = 3 if p == 2 else p + 2
    if value > 1:
        result.add(value)
    return frozenset(result)


def norm_rows(t, u):
    f = t * t + N * u * u
    g = (t + u) ** 2 + N * u * u
    # The third generator is (t + u sqrt(-N))(t+u - u sqrt(-N)).
    x = t * (t + u) + N * u * u
    assert x * x + N * u**4 == f * g
    return (f, g, f * g), (t, t + u, x)


def kernel(labels):
    result = set()
    for e in range(1 << len(labels)):
        value = prod(label for i, label in enumerate(labels) if e & (1 << i))
        if value >= 0 and isqrt(value) ** 2 == value:
            result.add(e)
    return result


def specialization_check():
    private = accidental = usable = 0
    for u in range(1, 9):
        # The resultant in T of the two monic quadratics.
        bad = u**4 * (1 + 4 * N)
        for t in range(-96, 97):
            (f, g, fg), roots = norm_rows(t, u)
            assert bad % gcd(f, g) == 0
            sf, sg = odd_primes_in_value(f), odd_primes_in_value(g)
            is_private = all(any(bad % p for p in support) for support in (sf, sg))
            relations = kernel((f, g, fg))
            assert {0, 7} <= relations
            if is_private:
                private += 1
                assert relations == {0, 7}
            if relations != {0, 7}:
                accidental += 1
            if gcd(fg, N) == 1:
                usable += 1
                assert prod(roots) * pow(fg, -1, N) % N == 1
    labels, roots = norm_rows(2, 1)
    assert labels[0] == 81 and 1 in kernel(labels)
    assert gcd(isqrt(labels[0]) - roots[0], N) == 7
    print(f'norm grid: 1544 points, {private} with private witnesses, '
          f'{accidental} with extra dependencies, {usable} unit triangles; '
          'exception (2,1) splits 77')


def fiber(value):
    return tuple(x for x in range(N) if x * x % N == value % N)


def mask_check():
    c = (5, 8, 13)
    fibers = tuple(fiber(z * z) for z in c)
    signs = set(fiber(1))
    assert len(signs) == 4 and all(len(values) == 4 for values in fibers)
    for t, u in ((3, 1), (5, 3), (-2, 3)):
        labels, (x, y, z) = norm_rows(t, u)
        assert gcd(labels[2], N) == 1
        for independent in (False, True):
            public = (c[0] * x, c[1] * y, (c[2] if independent else c[0] * c[1]) * z)
            marginal = [Counter() for _ in labels]
            total = Counter()
            for v in product(*(fibers if independent else fibers[:2])):
                den = (v[0], v[1], v[2] if independent else v[0] * v[1])
                normed = tuple(w * pow(b, -1, N) % N for w, b in zip(public, den))
                for i, w in enumerate(normed):
                    assert w * w % N == labels[i] % N
                    marginal[i][w] += 1
                sign = prod(normed) * pow(labels[2], -1, N) % N
                total[sign] += 1
                if independent:
                    assert sign == prod(c) * pow(prod(v), -1, N) % N
            for label, law in zip(labels, marginal):
                assert set(law) == set(fiber(label)) and len(set(law.values())) == 1
            expected = {s: 16 for s in signs} if independent else {1: 16}
            assert total == expected
    print('mask fibers: each marginal uniform; shared masks split 0/16, '
          'three independent masks split 32/64 at each of 3 parameter points')


def bezout(a, b):
    if not b:
        return a, 1, 0
    q, r = divmod(a, b)
    g, x, y = bezout(b, r)
    return g, y, x - q * y


def constant_quotient(num, den):
    g, acc = N, 0
    for u, v in zip(num, den):
        g, a, b = bezout(g, v)
        acc = (a * acc + b * u) % N
    assert g == 1
    assert all((u - acc * v) % N == 0 for u, v in zip(num, den))
    return acc


def coefficient_check():
    den = (7, 11)
    assert all(gcd(x, N) > 1 for x in den)
    mixed = 34
    assert mixed * mixed % N == 1
    num = tuple(mixed * x % N for x in den)
    c = constant_quotient(num, den)
    assert c == mixed and gcd(c - 1, N) == 11
    print('coefficient gcd: mixed constant 34, divisor 11; no unit coefficient needed')


def cubic_check():
    # The geometric inputs T^3+2 and T^3+5 are distinct; their resultant is 3^3.
    private = extra = 0
    for t in range(1, 129):
        f, g = t**3 + 2, t**3 + 5
        assert 27 % gcd(f, g) == 0
        if all(odd_primes_in_value(v) - {3} for v in (f, g)):
            private += 1
            assert kernel((f, g)) == {0}
        extra += kernel((f, g)) != {0}
    # A signed square gives a valid character-sieve constraint too.
    assert kernel((-2, -8)) == {0, 3}
    print(f'cubic grid: {private}/128 with private witnesses, {extra} extra kernels')


if __name__ == '__main__':
    print(f'Python {python_version()}')
    specialization_check()
    mask_check()
    coefficient_check()
    cubic_check()
    print('all checks passed')
