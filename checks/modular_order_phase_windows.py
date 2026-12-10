"""Exact finite controls for modular-order-bits-by-interval-shifts; CPython 3, stdlib.
Inputs: four unit pairs below. Expected: nonzero residual phases and all four exact orders.
No distance algorithm is assumed: finite windows are enumerated or checked by intersection sizes.
"""
from fractions import Fraction
from math import prod
from platform import python_version


def nearest(x):
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


def crt(rows):
    modulus = prod(rows)
    return sum(x * (modulus // l) * pow(modulus // l, -1, l)
               for l, x in rows.items()) % modulus


def prime_rows(c):
    rows, product, k = [], 1, 2
    while product <= c + 1:
        if all(k % l for l in rows if l * l <= k):
            rows.append(k)
            product *= k
        k += 1
    return rows


def exact_order(g, modulus):
    cur = 1
    for d in range(1, modulus + 1):
        cur = cur * g % modulus
        if cur == 1:
            return d
    raise ValueError('nonunit')


def check(modulus, g):
    r = exact_order(g, modulus)
    c0 = 1 << (8 * modulus * modulus - 1).bit_length()
    c = nearest(Fraction(c0, r))
    residual = Fraction(c0, r) - c
    phase = Fraction(nearest(4096 * residual), 4096)
    primes = prime_rows(c0)
    t = 4096 * primes[-1]
    power = 1 << (r.bit_length() - 1)
    scale = power + Fraction((r - power) * t // power * power, t)
    assert 0 <= r - scale <= Fraction(r, t)
    residues = {}
    for l in primes:
        h = max(1, scale // (8*l))
        close = []
        for b in range(l):
            k = nearest((c0 - (b + phase) * scale) / l)
            shift = min(k % r, (-k) % r)
            # Equal point masses in the two intervals: distance is min(h, shift)/h.
            if b == c % l:
                assert shift <= max(1, h // 100) and shift < h / 3, (r, l, h, shift)
            else:
                assert shift >= h
            if 3 * shift < h:
                close.append(b)
        assert len(close) == 1
        residues[l] = close[0]
    candidate = nearest(Fraction(c0, crt(residues)))
    assert candidate == r
    corrupted = {1, max(1, r-1), r+1, 2*r, candidate}
    verified = [d for d in corrupted if 1 <= d <= modulus and pow(g, d, modulus) == 1]
    assert min(verified) == r
    # A direct observation on actual powers also covers partial overlap, wrap, and disjointness.
    h = 13
    left = {pow(g, x, modulus) for x in range(h)}
    for k in (0, 1, h-1, h, r-h+1, r+2):
        right = {pow(g, k+x, modulus) for x in range(h)}
        assert len(left - right) == min(h, k % r, -k % r)
    return r, residual


if __name__ == '__main__':
    data = [(1009, 11), (10007, 5), (65537, 3), (101*103, 2)]
    outputs = [check(modulus, g) for modulus, g in data]
    assert any(abs(residual) > Fraction(1, 4) for _, residual in outputs)
    assert any(residual == 0 for _, residual in outputs)
    print('CPython', python_version(), 'orders and offsets:', outputs)
