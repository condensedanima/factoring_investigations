"""Exhaust the finite groups listed in main; no dependencies beyond Python 3.8+.

Expected: exact kernel counts for ranks 1 and 2, 24/64 complete three-prime
splits, and uniform outputs for all 64 conditional lifts of the two fixed
projected inputs. The factoring routine split_block receives no prime factors.
"""

from collections import Counter
from itertools import product
from math import gcd, prod
from platform import python_version


def height(x, modulus):
    for h in range(modulus.bit_length() + 1):
        if x == 1:
            return h
        x = x * x % modulus
    raise ValueError("input does not have 2-power order")


def split_block(block, words):
    s, g = max((height(w % block, block), w % block) for w in words)
    if not s:
        return None
    zeta = pow(g, 1 << (s - 1), block)
    divisor = gcd(zeta - 1, block)
    if divisor != 1:
        assert divisor < block
        return divisor
    for word in words:
        w = word % block
        inverse_digit = pow(g, -1, block)
        for j in range(s):
            unit = pow(w, 1 << (s - j - 1), block)
            divisor = gcd(unit - 1, block)
            if 1 < divisor < block:
                return divisor
            if divisor == 1:
                w = w * inverse_digit % block
            inverse_digit = inverse_digit * inverse_digit % block
        assert w == 1
    return None


def partition(modulus, words):
    queue = [modulus]
    result = []
    while queue:
        block = queue.pop()
        factor = split_block(block, words)
        if factor is None:
            result.append(block)
        else:
            queue.extend((factor, block // factor))
    return sorted(result)


def sylow(modulus):
    return [u for u in range(1, modulus) if pow(u, 1 << modulus.bit_length(), modulus) == 1]


def counts(first, second):
    # Each input is a prime power. List the actual local group, not assumed generators.
    a = len(sylow(first)).bit_length() - 1
    b = len(sylow(second)).bit_length() - 1
    modulus = first * second
    units = sylow(modulus)
    denominators = []
    for r in (1, 2):
        misses = 0
        for words in product(units, repeat=r):
            blocks = partition(modulus, words)
            assert blocks == [modulus] or blocks == sorted((first, second))
            misses += len(blocks) == 1
        numerator = 1 + sum(((1 << (r*j)) - (1 << (r*(j-1)))) * (1 << (j-1))
                            for j in range(1, min(a, b) + 1))
        assert misses == numerator
        denominators.append(f"{misses}/{len(units)**r}")
    return denominators


def word(values, exponents, modulus):
    return prod(pow(value, exponent, modulus) for value, exponent in zip(values, exponents)) % modulus


def small_order(value, modulus):
    # Deliberately exhaustive on the fixed example, not a polynomial-time finder.
    w = value
    for k in range(1, modulus + 1):
        if w == 1:
            return k
        w = w * value % modulus
    raise AssertionError("not a unit")


def primitive_at_two(row):
    common = gcd(*map(abs, row))
    return tuple(x // (common & -common) for x in row)


def fixed_projection():
    modulus = 91
    power = 1 << modulus.bit_length()
    z = tuple(pow(x, power, modulus) for x in (2, 3))
    u, v = (1, -1), (1, -2)
    a, b = (small_order(word(z, row, modulus), modulus) for row in (u, v))
    row1 = tuple(2 * a * x for x in u)
    row2 = tuple(x + 8 * b * y for x, y in zip(row1, v))
    assert all(word(z, row, modulus) == 1 for row in (row1, row2))
    assert all((x - y) % 2 == 0 for x, y in zip(primitive_at_two(row1), primitive_at_two(row2)))
    # A unimodular row subtraction is essential: dividing the two rows separately
    # would leave identical directions modulo 2.
    basis = primitive_at_two(row1), primitive_at_two(tuple(y - x for x, y in zip(row1, row2)))
    fibers = [[x for x in range(modulus) if pow(x, power, modulus) == zi] for zi in z]
    image = Counter(tuple(word(lifts, row, modulus) for row in basis) for lifts in product(*fibers))
    assert image == Counter(product(sylow(modulus), repeat=2))
    # Planted root control. Published relation is valid, but the roots are dependent.
    for x in range(1, modulus):
        if gcd(x, modulus) == 1:
            assert word((x, pow(x, 2, modulus)), (-2, 1), modulus) == 1
    return z, len(image)


def main():
    print("Python", python_version())
    for p, q in ((3, 7), (5, 13), (7, 17), (9, 25), (41, 73)):
        print(f"{p}*{q}: unsplit at ranks 1,2:", *counts(p, q))
    modulus = 3 * 7 * 11
    units = sylow(modulus)
    three = sum(partition(modulus, words) == [3, 7, 11] for words in product(units, repeat=2))
    assert three == 24 and len(units)**2 == 64
    z, pairs = fixed_projection()
    print(f"three Blum primes: complete splits {three}/64; projected z={z}, {pairs} equiprobable outputs")


if __name__ == '__main__':
    main()
