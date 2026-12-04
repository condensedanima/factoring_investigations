"""Finite test of a relation family, not a general factoring routine.

Run: python3 checks/near_square_rank_wave2.py (standard library only).
For k=16,19,22 take the first 3-mod-4 prime above 2^k and the last below
2^(k+1). Both the translation window and the smoothness bound are n^2,
n=bit_length(pq). Expected rows and observed interpreter: see
log/2026-12-03-quantum-directions.md. No randomness.
"""

from math import gcd, isqrt
from sys import version


def is_prime(x):
    return x >= 2 and (x == 2 or (x % 2 and all(x % m for m in range(3, isqrt(x) + 1, 2))))


def jacobi_bit(x, n):
    bit = 0
    x %= n
    while x:
        while not x % 2:
            x //= 2
            bit ^= n % 8 in (3, 5)
        bit ^= x % 4 == n % 4 == 3
        x, n = n % x, x
    assert n == 1
    return bit


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            col = row.bit_length() - 1
            if col not in pivots:
                pivots[col] = row
                break
            row ^= pivots[col]
    return len(pivots)


def check_dependencies(rows, probes, modulus):
    """Inspect actual roots on a kernel basis, without using Jacobi labels."""
    pivots = {}
    for i, row in enumerate(rows):
        selected = 1 << i
        while row:
            col = row.bit_length() - 1
            if col not in pivots:
                pivots[col] = row, selected
                break
            old_row, old_selected = pivots[col]
            row ^= old_row
            selected ^= old_selected
        else:
            left = right = 1
            while selected:
                low = selected & -selected
                x, value = probes[low.bit_length() - 1]
                left = left * x % modulus
                right *= value
                selected ^= low
            root = isqrt(right)
            assert root * root == right and (left * left - right) % modulus == 0
            divisor = gcd(left - root, modulus)
            if 1 < divisor < modulus:
                return divisor
    return None


def observe(k):
    p = next(x for x in range(2**k + 3, 2 ** (k + 1), 4) if is_prime(x))
    q = next(x for x in range(2 ** (k + 1) - 1, p, -4) if is_prime(x))
    n = (p * q).bit_length()
    modulus = p * q
    width = n * n
    base = [(a, jacobi_bit(a, modulus)) for a in range(2, width + 1) if is_prime(a)]
    start = isqrt(modulus) + 1
    fermat_offset = (p + q) // 2 - start
    assert 2 * p > q and fermat_offset >= width and width < p
    rows, augmented, probes = [], [], []
    for x in range(start, start + width):
        assert gcd(x, modulus) == 1
        cofactor = x * x - modulus
        parity = weighted = 0
        for j, (a, b) in enumerate(base):
            while cofactor % a == 0:
                cofactor //= a
                parity ^= 1 << j
                weighted += b
            if cofactor == 1:
                break
        if cofactor != 1:
            continue
        assert weighted % 2 == 0
        sign = (jacobi_bit(x, modulus) - weighted // 2) % 2
        rows.append(parity)
        augmented.append(parity | (sign << len(base)))
        probes.append((x, x * x - modulus))
    r, r_aug = rank(rows), rank(augmented)
    divisor = check_dependencies(rows, probes, modulus)
    assert (r_aug > r) == (divisor is not None)
    assert divisor in (None, p, q)
    return p, q, n, width, fermat_offset, len(rows), r, r_aug, divisor or '-'


if __name__ == '__main__':
    print('Python', version.split()[0])
    print('p q n window fermat_offset smooth_rows rank augmented_rank checked_divisor')
    for exponent in (16, 19, 22):
        print(*observe(exponent))
