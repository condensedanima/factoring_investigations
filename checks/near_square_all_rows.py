"""Finite square-class tests of x*x-k*N, without discarding any cofactors.

Run: python3 checks/near_square_all_rows.py (standard library). The same
Blum-prime construction as wave 2 is tested at k=16,19,22 and extended to
25. Use W=n^2 probes in total, first with multiplier 1, then distributed
equally among 1,3,5,7. Binary ranks must predict the actual gcd from a
square product on every input. Includes repeated and private-square blocks.
"""

from math import gcd, isqrt, prod
from sys import version

from near_square_rank_wave2 import check_dependencies, is_prime, jacobi_bit, rank


def coprimes(values):
    pool = {v for v in values if v > 1}
    final = set()
    while pool:
        total = prod(pool)
        separate = {v for v in pool if gcd(v, total // v) == 1}
        final.update(separate)
        pool -= separate
        if not pool:
            break
        # Pick a smallest overlapping pair by list order; its common factor
        # replaces both occurrences. The product of distinct entries decreases.
        rest = sorted(pool)
        a = rest[0]
        for b in rest[1:]:
            g = gcd(a, b)
            if g > 1:
                pool.difference_update((a, b))
                pool.update(t for t in (a // g, b // g, g) if t > 1)
                break
        else:
            raise AssertionError('overlapping divisor lost')
    return sorted(final)


def decompose(n, bases):
    for j, b in enumerate(bases):
        e = 0
        while n % b == 0:
            n //= b
            e += 1
        if e:
            yield j, e
        if n == 1:
            return
    assert n == 1


def observe(k, multipliers):
    p = next(x for x in range(2**k + 3, 2**(k + 1), 4) if is_prime(x))
    q = next(x for x in range(2**(k + 1) - 1, p, -4) if is_prime(x))
    N = p * q
    width = N.bit_length()**2
    start = isqrt(N) + 1
    assert (p + q) // 2 - start >= width and width < p
    probes = []
    size, extra = divmod(width, len(multipliers))
    for j, multiplier in enumerate(multipliers):
        m = multiplier * N
        start = isqrt(m) + 1
        probes.extend((x, x*x - m) for x in range(start, start + size + (j < extra)))
    small = [s for s in range(2, width + 1) if is_prime(s)]
    small_bits = [jacobi_bit(s, N) for s in small]
    partial, tails = [], []
    for _, n in probes:
        row = weight = 0
        for j, s in enumerate(small):
            while n % s == 0:
                n //= s
                row ^= 1 << j
                weight += small_bits[j]
            if n == 1:
                break
        partial.append((row, weight))
        tails.append(n)
    blocks = coprimes(tails)
    normalized = []
    for b in blocks:
        g, weight = b, 1
        while (s := isqrt(g))**2 == g:
            g, weight = s, 2 * weight
        normalized.append((weight, jacobi_bit(g, N)))
    enc = {1: (0, 0)}
    for j, b in enumerate(blocks, len(small)):
        mult, bit = normalized[j - len(small)]
        enc[b] = (1 << j if mult % 2 else 0, mult * bit)
    for n in set(tails) - enc.keys():
        row = weight = 0
        for j, e in decompose(n, blocks):
            r, w = enc[blocks[j]]
            if e % 2:
                row ^= r
            weight += e * w
        enc[n] = row, weight
    rows, augmented = [], []
    sign_col = 1 << (len(small) + len(blocks))
    for (x, _), (r, w), n in zip(probes, partial, tails):
        t, u = enc[n]
        assert (w + u) % 2 == 0
        row = r ^ t
        sign = (jacobi_bit(x, N) - (w + u) // 2) % 2
        rows.append(row)
        augmented.append(row | (sign * sign_col))
    r, aug = rank(rows), rank(augmented)
    f = check_dependencies(rows, probes, N)
    assert (aug != r) == (f is not None) and f in (None, p, q)
    return (N, N.bit_length(), width, tails.count(1), r, width - r, aug, f or '-')


if __name__ == '__main__':
    bases = coprimes((1, 12, 18, 12, 36, 35**2))
    assert bases == [2, 3, 35**2]
    assert list(decompose(18, bases)) == [(0, 1), (1, 2)]
    print('Python', version.split()[0])
    print('multipliers N bits rows smooth_only rank nullity augmented_rank proper_gcd')
    for multipliers in ((1,), (1, 3, 5, 7)):
        for exponent in (16, 19, 22, 25):
            print(','.join(map(str, multipliers)), *observe(exponent, multipliers))
