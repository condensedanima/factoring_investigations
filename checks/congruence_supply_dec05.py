"""Check the complete height-N lift list and compare it with principal convergents.

Run: python3 checks/congruence_supply_dec05.py (CPython 3.14.8, stdlib).
The exhaustive scan and trial factorization below are finite reference checks only.
"""
from fractions import Fraction
from math import gcd, isqrt
from platform import python_version


def convergents(z, n):
    a, b = z, n
    h0, h1, k0, k1 = 0, 1, 1, 0
    while b:
        q, r = divmod(a, b)
        a, b = b, r
        h0, h1 = h1, h0 + q * h1
        k0, k1 = k1, k0 + q * k1
        yield h1, k1


def height_lifts(z, n):
    """All primitive approximation pairs (Bz-hN,B) with 0<|Bz-hN| B<=N."""
    cf = list(convergents(z, n))
    found = set()
    for (p, q), (_, q_next) in zip(cf, cf[1:]):
        if q == q_next:
            continue
        # The other initial convergent can also qualify; it has determinant 1.
        found.add((q * z - p * n, q))
        for s in (-1, 1):
            residue = (-s * pow(p, -1, q)) % q if q > 1 else 0
            for lo, hi in ((q, min(2 * q, q_next - 1)),
                           (max(q, q_next - 2 * q), q_next - 1)):
                for b in range(lo + (residue - lo) % q, hi + 1, q):
                    h = (b * p + s) // q
                    a = b * z - h * n
                    if 0 < abs(a) * b <= n:
                        found.add((a, b))
    return sorted(found, key=lambda ab: (ab[1], ab[0]))


def exhaustive(z, n):
    result = []
    for b in range(1, n):
        h0 = b * z // n
        for h in (h0, h0 + 1):
            a = b * z - h * n
            if 0 < abs(a) * b <= n and gcd(b, h) == 1:
                result.append((a, b))
    return sorted(result, key=lambda ab: (ab[1], ab[0]))


def parity(a, b):
    support = {-1} if a < 0 else set()
    u = abs(a) * b
    f = 2
    while f * f <= u:
        while u % f == 0:
            u //= f
            support.symmetric_difference_update((f,))
        f += 1 if f == 2 else 2
    if u > 1:
        support.add(u)
    return support


def first_mixed(n, root, lifts):
    """Test a basis of all signed binary dependencies, including within-cell ones."""
    basis = {}
    for i, (a, b) in enumerate(lifts):
        support = parity(a, b)
        mask = 1 << i
        while support:
            pivot = max(support)
            if pivot not in basis:
                basis[pivot] = (support, mask)
                break
            other, word = basis[pivot]
            support ^= other
            mask ^= word
        else:
            word = [ab for j, ab in enumerate(lifts) if mask >> j & 1]
            product = Fraction(1)
            for a, b in word:
                product *= Fraction(a, b)
            u, v = isqrt(product.numerator), isqrt(product.denominator)
            assert Fraction(u, v) ** 2 == product
            r = pow(root, len(word), n) * v * pow(u, -1, n) % n
            assert r * r % n == 1
            g = gcd(r - 1, n)
            if 1 < g < n:
                return word, r, g
    return None


def main():
    moduli = (15, 35, 77, 143, 209)
    count = 0
    for n in moduli:
        for z in range(1, n):
            if gcd(z, n) == 1:
                assert height_lifts(z, n) == exhaustive(z, n), (n, z)
                count += 1
    print('CPython', python_version())
    print('complete list equals exhaustive scan:', moduli, 'unit labels:', count)

    # The same first promoted level as the public ladder: root=a^(2^(bits-1)).
    n, base = 209, 6
    root = pow(base, 1 << (n.bit_length() - 1), n)
    z = root * root % n
    full = height_lifts(z, n)
    cf = [(b * z - h * n, b) for h, b in convergents(z, n) if b < n]
    assert all(gcd(b, n) == 1 for _, b in full)
    assert first_mixed(n, root, cf) is None
    assert all(first_mixed(n, root, [ab]) is None for ab in full)
    split = first_mixed(n, root, full)
    assert (root, z, split) == (169, 137, ([(-5, 32), (-1, 90)], 153, 19))
    print('N, base, promoted root, square:', (n, base, root, z))
    print('principal:', cf, 'no mixed dependency; no singleton splits')
    print('extra:', [v for v in full if v not in cf])
    print('word, mixed root, gcd:', split)


if __name__ == '__main__':
    main()
