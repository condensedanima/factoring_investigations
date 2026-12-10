"""Finite controls for log/padic-power-window-round.md; Python 3.8+, stdlib.

Run: python checks/padic_power_window_round.py
Inputs: M=2..96 for the log decoder; semiprimes listed in each control.
Expected: five OK lines. No finite-size estimate of the asymptotic gap.
"""

from math import gcd


def orbit(base, modulus):
    values = [1]
    value = base % modulus
    while value != 1:
        values.append(value)
        value = value * base % modulus
    return values


def radical(modulus):
    # Ground truth for the class count only; the decoder does not call this.
    n, rad, p = modulus, 1, 2
    while p * p <= n:
        if n % p == 0:
            rad *= p
            while n % p == 0:
                n //= p
        p += 1
    return rad * n


def is_principal(value, modulus):
    return pow(value - 1, (modulus - 1).bit_length(), modulus) == 0


def principal_log(base, value, modulus):
    exponent, stride = 0, 1
    while base != 1:
        d = gcd(base - 1, modulus)
        t = gcd(d, modulus // d)
        digit = (value - 1) // d * pow((base - 1) // d, -1, t) % t
        exponent += stride * digit
        stride *= t
        value = value * pow(base, -digit, modulus) % modulus
        base = pow(base, t, modulus)
    return exponent, stride


def small_reduced_order_log(base, value, modulus, bound):
    h = 1
    for a in range(1, bound + 1):
        h = h * base % modulus
        if is_principal(h, modulus):
            break
    else:
        return None
    inv = pow(base, -1, modulus)
    for j in range(a):
        if is_principal(value, modulus):
            q, t = principal_log(h, value, modulus)
            return a * q + j, a * t
        value = value * inv % modulus
    raise AssertionError("promised orbit value not found")


def check_decoder():
    for m in range(2, 97):
        rad = radical(m)
        count = 0
        for g in range(1, m):
            if gcd(g, m) != 1:
                continue
            principal = is_principal(g, m)
            assert principal == (g % rad == 1)
            count += principal
            values = orbit(g, m)
            a = len(orbit(g, rad))
            for x, y in enumerate(values):
                if principal:
                    assert principal_log(g, y, m) == (x, len(values))
                expected = (x, len(values)) if a <= 3 else None
                assert small_reduced_order_log(g, y, m, 3) == expected
        assert count == m // rad
    print("OK: principal and small-reduced-order logarithms, M=2..96")


def split_from_multiple(base, multiple, modulus):
    while multiple % 2 == 0:
        multiple //= 2
        z = pow(base, multiple, modulus)
        if z != 1:
            return gcd(z - 1, modulus)
    return 1


def v2(n):
    return (n & -n).bit_length() - 1


def check_fermat():
    for p, q in ((3, 5), (7, 11), (13, 37), (17, 41)):
        n = p * q
        liars = split_liars = 0
        for g in range(1, n):
            if gcd(g, n) != 1:
                continue
            rp, rq = len(orbit(g, p)), len(orbit(g, q))
            r = rp * rq // gcd(rp, rq)
            separable = v2(rp) != v2(rq)
            for e in (n - 1, n + 1):
                d = len(orbit(pow(g, e, n), n))
                for x in range(r):
                    y = pow(g, x, n)
                    assert (pow(y, e, n * n) % n == 1) == (x % d == 0)
                got_split = split_from_multiple(g, e * d, n) in (p, q)
                assert got_split == separable
                if e == n - 1 and d == 1:
                    liars += 1
                    split_liars += got_split
        common = gcd(p - 1, q - 1)
        scale = 4 ** v2(common)
        assert liars == common**2
        assert 3 * scale * split_liars == 2 * (scale - 1) * liars
    print("OK: Fermat gates, order multiples, and exact liar counts")


def jacobi(a, n):
    assert n > 0 and n % 2
    sign = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def check_reciprocity():
    for n in (15, 21, 35, 65):
        disc = n if n % 4 == 1 else -n
        for y in range(n):
            for u, c in ((1, 0), (2, 3), (5, 7), (0, 0)):
                z = (u * y + c) % n
                v = z if z % 2 else z + n
                for den in (v, v + 2 * n):
                    assert jacobi(disc, den) == jacobi(u * y + c, n)
                ratio = 1 if n % 4 == 1 else -1
                assert jacobi(n, v + 2 * n) == ratio * jacobi(n, v)
    print("OK: signed reciprocal invariant and unsigned lift-sign flip")


def check_product_carry():
    for n in (15, 35, 77):
        for h, c in ((1, 0), (1, n - 1), (-1, n // 2), (3, 4), (-4, 5)):
            for j in range(n.bit_length()):
                m = 2 ** (j + 1)
                inv = pow(n, -1, m)
                bits = []
                for z in range(n):
                    k = (h * z + c) // n
                    poly = h * z * z + (c - k * n) * z
                    reconstructed = (poly % m - poly % n) * inv % m
                    carry = z * ((h * z + c) % n) // n
                    assert reconstructed == carry % m
                    bits.append((carry >> j) & 1)
                jumps = sum(bit != bits[i - 1] for i, bit in enumerate(bits))
                assert jumps <= 2 * (1 + abs(h)) * (2 + 2 * n // m)
    print("OK: actual multiplication carries on positive and negative slopes")


def check_lifts():
    for n in (15, 35, 77):
        for g in range(1, n):
            if gcd(g, n) != 1:
                continue
            values = orbit(g, n)
            for k in (2, 3):
                modulus = n**k
                s = n ** (k - 1) * 3
                b = pow(g, s, modulus)
                for x, y in enumerate(values):
                    z = pow(b, x, modulus)
                    for lift in (y - n, y, y + 2 * n):
                        assert pow(lift, s, modulus) == z
            modulus = n * n
            tagged = (1 + n) * pow(g, n, modulus) % modulus
            for x, y in enumerate(values + [1]):
                supplied = pow(tagged, x, modulus)
                principal = supplied * pow(y, -n, modulus) % modulus
                assert principal == 1 + n * x
            assert pow(tagged, len(values), modulus) != 1
            # The unsaturated canonical power can change with the representative.
            assert pow(g + n, n + 1, modulus) != pow(g, n + 1, modulus)
    print("OK: saturated lifts and the correlated tag including period wrap")


if __name__ == "__main__":
    check_decoder()
    check_fermat()
    check_reciprocity()
    check_product_carry()
    check_lifts()
