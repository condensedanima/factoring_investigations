"""Finite witnesses for log/2026-12-05-modular-correspondences.md.

Run: python3 checks/modular_correspondences_dec05.py (standard library only).
Inputs and expected mathematical outcomes are fixed below. The functions named
public_* take only the composite modulus (and the indicated public point).
"""

from itertools import combinations
from math import gcd, isqrt
from platform import python_version


# H_{-15}(T)=T^2+A*T+B. The ring operation uses the pair u+v*T.
A, B = 191025, -121287375


def mul(z, w, m):
    a, b = z
    c, d = w
    return (a * c - B * b * d) % m, (a * d + b * c - A * b * d) % m


def power_t(k, m):
    z, w = (1, 0), (0, 1)
    while k:
        if k & 1:
            z = mul(z, w, m)
        w = mul(w, w, m)
        k //= 2
    return z


def norm(z):
    a, b = z
    return a * a - A * a * b + B * b * b


def public_packet_gcds(n, j=1):
    a, b = power_t(n**j, n)
    return gcd(n, norm((a, b - 1))), gcd(n, norm((a + A, b + 1)))


def frobenius_label(p):
    v = power_t(p, p)
    if v == (0, 1):
        return "fix"
    if v == (-A % p, -1 % p):
        return "swap"
    raise AssertionError((p, v))


def prime_factors(n):
    factors = []
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            factors.append(p)
            while n % p == 0:
                n //= p
        if p * p > n:
            break
    if n > 1:
        factors.append(n)
    return factors


def packet_checks():
    # Phi_2(x,y) in s=x+y, t=xy; specialize to the two conjugate CM j's.
    s, t = -A, B
    phi_2 = (s**3 + 1485 * s * t - t**2 - 162000 * (s * s - 2 * t)
             + 40773375 * t + 8748000000 * s - 157464000000000)
    assert phi_2 == 0 and A * A - 4 * B == 5 * 85995**2
    cross, repeated = prime_factors(abs(B)), prime_factors(A * A - 4 * B)
    assert cross == [3, 5, 11] and repeated == [3, 5, 7, 13]
    print(f"CM collisions: -3/-15={cross}, -15 repeats={repeated}")
    p, q = 101, 103
    labels = frobenius_label(p), frobenius_label(q)
    assert labels == ("fix", "swap")
    print(f"N={p*q}: true labels={labels}, public gcds={public_packet_gcds(p*q)}")
    primes = [p for p in range(31, 201) if all(p % t for t in range(2, isqrt(p) + 1))]
    pairs = mixed = hits = mixed_hits = 0
    later_hit = None
    for p, q in combinations(primes, 2):
        n = p * q
        diff = frobenius_label(p) != frobenius_label(q)
        hit = any(1 < g < n for g in public_packet_gcds(n))
        pairs += 1
        mixed += diff
        hits += hit
        mixed_hits += diff and hit
        if not hit and later_hit is None:
            for j in range(2, 9):
                gcds = public_packet_gcds(n, j)
                if any(1 < g < n for g in gcds):
                    later_hit = (n, j, gcds)
                    break
    print(f"31..200: pairs={pairs}, mixed={mixed}, public splits={hits}, mixed splits={mixed_hits}")
    assert later_hit is not None
    print(f"first split requiring a later iterate (N,j,gcds): {later_hit}")


def add(p, d, P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    slope = ((3 * x * x - d) * pow(2 * y, -1, p) if P == Q
             else (v - y) * pow(u - x, -1, p)) % p
    a = (slope * slope - x - u) % p
    return a, (slope * (x - a) - y) % p


def multiple(p, d, k, P):
    if k < 0 and P is not None:
        P = P[0], -P[1] % p
    k = abs(k)
    R = None
    while k:
        if k & 1:
            R = add(p, d, R, P)
        P = add(p, d, P, P)
        k //= 2
    return R


def public_degree_five(n, x, y):
    # x,y,2 are units in the fixture; x([2]P)=-x(P) tests the two x-labels.
    d = (x**3 - y * y) * pow(x, -1, n) % n
    assert gcd(2 * x * y * d, n) == 1
    u = ((3 * x * x - d)**2 * pow(4 * y * y, -1, n) - 2 * x) % n
    return gcd(n, u + x)


def point_checks():
    n, x, y = 143, 1, 4
    g = public_degree_five(n, x, y)
    assert g == 13 and multiple(13, -15, 5, (x, y)) is None
    assert multiple(11, -15, 5, (x, y)) is not None
    print(f"degree-five screen: N={n} x={x} y={y} gcd={g}; scalar [5] separates too")
    count = 0
    for p in (7, 11, 19, 23):
        for d in (1, 2, 3):
            points = [None] + [(x, y) for x in range(p) for y in range(p)
                               if (y * y - x**3 + d * x) % p == 0]
            assert len(points) == p + 1
            for P in points:
                for a, b in ((0, 1), (2, 0), (2, 1), (1, 1), (-3, 5), (6, -6), (12, 18), (21, 28)):
                    A0, B0 = multiple(p, d, a, P), multiple(p, d, b, P)
                    # Direct (a+bi)P=O in F_{p^2}; -i(u,v)=(-u,-iv) can
                    # equal a rational affine point only when v=0.
                    actual = (A0 is None if B0 is None else
                              B0[1] == 0 and A0 == (-B0[0] % p, 0))
                    h = gcd(a, b)
                    T = multiple(p, d, h, P)
                    expected = T is None or (a // h % 2 == b // h % 2 == 1 and T == (0, 0))
                    assert actual == expected, (p, d, P, a, b)
                    count += 1
    print(f"inert rational CM kernel: {count} point/endomorphism comparisons matched")


if __name__ == "__main__":
    print(f"CPython {python_version()}")
    packet_checks()
    point_checks()
