"""Paired-CM valuation control. Standard library, CPython 3.14.8.

Run: python3 checks/paired_gaussian_cm_transfer.py
Expected: signed minor multiple 336384, marked order 24, divisor 11;
10 distinct products at each of 1009 and 1019. This is a planted pair.
"""

from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm


def mul(z, w):
    x, y = z
    u, v = w
    return x * u - y * v, x * v + y * u


def power(z, k, n):
    w = (1, 0)
    while k:
        if k & 1:
            w = tuple(x % n for x in mul(w, z))
        z = tuple(x % n for x in mul(z, z))
        k >>= 1
    return w


def hilbert(z, n):
    x, y = z
    inv = pow(x * x + y * y, -1, n)
    return tuple(c * inv % n for c in mul(z, z))


def divide(z, w):
    x, y = z
    u, v = w
    norm = u * u + v * v
    a, b = x * u + y * v, y * u - x * v
    return None if a % norm or b % norm else (a // norm, b // norm)


def value(f, z):
    a, b, c = f
    x, y = z
    return a * (x * x - y * y) + b * x + c, (2 * a * x + b) * y


def column(polys, z, primes):
    # All support primes in this example are simple split primes. Check
    # completeness by dividing the Gaussian value down to a unit.
    x, y = z
    out, norms = {}, []
    for j, f in enumerate(polys):
        co, lin, const = f
        v = value(f, z)
        norms.append(sum(t * t for t in v))
        assert v != (0, 0)
        for p, pi in primes:
            u, w = pi
            assert u * u + w * w == p and co % p
            s = -u * pow(w, -1, p) % p
            for sign in (1, -1):
                g = u, sign * w
                k = 0
                while (q := divide(v, g)) is not None:
                    k += 1
                    v = q
                if k:
                    r = (x + sign * s * y) % p
                    assert (co * r * r + lin * r + const) % p == 0
                    assert (2 * co * r + lin) % p
                    key = j, p, r
                    out[key] = out.get(key, 0) + sign * k
        assert sum(t * t for t in v) == 1
    return out, tuple(norms)


def dot(a, b):
    return sum(v * b.get(k, 0) for k, v in a.items())


def marked_control():
    n, m, ell = 77, 2, 5
    pi = (2, 1)
    polys = ((32125393, -1317141113, 9954854209), (1, -41, 1))
    for a, b, c in polys:
        disc = b * b - 4 * a * c
        assert disc > 0 and isqrt(disc) ** 2 != disc
        assert gcd(gcd(a, b), c) == gcd(a, n) == 1
        assert (a * m * m + b * m + c) % n == 0
    roots = [[r for r in range(ell) if value(f, (r, 0))[0] % ell == 0] for f in polys]
    assert roots == [[2, 4], []]
    primes = [(5, pi), (41, (5, 4))]
    # The input points have no hidden roots attached to them.
    points = [(41, 1), (0, 1)]
    assert all(gcd((x - m) ** 2 + y * y, n) == 1 for x, y in points)
    (v, norm_v), (w, norm_w) = [column(polys, z, primes) for z in points]
    assert norm_v == norm_w
    marks = {(0, ell, r) for r in roots[0]}
    keys = v.keys() | w.keys()
    diff = {k: v.get(k, 0) - w.get(k, 0) for k in keys}
    assert {k for k in keys if diff[k]} == marks
    (exact,) = {diff[k] for k in marks}
    assert exact == 24
    # V^t V is 2 x 2. It has the same nonzero eigenvalues as V V^t.
    a, b, c = dot(v, v), dot(v, w), dot(w, w)
    delta = a * c - b * b
    assert (a, b, c, delta) == (580, 4, 580, 336384)
    # phi(k) | 4 for a root of unity in either quartic field.
    H = lcm(1, 2, 3, 4, 5, 6, 8, 10, 12)
    E = H * delta
    g = hilbert(pi, n)
    assert power(g, E, n) == (1, 0)
    odd = E // (E & -E)
    z = power(g, odd, n)
    for _ in range(n.bit_length() + 2):
        f = gcd(n, z[0] - 1, z[1])
        if 1 < f < n:
            break
        z = power(z, 2, n)
    assert f == 11
    assert power(g, exact, n) == (1, 0)
    assert all(power(g, exact // r, n) != (1, 0) for r in (2, 3))
    print(f"signed minor multiple {delta}, marked order {exact}, divisor {f}")


def local_controls():
    for p in (3, 5, 7, 11, 13, 17, 19, 23):
        size = p - (1 if p % 4 == 1 else -1)
        heights, seen = {}, set()
        for x in range(p):
            for y in range(p):
                norm = (x * x + y * y) % p
                if not norm:
                    continue
                g = hilbert((x, y), p)
                chi = pow(norm, (p - 1) // 2, p)
                assert power(g, size // 2, p) == (chi, 0)
                seen.add(g)
        assert len(seen) == size
        for g in seen:
            a = power(g, size // (size & -size), p)
            k = 0
            while a != (1, 0):
                a = power(a, 2, p)
                k += 1
            heights[k] = heights.get(k, 0) + 1
        assert 2 * max(heights.values()) <= size
    gs = [(2, 1), (3, 2), (4, 1), (5, 2)]
    for p in (1009, 1019):
        pairs = list(combinations_with_replacement(gs, 2))
        images = {hilbert(mul(z, w), p) for z, w in pairs}
        assert len(images) == len(pairs) == 10
        print(f"{len(images)} distinct Gaussian products modulo {p}")


if __name__ == "__main__":
    marked_control()
    local_controls()
