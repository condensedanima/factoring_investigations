"""Finite controls for the affine square-subgroup collision. Run with python3.

The CRT factors enumerate the reference projective line and grade the answers.
start() exhausts a small conic in place of the general Adleman--Estes--McCurley
solver. It and the secant parametrization do not accept a factorization.
"""
from cmath import exp, pi
from collections import Counter
from fractions import Fraction
from math import gcd


def chi(x, p):
    y = pow(x % p, (p - 1) // 2, p)
    return -1 if y == p - 1 else y


def roots_in_direction(p, q):
    """One primitive vector per projective point (reference enumeration)."""
    inv = pow(p, -1, q)

    def crt(a, b):
        return a + p * ((b - a) * inv % q)

    return [(crt(u, w), crt(v, z))
            for u, v in [(a, 1) for a in range(p)] + [(1, 0)]
            for w, z in [(b, 1) for b in range(q)] + [(1, 0)]]


def start(n, a, b, s, t):
    ys = {b * v * v % n: v for v in range(n)}
    for u in range(n):
        value = (s * a * u * u + t) % n
        if value in ys:
            return u, ys[value]
    raise AssertionError('unit discriminant conic has no affine point')


def slots(n, reps1, reps2, s, t, directions):
    result = Counter()
    for i, a in enumerate(reps1):
        for j, b in enumerate(reps2):
            x0, y0 = start(n, a, b, s, t)
            for u, v in directions:
                den = (b * v * v - s * a * u * u) % n
                if gcd(den, n) != 1:
                    continue
                cross = 2 * (b * y0 * v - s * a * x0 * u) * pow(den, -1, n)
                x, y = (x0 - cross * u) % n, (y0 - cross * v) % n
                if gcd(x * y, n) != 1:
                    continue
                h = a * x * x % n
                assert (b * y * y - s * h - t) % n == 0
                result[h, i, j] += 1
    return result


def check(p, q):
    n = p * q
    dirs = roots_in_direction(p, q)
    S, phi = len(dirs), (p - 1) * (q - 1)
    D = next(z for z in range(2, n) if (chi(z, p), chi(z, q)) == (1, -1))
    E = next(z for z in range(2, n) if (chi(z, p), chi(z, q)) == (-1, 1))
    units = {x for x in range(n) if gcd(x, n) == 1}
    H = {x for x in units if chi(x, p) == 1}
    s, t = 3, 4
    for target in (D, E):
        K = {x for x in units if chi(x, p if target == D else q) == 1}
        counts = slots(n, (1, D), (1, target), s, t, dirs)
        by_x = Counter()
        for (x, i, j), v in counts.items():
            by_x[x] += v
        want = {x for x in H if (s * x + t) % n in K}
        assert by_x == Counter({x: 16 for x in want})
        raw = Fraction(by_x.total(), 4 * S)
        assert raw * Fraction(S, 2 * phi) == Fraction(len(want), len(H))
        if target == D:
            four_C = (p - 2 - chi(-t * pow(s, -1, p), p) - chi(t, p) - chi(s, p)) * (q - 2)
        else:
            four_C = (p - 2 - chi(-t * pow(s, -1, p), p)) * (q - 2 - chi(t, q))
        assert four_C == 4 * len(want)

    def defect(u, v):
        hits = [any(gcd(u - a * v, n) != 1 for a in (i, i + 1)) for i in (0, 2, 4, 6)]
        return hits[0] or hits[1] or (hits[2] and hits[3])

    assert sum(defect(u, v) for u, v in dirs) == 2 * (S - phi)
    phases = [exp(2j * pi * j / n) for j in range(n)]
    mass = [abs(sum(phases[k * h % n] for h in H)) ** 2 / (n * len(H)) for k in range(n)]
    proper = Fraction(n + q - 2, 2 * n)
    assert abs(sum(mass[k] for k in range(n) if 1 < gcd(k, n) < n) - proper) < 1e-10
    null = [0.5 if k == 0 else 0.5 / phi if k in units else 0 for k in range(n)]
    assert abs(sum(abs(a - b) for a, b in zip(mass, null)) / 2 - proper) < 1e-10
    if p % 4 == q % 4 == 3:
        B = (1, -1, D, -D)
        labels = slots(n, B, B, s, t, dirs)
        expected = {}
        for x in units:
            y = (s * x + t) % n
            if y not in units:
                continue
            i, j = [next(i for i, a in enumerate(B) if chi(a * v, p) == chi(a * v, q) == 1)
                    for v in (x, y)]
            expected[x, i, j] = 16
        assert labels == expected
    print(f'N={n}, split={p}, affine charts passed; additive Fourier proper-gcd mass={proper}')


if __name__ == '__main__':
    check(11, 19)
    check(13, 17)
