"""Finite fixtures for log/2026-12-06-joint-born-sampling.md.

Run: python3 checks/2026-12-06-joint-born-sampling.py
Inputs: N=77, twists 1,3; N=15 for the prime-3 phase case. No search.
Expected stdout: joint-born: scalar inverse, TV witness, rejection spectrum, phased supports OK
Pure Python (CPython 3.14.8); direct finite QFT uses tolerance 2e-12.
The known factors are used only to check the laws, not to implement a factorer.
"""

from cmath import exp
from collections import defaultdict
from math import cos, gcd, isqrt, pi


EPS = 2e-12


def roots(n, a):
    return [r for r in range(n) if r * r % n == a % n]


def cosine(n, z):
    return cos(2 * pi * (z % n) / n)


def sign(n, z):
    return 1 if 4 * min(z % n, -z % n) < n else -1


def e(n, z):
    return exp(2j * pi * (z % n) / n)


def direct(n, fiber, k):
    return abs(sum(e(n, k * r) for r in fiber)) ** 2 / 4


def spectrum(n, values, j):
    return sum(v * e(n, -j * z) for z, v in enumerate(values)) / n


def check_laws():
    n, p, q, u = 77, 7, 11, 43
    assert (u % p, u % q) == (1, q - 1)
    scalar = defaultdict(float)
    scalar_null = defaultdict(float)
    for z in range(n):
        scalar[z * z % n] += direct(n, roots(n, 1), z) / n
        scalar_null[z * z % n] += (1 + cosine(n, 2 * z)) / n
    assert abs(sum(scalar.values()) - 1) < EPS
    nonunit = sum(v for x, v in scalar.items() if gcd(x, n) > 1)
    assert abs(nonunit - (2 / p + 2 / q - 4 / n)) < EPS

    d_n = sum(abs(cosine(n, z) * cosine(n, u * z)) for z in range(n)) / n
    crt = sum(abs(cos(2 * pi * i / p) + cos(2 * pi * j / q))
              for i in range(p) for j in range(q)) / (2 * n)
    assert abs(crt - d_n) < EPS and 0.4 < d_n < 0.42
    assert abs(sum(abs(scalar[x] - scalar_null[x]) for x in scalar) / 2 - d_n) < EPS
    for t, expected_centers in ((1, [1]), (3, [3, 5])):
        centers = [a for a in range(1, isqrt(n) + 1, 2)
                   if gcd(a, n) == 1 and roots(n, t * a)]
        assert centers == expected_centers
        for a in centers:
            rs = roots(n, t * a)
            assert len(rs) == 4
            prob = [direct(n, rs, k) / n for k in range(n)]
            null = [(1 + sum(cosine(n, 2 * w * k) for w in rs) / 4) / n
                    for k in range(n)]
            witness = [sign(n, rs[0] * k) * sign(n, rs[0] * u * k) for k in range(n)]
            assert abs(sum(abs(v - g) for v, g in zip(prob, null)) / 2 - d_n) < EPS
            assert abs(sum((v - g) * w for v, g, w in zip(prob, null, witness)) - 2 * d_n) < EPS
            pushed = defaultdict(float)
            for k, pr in enumerate(prob):
                pushed[t * a * k * k % n] += pr
            assert pushed.keys() == scalar.keys()
            assert all(abs(pushed[x] - mass) < EPS for x, mass in scalar.items())
            rebuilt = [0.0] * n
            for x, mass in scalar.items():
                if gcd(x, n) == 1:
                    vs = roots(n, t * pow(x, -1, n) * a)
                    ks = [pow(v, -1, n) for v in vs]
                    assert len(ks) == 4
                elif x == 0:
                    ks = [0]
                else:
                    # Proper gcd branch, enumerating the exact local congruence here.
                    ks = [k for k in range(n) if t * a * k * k % n == x]
                    assert len(ks) == 2
                for k in ks:
                    rebuilt[k] += mass / len(ks)
            assert all(abs(v - r) < EPS for v, r in zip(prob, rebuilt))

    # An omniscient rejection b=D/4 attains TV zero and must exhibit a recoverable label.
    alpha = 1 / 4
    f = [alpha * (direct(n, roots(n, 1), z) - 1 - cosine(n, 2 * z)) for z in range(n)]
    pairing = sum(v * sign(n, z) * sign(n, u * z) for z, v in enumerate(f)) / n
    assert abs(pairing - 2 * alpha * d_n) < EPS
    for h in (1 + u, 1 - u):
        assert abs(spectrum(n, f, h) - 1 / 8) < EPS
        assert gcd(h, n) in (p, q)
    # Even a unit h=a+bu need not be discarded: small labels recover u.
    a, b = 3, 1
    h = (a + b * u) % n
    assert gcd(h, n) == 1 and (h - a) * pow(b, -1, n) % n == u


def check_phases(n, u, t, a):
    # Gaussian integer coefficients, exactly, scaled by 4 to remove the Born denominator.
    rs = roots(n, t * a)
    w = rs[0]
    vs = [w, -w % n, u * w % n, -u * w % n]
    assert set(vs) == set(rs) and len(rs) == 4
    mixed = {(i * (1 + j * u)) % n for i in (-1, 1) for j in (-1, 1)}
    remote = {(2 * u) % n, (-2 * u) % n}
    for phase_values in ((1, -1, 1j, -1j), (1, 1, 1, 1)):
        phase = dict(zip(vs, phase_values))
        full, both_pairs, one_pair = defaultdict(complex), defaultdict(complex), defaultdict(complex)
        for r in rs:
            for v in rs:
                j = (r - v) * pow(w, -1, n) % n
                coef = phase[r] * phase[v].conjugate()
                full[j] += coef
                if r == v or (r + v) % n == 0:
                    both_pairs[j] += coef
                if r == v or ((r + v) % n == 0 and r in vs[:2]):
                    one_pair[j] += coef
        assert {j for j in full if full[j] != both_pairs[j]} <= mixed
        assert {j for j in full if full[j] != one_pair[j]} <= mixed | remote
        if phase_values == (1, 1, 1, 1):
            assert {j: full[j] - both_pairs[j] for j in mixed} == dict.fromkeys(mixed, 2)
            assert all(full[j] - one_pair[j] == 1 for j in remote)


if __name__ == '__main__':
    check_laws()
    check_phases(77, 43, 3, 5)
    check_phases(15, 4, 1, 1)
    print('joint-born: scalar inverse, TV witness, rejection spectrum, phased supports OK')
