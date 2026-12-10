"""Exact finite controls for log/diagonal-search-wave.md (Python >= 3.10).

Run: python3 checks/diagonal_search_wave.py
No number-field, factoring, or elliptic-curve packages are used. The small
primality test and small sampling box here are controls, not the asymptotic
prime test or box used in the proof.
"""
from fractions import Fraction
from itertools import product
from math import ceil, gcd, isqrt
from platform import python_version
from random import Random


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def gs(rows):
    ortho = []
    mu = []
    for row in rows:
        c = [Fraction(dot(row, g), dot(g, g)) for g in ortho]
        ortho.append([r - sum(q * g[j] for q, g in zip(c, ortho))
                      for j, r in enumerate(row)])
        mu.append(c)
    return mu, [dot(g, g) for g in ortho]


def lll(rows):
    rows = [list(r) for r in rows]
    i = 1
    while i < len(rows):
        for j in range(i - 1, -1, -1):
            mu, _ = gs(rows)
            q = round(mu[i][j])
            rows[i] = [a - q * b for a, b in zip(rows[i], rows[j])]
        mu, sq = gs(rows)
        if sq[i] >= (Fraction(3, 4) - mu[i][i - 1] ** 2) * sq[i - 1]:
            i += 1
        else:
            rows[i - 1], rows[i] = rows[i], rows[i - 1]
            i = max(1, i - 1)
    return rows


def floor_cuberoot(n):
    lo, hi = 0, 1 << ((n.bit_length() + 2) // 3)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    return hi if hi**3 <= n else lo


def cross(x, y):
    return [x[(i + 1) % 3] * y[(i + 2) % 3] - x[(i + 2) % 3] * y[(i + 1) % 3]
            for i in range(3)]


def norm(g):
    u, v, w = g
    return u**3 + 2*v**3 + 4*w**3 - 6*u*v*w


def binary(x, y):
    return x**3 + 2*y**3


def generator(p):
    """For a known prime p=2 mod 3, return an element of norm p."""
    rho = pow(2, (2*p - 1) // 3, p)
    assert pow(rho, 3, p) == 2 % p
    rows = lll(((p, 0, 0), (-rho, 1, 0), (-(rho*rho % p), 0, 1)))
    dual = [cross(rows[(i+1) % 3], rows[(i+2) % 3]) for i in range(3)]
    assert abs(dot(rows[0], dual[0])) == p
    radius = 2 * (floor_cuberoot(p) + 1)
    limits = [ceil(Fraction(radius * sum(map(abs, c)), p)) for c in dual]
    for coeff in product(*(range(-m, m + 1) for m in limits)):
        g = [sum(coeff[i] * rows[i][j] for i in range(3)) for j in range(3)]
        if max(map(abs, g)) <= radius and norm(g) == p:
            return g
    raise AssertionError('balanced generator missing')


def four_point(p):
    u, v, w = generator(p)
    x, y = u*v - 2*w*w, v*v - u*w
    assert binary(x, y) == p * binary(v, -w) != 0
    return x, y, v, -w


def small_prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def diagonal_control(b):
    # Distinct odd primes prevent two-coordinate cancellation. Mixed signs
    # exercise the sign normalization used in prime sampling.
    assert gcd(*b) == 1
    bound, seed = 200_000, 20261209
    rng = Random(seed)
    for trial in range(1, 1001):
        t = [(1 if c > 0 else -1) * rng.randrange(floor_cuberoot(bound // abs(c)) + 1)
             for c in b]
        p = sum(c * z**3 for c, z in zip(b, t))
        if bound <= p <= 2*bound and p % 3 == 2 and small_prime(p):
            x, y, v, w = four_point(p)
            point = [(x, y)] + [(-v*z, -w*z) for z in t]
            assert any(any(pair) for pair in point)
            assert sum(c * binary(*pair) for c, pair in zip((1, *b), point)) == 0
            return trial, p, t, point[0]
    raise AssertionError('finite control missed its prime')


def local_control():
    # Many primes dividing all but one coefficient; primitive, not pairwise
    # coprime. Compute exact scalar-orbit frequencies by convolution.
    d = 9*5*7
    b = (1, 35, 70, 105, 140, 175, 210, 245, 280)
    hist = [1] + [0] * (d - 1)
    for c in b:
        counts = {}
        for x in range(d):
            r = c*x**3 % d
            counts[r] = counts.get(r, 0) + 1
        hist = [sum(v * hist[(h-r) % d] for r, v in counts.items()) for h in range(d)]
    units2 = [h for h in range(d) if gcd(h, d) == 1 and h % 3 == 2]
    chi5 = lambda h: 1 if h % 5 in (1, 4) else -1
    mass = sum(hist[h] for h in units2)
    good = sum(hist[h] for h in units2 if chi5(h) == -1)
    assert good > 0 and 2*good == mass
    return Fraction(mass, d**len(b))


def segre_control():
    # Both local orientations for the 8-cube relaxation; unit determinant in
    # each. a is split at 7 and b at 13; the other parameter is a noncube.
    good = []
    for p, a, b in ((7, 1, 2), (13, 2, 1)):
        zeta = next(z for z in range(2, p) if pow(z, 3, p) == 1)
        matrix = (1, 1, -1, -zeta) if a == 1 else (1, -1, 1, -zeta)
        x, y, z, w = matrix
        assert (x**3 + b*y**3 + a*z**3 + a*b*w**3) % p == 0
        assert (x*w-y*z) % p != 0
        good.append((p, (x*w-y*z) % p))
    return good


if __name__ == '__main__':
    print('Python', python_version())
    primes = [p for p in range(5, 1000, 3) if small_prime(p)]
    for p in primes:
        four_point(p)
    print('pure-cubic norms and four-coordinate points:', len(primes), 'primes from 5 to 999')
    weights = (5, -7, 11, -13, 17, -19, 23, -29, 31)
    for k in (5, 9):
        trial, p, t, head = diagonal_control(weights[:k])
        print(f'{2*k+2}-variable control: trial={trial}, p={p}, t={t}, first pair={head}')
    print('D=315: unit mass at 2 mod 3 and equal quadratic-sign halves:', local_control())
    print('full-rank local matrices (prime, determinant):', segre_control())
