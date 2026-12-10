"""Finite controls for the prescribed norm flags and the Hopf fibers.

Run: python3 checks/shell_to_factor.py (CPython 3.14, standard library).
Quaternion tuples contain twice the four Hurwitz coordinates. Exhaustive shell
and divisor enumeration here are reference calculations, not the samplers.
"""

from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt


def divisors(n):
    return [a for a in range(1, n + 1) if n % a == 0]


def hnfs(index):
    return {(u, j, index // u) for u in divisors(index) for j in range(u)}


def check_superlattices():
    cases = 0
    for s1, s2 in [(1, 21), (3, 9), (5, 45), (15, 45), (9, 135)]:
        for a in divisors(s1 * s2):
            c = gcd(a, s2)
            u0 = a // c
            h = gcd(a, s1) // u0
            assert h == gcd(a, s1 * s2 // a, s1)
            allowed = {(u, j, d) for u, j, d in hnfs(a)
                       if s1 % u == 0 and s2 % d == 0 and (s2 // d * j) % u == 0}
            scaled = {(u0 * u, u0 * j, (c // h) * d) for u, j, d in hnfs(h)}
            assert scaled == allowed
            cases += 1
    return cases


@cache
def shell(n):
    limit = isqrt(4 * n)
    result = []
    for parity in range(2):
        coords = range(-limit + (limit + parity) % 2, limit + 1, 2)
        pairs = defaultdict(list)
        for a in coords:
            for b in coords:
                s = a * a + b * b
                if s <= 4 * n:
                    pairs[s].append((a, b))
        for s, ab in pairs.items():
            for z in ab:
                result.extend(z + w for w in pairs.get(4 * n - s, ()))
    return result


def mul(q, t):
    a, b, c, d = q
    e, f, g, h = t
    return ((a*e-b*f-c*g-d*h)//2, (a*f+b*e+c*h-d*g)//2,
            (a*g-b*h+c*e+d*f)//2, (a*h+b*g-c*f+d*e)//2)


def conj(q):
    a, b, c, d = q
    return a, -b, -c, -d


def left_reps(n):
    seen = set()
    reps = []
    for t in shell(n):
        if t not in seen:
            reps.append(t)
            seen.update(mul(u, t) for u in shell(1))
    assert len(seen) == len(shell(n)) == 24 * len(reps)
    return reps


def check_product(n):
    paths = Counter(mul(delta, beta) for beta in left_reps(n) for delta in shell(n))
    assert paths.keys() == set(shell(n*n))
    for gamma, count in paths.items():
        assert count == sum(divisors(gcd(n, *gamma)))
    return len(paths), paths.total()


def check_bridge(p, q, alpha):
    n = p * q
    assert alpha in shell(n)
    reps = left_reps(n)
    total = mixed = neither_global = 0
    for beta in reps:
        ab = mul(alpha, conj(beta))
        right = gcd(n, *ab)
        for dt in reps:  # delta = conjugate(dt), a right-unit representative
            mid = mul(dt, ab)
            if gcd(n, *mid) != n:
                continue
            eta = tuple(x // n for x in mid)
            assert sum(x*x for x in eta) == 4*n
            assert mul(conj(dt), mul(eta, beta)) == tuple(n*x for x in alpha)
            left = gcd(n, *mul(dt, alpha))
            total += 1
            mixed += 1 < right < n
            neither_global += right != n and left != n
    assert (total, mixed, neither_global) == ((2*p+1)*(2*q+1), 2*n+p+q, 2*n)
    return total, mixed, neither_global


def hopf(t):
    a, b, c, d = t
    return (a*a+b*b-c*c-d*d)//4, (b*c+a*d)//2, (b*d-a*c)//2


def sphere(radius):
    points = set()
    for x in range(-radius, radius + 1):
        l = isqrt(radius*radius - x*x)
        for y in range(-l, l+1):
            z2 = radius*radius - x*x - y*y
            z = isqrt(z2)
            if z*z == z2:
                points.add((x, y, z))
                points.add((x, y, -z))
    return points


@cache
def r2(n):
    count = 0
    for x in range(-isqrt(n), isqrt(n)+1):
        y = isqrt(n-x*x)
        if x*x+y*y == n:
            count += 1 + (y != 0)
    return count


def check_hopf(m):
    points = sphere(m)
    fibers = Counter(map(hopf, shell(m)))
    assert fibers.keys() <= points
    for v in points:
        assert fibers[v] == r2(gcd(*v))
    lifted = Counter()
    for d in divisors(m):
        for h in shell(m // d):
            v = hopf(h)
            if gcd(*v) == 1:
                lifted[tuple(d*x for x in v)] += 1
    assert lifted.keys() == points and set(lifted.values()) == {4}
    return sum(gcd(*v) == 1 for v in points), len(points)


if __name__ == '__main__':
    print('superlattice cases:', check_superlattices())
    print('norm-225 endpoints, paths:', *check_product(15))
    for p, q, alpha in [(3, 5, (2, 2, 4, 6)), (5, 7, (2, 6, 6, 8)),
                        (7, 11, (0, 4, 6, 16))]:
        print('bridge', p*q, *check_bridge(p, q, alpha))
    for m in (1, 5, 9, 15, 21, 25, 65, 77):
        print('ternary radius', m, *check_hopf(m))
