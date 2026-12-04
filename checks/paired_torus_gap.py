"""Exact finite tests with CPython 3, standard library. Run: python3 checks/paired_torus_gap.py
Expected: PASS for each listed semiprime and the nonprincipal ideal bridge.
The supplied primes are solely for the comparison oracle. Small norm balls replace the asymptotic schedule.
"""
from collections import defaultdict
from itertools import product
from math import gcd, lcm
from sys import version

ONE = (1, 0)


def leg(a, p):
    t = pow(a % p, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def jac(a, n):
    s, a = 1, a % n
    while a:
        while not a & 1:
            a //= 2
            if n % 8 in (3, 5):
                s = -s
        if a % 4 == n % 4 == 3:
            s = -s
        a, n = n % a, a
    return s if n == 1 else 0


def mul(z, w, d, n):
    a, b = z
    c, e = w
    return ((a * c + d * b * e) % n, (a * e + b * c) % n)


def power(z, k, d, n):  # z has norm one
    if k < 0:
        z, k = (z[0], -z[1] % n), -k
    h = ONE
    while k:
        if k & 1:
            h = mul(h, z, d, n)
        z = mul(z, z, d, n)
        k //= 2
    return h


def norm(z, d):
    return z[0] ** 2 - d * z[1] ** 2


def hilbert(z, d, n):
    b = pow(norm(z, d), -1, n)
    return tuple(v * b % n for v in mul(z, z, d, n))


def order(z, d, r):
    h = ONE
    for k in range(1, r + 2):
        h = mul(h, z, d, r)
        if h == ONE:
            return k
    raise AssertionError((z, d, r))


def orientation(p, q):
    n, gap = p * q, (q - p) // 2
    a = (n - 1) // 2
    signs = {s: [d for d in range(-1, -4 * q, -1) if leg(d, p) == s and leg(d, q) == -s] for s in (1, -1)}
    comps = []
    for s in (1, -1):
        d = signs[s][0]
        # A scaled public box, not the full asymptotic norm-ball lower bound.
        base = {hilbert(z, d, n) for z in product(range(7), repeat=2) if gcd(norm(z, d), n) == 1}
        orders = []
        for r in (p, q):
            local = {(u, v) for u, v in product(range(r), repeat=2) if (u*u - d*v*v) % r == 1}
            assert len(local) == r - leg(d, r)
            orders.append(lcm(*(order((u % r, v % r), d, r) for u, v in base)))
        for z in base:
            assert power(z, a, d, n) == power(z, s * gap, d, n)
        comps.append((d, base, orders[-1]))
    r1, r2 = (c[2] for c in comps)
    assert gcd(r1, r2) <= 2 and lcm(r1, r2) >= r1 * r2 // 2
    # Only one orientation is inverted in the public product target.
    for i, (d, base, _) in enumerate(comps):
        assert all(power(z, a if not i else -a, d, n) == power(z, gap, d, n) for z in base)
    assert lcm(r1, r2) > 2 * gap
    # A same-orientation pair need not give the right log after that inversion.
    d = signs[1][1]
    assert any(power(hilbert(z, d, n), -a, d, n) != power(hilbert(z, d, n), gap, d, n)
               for z in product(range(n), (1,)) if gcd(norm(z, d), n) == 1)
    return r1, r2


def tagged(p, q):
    n = p*q
    for sign in (-1, 1):
        d = next(d for d in range(-1, -2*n, -1) if jac(-d, n) == sign)
        tags = {}
        for z in product(range(n), repeat=2):
            h = norm(z, d)
            if gcd(h, n) == 1:
                g = hilbert(z, d, n)
                j = jac(h, n)
                if g in tags:
                    assert tags[g] == j
                tags[g] = j
        assert len(tags) == (p-leg(d, p)) * (q-leg(d, q))
        fibers = defaultdict(list)
        for z, j in tags.items():
            fibers[mul(z, z, d, n), j].append(z)
        if sign == 1:
            assert tags[(n-1, 0)] == 1  # global minus survives, so do not drop the hypothesis
            continue
        ratios = set()
        for pair in fibers.values():
            z, w = pair  # exactly two representatives, for every fiber
            ratio = mul(z, (w[0], -w[1]), d, n)
            assert ratio[1] == 0 and gcd(ratio[0]-1, n) in (p, q)
            ratios.add(ratio)
        assert len(ratios) == 1


def class_bridge():
    d = -5
    assert all(x*x+5*y*y != 2 for x,y in product(range(-2,3), repeat=2))
    z1, z2, alpha = (1, 1), (3, 1), (-1, 2)
    assert [norm(z,d) for z in (z1,z2,alpha)] == [6,14,21]
    for r in (11, 19):
        assert mul(z1,z2,d,r) == tuple(2*v % r for v in alpha)
        assert mul(hilbert(z1,d,r),hilbert(z2,d,r),d,r) == hilbert(alpha,d,r)
    print('nonprincipal norm-2 bridge in Q(sqrt(-5)): PASS')


if __name__ == '__main__':
    print('CPython', version.split()[0])
    for p,q in ((3,5),(5,7),(7,11),(5,13),(3,47),(11,17)):
        a,b = orientation(p,q)
        tagged(p,q)
        print(f'{p}*{q}: gap, all tagged fibers, same-sign controls PASS; local tuple orders {a}, {b}')
    class_bridge()
