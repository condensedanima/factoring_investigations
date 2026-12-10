"""Exact small checks for paired-label-coupling.md; standard-library Python 3.

Run: python3 checks/paired_label_coupling_dec05.py
Checks all primitive reduced forms at D=15,30,35,70, then uses the fixed
prime window [8192,16384) at N=71*73. Expected: four parallel fibers for
each represented unit, a mixed triangle with three inequivalent nontrivial
square classes, and a same-class prime replacement with the planted root.
The small window is for exact witnesses, not for asymptotic probabilities.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod
from platform import python_version


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def reduced_forms(d):
    for a in range(1, isqrt(4*d // 3) + 1):
        for b in range(-a, a + 1):
            c, rem = divmod(b*b + 4*d, 4*a)
            if not rem and (0 <= b <= a <= c or 0 < -b < a < c) and gcd(a, b, c) == 1:
                yield a, b, c


def check_fibers():
    total = 0
    ramified_leader = False
    for n, k in product((15, 35), (1, 2)):
        for a, b, c in reduced_forms(k*n):
            total += 1
            ramified_leader |= gcd(a, n) > 1
            fibers = defaultdict(set)
            for x, y in product(range(n), repeat=2):
                fibers[(a*x*x + b*x*y + c*y*y) % n].add((x, y))
            kernel = fibers[0]
            assert len(kernel) == n
            for unit, points in fibers.items():
                if gcd(unit, n) != 1:
                    continue
                unseen = set(points)
                assert len(unseen) == 4*n
                for _ in range(4):
                    x0, y0 = min(unseen)
                    translate = {((x0+x) % n, (y0+y) % n) for x, y in kernel}
                    assert translate <= unseen
                    unseen -= translate
                assert not unseen
    assert ramified_leader
    return total


def gauss(m, h, d):
    u, v = (m, 0), (h, 1)

    def dot(s, t):
        return s[0]*t[0] + d*s[1]*t[1]

    while True:
        if dot(u, u) > dot(v, v):
            u, v = v, u
        s, a = dot(u, v), dot(u, u)
        if 2*abs(s) <= a:
            return u, v
        t = (2*s + a) // (2*a)
        v = v[0] - t*u[0], v[1] - t*u[1]


@cache
def edge(d, p, hp, q, hq):
    m = p*q
    h = hp + p*((hq-hp)*pow(p, -1, q) % q)
    (x, y), (u, v) = gauss(m, h, d)
    a, rem = divmod(x*x + d*y*y, m)
    assert not rem and (x-h*y) % m == 0
    return a, x, y, x*x + d*y*y < u*u + d*v*v


def prime_pools(n, s):
    # Enumerate only this tiny fixture's public masks, not input-prime characters.
    residues = {s*u*u % n for u in range(1, n) if gcd(u, n) == 1}
    pools = defaultdict(list)
    for p in range(8195, 16384, 8):
        if p % n not in residues or not prime(p):
            continue
        ks = [k for k in (1, 2) if pow(-k*n, (p-1)//2, p) == 1]
        assert len(ks) == 1
        k, = ks
        pools[k].append((p, pow(-k*n, (p+1)//4, p)))
    return pools


def mixed_triangle(n, pools):
    for k, group in sorted(pools.items()):
        d = k*n
        for (p, hp), (q, hq), (r, hr) in combinations(group, 3):
            vertices = ((p, hp, q, hq), (q, hq, r, hr), (r, hr, p, hp))
            options = [tuple(edge(d, u, hu, v, sign*hv) for sign in (1, -1))
                       for u, hu, v, hv in vertices]
            for choice in product(*options):
                a = tuple(row[0] for row in choice)
                if any(isqrt(t)**2 == t for t in a) or gcd(prod(a), n) > 1:
                    continue
                m = isqrt(prod(a))
                if m*m != prod(a):
                    continue
                # If three nonsquare classes multiply to 1, they are distinct.
                root = prod(row[1] for row in choice)*pow(p*q*r, -1, n) % n
                assert root*root % n == m*m % n
                factor = gcd(root-m, n)
                if 1 < factor < n:
                    return k, (p, q, r), a, tuple(row[1:3] for row in choice), m, root, factor
    raise AssertionError('no mixed triangle in the specified window')


def planted_replacement(n, pools):
    for k, group in sorted(pools.items()):
        d = k*n
        for p, hp in group:
            u, v = gauss(p, hp, d)
            for i, j in product(range(-20, 21), repeat=2):
                x, y = i*u[0]+j*v[0], i*u[1]+j*v[1]
                q, rem = divmod(x*x+d*y*y, p)
                if rem or not 8192 <= q < 16384 or q == p or q % 8 != 3 or not prime(q):
                    continue
                hq = -x*pow(y, -1, q) % q  # Choose I_q = (conjugate(alpha)/p) I_p.
                rho = x*pow(p, -1, n) % n
                assert rho*rho*p % n == q % n
                for r, hr in group:
                    if r in (p, q):
                        continue
                    a, z, w, unique = edge(d, p, hp, r, hr)
                    if not unique or isqrt(a)**2 == a or gcd(a, n) > 1:
                        continue
                    b, zp, wp, unique_new = edge(d, q, hq, r, hr)
                    zt, rem_z = divmod(x*z+d*y*w, p)
                    wt, rem_w = divmod(x*w-y*z, p)
                    assert not rem_z and not rem_w and unique_new and b == a
                    assert (zp, wp) in ((zt, wt), (-zt, -wt))
                    assert zp % n in (rho*z % n, -rho*z % n)
                    return k, (p, q, r), (x, y), a, (z, w), (zp, wp), rho
    raise AssertionError('no planted replacement in the specified window')


if __name__ == '__main__':
    n = 5183
    pools = prime_pools(n, 8387 % n)
    print('CPython', python_version(), 'primitive reduced forms checked:', check_fibers())
    print('mixed triangle: k, primes, labels, vectors, integer root, residue root, gcd =',
          mixed_triangle(n, pools))
    print('transport: k, original/replacement/anchor, alpha, label, vectors, rho =',
          planted_replacement(n, pools))
