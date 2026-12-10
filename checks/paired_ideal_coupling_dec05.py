"""Exact, scaled finite experiments for paired ideal-class coupling (CPython 3.14.8).

Run: python3 checks/paired_ideal_coupling_dec05.py. Standard library only.
For N=77 compare entire shortest-vector output sets at all four orientations
and all four masks, then test a principal relation on distinct prime labels
at N=251*269. The prime interval is [8N,16N), not the asymptotic interval.
The relation search and sampler do not use the factors of either modulus.
Expected: the joint mask support has size 4; the prime-label relation yields 269.
"""
from itertools import combinations, product
from math import gcd, isqrt, prod
from random import Random


def prime_flags(limit):
    flags = bytearray(b'\1') * limit
    flags[:2] = b'\0\0'
    for p in range(2, isqrt(limit - 1) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((limit - 1 - p*p) // p + 1)
    return flags


def crt(a, m, b, n):
    return a + m * ((b-a) * pow(m, -1, n) % n)


def shortest(m, h, d):
    a, b = (m, 0), (h, 1)
    def dot(u, v):
        return u[0]*v[0] + d*u[1]*v[1]
    while True:
        if dot(a, a) > dot(b, b):
            a, b = b, a
        den, num = dot(a, a), dot(a, b)
        if 2*abs(num) <= den:
            return a
        q = (2*num + den) // (2*den)
        b = b[0] - q*a[0], b[1] - q*a[1]


def split_data(n):
    # Fix k=1 and preselect the first split prime in the tiny trial window.
    z = 8*n
    flags = prime_flags(2*z)
    roots = {p: pow(-n, (p+1)//4, p) for p in range(z+3, 2*z, 8)
             if flags[p] and pow(-n, (p-1)//2, p) == 1}
    return z, flags, roots


def public_pair(n, z, roots, candidates, target, rng):
    while True:
        p = rng.choice(candidates)
        v = rng.randrange(1, n)
        if gcd(v, n) != 1:
            continue  # do not use the unit sampler's easy gcd in these fixtures
        q = z + crt(target*v*v*pow(p, -1, n) % n, n, 3, 8)
        if q in roots and p != q:
            return p, q, v


def replace(n, z, p, h, eligible, forbidden):
    # Preselect the linear scalar residue before searching the norm lattice.
    # Enumerating the small box makes this example deterministic.
    for r in range(2, n-1):
        if gcd(r, n) != 1:
            continue
        for y in range(1, isqrt(2*p*z//n) + 1):
            xmax = isqrt(2*p*z - n*y*y)
            x0 = crt(p*r % n, n, -h*y % p, p)
            for sign_x in (x0, x0 - n*p):  # n*p > 2*xmax in this fixture
                x = sign_x
                if abs(x) > xmax:
                    continue
                pp, rem = divmod(x*x+n*y*y, p)
                if not rem and pp in eligible and pp not in forbidden:
                    hh = x*pow(y, -1, pp) % pp
                    assert hh*hh % pp == -n % pp and x % n == p*r % n
                    return pp, hh, r
    raise ValueError('fixture has no replacement')


def minima(n, p, h, q, g, v):
    m, slope = p*q, crt(h % p, p, g % q, q)
    x, y = shortest(m, slope, n)
    bound = x*x + n*y*y
    assert bound % m == 0
    out = set()
    for y in range(0, isqrt(bound//n)+1):
        x0 = slope*y % m
        for x in (x0, x0-m):
            if x*x+n*y*y == bound:
                out.update((bound//m, sign*x*pow(v, -1, n) % n) for sign in (-1, 1))
    return out


def coupling_fixture():
    n, t = 77, 4
    z, _, roots = split_data(n)
    p, q, _ = public_pair(n, z, roots, tuple(roots), t, Random(68))
    u, hu, r = replace(n, z, p, roots[p], roots, {p, q})
    v, hv, s = replace(n, z, q, roots[q], roots, {p, q, u})
    masks = [a for a in range(n) if t*a*a % n == p*q % n]
    joint = set()
    for a in masks:
        b = a*r*s % n
        assert t*b*b % n == u*v % n
        joint.add((a, b))
        for e, f in product((-1, 1), repeat=2):
            assert minima(n, p, e*roots[p], q, f*roots[q], a) == minima(n, u, e*hu, v, f*hv, b)
    assert len(joint) == len({b for _, b in joint}) == 4
    assert minima(n, p, -roots[p], u, hu, p*r % n) == {(1, 1), (1, n-1)}
    print(f'N={n}: {p,q} -> {u,v}; all 16 mask/orientation comparisons agree; 4 joint masks.')


def class_relation(labels, d):
    # Solve without inspecting the stored modular roots. Distinct prime norms
    # make both ideal multiplication and conjugation simple CRT operations.
    for size in range(2, len(labels)+1):
        for indices in combinations(range(len(labels)), size):
            for tail in product((1, -1), repeat=size-1):
                m, h = 1, 0
                for i, e in zip(indices, (1, *tail)):
                    a, g = labels[i]
                    h, m = crt(h, m, e*g % a, a), m*a
                x, y = shortest(m, h, d)
                if x*x+d*y*y == m:
                    return indices, x, y
    return None


def relation_fixture():
    n = 251*269
    z, flags, roots = split_data(n)
    candidates, rng = tuple(roots), Random(1205)
    for _ in range(12):
        rows = {}
        for _ in range(5000):
            p, q, v = public_pair(n, z, roots, candidates, 1, rng)
            x, y = shortest(p*q, crt(roots[p], p, roots[q], q), n)
            a, rem = divmod(x*x+n*y*y, p*q)
            assert not rem
            if a <= 2 or not flags[a] or gcd(a, n*y) != 1 or a in rows:
                continue
            w = x * pow(v, -1, n) % n
            assert w*w % n == a % n
            rows[a] = (x*pow(y, -1, a) % a, w)
            if len(rows) >= 6:
                break
        labels = [(a, g) for a, (g, _) in rows.items()]
        hit = class_relation(labels, n)
        if hit is None:
            continue
        indices, x, y = hit
        chosen = tuple(labels[i][0] for i in indices)
        w = prod(rows[a][1] for a in chosen) % n
        factor = gcd(w-x, n)
        if 1 < factor < n:
            print(f'N={n}: independent prime labels {chosen}, {abs(x)}^2 + {n}*{abs(y)}^2 = {prod(chosen)}; gcd={factor}.')
            return
    raise AssertionError('fixture did not give a mixed relation')


def both_fields_fixture(n, k):
    d = k*n
    for scale in (1, 2, 4):
        z = 8*n*scale
        flags = prime_flags(2*z)
        for p in range(z+3, 2*z, 8):
            if not flags[p] or pow(-d, (p-1)//2, p) != 1:
                continue
            h, j = (pow(v, (p+1)//4, p) for v in (-d, -2))
            # Mod p, m*(j_variable+j)*(u_variable+h) vanishes at exactly
            # the three orientations other than the old one. Work in 1,j,u,ju.
            def centered(v):
                return (v+p//2) % p - p//2
            for m in range(1, p):
                c, e = centered(m*j), centered(m)
                if d*(c*c+2*e*e) > 4*p*p:
                    continue
                a0, b0 = centered(m*j*h), centered(m*h)
                for da, db in product((0, -p, p), repeat=2):
                    a, b = a0+da, b0+db
                    x, y = a*a+2*b*b-d*(c*c+2*e*e), 2*a*c+4*b*e
                    s, t = a*a+2*b*b+d*(c*c+2*e*e), 2*a*e-2*b*c
                    if not t or 25*2*d*t*t > 9*s*s:
                        continue  # positive real embeddings, ratio in [1/4,4]
                    norm = x*x+d*y*y
                    assert norm == s*s-2*d*t*t
                    q, rem = divmod(norm, p**3)
                    if rem or not (z <= q < 2*z) or q == p or q % 8 != 3 or not flags[q]:
                        continue
                    hq, jq = (pow(v, (q+1)//4, q) for v in (-d, -2))
                    new = [(j1, h1) for j1, h1 in product((jq, -jq), (hq, -hq))
                           if (a+b*j1+c*h1+e*j1*h1) % q == 0]
                    assert len(new) == 1
                    j1, h1 = new[0]
                    assert all(v % p == 0 for v in (x, y, s, t))
                    x, y, s, t = (v//p for v in (x, y, s, t))
                    assert (x-y*h) % p == (s-t*j*h) % p == 0
                    assert (x+y*h1) % q == (s+t*j1*h1) % q == 0
                    assert x*x+d*y*y == s*s-2*d*t*t == p*q
                    mask = (a*a+2*b*b)*pow(p, -1, n) % n
                    assert x % n == s % n == mask and mask*mask % n == p*q % n
                    print(f'N={n}, k={k}: simultaneous prime replacement {p}->{q}; both principal generators have residue {mask}.')
                    return
    raise AssertionError('no simultaneous prime replacement in the fixture windows')


if __name__ == '__main__':
    coupling_fixture()
    relation_fixture()
    for k in (1, 2):
        both_fields_fixture(77, k)
    assert 8**2-65 == -1 and 8**2 % 65 == 64
    assert 55**2-21*12**2 == 1 and gcd(55-1, 21) == 3
    print('Real units: norm -1 at D=65 squares to global sign; norm +1 at D=21 splits by 3.')
