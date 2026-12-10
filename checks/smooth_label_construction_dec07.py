"""Exact fixtures for log/2026-12-07-smooth-label-construction.md.

Run: python3 checks/smooth_label_construction_dec07.py
Inputs: N=77, k=43, planted prime 3, output prime 5; the counting
fixture uses N=1000003*1000033 and primes in (40,80]. No randomness,
third-party packages, or asymptotic claims. Python >=3.8.
Expected output after the interpreter version:
  norm row: 3 * 5; roots [13, 20, 57, 64]; gcd 7
  odd-cohort obstruction and even/odd planted counts: OK
  full-divisor signs at squarefree and repeated prime powers: OK
"""
from itertools import combinations, product
from math import factorial, gcd, isqrt
from platform import python_version


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def character(a, p):
    v = pow(a % p, (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def crt_add(x, m, y, p):
    return x + m * (((y - x) * pow(m, -1, p)) % p)


def shortest_form(d, m, b):
    # The rows of the basis are (u,v) for m*u + (b+sqrt(d))*v/2.
    c = (b * b - d) // (4 * m)
    assert b % 2 and b * b - 4 * m * c == d

    def norm(x):
        u, v = x
        return m * u * u + b * u * v + c * v * v

    def twice_dot(x, y):
        u, v = x
        s, t = y
        return 2 * m * u * s + b * (u * t + s * v) + 2 * c * v * t

    x, y = (1, 0), (0, 1)
    while True:
        if norm(y) < norm(x):
            x, y = y, x
        h = norm(x)
        dot = twice_dot(x, y)
        if abs(dot) <= h:
            return h, 2 * m * x[0] + b * x[1]
        k = (dot + h) // (2 * h)
        y = y[0] - k * x[0], y[1] - k * x[1]


def norm_row():
    n, k, planted, wanted = 77, 43, 3, 5
    d = -k * n
    roots_d = {p: next(x for x in range(p) if (x * x - d) % p == 0)
               for p in [planted] + list(range(83, 600))
               if prime(p) and character(d, p) == 1}
    for p, q in combinations((s for s in roots_d if s != planted), 2):
        masks = [v for v in range(n) if (v * v - p * q) % n == 0]
        if not masks:
            continue
        m, b = 1, 0
        for s in (planted, p, q):
            b = crt_add(b, m, roots_d[s], s)
            m *= s
        b += m if b % 2 == 0 else 0
        value, x = shortest_form(d, m, b)
        if value != wanted:
            continue
        out = sorted(x * pow(2 * v, -1, n) % n for v in masks)
        assert out == [w for w in range(n) if (w*w - planted*wanted) % n == 0]
        assert out == [13, 20, 57, 64] and gcd(out[1] - out[0], n) == 7
        print(f'norm row: {planted} * {wanted}; roots {out}; gcd 7')
        return
    raise AssertionError('no fixture row')


def ambiguous_translations():
    for parts, k in (((7, 11), 43), ((9, 125), 7), ((9, 25, 7), 13)):
        n = 1
        for x in parts:
            n *= x
        disc = -k*n
        assert disc % 4 == 1 and gcd(k, n) == 1
        roots = set()
        for flags in product((0, 1), repeat=len(parts)):
            d = 1
            for flag, x in zip(flags, parts):
                if flag:
                    d *= x
            assert gcd(d, disc//d) == 1
            m, a = d - disc//d, d + disc//d
            assert gcd(m, n) == 1 and a*a - m*m == 4*disc
            z = a * pow(m, -1, n) % n
            for flag, x in zip(flags, parts):
                assert (z + 1 if flag else z - 1) % x == 0
            assert gcd(z+1, n) == d and gcd(z-1, n) == n//d
            roots.add(z)
        assert roots == {z for z in range(n) if (z*z-1) % n == 0}
    print('full-divisor signs at squarefree and repeated prime powers: OK')


def genus_counts():
    for indices in product((3, 5), repeat=3):
        v = indices[0] * indices[1] * indices[2]
        assert character(v, 7) == -1 and character(v, 11) == 1
        assert character(3*v, 7) == character(3*v, 11) == 1

    p, q = 1000003, 1000033
    n = p*q
    assert prime(p) and prime(q)
    cohort = [v for v in range(41, 81) if prime(v)]
    witnessed = set()
    for k in [j for j in range(5, 102) if prime(j) and (j+n) % 4 == 0]:
        s = [v for v in cohort if character(-k*n, v) == 1]
        if len(s) < 4:
            continue
        sign = {v: (character(v, p) == -1) + 2*(character(v, q) == -1) for v in s}
        for r in (2, 3):
            d = r + (r % 2)
            hist = [0]*4
            for u in product(s, repeat=d//2):
                c = 0
                for v in u:
                    c ^= sign[v]
                hist[c] += 1
            good = 0
            labels = {}
            for u in product(s, repeat=d):
                c = 0
                for v in u:
                    c ^= sign[v]
                if c:
                    continue
                good += 1
                if len(set(u)) == d:
                    a = 1
                    for v in u[:r]:
                        a *= v
                    planted = u[-1] if r % 2 else 1
                    assert a <= isqrt(n)//2
                    assert character(a*planted, p) == character(a*planted, q) == 1
                    key = (planted, a)
                    labels[key] = labels.get(key, 0) + 1
            assert good == sum(h*h for h in hist) and 4*good >= len(s)**d
            assert all(v == factorial(r) for v in labels.values())
            if labels:
                witnessed.add(r)
    assert witnessed == {2, 3}
    print('odd-cohort obstruction and even/odd planted counts: OK')


if __name__ == '__main__':
    print('Python', python_version())
    norm_row()
    genus_counts()
    ambiguous_translations()
