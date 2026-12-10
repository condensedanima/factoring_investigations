"""Fixed controls for the 2026-12-06 metaplectic-reciprocity note; run with Python and SymPy."""
from cmath import exp, tau
from collections import defaultdict
from math import gcd, isqrt

import sympy as sp


def centered(x, n):
    return (x + n // 2) % n - n // 2


def e(x, n):
    return exp(1j * tau * (x % n) / n)


def geometric(v, length, n):
    if v % n == 0:
        return 1
    return (1 - e(length * v, n)) / ((1 - e(v, n)) * length)


def integer_interval_roots(n, linear, constant, lo, hi):
    """List modular roots of one monic quadratic, using translated LLL intervals."""
    x = sp.symbols('x')
    width = max(1, isqrt(n) // 8)
    m = 2
    while (2*m)**2 * 2**(2*m-1) * width**(4*m-2) >= n**(2*m-2):
        m += 1
    out = set()
    for start in range(lo, hi+1, 2*width+1):
        center = start + width
        f = sp.Poly(x*x + centered(2*center+linear, n)*x
                    + centered(center*center+linear*center+constant, n), x)
        rows = []
        for j in range(m):
            poly = n**(m-1-j) * f**j
            for i in (0, 1):
                g = sp.Poly(x**i, x) * poly
                rows.append([int(g.nth(k)) * width**k for k in range(2*m)])
        v = sp.Matrix(rows).lll(delta=sp.Rational(3, 4)).row(0)
        g = sp.Poly.from_list([int(v[k]) // width**k for k in reversed(range(2*m))], x)
        for y in g.ground_roots():
            if y.is_Integer and abs(y) <= width:
                t = center + int(y)
                if lo <= t <= hi and (t*t+linear*t+constant) % n == 0:
                    out.add(t)
    return out


def short_spectrum_fixture():
    p, q, a, d, radius = 101, 113, 97, 79, 106
    n = p*q
    crt = lambda u, v: (u + p*((v-u)*pow(p, -1, q) % q)) % n
    roots = {crt(i, j) for i in (20, -20) for j in (60, -60)}
    s = crt(20, 60)
    assert len(roots) == 4 and all(r*r % n == a for r in roots)
    z = 2*d*s % n
    mixed = set()
    for sign in (-1, 1):
        mixed |= {v for v in integer_interval_roots(n, sign*z, 0, -radius, radius)
                  if 1 < gcd(v, n) < n}
    ref = {centered(d*(r-t), n) for r in roots for t in roots
           if r != t and (r+t) % n and abs(centered(d*(r-t), n)) <= radius}
    assert mixed == ref == {-101, 101}
    # A linear modulation shifts the short-root search far away from zero.
    center = (d*s) % n + 7
    near = integer_interval_roots(n, 0, -d*d*a, center-radius, center+radius)
    assert near == {v for r in roots for v in ((d*r) % n,) if abs(v-center) <= radius}
    assert (d*s) % n in near
    length, start = 997, 23
    direct = sum(e((start+j*d)*r-j*center, n) for j in range(length)
                 for r in roots)/(4*length)
    cutoff = sum(e(start*(v*pow(d, -1, n)), n)*geometric(v-center, length, n)
                 for v in near)/4
    assert abs(direct-cutoff) < n/(2*length*radius) + 1e-11
    print('N=11413 A=97 stride=79: short mixed modes = [-101, 101]; modulated cutoff passed')


def comb_fixture():
    n, a, c, w = 391, 13, 4, 3
    roots = [x for x in range(n) if x*x % n == a]
    assert roots == [144, 178, 213, 247]
    m = c*a
    cls = lambda s: int(s % 5 < 3)
    phase = lambda s: 1j**(s % 4)
    true, paired, residual = (defaultdict(complex) for _ in range(3))
    for k in range(n):
        cell = (k % m, k // (m*w))
        for label in (0, 1):
            key = (label, cell)
            rs = [s for s in roots if cls(s) == label]
            amplitudes = {s: phase(s)*e(k*s, n) for s in rs}
            true[key] += abs(sum(amplitudes.values()))**2/(4*n)
            for s in rs:
                orbit = [x for x in (s, (-s) % n) if cls(x) == label]
                paired[key] += abs(sum(amplitudes[x] for x in orbit))**2/(4*n*len(orbit))
                for t in rs:
                    if s == t or (s+t) % n == 0:
                        continue
                    v = centered(m*(s-t), n)
                    g = gcd(v, n)
                    assert g in (17, 23)
                    assert (v*v-4*c*c*a**3) % (n//g) == 0
                    residual[key] += amplitudes[s]*amplitudes[t].conjugate()/(4*n)
    assert abs(sum(true.values())-1) < 1e-12 and abs(sum(paired.values())-1) < 1e-12
    assert max(abs(prob-paired[cell]-residual[cell]) for cell, prob in true.items()) < 1e-12
    assert sum(abs(x) for x in residual.values()) > 1e-3
    print('N=391 A=13 stride=52 W=3: class-resolved comb residual = mixed terms only')


if __name__ == '__main__':
    short_spectrum_fixture()
    comb_fixture()
