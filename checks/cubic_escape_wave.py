#!/usr/bin/env python3
"""Exact small controls for log/cubic-escape-wave.md; run with python3, no network."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import gcd
from platform import python_version

import sympy as sp


def field_norm(a, xyz):
    m = sp.Matrix([[0, 0, 1], [1, 0, a + 3], [0, 1, a]])
    x, y, z = xyz
    u = x * sp.eye(3) + y * m + z * m**2
    return u.det().expand(), (u**2).trace().expand()


def smooth_example():
    # Shanks parameters (1,65) at N=35; integral H agrees with the smooth
    # four-cube + four-cube + one-cube model at auxiliary characteristic 11.
    n, t = 35, 11
    x, y, z = (sp.symbols(f'{b}:3') for b in 'xyz')
    u, ux = field_norm(1, x)
    v, vy = field_norm(65, y)
    vz = v.xreplace(dict(zip(y, z)))
    f0 = u - n * v - n**2 * vz
    target = (u + pow(2, -1, t) * z[0] * ux + pow(6, -1, t) * z[0]**3
              - n * (v + pow(2, -1, t) * z[1] * vy + pow(6, -1, t) * z[1]**3)
              + z[2]**3)
    h = sp.Poly((target - f0) * pow(n**3, -1, t), *x, *y, *z, modulus=t).as_expr()
    f = f0 + n**3 * h
    assert sp.Poly(f - target, *x, *y, *z, modulus=t).is_zero
    assert h.subs(dict.fromkeys(z, 0)) == 0
    for e in (1, 2):
        seed = dict(zip(x + y + z, (n**e,) + (0,) * 8))
        assert f.subs(seed) == n**(3 * e)
    return sp.lambdify(x, u, 'math'), sp.lambdify(y, v, 'math')


def density_controls():
    p, r, n = 5, 7, 35
    u, v = smooth_example()
    assert [a for a in range(p) if (a**3 - a*a - 4*a - 1) % p == 0] == [1, 2, 3]
    assert sum(u(*x) % r == 0 for x in product(range(r), repeat=3)) == 1
    ys = list(product(range(p), repeat=3))
    assert sum(v(*y) % p == 0 for y in ys) == 1
    split = [[(x + a*y + a*a*z) % p for a in (1, 2, 3)] for x, y, z in ys]
    assert all((b[0]*b[1]*b[2] - u(*a)) % p == 0 for a, b in zip(ys, split))
    simple = sum(x.count(0) == 1 for x in split)
    unit_w = [w for w in range(p*p) if w % p]
    counts = Counter(u(*x) % (p*p) for x in product(range(p*p), repeat=3))
    for e in (1, 2):
        # After all nine old coordinates are scaled by p^e, enumerate the
        # X,W congruence mod p² for *every* Y mod p; Z,H are invisible.
        for y in ys:
            lifts = sum(counts[(n*v(*y) + r**(3*e)*w**3) % (p*p)] for w in unit_w)
            assert lifts == p**3 * (p - 1)**3
        bad = Fraction((p - 1)**3, p**(6*e + 3))
        regular_good = Fraction(simple, p**2)
        assert regular_good == 3 * Fraction(p - 1, p)**2
        good_lower = regular_good / (regular_good + bad)
        assert 1 - good_lower < Fraction(1, 3*p**(6*e))
        print(f'N=35, e={e}: scaled X,W lifts per Y mod 25={lifts}; '
              f'bad mass={bad}; simple mass={regular_good}; success >= {good_lower}')
    # Two padding coordinates allow a zero target at primitive W. The
    # W derivative still lifts each such residue with the full multiplicity.
    pairs = [(a, b) for a, b in product(range(p*p), repeat=2) if a % p or b % p]
    targets = Counter((r**3 * (a**3 + b**3)) % (p*p) for a, b in pairs)
    zero = sum((a**3 + b**3) % p == 0 for a, b in product(range(p), repeat=2) if a or b)
    base = (p*p - 1 - zero) * (p-1)**2 + zero * (3*p*p - 3*p + 1)
    for y in ys:
        lifts = sum(mult * counts[(n*v(*y) + val) % (p*p)] for val, mult in targets.items())
        assert lifts == base * p**4
    print(f'N=35, k=2, e=1: nonzero W at zero target={zero}; '
          f'scaled X,W lifts per Y mod 25={lifts}')


def vp(x, p):
    assert x
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


def minor_contents(m, symbols):
    out = []
    for k in (1, 2, 3):
        ix = list(combinations(range(3), k))
        coeffs = (int(c) for i in ix for j in ix
                  for c in sp.Poly(m.extract(i, j).det(), *symbols).coeffs())
        out.append(reduce(gcd, coeffs, 0))
    return out


def hensel(f, df, p, t, h):
    for j in range(1, h):
        assert f(t) % (p**j) == 0
        t += p**j * ((-f(t)//(p**j) * pow(df(t), -1, p)) % p)
    assert f(t) % (p**h) == 0
    return t


def component_controls():
    # Normalized cubic t^3+t S+65 C, S=sum u_i², C=sum u_i³. S,C are
    # algebraically independent at 5,13 (two-variable Jacobian 6uv(v-u)).
    s, c = sp.symbols('S C')
    n = 65
    t = sp.Matrix([[0, 0, -n*c], [1, 0, -s], [0, 1, 0]])
    q = t**2 + s*sp.eye(3)
    tests = (
        ('t', t, lambda z: z, (0, 0, 1)),
        ('Q', q, lambda z: z*z + 1, (0, 1, 1)),
        ('tQ', t*q, lambda z: z*(z*z + 1), (1, 1, 1)),
        ('65²Q', n**2*q, lambda z: n**2*(z*z + 1), (2, 3, 3)),
        ('Q²', q**2, lambda z: (z*z + 1)**2, (0, 2, 2)),
    )
    for name, mat, ev, expected in tests:
        cont = minor_contents(mat, (s, c))
        for p in (5, 13):
            vals = [0] + [vp(v, p) for v in cont]
            smith = tuple(b-a for a, b in zip(vals, vals[1:]))
            assert smith == expected
            f = lambda z: z**3 + z + n
            df = lambda z: 3*z*z + 1
            roots = [z for z in range(p) if f(z) % p == 0]
            assert len(roots) == 3
            local = [vp(ev(hensel(f, df, p, z, 6)), p) for z in roots]
            assert tuple(sorted(local)) == smith
            assert all(h == smith[1] for z, h in zip(roots, local) if z)
        print(f'N=65, {name}: Smith exponents={expected}, nonlinear component={expected[1]}')
    inconsistent = minor_contents(q + 5*t, (s, c))
    assert vp(inconsistent[1], 5) > vp(inconsistent[1], 13)
    value = inconsistent[1]
    while value % n == 0:
        value //= n
    assert gcd(n, value) == 5
    print('N=65, Q+5t: common-minor test returns 5')


if __name__ == '__main__':
    print(f'Python {python_version()} SymPy {sp.__version__}')
    density_controls()
    component_controls()
