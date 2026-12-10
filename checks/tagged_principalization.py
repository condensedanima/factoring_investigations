"""Direct small-ideal controls for log/2026-12-08-tagged-principalization.md.

Run: python3 checks/tagged_principalization.py (CPython 3.14, SymPy 1.14).
Expected: index 2, generators of P*Pbar and P^2 from relations, a primitive
norm-minus-one unit, and exact recovery of the 400-bit winding ratios.
The expanded finite boxes are not used for the asymptotic running time.
"""
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
from math import gcd, isqrt, lcm
from platform import python_version
from random import Random

import sympy
from sympy import Matrix, primerange
from sympy.matrices.normalforms import hermite_normal_form

from correlated_winding import mul, power, valuations

D = 10
# P=(3,1+sqrt(10)) corresponds to evaluation at -1 mod 3.
BASE = [(r, next(t for t in range(1, r) if (t*t-D) % r == 0))
        for r in primerange(3, 48) if pow(D, (r-1)//2, r) == 1]


@cache
def root3(delta):
    """Chosen root of 10 mod 3^abs(delta); P for positive delta."""
    if not delta:
        return 0, 1
    r, mod = 2 if delta > 0 else 1, 3
    for _ in range(1, abs(delta)):
        r += (D-r*r)//mod * pow(2*r, -1, 3) % 3 * mod
        mod *= 3
    return r, mod


@cache
def pool(delta):
    # b in P^delta or Pbar^(-delta). Enumerate actual quotient ideals;
    # no class number, principality predicate or distinguished unit as input.
    r, mod = root3(delta)
    width = isqrt(2500*mod)
    candidates = []
    for y in range(-12, 13):
        for x in range(-width+(width-r*y) % mod, width+1, mod):
            norm = abs(x*x-D*y*y)
            quotient, rem = divmod(norm, mod)
            if rem or not (1 < quotient <= 600 and gcd(quotient, 30) == 1):
                continue
            row = valuations(x, y, D, BASE)
            if row is not None:
                # H=(b)P^(-delta) has norm prime to 3. The first two
                # valuations belong to the tag, not the finite factor base.
                assert sum(row[:2]) == abs(delta)
                candidates.append((row[2:], (x, y)))
    return candidates


def batch(rng, tagged):
    cols, elts, tags = [], [], []
    while len(cols) <= 2*(len(BASE)-1):
        j, k = (rng.randrange(6), rng.randrange(6)) if tagged else (0, 0)
        allowed = pool(j-k)
        if not allowed:
            continue
        col, (x, y) = rng.choice(allowed)
        scalar = 3**min(j, k)
        tags.append((j, k))
        cols.append(col)
        elts.append((scalar*x, scalar*y))
    kernel = Matrix(cols).T.nullspace()[0]
    den = lcm(*(int(q.q) for q in kernel))
    c = [int(q*den) for q in kernel]
    common = gcd(*c)
    c = [a//common for a in c]
    m = tuple(sum(z*t[i] for z, t in zip(c, tags)) for i in (0, 1))
    b = (1, 0)
    for g, e in zip(elts, c):
        if e:
            b = mul(b, power(g, e, D), D)
    return m, b


def exact_ideal(m, a):
    # Test equality of two actual ideals, including negative tag coordinates.
    j, k = m
    scalar = Fraction(3)**min(j, k)
    x, y = (Fraction(z)/scalar for z in a)
    assert x.denominator == y.denominator == 1
    r, mod = root3(j-k)
    assert abs(x*x-D*y*y) == mod and (x+r*y) % mod == 0


def tag_control():
    rng = Random(820317)
    rows, elts = [], []
    for _ in range(64):
        m, a = batch(rng, True)
        exact_ideal(m, a)
        rows.append(m)
        elts.append(a)
    A = Matrix(rows).T
    basis = hermite_normal_form(A)
    # Independent ground truth: (1+sqrt(10))=P^2, P*Pbar=(3), while
    # x^2-10y^2=+/-3 is impossible mod 5. The lattice is j+k even.
    assert {u*u % 5 for u in range(5)}.isdisjoint({3, -3 % 5})
    assert basis == Matrix([[2, 1], [0, 1]])
    from sympy.matrices.normalforms import smith_normal_decomp
    from sympy import ZZ
    diag, left, right = smith_normal_decomp(A, domain=ZZ)
    for m in ((2, 0), (1, 1)):
        q = left*Matrix(m)
        coeff = right * Matrix([q[i]/diag[i, i] if i < 2 else 0
                                for i in range(len(rows))])
        assert all(z.is_Integer for z in coeff) and A*coeff == Matrix(m)
        a = (1, 0)
        for seed, e in zip(elts, coeff):
            if e:
                a = mul(a, power(seed, int(e), D), D)
        exact_ideal(m, a)
    return len(rows), int(basis.det())


def bezout(z):
    g, c = 0, []
    for t in z:
        if t == 0:
            c.append(0)
            continue
        d = gcd(g, t)
        b = pow(t//d, -1, g//d) if g not in (0, d) else (d//t if g == 0 else 0)
        a = (d-t*b)//g if g else 0
        c = [a*v for v in c] + [b]
        g = d
    assert sum(v*t for v, t in zip(c, z)) == g
    return g, c


def recover(logs, bound):
    # Inputs are dyadic/rational approximations; no unknown winding is supplied.
    j = next(i for i, v in enumerate(logs) if abs(v) > Fraction(1, 4))
    ratio = [(v/logs[j]).limit_denominator(bound) for v in logs]
    den = lcm(*(r.denominator for r in ratio))
    normalized = [int(r*den) for r in ratio]
    g, c = bezout(normalized)
    assert g == 1
    return normalized, c


def regulator_control():
    rng = Random(914205)
    units = [batch(rng, False)[1] for _ in range(40)]
    with localcontext() as ctx:
        ctx.prec = 110
        root = Decimal(D).sqrt()
        logs = []
        for a in units:
            exact_ideal((0, 0), a)
            x, y = map(int, a)
            # Avoid cancellation in x+y*sqrt(D) when its absolute value <1.
            mag = (abs(x)+abs(y)*root).ln()
            logs.append(Fraction(-mag if x*y < 0 else mag))
        _, c = recover(logs, 2**40)
    a = (1, 0)
    for u, v in zip(units, c):
        if v:
            a = mul(a, power(u, v, D), D)
    x, y = map(abs, a)
    assert (x, y) == (3, 1) and x*x-D*y*y == -1
    return len(units), (int(x), int(y))


def precision_control():
    h = 2**400
    w = (0, -(h-7), 3*(h-7), h-9, (h-7)*(h-9))
    assert gcd(*w) == 1
    with localcontext() as ctx:
        ctx.prec = 1400
        R = (Decimal(3)+Decimal(D).sqrt()).ln()
        scale = 1 << 3500
        for factor in (1, 21):
            logs = [Fraction(int(factor*t*R*scale), scale) for t in w]
            normalized, c = recover(logs, 21*h*h)
            assert normalized == [-t for t in w]
            assert abs(sum(z*t*factor for z, t in zip(c, w))) == factor
    return 'zero, negative, 400-bit indices, 800-bit product, common gcd 21'


if __name__ == '__main__':
    print(f'Python {python_version()}, SymPy {sympy.__version__}')
    print('tagged relations, reconstructed subgroup index:', tag_control())
    print('unplanted unit batches, recovered primitive (x, y):', regulator_control())
    print('rational reconstruction controls:', precision_control())
