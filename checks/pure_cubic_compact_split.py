"""Run: python3 checks/pure_cubic_compact_split.py [N [last_cell]]

No inputs except a radicand and a cell cutoff for the unit search. Uses fixed
rank LLL, integer roots, rational polynomial elimination and rational roots;
no integer factoring, class group or number-field unit routine. Default
controls include input-only splits, a negative binary exponent, and a product
whose individual factors are not units. Prints software versions and factors.
"""
import platform
import sys
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm

import fpylll
import sympy as S
from fpylll import IntegerMatrix, LLL


ONE = (1, 0, 0)


def mul(x, y, n):
    a, b, c = x
    d, e, f = y
    return (a*d+n*(b*f+c*e), a*e+b*d+n*c*f, a*f+b*e+c*d)


def cube(x, n):
    return mul(mul(x, x, n), x, n)


def norm(x, n):
    a, b, c = x
    return a**3+n*b**3+n**2*c**3-3*n*a*b*c


def rational_root(x):
    x = S.Rational(x)
    a, ok = S.integer_nthroot(abs(x.p), 3)
    b, yes = S.integer_nthroot(x.q, 3)
    return S.Rational((-a if x < 0 else a), b) if ok and yes else None


def valuation_split(r, n):
    r = S.Rational(r)
    for v in (abs(int(r.p)), int(r.q)):
        while v % n == 0:
            v //= n
        g = gcd(v, n)
        if 1 < g < n:
            return g
    return None


@lru_cache(maxsize=64)
def cube_fiber(b, n):
    """Return the pairs (v,r) on the three disjoint rational charts: b=r*v³."""
    pivot = next(i for i, c in enumerate(b) if c)
    out = []
    for first in range(3):
        unknown = S.symbols(f'x:{2-first}')
        v = (0,)*first + (1,) + unknown
        w = cube(v, n)
        pol = [b[pivot]*w[j]-b[j]*w[pivot] for j in range(3) if j != pivot]
        if not unknown:
            points = [()] if not any(pol) else []
        elif len(unknown) == 1:
            g = S.gcd(S.Poly(pol[0], *unknown, domain=S.QQ), S.Poly(pol[1], *unknown, domain=S.QQ))
            points = [(x,) for x in g.ground_roots()]
        else:
            x, y = unknown
            basis = S.groebner(pol, x, y, domain=S.QQ, order='lex').polys
            univar = next(h.as_expr() for h in reversed(basis) if h.degree(x) <= 0)
            points = []
            for yy in S.Poly(univar, y, domain=S.QQ).ground_roots():
                hx = S.gcd_list([h.as_expr().subs(y, yy) for h in basis])
                for xx in S.Poly(hx, x, domain=S.QQ).ground_roots():
                    points.append((xx, yy))
        for point in points:
            v0 = (0,)*first + (1,) + point
            w0 = cube(v0, n)
            r = S.Rational(b[pivot], w0[pivot])
            assert b == tuple(r*s for s in w0)
            out.append((v0, r))
    return tuple(out)


def split_compact(n, factors):
    """Promised: product is a nontorsion real cubic unit, N in theorem family."""
    bases = [a for a, _ in factors]
    exps = [e for _, e in factors]
    B = ONE
    peeled = 0
    while True:
        b = B
        for i, a in enumerate(bases):
            exps[i], rem = divmod(exps[i], 3)
            for _ in range(rem):
                b = mul(b, a, n)
        root = None
        for v, r in cube_fiber(b, n):
            g = valuation_split(r, n)
            if g is not None:
                return g, peeled
            scalar = rational_root(r)
            if scalar is not None:
                root = tuple(scalar*c for c in v)
        if root is None:
            raise ValueError('cofactor or supplied unit is outside the proved promise')
        if not any(exps) and root in (ONE, (-1, 0, 0)):
            raise ValueError('torsion input')
        B = root
        peeled += 1


def find_unit(n, last_cell):
    """Search real log in [0,(last_cell+1)*log(4)] in the known power order."""
    for k in range(last_cell+1):
        scale = 1 << (12*k+6*n.bit_length()+30)
        a = S.Rational(S.integer_nthroot(n*scale**3, 3)[0], scale)
        rt = S.Rational(isqrt(3*scale**2), scale)
        t = 2**k
        approx = S.Matrix([[1, 1, 0], [a, -a/2, a*rt/2], [a*a, -a*a/2, -a*a*rt/2]])*S.diag(S.Rational(1, t*t), t, t)
        den = lcm(*(int(S.denom(z)) for z in approx))
        rows = IntegerMatrix.from_matrix([[int(v*den) for v in row] for row in approx.tolist()])
        trans = IntegerMatrix.identity(3)
        LLL.reduction(rows, trans, method='proved')
        U = S.Matrix(3, 3, lambda i, j: trans[i,j])
        for row in U.tolist():
            if (row[1] or row[2]) and abs(norm(row, n)) == 1:
                return tuple(row), k
        # Radius 6 covers every scaled unit in this cell including rounding.
        # Columns of the inverse bound the three integer combination weights.
        inv = S.Matrix(3, 3, lambda i, j: rows[i,j]).inv()*den
        radii = []
        for i in range(3):
            bound = S.Rational(36*inv[:,i].dot(inv[:,i]))
            radii.append(isqrt(int(bound.p // bound.q)))
        for coeff in product(*(range(-r, r+1) for r in radii)):
            v = tuple((S.Matrix([coeff])*U).tolist()[0])
            if (v[1] or v[2]) and abs(norm(v, n)) == 1:
                return v, k
    raise LookupError(f'no nontorsion unit in tested cells through {last_cell}')


def main():
    print(f'Python {platform.python_version()}, SymPy {S.__version__}, fpylll {fpylll.__version__}')
    cases = [int(sys.argv[1])] if len(sys.argv)>1 else [55, 253]
    limit = int(sys.argv[2]) if len(sys.argv)>2 else 128
    for n in cases:
        u, cell = find_unit(n, limit)
        g, _ = split_compact(n, [(u, 1)])
        assert n % g == 0 and 1 < g < n
        print(f'N={n}, first successful search cell {cell}, integer unit {u}: {g} * {n//g}')
        # The huge exponent is never expanded. Bases (N*u) and N are
        # individually nonunits; signed exponents cancel their divisors.
        e = -(3**7)*(2**2048+1)
        g2, peeled = split_compact(n, [(tuple(n*x for x in u), e), ((n, 0, 0), -e)])
        assert g2 in (g, n//g) and peeled >= 7
        print(f'  {abs(e).bit_length()}-bit negative exponent, {peeled} exact cube strips: factor {g2}')
    # A missing first coefficient uses a genuine second/third projective chart.
    for v in ((0, 1, 2), (0, 0, 1)):
        assert (v, 1) in cube_fiber(cube(v, 55), 55)
    assert valuation_split(S.Rational(1, 5*55**3), 55)==5
    assert valuation_split(S.Rational(11, 5), 55) in (5, 11)
    assert valuation_split(S.Rational(1, 55**3), 55) is None
    print('Projective charts, denominator-only and opposite valuations passed.')


if __name__ == '__main__':
    main()
