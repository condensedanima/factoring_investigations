"""Run: python3 checks/pure_cubic_binomial_cycles.py (SymPy).
Expected: exact cube classes on quadratic residual and cubic line sections at
N=55 and N=667, including nontrivial and aligned scalar valuations.
"""
import platform
from math import gcd

import sympy as S

x, a = S.symbols('x a')


def field_equal(left, right, n):
    num, den = S.fraction(S.cancel(left-right))
    return S.rem(num, a**3-n, a) == 0 and S.rem(den, a**3-n, a) != 0


def fiber_norm(eq, v):
    poly = S.Poly(eq, x).monic().as_expr()
    # The product of v over the intersection, with scheme multiplicity.
    return S.resultant(poly, v, x)


def main():
    print(f'Python {platform.python_version()}, SymPy {S.__version__}')
    for p,q in ((11,5), (29,23)):
        n=p*q
        assert p%9==2 and q%9==5
        c=S.Rational(3,n)
        # X-Z=kY passes through O. Remove it and work with Y=1.
        for k in (1,-2,p,n):
            z=x-k
            eq=x**3-z**3-n
            b=fiber_norm(eq,x-a)
            s=fiber_norm(eq,x-z)
            assert s==k**2
            assert field_equal(b, s*c**2*(a**2*(k-a)/(3*k))**3, n)
            assert gcd(int(s),n) == gcd(k*k,n)
        # Lines missing O; the determinant norm works for reducible sections too.
        for A,B,C in ((2,3,1),(0,1,1),(-1,3,2),(1,0,2)):
            z=(A*x+B)/C
            eq=x**3-z**3-n
            b,s=(fiber_norm(eq,v) for v in (x-a,x-z))
            assert s==S.Rational((C-A)**3*n,C**3-A**3)
            assert field_equal(b, s*c**3*((A*a+B)/((C-A)*a*c))**3, n)
        print(f'N={n}: quadratic and cubic formulas passed; at k={p}, scalar gcd={gcd(p*p,n)}')


if __name__=='__main__':
    main()
