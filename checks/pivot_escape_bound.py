#!/usr/bin/env python3
"""Exact public work-coefficient checks for the two-tier example (Python 3.9+).

Run: python3 checks/pivot_escape_bound.py
Expected: 12 ordinary auxiliary stages; positive low mean margin; endpoint below GNFS.
This checks inequalities, not smoothness, ranks, or a factoring implementation.
"""
from fractions import Fraction as F


A = F('.92')                 # main and ordinary auxiliary algebraic base
U = F('.934')                # ordinary auxiliary rational cofactor bound
R = F(1000)                  # main rational cofactor bound
eta = F('.075')              # log number of fields per shared environment
B = A - eta                  # forked algebraic base
c = F('1.001')               # per-pivot time allowance
C = F('1.922')               # total time budget
x = F('.71')                 # only used in auxiliary sampling-prime guard
lo, hi = F('1.43'), F('1.44')
eps = mu = F('0.00001')
G = 10**7


def up(t):
    return F(-((-t.numerator * G) // t.denominator), G)


def main():
    assert A + c < C and 2*A + eta < C and C**3 < F(64, 9)
    assert min(lo, hi) > 2*x

    # For each fixed p, u=log p/H lies in [A,U]; e=(u+c)/2.
    # The loss is largest at U, while the scalar margin is smallest at A.
    r = 1/(3*lo*A)
    bmax = (1/lo + lo*(U+c)/2)/(3*B)
    bmin = (1/lo + lo*(A+c)/2)/(3*B)
    margin = c + eta - r - bmax
    assert margin > F('.001') and c-r-bmin < -F('.06')
    assert B < (A+c)/2 and U < c
    assert c-r+eta+eps < F('.823') and lo**2*(A+c)/2 > F(6, 5)
    assert lo/3+eta < C

    # Pinned A.4, with rational cofactor U, algebraic clamp A, initial p<=R.
    sr = 1/(3*hi*U)
    daux = 3*(c-sr-eps)
    T = up((1/hi + hi*(R+c+mu)/2)/(daux-hi/2))
    e = up((R+T+c+mu)/2)
    source_T, source_e = T, e
    loss = sr + (1/hi+hi*e)/(3*T)
    assert loss < c and 2*e - R - T - loss > mu
    assert e > T and A > sr and hi**2*(A+c)/2 > F(6, 5)
    stages = 0
    max_loss = loss
    while T != A:
        e = up((T+c+mu)/2)
        child = max(A, up((1/hi+hi*e)/daux))
        assert T > child and e > child and e > sr
        loss = sr + (1/hi + hi*e)/(3*child)
        assert 2*e - T - loss > mu and loss < c
        max_loss = max(max_loss, loss)
        T = child
        stages += 1
    assert stages == 12

    # C_tier^3 = (142+13*sqrt(13))/27. Square sides of rational sign tests.
    L, H = F('1.91249980413'), F('1.91249980414')
    assert 0 < 27*L**3-142 < 27*H**3-142
    assert (27*L**3-142)**2 < 13**3 < (27*H**3-142)**2
    print(f'low: r={float(r):.10f}, b_max={float(bmax):.10f}, mean margin={float(margin):.10f}')
    print(f'high: source T={float(source_T):.7f}, e={float(source_e):.7f}; '
          f'{stages} internal stages, max loss={float(max_loss):.10f}')
    print(f'all checked; {float(L):.11f} < two-tier terminal infimum < {float(H):.11f}; C^3 < 64/9')


if __name__ == '__main__':
    main()
