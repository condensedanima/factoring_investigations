#!/usr/bin/env python3
"""Finite examples for log/2026-12-06-compact-arch-order.md.
Python 3.14.8, SymPy 1.14.0. No random choices or floating point.
"""
from fractions import Fraction
from math import gcd, prod

import sympy as sp


X = sp.Symbol('X')


def floor_window():
    Q = 64
    scale = 16 * Q**2
    width = Fraction(1, 2 * Q)
    for b in range(1, Q + 1):
        for a in range(-b, b + 1):
            x = Fraction(a, b)
            approx = Fraction((x * scale).__floor__(), scale)
            moment = 0
            first = None
            for k in range(1, Q + 1):
                hit = (k * approx + width).__floor__() - (k * approx - width).__floor__()
                assert hit == int(k % x.denominator == 0)
                moment += k * hit
                if first is None and (k & (k - 1)) == 0 and moment:
                    first = moment
            assert first == b // gcd(a, b)
    print('first nonzero dyadic moment: all a/b, 1 <= b <= 64, -b <= a <= b')


def near_split():
    d, p, T = 10, 13, 30
    f = sp.Poly(prod(X - j * T for j in range(d)) + p, X)
    assert f.is_irreducible
    assert all(f.eval(j*T) == p and f.diff().eval(j*T) % p for j in range(d))
    assert all(f.eval(j*T - 1) * f.eval(j*T + 1) < 0 for j in range(d))
    print('degree-10 near-split example: ten distinct linear primes above 13')


def base_fields():
    # Cogentic Lemma 8.1, deliberately scaled parameters, not the asymptotic schedule.
    d, A, P, ell = 10, 400, 210, 17
    m = 6 * P * ell
    N = m**d - 1
    c = 105 * 3**80
    assert (m - 1)**d < N < m**d and 4*d*A <= m and gcd(N, P*ell) == 1
    mask = next(j for j in range(2**d)
                if sp.Poly(X**d + sum(((j >> t) & 1)*X**t for t in range(d)),
                           X, modulus=2).is_irreducible)
    missing = next(s for s in range(ell) if all((pow(x, d, ell) - x - s) % ell
                                                   for x in range(ell)))
    for i in (1, 2):
        centers = [A * (2*j + i) // (4*d) for j in range(d)]
        target = sp.Poly(c * prod(X - a for a in centers), X)
        roots = [x for x in range(ell) if x != m % ell][:d]
        mod_ell = sp.Poly(c*(prod(X-r for r in roots) if i == 1
                             else X**d-X-missing), X)
        pre = []
        for j in range(d):
            u = next(k for k in range(P*ell) if k % 2 == (mask >> j) & 1
                     and k % (P//2) == int(j == 0) and (k - mod_ell.nth(j)) % ell == 0)
            pre.append(int(u + P*ell*((2*(target.nth(j)-u) + P*ell)//(2*P*ell))))
        R = ((c*m**d + sum(t*m**j for j,t in enumerate(pre))) * pow(P*ell, -1, N)) % N
        co = pre[:]
        for j in range(d):
            R, digit = divmod(R, m)
            co[j] -= P*ell*digit
        f = sp.Poly(c*X**d + sum(t*X**j for j,t in enumerate(co)), X)
        assert R == 0 and int(f.eval(m)) % N == 0
        assert sp.Poly(f, X, modulus=2).is_irreducible
        assert len([x for x in range(ell) if f.eval(x) % ell == 0]) == (d if i == 1 else 0)
        assert all(t % (P//2) == int(j == 0) for j, t in enumerate(co))
        assert all(f.eval(a-1) * f.eval(a+1) < 0 for a in centers)
        p, degrees = next((p, ds) for p in sp.primerange(2, 200) if c % p
                          for fac in [sp.Poly(f, X, modulus=p).factor_list()[1]]
                          if all(e == 1 for _, e in fac)
                          for ds in [sorted(g.degree() for g, _ in fac)] if len(set(ds)) > 1)
        print(f'field {i}: v3(c[d-1])={sp.factorint(abs(co[-1]), limit=3).get(3,0)}, '
              f'first mixed unramified prime={p}, degrees={degrees}')


if __name__ == '__main__':
    floor_window()
    near_split()
    base_fields()
