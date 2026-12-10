#!/usr/bin/env python3
"""Exact fixtures for the two diagonal ideals in K_13 K_0. No point search."""
import platform
from itertools import product
from math import gcd

import sympy as sp

T = sp.symbols('T')
SHEETS = tuple(product(range(3), repeat=2))
I3 = sp.eye(3)
TENSOR = sp.kronecker_product


def f(a, x):
    return x**3 - a*x**2 - (a+3)*x - 1


def companion(a):
    return sp.Matrix([[0, 0, 1], [1, 0, a+3], [0, 1, a]])


def automorphism(a):
    t = companion(a)
    s = t**2 - (a+1)*t - 2*I3  # multiplication by sigma(theta)
    one = I3[:, 0]
    return sp.Matrix.hstack(one, s*one, s**2*one)


def mod(v, n):
    return v.applyfunc(lambda t: int(t) % n)


def roots(a, p):
    r = min(t for t in range(p) if f(a, t) % p == 0)
    ans = [r]
    for _ in range(2):
        ans.append(-pow(1+ans[-1], -1, p) % p)
    assert len(set(ans)) == 3 and all(f(a, t) % p == 0 for t in ans)
    return ans


def fixture(p, generators):
    # In the tensor power basis x^i y^j, V evaluates on the nine labelled sheets.
    k, l = roots(13, p), roots(0, p)
    V = sp.Matrix([[(x**i * y**j) % p for i, j in SHEETS] for x, y in product(k, l)])
    det = int(V.det()) % p
    assert det
    vi = V.inv_mod(p)
    ep = []
    for label, sign in [('+', 1), ('-', -1)]:
        support = sp.Matrix([int((i+sign*j) % 3 == 0) for i, j in SHEETS])
        e = mod(vi * support, p)
        ep.append(e)
        # Define I by valuations given by support at each p|N and zero elsewhere,
        # equivalently I = (N,1-e) locally after lifting e.  Unramified sheets
        # have degree 1 here.  Sum valuations of ACTUAL conjugate ideals for
        # each subgroup norm, pulled back to E.  Three disjoint supports covering
        # all sheets give exactly p O_E, not just equality of absolute indices.
        for name in ('K', 'L', 'M'+label):
            g = generators[name]
            v = sum((mod(V*(g**n)*e, p) for n in range(3)), sp.zeros(9, 1))
            assert list(v) == [1]*9, (p, label, name, list(v))
    print(f'p={p}: K,L roots {k}, {l}; det(V) mod p={det}; all six ideal norm profiles=(1,)*9')
    return ep


def split_example():
    p, q = 19, 37
    n = p*q
    sk, sl = automorphism(13), automorphism(0)
    actions = {'K': TENSOR(I3, sl), 'L': TENSOR(sk, I3),
               'M+': TENSOR(sk, sl), 'M-': TENSOR(sk, sl**2)}
    ep, eq = fixture(p, actions), fixture(q, actions)
    # CRT the IDEAL idempotent coefficients, not a desired root or an atom.
    e, h = [mod(u + p*mod((v-u)*pow(p, -1, q), q), n) for u, v in zip(ep, eq)]
    X, Y = TENSOR(companion(13), I3), TENSOR(I3, companion(0))
    def mul(u, v):
        return mod(sum((u[3*i+j]*(X**i)*(Y**j)*v for i, j in SHEETS), sp.zeros(9, 1)), n)
    b = mul(e, h)
    assert mul(e, e) == e and mul(h, h) == h and mul(b, b) == b
    xb = mod(X*b, n)
    pivot = next(i for i in range(9) if gcd(int(b[i]), n) == 1)
    lam = int(xb[pivot])*pow(int(b[pivot]), -1, n) % n
    assert xb == mod(lam*b, n) and lam == 118 and f(13, lam) % n == 0
    print(f'N={n}: Norm to K,L of each ideal, to M+ of I+, to M- of I-: (703); absolute norm in each cubic={n**3}')
    print(f'joint idempotent in tensor power basis={list(b)}; (theta-lambda)b=0 for lambda={lam}')
    def norm(a, coords):
        t = companion(a)
        x, y, z = coords
        return int((x*I3+y*t+z*t**2).det())
    x, y = (-6, 1, 3), (6, 6, -5)
    m, v = norm(13, x), norm(0, y)
    assert gcd(*(x+y)) == 1 and (m, v) == (13357, 19) and m == n*v
    print(f'primitive X={x}, Y={y}: Norm_K X={m}={n}*{v}, Norm_L Y={v}')


def frobenius(a, p):
    # T^p on the cubic residue algebra compared with the three rational deck maps.
    poly = lambda z: sp.Poly(z, T, modulus=p)
    fp = poly(T**p).rem(poly(f(a, T)))
    return [poly(T), poly(T**2-(a+1)*T-2), poly(-T**2+a*T+a+2)].index(fp)


def controls():
    d1, d2 = 217, 9
    assert [sp.discriminant(f(a, T), T) for a in (13, 0)] == [d1**2, d2**2]
    assert gcd(d1, d2) == 1
    exponents = {p: (frobenius(13, p), frobenius(0, p)) for p in (5, 13, 19)}
    assert exponents == {5: (2, 1), 13: (1, 1), 19: (0, 0)}
    print('Frobenius exponents:', exponents)
    for n, primes, expected in [(65, (5, 13), ([13], [5])), (247, (13, 19), ([13], []))]:
        assert gcd(n, 6*d1*d2) == 1
        # At an unramified p|N, a nonidentity Frobenius in H gives relative
        # residue degree 3 over E^H, incompatible with v_p(N)=1. Otherwise
        # E/E^H splits there. Away from N, disjoint ramification makes E/E^H
        # unramified and N is a unit; cyclic Hasse norm handles existence.
        blocked = tuple([p for p in primes if exponents[p] != (0, 0)
                         and (exponents[p][1]-s*exponents[p][0]) % 3 == 0] for s in (1, -1))
        both_inert = [p for p in primes if all(exponents[p])]
        assert blocked == expected and both_inert == ([5, 13] if n == 65 else [13])
        print(f'N={n}: relative norm blocked at H+,H-={blocked}; multinorm valuation obstruction at {both_inert}')


if __name__ == '__main__':
    print(f'{platform.python_implementation()} {platform.python_version()}, SymPy {sp.__version__}')
    split_example()
    controls()
