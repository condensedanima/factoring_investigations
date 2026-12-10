#!/usr/bin/env python3
"""Exact finite controls for the residue-marked sextic pencil. Requires SymPy."""
from itertools import combinations, product
from math import gcd, lcm, prod

from sympy import Poly, diff, factorint, isprime, primerange, rem, resultant, symbols
from sympy.ntheory.modular import crt

X, T = symbols('X T')
# Each entry gives the last (linear,constant) coefficient pair, indexed by a-1.
# The first two quadratics are T^2, except the second is T^2+1 at (7,3).
AUX = {
    5: [(1, 2), (0, 2), (0, 1), (1, 1)],
    7: [(1, 1), (1, 5), (1, 3), (1, 4), (1, 0), (1, 0)],
    11: [(2, 10), (0, 3), (1, 3), (1, 2), (1, 8),
         (0, 5), (0, 1), (0, 4), (1, 3), (0, 9)],
}


def quadratics(l, a):
    return [(0, 0), (0, int((l, a) == (7, 3))), AUX[l][a-1]]


def pattern(expr, r):
    factors = Poly(expr, T, modulus=r).factor_list()[1]
    assert all(e == 1 for _, e in factors)
    return sorted(g.degree() for g, _ in factors)


def check_aux():
    for l in AUX:
        for a in range(1, l):
            f = prod(T*T+b*T+c for b, c in quadratics(l, a))-a
            degrees = pattern(f, l)
            assert {5: degrees == [6], 7: degrees == [1, 5],
                    11: degrees in ([1, 2, 3], [1, 1, 1, 1, 2])}[l]
    print('All 20 nonzero auxiliary residues certified.')


def interpolate3(roots, values, r):
    coeff = [0, 0, 0]
    for i, x in enumerate(roots):
        y, z = (roots[j] for j in range(3) if j != i)
        scale = values[i]*pow((x-y)*(x-z), -1, r)
        for k, c in enumerate((y*z, -y-z, 1)):
            coeff[k] = (coeff[k]+c*scale) % r
    return coeff


def order_sieve(M, F, orders, t):
    """Either split M or extract a Shanks root from a supplied torsion exponent."""
    F = Poly(F, T, modulus=M)
    x = Poly(T, T, modulus=M)
    one = Poly(1, T, modulus=M)
    m = prod(l**e for l, e in orders.items())

    def power(k):
        b, v = x, one
        while k:
            if k & 1:
                v = (v*b).rem(F, auto=False)
            b = (b*b).rem(F, auto=False)
            k //= 2
        return v

    assert power(m) == one
    parts = [F]
    for l, e in orders.items():
        for j in range(1, e+1):
            h = power(m//l**j)-one
            new = []
            for part in parts:
                u, v = part, h
                while not v.is_zero:
                    g = gcd(int(v.LC()), M)
                    if g > 1:
                        return 'factor', g
                    v = v.mul_ground(pow(int(v.LC()), -1, M))
                    u, v = v, u.rem(v, auto=False)
                new += [s for s in (u, part.exquo(u, auto=False)) if s.degree()]
            parts = new
    for length in (1, 2):
        for subset in combinations(parts, length):
            Q = prod(subset, start=one)
            if Q.degree() == 2:
                y = -int(Q.nth(1))*pow(2, -1, M) % M
                g = gcd(y**3-t*y*y-(t+3)*y-1, M)
                if g > 1:
                    return ('root', y) if g == M else ('factor', g)
    raise AssertionError('no selected pair')


def check_global():
    t, p, q, pad = 191, 389, 409, 8682533
    M = p*q
    a = M*pad
    D = t*t+3*t+9
    assert isprime(pad) and pad > M and a % (27*D) == 1
    f = X**3-t*X**2-(t+3)*X-1
    # Elliptic pencil mod M: center theta, square class f'(theta).
    moduli = [M, *AUX]
    coords = [[(0, -2, 0), (t+3, 2*t, -2)]]
    for l in AUX:
        roots = [1, -pow(2, -1, l) % l, l-2]
        assert all(int(f.subs(X, x)) % l == 0 for x in roots)
        rows = quadratics(l, a % l)
        coords.append([interpolate3(roots, vals, l) for vals in zip(*rows)])
    b, c = (sum(int(crt(moduli, [row[j][k] for row in coords])[0])*X**k
                for k in range(3)) for j in range(2))
    g = T*T+b*T+c
    F = resultant(f, g, X)-a
    for l in AUX:
        expected = prod(T*T+u*T+v for u, v in quadratics(l, a % l))-a
        assert Poly(F-expected, T, modulus=l).is_zero
    assert rem(resultant(F, g, T)-a*a, f, X) == 0
    # Actual section point: A=(z0,z1,z2), B=(z3,z0,z1) in the power basis.
    # In E solve (I-h*(theta,theta^2,0)) A = h*z3 by signed minors.
    # Use the quotient ring first to keep the determinant coefficients small.
    from sympy import Matrix
    mat = Matrix([[int(i == j) if j < 3 else 0 for j in range(4)] for i in range(3)])
    for j, y in enumerate((X, X**2, 0, 1)):
        v = Poly(rem(g*y, f, X), X)
        for i in range(3):
            mat[i, j] -= v.nth(i)
    z = [rem((-1)**j*mat[:, [k for k in range(4) if k != j]].det(), F, T) for j in range(4)]
    assert any(z) and all(rem(e, F, T) == 0 for e in mat*Matrix(z))
    # Known-prime checks of the fixed-root gcd, not an unfactored-N solver.
    doubled = diff(f, X)**2-4*f*(2*X-t)
    marked = []
    for r in (p, q):
        roots = [x for x in range(r) if (x**3-t*x*x-(t+3)*x-1) % r == 0]
        assert len(roots) == 3 and pattern(F, r) == [1, 1, 2, 2]
        FP = Poly(F, T, modulus=r)
        # Freshman's dream at the known prime r, as a product check of the selector.
        sel = FP.gcd(Poly(T**r-T, T, modulus=r)).monic()
        assert sel.degree() == 2
        e = (-int(sel.nth(1))*pow(2, -1, r)) % r
        assert e in roots
        for w in roots:
            Q = Poly((X-w)**2-diff(f, X).subs(X, w), X, modulus=r)
            assert Q.gcd(Poly(f, X, modulus=r)).degree() == 0
            assert Poly(doubled-4*w*f, X, modulus=r).rem(Q).is_zero
        marked.append(e)
    y = int(crt([p, q], marked)[0]); assert int(f.subs(X, y)) % M == 0
    print(f'Global M={M}, t={t}, a={a}: section point and transfer verified; '
          f'known-prime fixed-pair centers {marked} give y={y}.')
    # Supply the exponent using fixture factors. The sieve itself only takes M.
    kind, answer = order_sieve(M, F, factorint(lcm(p*p-1, q*q-1)), t)
    assert ((kind == 'factor' and answer in (p, q)) or
            (kind == 'root' and int(f.subs(X, answer)) % M == 0))
    print(f'Supplied multiplicative exponent: {kind} {answer}.')


def check_fibers():
    for r in (13, 17):
        squares = {i*i % r for i in range(1, r)}
        seen = 0
        for u, v in product(range(1, r), repeat=2):
            ds = (u, v, pow(u*v, -1, r))
            if sum(d in squares for d in ds) != 1:
                continue
            seen += 1
            roots = [{w for w in range(r) if (2*w+b)**2 % r == d}
                     for b, d in zip((1, 2, 3), ds)]
            assert sorted(map(len, roots)) == [0, 0, 2]
        assert 4*seen == 3*(r-1)**2
    # Check both the split-count formula and the two-isogeny exceptions.
    for r in primerange(5, 100):
        r = int(r); squares = {i*i % r for i in range(1, r)}
        counts = [0]*4
        for l in range(2, r):
            roots = [0, 1, l]; derivs = [prod(x-y for y in roots if y != x) for x in roots]
            counts[sum(d % r in squares for d in derivs)] += 1
            I = 1-l+l*l; j = 256*I**3*pow((l*(1-l))**2, -1, r) % r
            neighbors = []
            for x, d in zip(roots, derivs):
                A = 3*x-1-l; A1, B1 = -2*A, A*A-4*d
                neighbors.append(256*(A1*A1-3*B1)**3*pow(B1**2*(A1*A1-4*B1), -1, r) % r)
            assert (j in neighbors) == (j in {v % r for v in (1728, 8000, -3375)})
        if r % 4 == 1:
            assert counts[3] == (r-5)//4 and counts[1]+counts[3] == r-2
        else:
            assert counts[0] == (r+1)//4 and counts[0]+counts[2] == r-2
        marked = total = 0
        for x in range(1, r-1):
            if (x*x+x+1) % r == 0:
                continue
            total += 1
            t = (x**3-3*x-1)*pow(x*(x+1), -1, r) % r
            orbit = (x, -pow(1+x, -1, r) % r, -(1+x)*pow(x, -1, r) % r)
            signed = [-(3*u*u-2*t*u-t-3) % r for u in orbit]
            k = sum(d in squares for d in signed)
            assert k in (1, 3)
            marked += k == 1
        assert total == r-2-2*(r % 3 == 1)
        assert 4*marked == 3*(r-(1 if r % 4 == 1 else 3))
    perm = [0, 1, 3, 2, 5, 4]
    fixed = [v for v in combinations(range(6), 2) if tuple(sorted(perm[i] for i in v)) == v]
    assert fixed == [(0, 1), (2, 3), (4, 5)]
    print('Norm-one counts at 13,17; elliptic counts and 2-isogenies at all primes 5..97 verified.')


def check_rational_transfer():
    gs = [T*T+T+3, T*T-T+1, T*T+2*T+5]
    hs = [T*T-T+2, T*T+T+1, T*T-3*T+1]; a = 14
    F = prod(gs)-a*prod(hs)
    for g, h in zip(gs, hs):
        den = prod(resultant(gi, h, T) for gi in gs)
        assert den and resultant(F, h, T)
        assert (resultant(F, g, T)*den ==
                a*a*resultant(F, h, T)*prod(resultant(g, hi, T) for hi in hs))
    print('Rational-pencil transfer verified on all three sheets.')


if __name__ == '__main__':
    check_aux(); check_global(); check_fibers(); check_rational_transfer()
