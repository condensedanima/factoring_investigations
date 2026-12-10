"""Run: python3 checks/prime_ideal_two_saturation.py (standard library).

Use the exact-identity radical routine of the companion quadratic fixture.
The relation search reads character bits of genuine field roots, not the
exponents used to build the fixture. Expected first sufficient level: 13;
projector 365 modulo 1769, factor 61.
"""

from itertools import combinations, product
from math import gcd, isqrt
from sys import version

from dyadic_regulator_splitting import GEN, field_root, power


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def probe(s, bits):
    order = 1 << bits
    for p in range(1 + 2*order, 5001, 2*order):
        if not prime(p) or (s*s+4) % p == 0:
            continue
        for r in range(p):
            if (r*r-s*r-1) % p == 0 and pow(r, (p-1)//2, p) == p-1:
                zeta = pow(r, (p-1)//order, p)
                assert pow(zeta, order//2, p) == p-1
                return p, r, {pow(zeta, j, p): j for j in range(order)}
    raise ValueError('no probe within the finite cutoff')


def image(x, root, mod):
    v = x[0] + x[1]*root
    return (v.numerator*pow(v.denominator, -1, mod)) % mod


def root_image(s, units, exps, j, p, r):
    # Coordinates of the individual units are small here, but the product
    # exponents may be signed. Restore the explicit quotients modulo p.
    m = 1 << j
    ans = 1
    for unit, exp in zip(units, exps):
        ans = ans*pow(image(unit, r, p), exp//m, p) % p
    if j:
        x, signs = field_root(s, units, [e % m for e in exps], j)
        assert signs[0] == 1  # all our base units have positive first image
        ans = ans*image(x, r, p) % p
    return ans


def kernel_preimage(columns):
    """Integral basis of the preimage of zero under a binary column map."""
    m = len(columns)
    # map every achieved binary image to one lift supported on pivot columns
    lift = {0: (0,)*m}
    out = []
    for j, col in enumerate(columns):
        e = tuple(int(i == j) for i in range(m))
        if col in lift:
            out.append(tuple(v+w for v, w in zip(e, lift[col])))
        else:
            out.append(tuple(2*v for v in e))
            lift.update({a ^ col: tuple(v+w for v, w in zip(t, e))
                         for a, t in lift.items()})
    return out


def v2(x):
    return (x & -x).bit_length()-1


def check():
    N, ell, E0 = 29*61, 19, 6
    n = N.bit_length()
    shapes, at = (1, 3), (227, 330)
    fixture = ((4, 36, 8), (-2, -12, 44))
    units = [[power(s, GEN, a) for a in es] for s, es in zip(shapes, fixture)]
    for col in range(3):
        ratio = image(units[0][col], at[0], N)*pow(image(units[1][col], at[1], N), -1, N) % N
        assert ratio == (pow(ell, E0, N) if col == 0 else 1)

    # Independent finite-field check at 32: the homogeneous determinant
    # is zero modulo 16 and nonzero modulo 32, regardless of row scaling
    # by odd units. The torsion sign disappears in each character.
    rows = []
    for s, us in zip(shapes, units):
        p, r, table = probe(s, 5)
        assert table[pow(p-1, (p-1)//32, p)] == 0
        rows.append([table[pow(image(u, r, p), (p-1)//32, p)] for u in us])
    D = (rows[0][1]*rows[1][2] - rows[0][2]*rows[1][1]) % 32
    assert D == 16

    probes = [probe(s, 1)[:2] for s in shapes]
    H = [tuple(int(i == j) for i in range(3)) for j in range(3)]
    for k in range(20):
        h = min((h for h in H if h[0]), key=lambda h: v2(h[0]))
        if k >= n + v2(h[0]) + v2(E0):
            break
        cols = []
        for h in H:
            mask = 0
            for i, (s, us, (p, r)) in enumerate(zip(shapes, units, probes)):
                u = root_image(s, us, h, k, p, r)
                c = pow(u, (p-1)//2, p)
                assert c in (1, p-1)
                mask |= (c == p-1) << i
            cols.append(mask)
        K = kernel_preimage(cols)
        H = [tuple(sum(H[j][i]*v for j, v in enumerate(c)) for i in range(3)) for c in K]
    else:
        raise ValueError('no certificate within the finite cutoff')

    assert k == 13 and v2(h[0]) == 1
    for row in fixture:  # only verify, never choose a lift with these data
        assert sum(a*v for a, v in zip(row, h)) % (1 << k) == 0
    roots = [root_image(s, us, tuple(2*v for v in h), k+1, N, r)
             for s, us, r in zip(shapes, units, at)]
    g = roots[0]*pow(roots[1], -1, N) % N
    exponent = 2*h[0]*E0
    assert pow(g, 1 << (k+1), N) == pow(ell, exponent, N)
    lam = v2(exponent)
    assert k+1 == n+lam
    odd = exponent >> lam
    w = pow(ell, odd, N)*pow(g, -(1 << n), N) % N
    inv = pow(odd, -1, 1 << n)
    z = pow(w, inv, N)
    y = pow(g, inv, N)*pow(ell, -((odd*inv-1) >> n), N) % N
    assert pow(z, 1 << n, N) == 1 and (z*pow(y, 1 << n, N)) % N == ell
    factor = gcd(z*z-1, N)
    assert (z, factor) == (365, 61)
    print('quadratic probes', probes, 'det mod 32', D)
    print('level', k, 'column', h, 'projector', z, 'root', y, 'factor', factor)


def diagonal_jump():
    # Scale both homogeneous columns by 2^T, leaving the target alone.
    # Never materialize a scaled unit. Find the removable powers by tests
    # of the original factors and read characters on the stripped columns.
    T = 37
    shapes = (1, 3)
    cols = [(power(1, GEN, a), power(3, GEN, b)) for a, b in ((4, -2), (36, -12), (8, 44))]
    stripped = []
    heights = []
    for col, exponent in zip(cols, (1, 1 << T, 1 << T)):
        def candidates(j):
            out = []
            for s, u in zip(shapes, col):
                q, r = divmod(exponent, 1 << j)
                assert not q  # only materialize a residual root
                x, signs = field_root(s, [u], [r], j)
                assert signs[0] == 1
                out.append(x)
            return out

        # Any j no larger than v_2(exponent) passes by the visible power.
        lo, hi = v2(exponent), T+6
        while lo < hi:
            mid = (lo+hi+1)//2
            try:
                candidates(mid)
            except ArithmeticError:
                hi = mid-1
            else:
                lo = mid
        heights.append(lo)
        stripped.append(candidates(lo))
    assert heights == [1, T+2, T+2]
    rows = []
    for i, s in enumerate(shapes):
        p, r, _ = probe(s, 1)
        rows.append([int(pow(image(c[i], r, p), (p-1)//2, p) == p-1) for c in stripped])
    assert (rows[0][1]*rows[1][2]-rows[1][1]*rows[0][2]) % 2 == 1
    print('compact diagonal jump', heights, 'stripped homogeneous determinant odd')


def projected_integer_shear():
    # In one field the unknown coordinate is an integer in the reference
    # u. Probe only modular images of the compact word; never expand it.
    exps = (-(1 << 96)+431, (1 << 87)+81, -(1 << 48)-23)
    small = (7, -11, 5)
    units = [power(1, GEN, a) for a in small]
    mod, x, count = 1, 0, 0
    for q in range(3, 160, 2):
        if not prime(q):
            continue
        res = None
        for p in range(q+1, 5000, q):
            if p == 5 or not prime(p):
                continue
            for r in range(p):
                if (r*r-r-1) % p:
                    continue
                zeta = pow(r, (p-1)//q, p)
                if zeta == 1:
                    continue
                v = 1
                for u, e in zip(units, exps):
                    v = v*pow(image(u, r, p), e, p) % p
                z = pow(v, (p-1)//q, p)
                res = next(j for j in range(q) if pow(zeta, j, p) == z)
                break
            if res is not None:
                break
        if res is not None:
            x += mod*((res-x)*pow(mod, -1, q) % q)
            mod *= q
            count += 1
        if mod.bit_length() > 106:
            break
    assert mod.bit_length() > 106
    if 2*x > mod:
        x -= mod
    assert x == sum(a*b for a, b in zip(small, exps))
    print('projected integer shear', x.bit_length(), 'bits from', count, 'odd primes')


def det(cols):
    # Fraction-free elimination on a square fixture, using columns as rows
    # (transposition does not change the determinant).
    a = [list(c) for c in cols]
    sign, denom = 1, 1
    for i in range(len(a)-1):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return 0
        if i != pivot:
            a[i], a[pivot] = a[pivot], a[i]
            sign = -sign
        v = a[i][i]
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                a[j][k] = (a[j][k]*v-a[j][i]*a[i][k])//denom
        denom = v
    return sign*a[-1][-1]


def valuation_control():
    cols = [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 0, 0), (1, 0, 0)]
    assert abs(det(cols[:3])) == 2
    coeffs = {}
    for ix in combinations(range(len(cols)), 3):
        k = sum(i+1 for i in ix)
        coeffs[k] = coeffs.get(k, 0) + det([cols[i] for i in ix])**2
    # The ordinary Gram determinant is even despite an odd pivot.
    assert sum(coeffs.values()) == 10
    assert min(k for k, c in coeffs.items() if c % 2) == 7
    for T in (1, 3, 6):
        x = list(range(1, T+2))
        y = list(range(T+2, 2*T+3))
        copies = list(range(2*T+3, 3*T+3))
        dim = 3*T+3

        def row(*entries):
            return tuple(int(i in entries) for i in range(dim))

        cs = [row(0)]
        cs += [row(0, a, b) for a, b in zip(x, y)]
        cs += [row(0, a, b) for a, b in zip(copies, y)]
        cs += [row(0, a, b, c) for a, b, c in zip(x, copies, y[1:])]
        cs += [row(0, x[-1])]
        D = abs(det(cs))
        cof = [det(cs[:j]+[row(x[0])]+cs[j+1:]) for j in range(dim)]
        assert D == 1 << T and gcd(D, *cof) == 1
    print('weighted pivot degree 7; sparse augmented multiplier exponents 1, 3, 6')


def block_control():
    # At depth j the square-class problem in the two-coordinate shear
    # family reduces to one prefix, even for a nonunit query coefficient.
    d = 6
    for a, y, b, j in product(range(1 << d), range(8), range(8), range(d+1)):
        m = 1 << j
        g = gcd(y, m)
        if b % g:
            expect = False
        elif m == g:
            expect = True
        else:
            expect = a % (m//g) == ((b//g)*pow(y//g, -1, m//g)) % (m//g)
        assert expect == ((y*a-b) % m == 0)
    print('shear prefix control: all 28672 congruences')


if __name__ == '__main__':
    print('Python', version.split()[0])
    check()
    diagonal_jump()
    projected_integer_shear()
    valuation_control()
    block_control()
