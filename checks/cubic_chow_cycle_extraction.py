#!/usr/bin/env python3
"""Exact content extraction for the Chow-form factor theorem.

Verifies claims/cubic-chow-cycle-factor-extraction.md on the smooth
8- and 9-variable cubics of claims/smooth-cubic-point-search-factoring.md,
using the Shanks 187 fixture of checks/cubic_norm_shell_descent.py.

Run: python3 checks/cubic_chow_cycle_extraction.py

Fixture (187 Shanks control, from the existing check and the
2026-12-09 norm-shell log):
  N = 187 = 11*17
  K = Q[x]/(x^3 - 13x^2 - 16x - 1), split at 11, inert at 17
  L = Q[x]/(x^3 - 3x  - 1),       inert at 11, split at 17
  repair prime 19
  rational point P = (3553,4199,-323,478,-4,-65), gcd(N,X(P)) = 17.

For a rational effective zero-cycle Z of degree m on
F = Nm_K X - N Nm_L Y - N^2 Nm_L Z + N^3 H
the Chow form is
  B(A,B',C) = prod_{Q in Z} (A.X(Q) + B'.Y(Q) + C.Z(Q)).
We primitive-normalize B, remove whole powers of N from every nonzero
coefficient b, and take gcd(N, b).  The theorem guarantees a proper
factor when 3 does not divide m.

The positive cycles below are genuine nonrational quadratic closed
points on F obtained as the residual pair of a rational secant through P.
They have Z != 0 and F0(Q) != 0, so they are moved points of the
perturbed cubic, not base points with Z = 0.  The negative controls are
irreducible degree-three line sections; their primitive Chow coefficients
all have equal 11- and 17-valuations, so the extraction returns no factor.
"""

from math import gcd, lcm
import sys

from cypari2 import Pari
from sage.all import GF, QQ, ZZ, PolynomialRing, matrix
from sage.version import version as sage_version

pari = Pari()
pari.allocatemem(128_000_000, silent=True)

N = 187
R_PRIME = 17          # K inert, L split
S_PRIME = 11          # K split, L inert
REPAIR = 19
AUX = 19              # smoothing prime; splits in both Shanks fields

x = pari('x')
fK = x**3 - 13*x**2 - 16*x - 1
fL = x**3 - 3*x - 1


def coeffs(poly, d):
    poly = poly.lift()
    return [QQ(int(c.numerator())) / int(c.denominator())
            for c in (poly.polcoef(i) for i in range(d))]


def norm_trace2(poly, V, S):
    """Norm and trace of the square of a linear form in the power basis."""
    basis = [pari(1), pari('x'), pari('x')**2]
    mult = []
    for a in basis:
        col = []
        for b in basis:
            col.append(coeffs(pari.Mod(a*b, poly), 3))
        mult.append(col)
    A = [[sum(V[h]*mult[h][j][i] for h in range(3))
          for j in range(3)] for i in range(3)]
    M = matrix(S, 3, 3, A)
    return M.det(), (M*M).trace()


def build_cubic(n):
    """F = F0 + N^3 H with H|Z=0=0 and F smooth (certified at AUX)."""
    S = PolynomialRing(ZZ, n, 'v')
    V = S.gens()
    X, Y, Z = V[:3], V[3:6], V[6:]
    nx, tx = norm_trace2(fK, X, S)
    ny, ty = norm_trace2(fL, Y, S)
    Z3 = tuple(Z) + (S.zero(),)*(3 - len(Z))
    nz, _ = norm_trace2(fL, Z3, S)
    F0 = nx - N*ny - N*N*nz
    target6 = (6*(nx - N*ny) + 3*Z[0]*tx + Z[0]**3
               - N*(3*Z[1]*ty + Z[1]**3))
    if n == 9:
        target6 += 6*Z[2]**3
    inv = pow(6*N**3, -1, AUX)
    diff = (target6 - 6*F0).dict()
    H = S({v: (int(c)*inv) % AUX for v, c in diff.items()})
    assert all(any(v[6:]) for v in H.dict())   # H vanishes on Z = 0
    F = F0 + N**3 * H
    return S, V, F, F0, H


def split_matrix(poly, t):
    k = GF(t)
    A = PolynomialRing(k, 'w')
    roots = A(coeffs(poly, 4)).roots(multiplicities=False)
    assert len(roots) == 3
    basis = [A.one(), A.gen(), A.gen()**2]
    E = matrix(k, [[b(v) for b in basis] for v in roots])
    assert E.det()
    return E


def smooth_certificate(F, n, t=AUX):
    """Check F mod t is a sum of cubes of independent linear forms."""
    k = GF(t)
    R = PolynomialRing(k, n, 'v')
    U = R.gens()
    EK, EL = split_matrix(fK, t), split_matrix(fL, t)
    M = matrix(k, n, n)
    for shift, E, j in ((0, EK, 6), (4, EL, 7)):
        q = 0 if shift == 0 else 3
        for i in range(4):
            M[shift+i, j] = 1
            for h in range(3):
                tr = sum(E[a, h] for a in range(3))
                M[shift+i, q+h] = tr if i == 0 else 2*E[i-1, h] - tr
    if n == 9:
        M[8, 8] = 1
    assert M.det()
    T = M.transpose().inverse()
    Fbar = R(F)
    grad = [Fbar.derivative(z) for z in U]
    diagonal = [k(1)/24]*4 + [-k(N)/24]*4 + ([k(1)] if n == 9 else [])
    for i, c in enumerate(diagonal):
        linear = sum(M[i, j]*U[j] for j in range(n))
        assert c
        assert sum(T[i, j]*grad[j] for j in range(n)) == 3*c*linear**2
    return int(M.det())


def chow_ring(n):
    R = PolynomialRing(ZZ, n, 'w')
    return R, R.gens()


def linear(coords, vars):
    return sum(int(coords[i])*vars[i]
               for i in range(len(coords)) if coords[i])


def eval_linear(coeffs, coords):
    return sum(int(coeffs[i])*int(coords[i]) for i in range(len(coords)))


def test_vectors(n):
    vecs = []
    for i in range(n):
        v = [0]*n
        v[i] = 1
        vecs.append(v)
    vecs.append([1]*n)
    vecs.append([(i*i + 1) % 5 - 2 for i in range(n)])
    return vecs


def primitive(poly):
    content = 0
    for c in poly.coefficients():
        content = gcd(content, abs(int(c)))
    assert content
    return poly // content, content


def point_chow(pt, vars):
    return linear(pt, vars)


def quadratic_chow(q, pt, D, vars):
    """Chow form of the residual pair of P + tD, q = a t^2 + b t + c."""
    a, b, c = int(q[2]), int(q[1]), int(q[0])
    L0 = linear(pt, vars)
    L1 = linear(D, vars)
    return a*L0**2 - b*L0*L1 + c*L1**2


def line_chow(F, n, U, V, vars):
    """Chow form of the degree-three cycle F(U + uV) = 0."""
    R = PolynomialRing(ZZ, 'u')
    u = R.gen()
    G = F(*[U[i] + u*V[i] for i in range(n)])
    c0, c1, c2, c3 = [int(G[i]) for i in range(4)]
    L0 = linear(U, vars)
    L1 = linear(V, vars)
    return c3*L0**3 - c2*L0**2*L1 + c1*L0*L1**2 - c0*L1**3


def valuation(value, p):
    value = abs(int(value))
    e = 0
    while value % p == 0 and value:
        value //= p
        e += 1
    return e


def valuation_pairs(poly):
    return sorted(set((valuation(c, R_PRIME), valuation(c, S_PRIME))
                      for c in poly.coefficients()))


def extraction_data(poly, modulus=N):
    """Exactly: remove whole powers of N, then gcd with N."""
    data = []
    for c in poly.coefficients():
        b = abs(int(c))
        e = 0
        while b % modulus == 0:
            b //= modulus
            e += 1
        data.append((e, gcd(modulus, b), int(c)))
    return data


def proper_factors(data):
    return {g for _, g, _ in data if 1 < g < N}


def fixture():
    assert int(pari.nfdisc(fK)) == 217**2
    assert int(pari.nfdisc(fL)) == 9**2
    nfK, nfL = pari.nfinit(fK), pari.nfinit(fL)
    assert len(pari.idealprimedec(nfK, S_PRIME)) == 3
    assert len(pari.idealprimedec(nfK, R_PRIME)) == 1
    assert len(pari.idealprimedec(nfL, S_PRIME)) == 1
    assert len(pari.idealprimedec(nfL, R_PRIME)) == 3

    a = pari.Mod(-x*x + 13*x + 11, fK)
    v = pari.Mod(3*x*x + x + 13, fL)
    y = pari(REPAIR)/v
    assert a.norm() == S_PRIME*REPAIR
    assert v.norm() == R_PRIME*REPAIR**2
    assert QQ(y.norm()) == QQ(REPAIR)/R_PRIME

    D = lcm(*[int(c.denominator()) for c in coeffs(a, 3) + coeffs(y, 3)])
    raw = [int(D*c) for c in coeffs(a, 3) + coeffs(y, 3)]
    g = gcd(*raw)
    pt = [q // g for q in raw]
    assert pt == [3553, 4199, -323, 478, -4, -65]
    assert gcd(*pt) == 1
    assert gcd(N, *pt[:3]) == R_PRIME
    print('fixture: N=%d r=%d s=%d repair=%d' % (N, R_PRIME, S_PRIME, REPAIR))
    print('  disc(K)=217^2 disc(L)=9^2; norms a=%d v=%d y=%s'
          % (int(a.norm()), int(v.norm()), y.norm()))
    print('  primitive P=', pt, ' gcd(N,X(P))=', gcd(N, *pt[:3]))
    return pt


def quadratic_fixture(n, F, F0, pt, D, label, expected):
    P = list(pt) + [0]*(n - 6)
    assert any(D[i] != 0 for i in range(6, n))
    R = PolynomialRing(QQ, 't')
    t = R.gen()
    G = F(*[P[i] + t*D[i] for i in range(n)])
    assert G(0) == 0
    q = G // t
    assert q.degree() == 2
    content = 0
    for c in q.coefficients():
        content = gcd(content, abs(int(c)))
    q = q // content
    RZ = PolynomialRing(ZZ, 't')
    q = RZ([int(c) for c in q.list()])
    disc = q.discriminant()
    assert disc != 0 and not disc.is_square()
    assert q[0] != 0                      # the pair does not contain P
    E = QQ.extension(q, 't')
    tE = E.gen()
    Q = [E(P[i]) + tE*D[i] for i in range(n)]
    assert F(*Q) == 0
    assert any(Q[i] != 0 for i in range(6, n))
    assert F0(*Q) != 0                    # genuinely moved off Z = 0
    a, b, c = int(q[2]), int(q[1]), int(q[0])
    for vec in test_vectors(n):
        L0, L1 = eval_linear(vec, P), eval_linear(vec, D)
        z = E(L0) + tE*L1
        assert z.norm()*a == a*L0**2 - b*L0*L1 + c*L1**2
    field_disc = int(E.discriminant())
    Rchow, vars = chow_ring(n)
    B, bcontent = primitive(quadratic_chow(q, P, D, vars))
    assert gcd(bcontent, N) == 1   # scaling does not change N-valuations
    assert B.degree() == 2
    data = extraction_data(B)
    factors = proper_factors(data)
    vals = valuation_pairs(B)
    assert factors and any(a != b for a, b in vals)
    assert expected <= factors
    print('%s: D=%s, degree 2, q=%s' % (label, D, q))
    print('  field disc=%d; 11 divides: %s, 17 divides: %s; '
          'F(Q)=0, F0(Q)!=0, Z!=0'
          % (field_disc,
             field_disc % S_PRIME == 0,
             field_disc % R_PRIME == 0))
    print('  Chow content=%d, nonzero coeffs=%d, v-pairs=%s'
          % (bcontent, len(B.coefficients()), vals))
    print('  extraction factors=%s expected=%s' % (sorted(factors), sorted(expected)))
    return q, B, factors


def negative_fixture(n, F, U, V, label):
    R = PolynomialRing(QQ, 'u')
    u = R.gen()
    G = F(*[U[i] + u*V[i] for i in range(n)])
    assert G.degree() == 3
    assert G.discriminant() != 0
    assert not G.roots(QQ)                # irreducible degree-three point
    RZ = PolynomialRing(ZZ, 'u')
    Gz = RZ([int(c) for c in G.list()])
    content = 0
    for c in Gz.coefficients():
        content = gcd(content, abs(int(c)))
    Gp = Gz // content
    c0, c1, c2, c3 = [int(Gp[i]) for i in range(4)]
    E3 = QQ.extension(Gp, 'u')
    u3 = E3.gen()
    for vec in test_vectors(n):
        L0, L1 = eval_linear(vec, U), eval_linear(vec, V)
        z = E3(L0) + u3*L1
        assert z.norm()*c3 == (c3*L0**3 - c2*L0**2*L1
                               + c1*L0*L1**2 - c0*L1**3)
    field_disc = int(pari.nfdisc(Gp))
    Rchow, vars = chow_ring(n)
    B, bcontent = primitive(line_chow(F, n, U, V, vars))
    assert gcd(bcontent, N) == 1   # scaling does not change N-valuations
    assert B.degree() == 3
    data = extraction_data(B)
    factors = proper_factors(data)
    vals = valuation_pairs(B)
    assert not factors
    assert all(a == b for a, b in vals)
    print('%s: U=%s V=%s' % (label, U, V))
    print('  degree-3 line section, G=%s' % Gp)
    print('  cubic field disc=%d; 11 divides: %s, 17 divides: %s; '
          'irreducible, distinct roots'
          % (field_disc,
             field_disc % S_PRIME == 0,
             field_disc % R_PRIME == 0))
    fac11, exp11 = pari.factormod(Gp, S_PRIME)
    fac17, exp17 = pari.factormod(Gp, R_PRIME)
    degs11 = sorted(int(pari.poldegree(f))
                    for f, e in zip(fac11, exp11) for _ in range(int(e)))
    degs17 = sorted(int(pari.poldegree(f))
                    for f, e in zip(fac17, exp17) for _ in range(int(e)))
    print('  residue factor degrees: mod 11 %s, mod 17 %s'
          % (degs11, degs17))
    print('  Chow content=%d, nonzero coeffs=%d, v-pairs=%s'
          % (bcontent, len(B.coefficients()), vals))
    print('  extraction factors=%s (negative control)'
          % sorted(factors))
    return Gp, B, factors


def main():
    print('Python', sys.version.split()[0],
          'PARI', '.'.join(str(c) for c in pari('version()')[:3]),
          'Sage', sage_version)
    pt = fixture()

    S9, V9, F9, F09, H9 = build_cubic(9)
    S8, V8, F8, F08, H8 = build_cubic(8)
    assert H9(*([0]*9)) == 0 and H8(*([0]*8)) == 0
    assert F9(*(pt + [0, 0, 0])) == 0
    assert F8(*(pt + [0, 0])) == 0
    det9 = smooth_certificate(F9, 9)
    det8 = smooth_certificate(F8, 8)
    print('smoothness: F9 and F8 are sums of cubes of independent linear '
          'forms mod %d; change-of-basis dets (%d, %d)' % (AUX, det9, det8))

    # Degree 1: the rational point itself.
    Rchow9, C9 = chow_ring(9)
    Bp, cp = primitive(point_chow(pt + [0, 0, 0], C9))
    assert gcd(cp, N) == 1
    pdata = extraction_data(Bp)
    pfactors = proper_factors(pdata)
    pvals = valuation_pairs(Bp)
    assert pfactors == {R_PRIME}
    assert any(a != b for a, b in pvals)
    print('rational point: degree 1, coefficients=%s'
          % [int(c) for c in Bp.coefficients()])
    print('  v-pairs=%s extraction factors=%s' % (pvals, sorted(pfactors)))

    # Degree 2: residual quadratic of a secant through P, in 9 and 8 variables.
    q1, B1, f1 = quadratic_fixture(
        9, F9, F09, pt, [0, 0, 0, 0, 0, 0, 0, -1, 0],
        'quadratic 9-var (ramified 11,17)', {R_PRIME})
    q2, B2, f2 = quadratic_fixture(
        9, F9, F09, pt, [0, 0, 0, 0, 0, 0, -4, -2, 3],
        'quadratic 9-var (ramified 11)', {S_PRIME, R_PRIME})
    q8, B8, f8 = quadratic_fixture(
        8, F8, F08, pt, [0, 0, 0, 0, 0, 0, 0, -1],
        'quadratic 8-var (ramified 11,17)', {R_PRIME})

    # Degree 4: union of the two distinct 9-variable quadratic cycles.
    assert q1 != q2 and B1 != B2
    B4, b4content = primitive(B1*B2)
    assert gcd(b4content, N) == 1
    assert B4.degree() == 4
    data4 = extraction_data(B4)
    factors4 = proper_factors(data4)
    vals4 = valuation_pairs(B4)
    assert {S_PRIME, R_PRIME} <= factors4
    assert any(a != b for a, b in vals4)
    print('degree-4 reducible union: content=%d, nonzero coeffs=%d, v-pairs=%s'
          % (b4content, len(B4.coefficients()), vals4))
    print('  extraction factors=%s' % sorted(factors4))

    # Degree 3: line sections with no informative coefficient.
    negative_fixture(
        9, F9,
        [-3, 1, -4, 3, -3, 3, 2, -2, 4],
        [-3, -4, -4, 1, -1, 0, 2, -2, 0],
        'negative 9-var line section')
    negative_fixture(
        8, F8,
        [0, 0, 0, 0, -4, 0, 3, -4],
        [-3, 0, 4, 2, -3, -2, 4, 1],
        'negative 8-var line section')
    print('all Chow content-extraction assertions passed')


if __name__ == '__main__':
    main()
