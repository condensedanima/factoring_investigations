"""Run python3 checks/planted_cubic_extension_decode.py (SageMath).

Exact controls for the planted closed-point decoder, with t=6, the graph
matrix of planted_norm_cubic_surface.py, and smoothing prime 101. The first
fixture uses M=115 and the recorded norm witness at padding prime 131. The
second uses M=575=5^2*23 and the first prime 554597 in a fixed cube-coset
progression with the same a modulo 101. PARI supplies a norm witness for this
fixture only. Quadratic and quartic points come from residual line and conic
intersections through one and two planted points, respectively. The decoder
receives none of the planted points or factors. Expect a verified split or
root on all three fixtures, with nonzero values in both unsmoothed equations.
The modular tests cover either degree of the monic gcd and a nonunit pivot.
"""

from itertools import product
from platform import python_version

from sage.all import NumberField, PolynomialRing, QQ, ZZ, Zmod, gcd, lcm, matrix, pari, prod
from sage.env import SAGE_VERSION


Q = PolynomialRing(QQ, "u")
K = NumberField(Q([-1, -9, -6, 1]), "theta")
THETA = K.gen()
ORBIT = (THETA, -1 / (1 + THETA), -(1 + THETA) / THETA)
S = PolynomialRing(K, "u")


def combine(coords, theta):
    a, b, c = coords
    return a + theta * (b + theta * c)


def blocks(z):
    a, b, c, d, e, f, g, h, i = z
    return (a, b, c), (d, a + 2*b + 3*c + d + e, 2*a + b + 3*c + 2*d + f), (g, h, i)


def norm_block(coords):
    return prod(combine(coords, theta) for theta in ORBIT)


def primitive_readout(c, n):
    coords = c.list()
    denom = lcm([x.denominator() for x in coords])
    coeffs = [ZZ(denom * x) for x in coords]
    content = gcd(coeffs)
    coeffs = [x // content for x in coeffs]
    d = gcd(n, K(Q(coeffs)).norm())
    if d == 1:
        return None
    if d != n:
        return "factor", d
    R = PolynomialRing(Zmod(n), "w")
    f = R([-1, -9, -6, 1])
    u, v = f, R(coeffs)
    while v:
        d = gcd(ZZ(v.leading_coefficient()), n)
        if d != 1:
            return "factor", d
        v *= ~v.leading_coefficient()
        u, v = v, u % v
    if u.degree() == 2:
        u = f // u
    assert u.degree() == 1 and u.is_monic()
    return "root", ZZ(-u[0])


def decode(n, algebra, coords):
    degree = algebra.modulus().degree()
    assert degree % 3 != 0
    rotations = []
    for block in blocks(coords):
        if any(block):
            rotations.extend(combine(block, algebra(th)) for th in ORBIT)
    powers = [tuple(x**j for j in range(degree+1)) for x in rotations]
    u = algebra.gen()
    basis = [u**j for j in range(degree)]
    for count, weights in enumerate(product(range(degree+1), repeat=len(rotations)), 1):
        value = prod(row[j] for row, j in zip(powers, weights))
        cols = [(value * x).lift() for x in basis]
        poly = matrix(K, degree, degree, lambda i, j: cols[j][i]).charpoly()
        for c in poly:
            if c and (answer := primitive_readout(c, n)):
                return count, answer
    raise AssertionError("no distinguishing characteristic coefficient")


def section_point(witness):
    basis = [tuple(ZZ(j == i) for j in range(9)) for i in range(4)]
    images = []
    for z in basis:
        x, y, _ = (combine(c, THETA) for c in blocks(z))
        images.append((x - witness*y).polynomial())
    base = matrix(QQ, 3, 4, lambda i, j: images[j][i]).right_kernel().basis()[0]
    return tuple(S(x) for x in base) + (S.zero(),) * 5


def closed_point(n, a, witness, degree):
    base = section_point(witness)
    tip = section_point(witness.polynomial()(ORBIT[1])) if degree == 4 else (S.zero(),) * 9
    u = S.gen()
    def section(z):
        x, y, _ = blocks(z[:4] + (S.zero(),) * 5)
        return norm_block(x) - a*norm_block(y)
    assert section(base) == section(tip) == 0
    hscale = n**3 * pow(int(n), -3, 101)
    for j, c in product(range(6), range(1, 4)):
        z = tuple(x + u*((i == j) + c*(i == 6)) + u*u*y
                  for i, (x, y) in enumerate(zip(base, tip)))
        nx, ny, nz = map(norm_block, blocks(z))
        ratio_eq = nx - a*ny
        core = ratio_eq - n**2*nz
        model = core + hscale * (section(z) + sum(x**3 for x in z[4:]) - core)
        residual, zero = Q([QQ(c) for c in model]).quo_rem(Q.gen())
        assert not zero
        if residual.degree() != degree or not residual.is_irreducible():
            continue
        algebra = S.quotient(S(residual.monic()), "v")
        coords = tuple(algebra(x) for x in z)
        assert coords[6] and not algebra(model) and algebra(core) and algebra(ratio_eq)
        return algebra, coords
    raise AssertionError(f"fixture menu did not give a point of degree {degree}")


def main():
    print(f"Python {python_version()}, Sage {SAGE_VERSION}, PARI {pari('version()')}")
    q = next(ZZ(39194 + 171801*j) for j in range(1, 128, 2)
             if ZZ(39194 + 171801*j).is_prime(proof=True))
    assert 575*q % 1701 == 1 and 575*q % 101 == 15065 % 101
    bnf = pari.bnfinit(pari("x^3-6*x^2-9*x-1"), 1)
    gen, residue = pari.bnfisnorm(bnf, 575*q, 0)
    assert residue == 1
    h = K(Q([QQ(gen.lift().polcoef(i)) for i in range(3)]))
    h0 = THETA**2+12*THETA-5
    fixtures = ((ZZ(115), ZZ(131), h0, 2), (ZZ(115), ZZ(131), h0, 4), (ZZ(575), q, h, 2))
    for n, ell, witness, degree in fixtures:
        a = n*ell
        assert witness.norm() == a
        algebra, coords = closed_point(n, a, witness, degree)
        count, (kind, value) = decode(n, algebra, coords)
        if kind == "root":
            assert (value**3-6*value**2-9*value-1) % n == 0
        else:
            assert 1 < value < n and n % value == 0
        print(f"M={n}, q={ell}: off-section degree-{degree} point, {count} polynomials, {kind}={value}")
    n = ZZ(575)
    root = next(ZZ(r) for r in range(n) if (r**3-6*r**2-9*r-1) % n == 0)
    assert primitive_readout(THETA-root, n) == ("root", root)
    second = -pow(1+int(root), -1, int(n)) % n
    third = -(1+root)*pow(int(root), -1, int(n)) % n
    assert primitive_readout((THETA-root)*(THETA-second), n) == ("root", third)
    assert primitive_readout(5*THETA**2+THETA-((5*root**2+root) % n), n) == ("factor", 5)
    print("Prime-power root and nonunit-leading-coefficient controls passed.")


if __name__ == "__main__":
    main()
