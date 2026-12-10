"""Finite controls for the prime diagonal cubic attack. Requires SymPy and PARI/GP (gp).

GP's bnfisnorm supplies independently checked small witnesses for these examples;
its running time is not the maximal-order/split-algebra bound in the proof.
"""
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm, prod
from subprocess import run

import sympy as sp


def gp_lines(program):
    result = run(['gp', '-q', '-f'], input=program, capture_output=True, text=True,
                 check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    return result.stdout.splitlines()


def norm(d, g):
    u, v, w = g
    return u**3 + d*v**3 + d**2*w**3 - 3*d*u*v*w


def finite_norm(d, m):
    """Use the integral radicand d*q^3 if d has denominator q."""
    d, m = Fraction(d), Fraction(m)
    q = d.denominator
    rad = int(d*q**3)
    ans = gp_lines(f'''g=bnfisnorm(bnfinit(x^3-{rad},1),{m},1);
print(g[2]);for(i=0,2,print(polcoef(lift(g[1]),i)));
''')
    assert ans[0] == '1' and len(ans) == 4
    g = tuple(Fraction(t)*q**i for i, t in enumerate(ans[1:]))
    assert norm(d, g) == m
    return g


def matrix_control(d, m, g):
    """Recover a rational norm from a split E-module in nonstandard coordinates."""
    d, m = sp.Rational(d), sp.Rational(m)
    w, x, y, z, t = sp.symbols('w x y z t')
    I = sp.eye(3)
    U = sp.Matrix([[0, 0, d], [1, 0, 0], [0, 1, 0]])
    def reduced(a):
        return sp.rem(sp.expand(a), w**2 + w + 1, w)
    def red(A):
        return A.applyfunc(reduced)
    def field(v):
        return v[0]*I + v[1]*U + v[2]*U**2
    # Multiply a real norm witness by (1+theta)/sigma(1+theta), of relative norm 1.
    H = red(field(g)*(I+U)*(I-w*U+(-1-w)*U**2)/(1+d))
    sigma = sp.diag(1, w, -1-w)
    C = sp.Matrix([[1, 2, 0], [0, 1, 1], [1, 0, 2]])
    M, J = C*U*C.inv(), red(C*H*sigma*C.inv())
    assert M**3 == d*I and red(J**3) == m*I and red(J*M-w*M*J).is_zero_matrix
    v0 = sp.Matrix([1, -1, 3])
    basis = sp.Matrix.hstack(v0, M*v0, M**2*v0)
    coeff = red(basis.inv()*J*v0)
    G = field(coeff)
    assert red(basis.inv()*J*basis-G*sigma).is_zero_matrix
    Gbar = G.subs(w, -1-w)
    rational_product = red(G*Gbar)
    assert not rational_product.has(w) and G.has(w)
    descended = (m*rational_product.inv())[:, 0]
    assert norm(d, descended) == m
    # Trace-free mixed terms disappear in the two four-dimensional norm subspaces.
    # Use the sparse representation to avoid obscuring the determinants by C.
    V = red(H*sigma)
    assert reduced((x*I+y*U-z*V).det()) == x**3 + d*y**3 - m*z**3
    for i in (1, 2):
        W = red(U*V**i)
        determinant = reduced((x*I+y*U+z*V+t*W).det())
        assert sp.expand(determinant-x**3-d*y**3-m*z**3-d*m**i*t**3) == 0
    # The i=2 case has not escaped pairing: d*(1)/(m*(d*m**2)) is a cube.
    assert d/(m*d*m**2) == (1/m)**3


def primitive(pt):
    pt = list(map(Fraction, pt))
    den = lcm(*(x.denominator for x in pt))
    nums = [int(x*den) for x in pt]
    common = gcd(*nums)
    return tuple(x//common for x in nums)


def diagonal(a, x):
    return sum(c*t**3 for c, t in zip(a, x, strict=True))


def six_prime_control():
    primes = (5, 11, 17, 1193, 29, 2633)
    assert all(p % 3 == 2 and sp.isprime(p) for p in primes) and len(set(primes)) == 6
    p, q, r, s, u, v = primes
    c = (r+s)//p
    assert p*c == r+s and q*c == u+v and c == 2*11**2
    assert all(sum(e*a for e, a in zip(signs, primes)) for signs in product((-1,0,1), repeat=6)
               if any(signs))
    d = Fraction(q, p)
    a, b, k = finite_norm(d, c)
    pt = primitive((a*b-d*k*k, b*b-a*k, -b, -b, k, k))
    assert any(pt) and diagonal(primes, pt) == 0
    return pt


def weights(nodes, d):
    # Evaluate the moment functional on the Lagrange cardinal polynomials.
    T = sp.Symbol('T')
    mu = (1, 0, 0, d, 0, 0, -8*d*d)
    ans = []
    for s in nodes:
        other = [v for v in nodes if v != s]
        poly = sp.Poly(prod(T-v for v in other), T)
        ans.append(Fraction(sum(poly.nth(i)*r for i, r in enumerate(mu)), prod(s-v for v in other)))
    return ans


def cube_class(a):
    a = Fraction(a)
    return tuple((p, e % 3) for p, e in sorted(sp.factorint(abs(a.numerator)*a.denominator**2).items())
                 if e % 3)


def norm_head_control():
    x, y, z = sp.symbols('x y z')
    for d, nodes in ((5, tuple(range(7))), (11, (-3,-2,0,1,3,4,7))):
        m = 17
        c = weights(nodes, d)
        forms = [x+s*y-sp.Rational(s*s, 2)*z for s in nodes]
        assert sp.expand(diagonal(c, forms)-norm(d, (x, y, z))) == 0
        if d == 5:
            vals = c+[-m]
            assert len({cube_class(u) for u in vals}) == len(vals)
            products = [cube_class(u*v) for u, v in combinations(vals, 2)]
            assert len(set(products)) == len(products) == 28
        g = finite_norm(d, m)
        pt = primitive([g[0]+s*g[1]-Fraction(s*s, 2)*g[2] for s in nodes]+[1])
        assert pt[-1] and diagonal(c+[-m], pt) == 0


def weighted_ryley(a, r):
    """Represent r by x^3+y^3+a*z^3, using only rational operations."""
    a, r = Fraction(a), Fraction(r)
    if not r:
        return (1, -1, 0)
    if r < 0:
        return tuple(-c for c in weighted_ryley(a, -r))
    s = r/(1+r)
    k = (s**3-r)/(3*s)
    disc = s*s-4*k
    h0, f, q = (s*s+disc)/4, -3*r*k, r*(s*s-k)
    for j in range(1, 26):
        h = a*j**3
        den = h*h-q*q*disc
        if not den:
            continue
        l0, l1 = f*h/den, f*q/den
        A = (s/2+l0*h0-l1*s*disc/2, s/2-l0*h0-l1*s*disc/2, j*l0)
        B = (Fraction(1,2)+l1*h0-l0*s/2, -Fraction(1,2)-l1*h0-l0*s/2, j*l1)
        lead = diagonal((1,1,a), B)
        if lead:
            t = -3*(A[0]*B[0]**2+A[1]*B[1]**2+a*A[2]*B[2]**2)/lead
            return tuple(v+t*w for v, w in zip(A, B))
    raise AssertionError('exceptional-parameter degree bound failed')


def elliptic_controls():
    p, q, h = 2, 5, 317
    tail, coords = (11,17,23,29,41), (2,2,1,1,1)
    assert all(v % 3 == 2 and sp.isprime(v) for v in (p,q,h,*tail))
    assert len({p,q,h,*tail}) == 8 and diagonal(tail, coords) == h and h % 9 == p % 9
    # Nonsingular residual cubing at each coefficient prime, and a unit mod-9 chart.
    for ell in (p,q,h):
        a, b = (v for v in (p,q,-h) if v % ell)
        r = pow((-a*pow(b, -1, ell)) % ell, (2*ell-1)//3, ell)
        assert (a+b*r**3) % ell == 0 and (3*b*r*r) % ell != 0
    assert (p-h) % 9 == 0
    D = p*q*h
    # These are algebraic upper/lower bounds, not analytic-rank heuristics.
    rank, torsion = gp_lines(f'''E=ellinit([0,0,0,0,{16*D**2}]);
a=ellrank(E);print([a[1],a[2]]);print(elltors(E)[1]);
''')
    assert rank == '[0, 0]' and torsion == '3'
    assert (4*D)**2 == 16*D**2
    assert diagonal((p,q,*tail), (-1,-1,-1,-1,1,-1,1)) == 0
    # Verify both directions of the specified cube-class test on soluble ternaries.
    h0 = 137
    for X,Y,Z in ((1,3,1), (7,21,7), (-1,-3,-1)):
        DD = p*q*h0
        assert p*X**3+q*Y**3 == h0*Z**3
        U = Fraction(-4*p*q*X*Y, Z**2)
        V = Fraction(4*p*q*(p*X**3-q*Y**3), Z**3)
        assert V**2 == U**3+16*DD**2
        k = Fraction(X, Z)
        assert (V+4*DD)/(8*p*p*q) == k**3
        assert -U/(4*p*q*k) == Fraction(Y, Z)
    return D


if __name__ == '__main__':
    d, m = Fraction(5, 2), Fraction(317, 2)
    matrix_control(d, m, finite_norm(d, m))
    print('Split cubic symbol: both four-term determinants, semilinear readout and rational norm descent verified.')
    print('Six distinct primes with a moving norm ratio: primitive point', six_prime_control())
    for a, r in product((Fraction(5,11), -17, 1, 29), (Fraction(23,7), -41, 0, 2)):
        assert diagonal((1,1,a), weighted_ryley(a, r)) == r
    print('Weighted Ryley: 16 affine targets, including unequal weights and rational coefficients.')
    norm_head_control()
    print('Seven evaluation weights: full ternary norm identity, point lift, and 28 distinct pair-product cube classes verified.')
    D = elliptic_controls()
    print(f'Represented prime 317: all local charts; E: y²=x³+16·{D}² has rank 0 and torsion order 3. The ternary has no rational point.')
