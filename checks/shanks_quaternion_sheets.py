"""Public quaternion-overorder construction and two small CRT controls.

Run with python3, cypari2 and SymPy. Only the independent check uses p,q.
The small control exponent has cofactor bound 7; the count in the note uses
bitlen(M)^3. Saturating both local groups is an explicit negative control.
"""

from math import gcd, lcm
from random import Random

from cypari2 import Pari
from sympy import Matrix, diag, eye, zeros


PARI = Pari()


def red(a, m):
    return a.applyfunc(lambda x: int(x) % m)


def as_pari(a):
    return PARI.matrix(a.rows, a.cols, [int(x) for x in a])


def evaluate(coef, theta):
    return (coef[0]*eye(3) + coef[1]*theta + coef[2]*theta**2)


def marker(t, m, v):
    """Integral adjugate marker, with square norm over Q, not only mod m."""
    theta = Matrix([[0, 0, 1], [1, 0, t+3], [0, 1, t]])
    moved = evaluate(v, -(eye(3)+theta).inv())
    d = int(moved.det())
    zmod = red(evaluate(v, theta)*moved.adjugate()*pow(d, -1, m), m)
    z = evaluate(zmod[:, 0], theta)
    h = z.adjugate()
    assert h.det() == z.det()**2
    return red(theta, m), red(h, m)


def quad_matrix(a, b, h, m):
    return a.row_join(red(h*b, m)).col_join(b.row_join(a))


def select(m, theta, h, exponent, seed):
    """Return the sheet support, signed square root, and overorder index."""
    identity, zero = eye(6), zeros(6)
    i = quad_matrix(zeros(3), eye(3), h, m)
    bar = diag(1, 1, 1, -1, -1, -1)
    rng = Random(seed)

    def cmat(coords):
        return quad_matrix(red(evaluate(coords[:3], theta), m),
                           red(evaluate(coords[3:], theta), m), h, m)

    def draw_c():
        return cmat([rng.randrange(m) for _ in range(6)])

    def mul(v, w):
        a, b = v
        c, d = w
        return red(a*c+i*b*d, m), red(a*d+b*c, m)

    # For v=a+bk, v/tau(v) = v^2/(a^2-i b^2). A unit determinant is
    # sufficient to invert the latter by adjugate, across the entire modulus.
    while True:
        a, b = draw_c(), draw_c()
        norm = red(a*a-i*b*b, m)
        det = int(norm.det())
        if gcd(det, m) == 1:
            break
    inv = red(norm.adjugate()*pow(det, -1, m), m)
    base = red((a*a+i*b*b)*inv, m), red(2*a*b*inv, m)
    w = identity, zero
    for digit in bin(exponent)[2:]:
        w = mul(w, w)
        if digit == '1':
            w = mul(w, base)

    # w=x+yk has norm one. On a field component of C, x=1 iff w=1,
    # since i y^2=x^2-1 and i is a unit. For a=x-1 solve a^2 z=a.
    a = red(w[0]-identity, m)
    z = PARI.matsolvemod(as_pari(red(a*a, m)), m, PARI.Col(list(map(int, a[:, 0]))))
    c = red(identity-a*cmat(list(map(int, z))), m)
    assert red(c*c-c, m) == zero and red(c*a, m) == zero
    eps = red(c*(identity-bar*c*bar), m)
    conjugate = red(bar*eps*bar, m)
    assert red(eps*conjugate, m) == zero
    e = red(eps+conjugate, m)[:3, :3]
    lam = red(i*(eps-conjugate), m)[:3, :3]
    assert red(e*e-e, m) == zeros(3) and red(lam*lam-h*e, m) == zeros(3)
    # Coefficient lattice of the odd part after clearing the denominator m.
    hn = PARI.mathnf(as_pari((m*identity).row_join(eps)))
    index = m**6 // int(hn.matdet())
    return e, lam, index


def at(a, y, r):
    return sum(int(a[k, 0])*y**k for k in range(3)) % r


def check():
    p, q = 59, 83
    m, t = p*q, 2017
    exponent = (m-1)*lcm(*range(1, 8))
    assert [(gcd(exponent, r-1), gcd(exponent, r+1)) for r in (p, q)] == [(2, 60), (2, 84)]
    f = lambda y: y**3-t*y*y-(t+3)*y-1
    for v, ranks in [((0, 1, 2), (1, 1)), ((1, 0, 1), (3, 1))]:
        theta, h = marker(t, m, v)
        e, lam, index = select(m, theta, h, exponent, 71)
        for r, rank in zip((p, q), ranks):
            roots = [y for y in range(r) if f(y) % r == 0]
            assert len(roots) == 3
            count = 0
            for y in roots:
                a, support, s = at(h, y, r), at(e, y, r), at(lam, y, r)
                assert support == int(pow(a, (r-1)//2, r) == 1)
                count += support
                if support:
                    assert s*s % r == a and pow(s, (r-1)//2, r) == r-1
                else:
                    assert s == 0
            assert count == rank
        assert index == p**ranks[0]*q**ranks[1]
        if ranks == (1, 1):
            y = int((theta*e).trace()) % m
            assert f(y) % m == 0
            print(f'{m}, sheet ranks {ranks}: overorder index {index}, Shanks root {y}')
        else:
            g = gcd(int(e.trace())-1, m)
            assert g == q
            print(f'{m}, sheet ranks {ranks}: overorder index {index}, trace gcd {g}')
    _, _, bad = select(m, theta, h, lcm(58, 60, 82, 84), 71)
    assert bad == 1
    print(f'both split-sheet groups killed: overorder index {bad}')


if __name__ == '__main__':
    check()
