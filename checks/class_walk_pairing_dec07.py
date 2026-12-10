"""Finite controls for log/2026-12-07-class-walk-and-elliptic-pairing.md.

Run: python3 checks/class_walk_pairing_dec07.py (standard library, Python >=3.8).
N=391, split prime 5, block size 4: F(2)=119, gcd=17. The two nodal
curves have discriminant valuations 1 and 2 at both primes of N.
"""
from fractions import Fraction
from math import gcd
from platform import python_version


def reduce_form(d, a, b):
    """Proper reduced form and twice the real coordinate of its shortest vector."""
    c, rem = divmod(b*b-d, 4*a)
    assert not rem
    x, y = 2*a, b  # twice the real coordinates of the moving basis
    while True:
        t = (b+a-1)//(2*a)
        b, c, y = b-2*a*t, c-b*t+a*t*t, y-t*x
        if a < c or (a == c and b >= 0):
            return (a, b, c), x
        a, b, c, x, y = c, -b, a, y, -x


def class_walk(n, ell=5, block=4):
    d = -n
    b = next(b for b in range(1, 2*ell, 2) if (b*b-d) % (4*ell) == 0)
    a = ell
    roots = {0: 1}
    classes = {}
    # Exact prime powers only for this short fixture. Each lift represents C^e.
    for e in range(1, 2*block*block+1):
        classes[e], x = reduce_form(d, a, b)
        if not e % 2:
            i = e//2
            roots[i] = x*pow(2*ell**i, -1, n) % n
            assert roots[i]**2 % n == classes[e][0] % n
        c = (b*b-d)//(4*a)
        b += 2*a*((-c*pow(b, -1, ell)) % ell)
        a *= ell

    f = [1]  # ascending coefficients; schoolbook at block size four
    for w in dict.fromkeys(roots[i] for i in range(block)):
        f = [(x-w*y) % n for x, y in zip([0]+f, f+[0])]
    i, j = 1, 2*block
    value = sum(c*roots[j]**k for k, c in enumerate(f)) % n
    factor = gcd(value, n)
    assert classes[2*i] == classes[2*j] and classes[j-i] == (10, 3, 10)
    assert 1 < factor < n and not n % factor
    print('baby roots:', [roots[i] for i in range(block)])
    print('F coefficients:', f, 'F(%d):' % roots[j], value, 'gcd:', factor)

    projective = set()
    for t in range(25):
        a, b, c = 5+3*t+20*t*t, 3+40*t, 20
        assert reduce_form(d, a, b)[0] == classes[1]
        if gcd(a, n) == 1:
            lift = b+2*a*((-c*pow(b, -1, a)) % a)
            form, x = reduce_form(d, a*a, lift)
            w = x*pow(2*a, -1, n) % n
            projective.add((form[0], min(w, n-w)))
    assert projective == {(4, 117)}
    print('pencil unit outputs up to sign:', projective)
    return factor


def discriminant(a, b, c):
    # y^2 = x^3 + a*x^2 + b*x + c
    return 16*(a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c)


def pairing_controls(n, known_factor):
    d, u = -n, 3
    for s, expected in ((1, 1), (d, 2)):
        v, w = -d*(u+d), d*s*s
        assert d**3+u*d*d+v*d+w == w  # x=0 and x=D both give y=s*sqrt(D)
        assert gcd(16*(u*u-3*v), n) == 1  # c4 is a unit
        assert gcd(v, n) == gcd(3*d*d+2*u*d+v, n) == n  # both at the node
        delta = discriminant(u, v, w)
        order = 0
        while delta % n == 0:
            delta //= n
            order += 1
        assert gcd(delta, n) == 1 and order == expected
        xdiff = Fraction(4*s*s, d)-d-u
        print('common I_n index:', order, 'x(P-Q):', xdiff,
              'denominator gcd:', gcd(xdiff.denominator, n))

    # Only now use the independently found divisor to verify the tangent types.
    p, q = known_factor, n//known_factor
    assert {pow(u, (r-1)//2, r) == 1 for r in (p, q)} == {True, False}
    # Positive control: the mixed support is deliberately present in x(Q)=17.
    h = 17
    v = (3*d-h**3-u*h*h)//h
    assert h**3+u*h*h+v*h+d == 4*d
    assert gcd(discriminant(u, v, d), n) == 1
    xdiff = Fraction(9*d, h*h)-u-h
    assert gcd(xdiff.denominator, n) == gcd(h, n) == h
    print('good-reduction mixed control: x(P-Q) =', xdiff)


if __name__ == '__main__':
    print('Python', python_version())
    n = 391
    pairing_controls(n, class_walk(n))
