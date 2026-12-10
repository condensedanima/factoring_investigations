"""Run: python3 checks/signed_cofactor_values.py (Python 3, standard library).
At 19*23, -psi_N(1)=284 and the divided cofactor derivative at x=2 is 224;
the same formula vanishes at the branch x=0. Includes an irreducible quadratic
resultant branch and the order-three theta comparator, not a factorer.
"""
from functools import cache
from math import gcd
from platform import python_version


class Quotient:
    """R[x]/(x^2-ux-v); scalar computations use the constant subring."""
    one = (1, 0)
    zero = (0, 0)

    def __init__(self, n, u=0, v=0):
        self.n, self.u, self.v = n, u, v

    def add(self, a, b):
        return ((a[0]+b[0]) % self.n, (a[1]+b[1]) % self.n)

    def scale(self, a, k):
        return (a[0]*k % self.n, a[1]*k % self.n)

    def mul(self, a, b):
        c = a[1]*b[1]
        return ((a[0]*b[0]+self.v*c) % self.n,
                (a[0]*b[1]+a[1]*b[0]+self.u*c) % self.n)

    def power(self, a, k):
        x = self.one
        while k:
            if k & 1:
                x = self.mul(x, a)
            k >>= 1
            if k:
                a = self.mul(a, a)
        return x

    def charpoly(self, a):
        z, w = a
        return ((z*z+self.u*z*w-self.v*w*w) % self.n, -(2*z+self.u*w) % self.n, 1)


def division(A, x, b=1):
    """psi_j for odd j and psi_j/(2y) for even j; no coordinate inversions."""
    add, power, mul, scale = A.add, A.power, A.mul, A.scale
    x2 = mul(x, x)
    f = mul(x, add(x2, (b, 0)))
    y4 = scale(mul(f, f), 16)  # (2y)^4
    p3 = add(add(scale(power(x2, 2), 3), scale(x2, 6*b)), (-b*b, 0))
    p4 = scale(add(add(add(power(x2, 3), scale(power(x2, 2), 5*b)),
                       scale(x2, -5*b*b)), (-b**3, 0)), 2)
    start = (A.zero, A.one, A.one, p3, p4)

    @cache
    def d(k):
        if k < len(start):
            return start[k]
        m = k//2
        if k % 2:
            a = mul(d(m+2), power(d(m), 3))
            c = mul(d(m-1), power(d(m+1), 3))
            if m % 2:
                c = mul(y4, c)
            else:
                a = mul(y4, a)
            return add(a, scale(c, -1))
        z = add(mul(d(m+2), power(d(m-1), 2)), scale(mul(d(m-2), power(d(m+1), 2)), -1))
        return mul(d(m), z)
    return d


def vd(n, k, w):
    A = Quotient(n)
    d = division(A, (w, 0))
    return d(2*k)[0]*pow(d(k)[0], -4, n) % n


def run():
    p, q = 19, 23
    n = p*q
    A = Quotient(n)
    k4 = -division(A, (1,0))(n)[0] % n
    deriv = -vd(n, n, 2) % n
    assert (k4, deriv) == (284, 224)
    assert -vd(n, n, 0) % n == 0
    for r, s in ((p,q), (q,p)):
        C = Quotient(r)
        assert k4 % r == division(C, (1,0))(s)[0]
        assert deriv % r == vd(r, s, 2)
        assert vd(r, s, 0) == s % r
    for r, s in ((p,q), (q,p)):
        # An algebra of degree two always has r^2 equal to the identity on its
        # geometric roots; include a nonsquare quadratic and a nonreduced one.
        for u, v in ((1,1), (0,-1), (2,-1)):
            C, D = Quotient(n,u,v), Quotient(r,u,v)
            X = (0,1)
            a = C.scale(division(C,X)(n), -1)
            assert tuple(z % r for z in C.charpoly(a)) == D.charpoly(division(D,X)(s))
        # Individual signed 3-torsion readout at a *formal* Kummer root.
        # The first criterion y^2 its being square in F_{r^2} need not match.
        b = 1
        C = Quotient(r, 0, -1)
        i = (0,1)
        w = next(( (k,j) for k in range(r) for j in range(r)
                   if division(C, (k,j), b)(3) == C.zero ))
        d = division(C,w,b)
        assert d(s) != C.zero and gcd(C.charpoly(d(s))[0], r) == 1
        U = C.scale(C.add(C.power(w, 3), w),4)
        true_sign = 1 if s%3==1 else -1
        defect = -1 if r%3==1 else 1
        assert d(s) == C.scale(C.power(U,(s*s-1)//6), true_sign)
        assert C.power(U,(r*r-1)//6) == (defect % r,0)
        assert C.scale(C.power(U,(n*n-1)//6), true_sign*defect) == d(s)
    print(f'Python {python_version()}; N={n}: signed 4-torsion value {k4}, divided derivative {deriv}; '
          'branch value 0, both local resultants and theta masks matched.')


if __name__ == '__main__':
    run()
