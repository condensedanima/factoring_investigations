"""Quartic-tower cofactor and primitive 3-torsion controls (Python 3, stdlib).

Run: python3 checks/semisimple_kummer_cofactor.py
Checks both fibers on 16 coordinates per input; expected gap squares are 16
and 256, and the signed 3-torsion lift gives gcd 19 at 437. Trial search for
the tiny fixture's norm solution is not the asymptotic modular-conic algorithm.
"""
from math import gcd, isqrt
from platform import python_version


class Tower:
    """(Z/n)[i,Z]/(i^2+1,Z^2-h), coefficient order 1,i,Z,iZ."""

    one = (1, 0, 0, 0)
    zero = (0, 0, 0, 0)

    def __init__(self, n, h):
        self.n = n
        self.h = h

    def add(self, x, y):
        return tuple((a + b) % self.n for a, b in zip(x, y))

    def sub(self, x, y):
        return tuple((a - b) % self.n for a, b in zip(x, y))

    def mul(self, x, y):
        a, b, c, d = x
        e, f, g, k = y
        u, v = self.h
        t, w = c*g-d*k, c*k+d*g
        return tuple(s % self.n for s in (
            a*e-b*f+u*t-v*w, a*f+b*e+u*w+v*t,
            a*g-b*k+c*e-d*f, a*k+b*g+c*f+d*e))

    def pow(self, x, m):
        y = self.one
        while m:
            if m & 1:
                y = self.mul(y, x)
            x = self.mul(x, x)
            m >>= 1
        return y

    def kappa(self, x):
        a, b, c, d = x
        return a, b, -c % self.n, -d % self.n

    def kummer(self, m, u):
        # y^2 = x^3+x, finite nonzero starting Kummer coordinate u.
        def dbl(P):
            x, z = P
            a, b = self.mul(x, x), self.mul(z, z)
            k = self.sub(a, b)
            t = self.mul(self.mul(x, z), self.add(a, b))
            return self.mul(k, k), tuple(4*s % self.n for s in t)

        def add(P, Q):
            x, z = P
            y, w = Q
            a = self.sub(self.mul(x, y), self.mul(z, w))
            b = self.sub(self.mul(x, w), self.mul(y, z))
            return self.mul(a, a), self.mul(u, self.mul(b, b))

        P, Q = (self.one, self.zero), (u, self.one)
        for bit in bin(m)[2:]:
            S = add(P, Q)
            P, Q = (dbl(P), S) if bit == '0' else (S, dbl(Q))
        return P

    def same_projective(self, P, Q):
        P, Q = (tuple(tuple(c % self.n for c in w) for w in T) for T in (P, Q))
        return (P != (self.zero, self.zero) and Q != (self.zero, self.zero)
                and self.mul(P[0], Q[1]) == self.mul(P[1], Q[0]))


def tiny_norm_solution(n):
    roots = {x*x % n: x for x in range(n)}
    for v in range(n):
        if (u := roots.get((-1-v*v) % n)) is not None:
            return u, v
    raise AssertionError('no fixture norm solution')


def public_value(n, h, w):
    A = Tower(n, h)
    return A.kummer(n, A.kappa(w))


def main():
    print('Python', python_version())
    for p, q, fixed_h in ((19, 23, None), (43, 59, (1, 1))):
        n = p*q
        h = fixed_h or tiny_norm_solution(n)
        if not fixed_h:
            assert (h[0]**2 + h[1]**2 + 1) % n == 0
        for r in (p, q):
            assert pow(sum(x*x for x in h), (r-1)//2, r) == r-1
        for t in range(16):
            w = (t, t*t+1, 1, t+2)
            P = public_value(n, h, w)
            for r in (p, q):
                A = Tower(r, h)
                wr = tuple(x % r for x in w)
                assert A.pow(wr, r*r) == A.kappa(wr)
                assert A.same_projective(P, A.kummer(n//r, wr))
        c = (p-q)**2 % n
        assert c % p == q*q % p and c % q == p*p % q
        assert (isqrt(4*n+c)-isqrt(c))//2 == p
        print(f'N={n} h={h}: 16 cofactor values, 2 fibers; gap square={c}')

    n, a, b = 437, 23, 76
    assert (a*a-b*b+3) % n == (2*a*b) % n == 0
    assert (3*(-4)*((-4)**3+64)) % n == 0
    assert gcd(b, n) == 19
    print('primitive 3-torsion signed lift: gcd=19')


if __name__ == '__main__':
    main()
