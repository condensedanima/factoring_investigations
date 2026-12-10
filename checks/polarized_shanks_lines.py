"""CPython 3.14, standard library. Run python3 checks/polarized_shanks_lines.py.
At N=11*41 and t=376 the public trace decoder returns 42 factors, 36 roots,
and three eigenlines. Nine scalar divisions of the eigenline are the nine
Shanks roots. Factors are used only to generate the exhaustive test inputs.
"""
from collections import Counter
from itertools import product
from math import gcd
from platform import python_version

from planted_kummer_power_readout import inv, mul, power


class Cubic:
    """Eisenstein-coefficient Shanks quotient; triples store 1,T,T^2."""

    def __init__(self, n, t):
        self.n, self.t = n, t
        self.zero = ((0, 0),) * 3
        self.one = self.scalar((1, 0))
        self.omega = self.scalar((0, 1))
        self.T = ((0, 0), (1, 0), (0, 0))
        # sigma(T)=-1/(1+T)=T^2-(t+1)T-2 in this presentation.
        self.image = (((-2) % n, 0), ((-t-1) % n, 0), (1, 0))
        self.image2 = self.mul(self.image, self.image)

    @staticmethod
    def scalar(x):
        return (x, (0, 0), (0, 0))

    def add(self, x, y):
        return tuple(((a+c) % self.n, (b+d) % self.n)
                     for (a, b), (c, d) in zip(x, y))

    def scale(self, x, k):
        return tuple(mul(v, k, self.n) for v in x)

    def mul(self, x, y):
        n = self.n
        coeff = [[0, 0] for _ in range(5)]
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                c, d = mul(a, b, n)
                coeff[i+j][0] += c
                coeff[i+j][1] += d
        for k in (4, 3):
            for j, v in enumerate((1, self.t+3, self.t)):
                for h in (0, 1):
                    coeff[k-3+j][h] += v*coeff[k][h]
        return tuple((a % n, b % n) for a, b in coeff[:3])

    def sig(self, x):
        return self.add(self.scalar(x[0]), self.add(self.scale(self.image, x[1]),
                                                    self.scale(self.image2, x[2])))

    def inverse(self, x):
        z = self.mul(self.sig(x), self.sig(self.sig(x)))
        norm = self.mul(x, z)
        assert norm == self.scalar(norm[0])
        return self.scale(z, inv(norm[0], self.n))

    def trace(self, x):
        value = self.add(x, self.add(self.sig(x), self.sig(self.sig(x))))
        assert value == self.scalar(value[0])
        return value[0]

    def resolvent(self):
        w = (0, 1)
        w2 = mul(w, w, self.n)
        a, b = self.sig(self.T), self.sig(self.sig(self.T))
        u = self.add(self.T, self.add(self.scale(a, w2), self.scale(b, w)))
        ubar = self.add(self.T, self.add(self.scale(a, w), self.scale(b, w2)))
        return self.mul(u, self.inverse(ubar))

    def decode(self, s):
        d = self.mul(self.sig(s), self.inverse(s))
        e0 = None
        for j in range(3):
            u = self.scale(d, power((0, 1), (-j) % 3, self.n))
            e = self.scale(self.add(self.one, self.add(u, self.mul(u, u))),
                           (pow(3, -1, self.n), 0))
            assert self.mul(e, e) == e
            if j == 0:
                e0 = e
            c, imag = self.trace(e)
            assert imag == 0
            for k in range(4):
                g = gcd(c-k, self.n)
                if 1 < g < self.n:
                    return 'factor', g
        if self.trace(e0) == (1, 0):
            y, imag = self.trace(self.mul(e0, self.T))
            assert imag == 0 and (y**3-self.t*y*y-(self.t+3)*y-1) % self.n == 0
            return 'root', y
        return 'eigenline', d[0]


def local_lines(r, t):
    roots = [z for z in range(r) if (z**3-t*z*z-(t+3)*z-1) % r == 0]
    assert len(roots) == 3
    for a, b in product(range(3), repeat=2):
        coeff = [[0, 0] for _ in range(3)]
        for i, k in enumerate((0, a, b)):
            z, u, v = (roots[(i+j) % 3] for j in range(3))
            weight = power((0, 1), k, r)
            for j, c in enumerate((u*v, -u-v, 1)):
                scale = c*pow((z-u)*(z-v), -1, r)
                for h in (0, 1):
                    coeff[j][h] = (coeff[j][h]+weight[h]*scale) % r
        yield coeff


def run():
    p, q, t = 11, 41, 376
    n = p*q
    A = Cubic(n, t)
    assert A.sig(A.image2) == A.mul(A.sig(A.image), A.sig(A.image))
    assert A.sig(A.sig(A.image)) == A.T
    g = A.resolvent()
    assert A.sig(g) == A.scale(g, power((0, 1), 2, n))
    g3 = A.mul(A.mul(g, g), g)
    assert g3 == A.scalar(g3[0])
    counts, roots_found, divisions = Counter(), set(), set()
    for l, r in product(local_lines(p, t), local_lines(q, t)):
        s = tuple(tuple(x+p*((y-x)*pow(p, -1, q) % q) for x,y in zip(c,d))
                  for c,d in zip(l,r))
        cube = A.mul(A.mul(s, s), s)
        assert cube == A.one
        kind, value = A.decode(s)
        counts[kind] += 1
        if kind == 'root':
            roots_found.add(value)
        d = A.mul(A.mul(A.sig(s), A.inverse(s)), A.inverse(g))
        if d == A.scalar(d[0]):
            assert mul(power(d[0], 3, n), g3[0], n) == (1, 0)
            divisions.add(d[0])
    assert counts == {'factor': 42, 'root': 36, 'eigenline': 3}
    assert len(roots_found) == len(divisions) == 9
    print(f'Python {python_version()}; N={n}, t={t}: 42 factors, 36 roots, 3 eigenlines; 9 scalar divisions.')


if __name__ == '__main__':
    run()
