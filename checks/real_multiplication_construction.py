"""Exact small controls for the real-multiplication note; Python 3, no packages.

The ideal kernel is computed without a list of prime factors. Powers are expanded
only for these small controls, not in the polynomial-bit window algorithm.
"""

from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import gcd, isqrt, lcm
import platform


def det(a):
    if not a:
        return 1
    return sum((-1)**j * x * det([row[:j] + row[j+1:] for row in a[1:]])
               for j, x in enumerate(a[0]))


def left_quaternion(a, b, c, d):
    return [[a, -b, -c, -d], [b, a, -d, c],
            [c, d, a, -b], [d, -c, b, a]]


def smith_factors(m):
    divisors = [1]
    for k in range(1, 5):
        minors = (det([[m[i][j] for j in js] for i in rows])
                  for rows in combinations(range(4), k)
                  for js in combinations(range(4), k))
        divisors.append(reduce(gcd, minors, 0))
    return [d // c for c, d in zip(divisors, divisors[1:])]


def bezout(a, b):
    if b == 0:
        return abs(a), 1 if a >= 0 else -1, 0
    g, u, v = bezout(b, a % b)
    return g, v, u - (a // b) * v


def hnf(gens):
    """Column HNF (h,0),(a,f) of a rank-two integer lattice."""
    index = reduce(gcd, (x*v-y*u for (x, y), (u, v) in combinations(gens, 2)), 0)
    f = t = 0
    for x, y in gens:
        f, u, v = bezout(f, y)
        t = u*t + v*x
    h = index // f
    return (h, 0), (t % h, f)


class Quadratic:
    """Pairs denote x+y*omega, omega=(1+sqrt(N))/2."""
    one = ((1, 0), (0, 1))

    def __init__(self, n):
        self.n = n
        self.c = (n-1)//4

    def mul(self, a, b):
        x, y = a
        z, w = b
        return x*z + self.c*y*w, x*w + y*z + y*w

    @staticmethod
    def bar(a):
        x, y = a
        return x+y, -y

    def inverse(self, a):
        x, y = self.bar(a)
        nm, _ = self.mul(a, (x, y))
        return Fraction(x, nm), Fraction(y, nm)

    def power(self, a, n):
        if n < 0:
            return self.power(self.inverse(a), -n)
        r = (1, 0)
        while n:
            if n % 2:
                r = self.mul(r, a)
            a = self.mul(a, a)
            n //= 2
        return r

    def principal(self, a):
        return hnf([a, self.mul(a, (0, 1))])

    def quotient(self, i, g):
        ng = g[0][0]*g[1][1]
        gens = [self.mul(a, self.bar(b)) for a in i for b in g]
        assert all(x % ng == y % ng == 0 for x, y in gens)
        return hnf([(x//ng, y//ng) for x, y in gens])

    def coprime_matrix(self, zs):
        starts = [self.principal(a) for z in zs for a in (z, self.bar(z))]
        base = set(starts) - {self.one}
        while True:
            for i, j in combinations(sorted(base), 2):
                g = hnf(i+j)
                if g != self.one:
                    base.difference_update((i, j))
                    base.update({g, self.quotient(i, g), self.quotient(j, g)} - {self.one})
                    break
            else:
                break
        rows = []
        for g in sorted(base):
            powers = []
            for k, current in enumerate(starts):
                e = 0
                while hnf(current+g) == g:
                    current = self.quotient(current, g)
                    e += 1
                starts[k] = current
                powers.append(e)
            rows.append([x-y for x, y in zip(powers[::2], powers[1::2])])
        assert set(starts) == {self.one}
        return rows


def kernel(rows, n):
    a = [list(map(Fraction, row)) for row in rows]
    pivots = []
    for j in range(n):
        r = len(pivots)
        k = next((k for k in range(r, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        a[r] = [x/a[r][j] for x in a[r]]
        for k in range(len(a)):
            if k != r:
                a[k] = [x-a[k][j]*y for x, y in zip(a[k], a[r])]
        pivots.append(j)
    for j in range(n):
        if j not in pivots:
            v = [Fraction(0)] * n
            v[j] = 1
            for k, p in enumerate(pivots):
                v[p] = -a[k][j]
            d = lcm(*(x.denominator for x in v))
            yield [int(d*x) for x in v]


def collapsed_unit(field, zs, e):
    unit = (1, 0)
    for z, exponent in zip(zs, e):
        w = field.mul(z, field.inverse(field.bar(z)))
        unit = field.mul(unit, field.power(w, 3*exponent))
    a, b = unit
    assert int(a) == a and int(b) == b and not int(b) % 2
    x, y = int(a)+int(b)//2, int(b)//2
    assert x*x-field.n*y*y == 1
    return x, y


def main():
    n = 77
    m = left_quaternion(8, 3, 2, 0)
    assert all(sum(x*y for x,y in zip(m[i],m[j])) == n*(i==j)
               for i,j in product(range(4), repeat=2))
    assert smith_factors(m) == [1, 1, n, n]

    # The nonunit determinant m0+theta uses only m0=ceil(sqrt(N)).
    # Its odd partner is not in the cyclic subgroup returned by the kernel.
    f = Quadratic(n)
    m0 = isqrt(n)+1
    row = (m0-1, 2)
    rows = f.coprime_matrix([row])
    es = list(kernel(rows, 1))
    assert es == [[1]]
    x, y = collapsed_unit(f, [row], es[0])
    u = isqrt((x+1)//2)
    assert (u, y//(2*u)) == (351, 40)
    assert (x, y) == (u*u+n*40**2, 2*u*40)
    assert gcd(x-1,n) == n and gcd(u-1,n) == 7

    # Two distinct oriented split primes and a dependent product;
    # a relation of zero angle must not pass the winding test.
    a, b = (9, 2), (11, 2)  # 10+theta and 12+theta
    menu = [a, b, f.mul(a,b)]
    relations = list(kernel(f.coprime_matrix(menu), 3))
    assert relations == [[-1, -1, 1]]
    assert collapsed_unit(f, menu, relations[0]) == (1, 0)

    # For this Gaussian coefficient box every unit lies on a Gaussian-unit
    # multiple of the real axis. The box includes non-torsion units.
    nn = 33
    hits = []
    for a,c in product(range(-23, 24), repeat=2):
        for b,d in product(range(-4, 5), repeat=2):
            r, s = a*a+c*c+nn*(b*b+d*d), 2*(a*b+c*d)
            if r*r-nn*s*s == 1:
                assert (a == b == 0 or c == d == 0)
                hits.append((a,b,c,d))
    assert len(hits) == 12 and (23,4,0,0) in hits
    print(f'CPython {platform.python_version()}; Smith(M)=(1,1,77,77)')
    print(f'N=77: nonunit menu -> ({x},{y}); half -> (351,40); gcd=7')
    print('three-row zero-angle kernel:', relations[0])
    print(f'N=33 Gaussian box: {len(hits)} units')


if __name__ == '__main__':
    main()
