"""Exact inert three-term graph checks in F_q[t]/(t^3-t-b); stdlib only.
Run python3 checks/inert_singer_graph.py. Known small primes are diagnostics.
"""
from collections import Counter
from itertools import product
from math import gcd


ZERO = (0, 0, 0)
ONE = (1, 0, 0)


def prime_divisors(n):
    s = 2
    while s*s <= n:
        if n % s == 0:
            yield s
            while n % s == 0:
                n //= s
        s += 1
    if n > 1:
        yield n


class Cubic:
    def __init__(self, q):
        self.q = q
        values = {(x**3-x) % q for x in range(q)}
        self.b = next(i for i in range(q) if i not in values)
        self.h = h = q*q+q+1
        divisors = tuple(prime_divisors(h))
        for v in product(range(q), repeat=3):
            if v == ZERO:
                continue
            g = self.power(v, q-1)
            if all(self.power(g, h//s) != ONE for s in divisors):
                break
        self.T = [ONE]
        for _ in range(1, h):
            self.T.append(self.mul(self.T[-1], g))
        self.squares = {self.mul(v, v) for v in product(range(q), repeat=3)}

    def mul(self, x, y):
        u, v, w = x
        i, j, k = y
        a = v*k+w*j
        b = w*k
        return ((u*i+self.b*a) % self.q,
                (u*j+v*i+a+self.b*b) % self.q,
                (u*k+v*j+w*i+b) % self.q)

    def power(self, v, n):
        z = ONE
        while n:
            if n & 1:
                z = self.mul(z, v)
            n //= 2
            if n:
                v = self.mul(v, v)
        return z

    def add(self, x, y, constant=0):
        q = self.q
        return ((constant+x[0]+y[0]) % q, (x[1]+y[1]) % q, (x[2]+y[2]) % q)

    def sign(self, z):
        return 0 if z == ZERO else (1 if z in self.squares else -1)

    def graph(self, i, e):
        return self.add(self.T[i], self.T[e*i % self.h], 1)


def check_lines(F):
    h, q = F.h, F.q
    D = {i for i in range(h) if F.graph(i, q+1) == ZERO}
    neg = {-i % h for i in D}
    differences = Counter((i-j) % h for i in D for j in D if i != j)
    assert differences == dict.fromkeys(range(1, h), 1)
    for e in range(h):
        actual = {i for i in range(h) if F.graph(i, e) == ZERO}
        g, t = gcd(h, e+q*q), gcd(h, e+q)
        first = {i for i in D if i*g % h == 0}
        second = {i for i in neg if i*t % h == 0}
        assert actual == first | second
        for n, order in ((len(first), g), (len(second), t)):
            assert n*(n-1) <= order-1


def check_slopes(F, p, j):
    h, q = F.h, F.q
    e = p*q-q**j
    direct = Counter(F.sign(F.graph(i, e)) for i in range(h))
    for k, m in ((1, 1), (2, 3), (3, 2)):
        a = m-k*(j == 2)
        B = k*p-m*q-k*(j == 1)-a
        g = gcd(k, h)
        reduced = Counter()
        for coset in range(g):
            c, ce = F.T[coset], F.T[e*coset % h]
            for l, x in enumerate(F.T):
                # y=x^q and x^(-a)y^B are evaluated in the actual cubic field.
                xk = F.power(x, k)
                xa = F.T[-a*l % h]
                yB = F.T[(q*l % h)*B % h]
                z = F.add(F.mul(c, xk), F.mul(ce, F.mul(xa, yB)), 1)
                reduced[F.sign(z)] += 1
        assert reduced == {s: g*n for s, n in direct.items()}


def check_random_coefficient(F, e):
    q, h = F.q, F.h
    fibers = Counter(F.mul(F.add(ONE, u), F.T[-e*i % h]) for i, u in enumerate(F.T))
    assert max(fibers.values()) <= 3*q
    total = 0
    for c in product(range(q), repeat=3):
        score = sum(F.sign(F.add(u, F.mul(c, F.T[e*i % h]), 1)) for i, u in enumerate(F.T))
        total += score*score
    assert total == q**3*sum(n*n for n in fibers.values())-h*h


def main():
    for q in (5, 7, 11, 13, 17, 19):
        F = Cubic(q)
        check_lines(F)
        for p in (5, 7, 11, 13, 17, 19, 23, 29, 31):
            if p != q and q < 2*p and p < 2*q:
                for j in (1, 2):
                    check_slopes(F, p, j)
        if q == 7:
            check_random_coefficient(F, 11*q-q*q)
        print(f'q={q}: exact zero formula for all {F.h} exponents; both local orientations')


if __name__ == '__main__':
    main()
