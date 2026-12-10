"""Exact fixtures for the prime-center, relative-norm and tower constructions.

Run: python3 checks/2026-12-06-prime-center-descent.py
Standard library. The finite bottom conic solver enumerates its fiber instead of
implementing the published asymptotically fast base algorithm. No prime factors
are inputs to the simultaneous-norm or tower solver in these fixtures.
"""
from collections import Counter
from math import gcd, isqrt, prod
from random import Random


class Zmod:
    def __init__(self, n):
        self.n = n
        self.zero, self.one = 0, 1
        self.sqrts = [[] for _ in range(n)]
        for x in range(n):
            self.sqrts[x*x % n].append(x)

    def add(self, a, b): return (a+b) % self.n
    def neg(self, a): return -a % self.n
    def mul(self, a, b): return a*b % self.n
    def inv(self, a): return pow(a, -1, self.n)
    def unit(self, a): return gcd(a, self.n) == 1
    def rnd(self, rng): return rng.randrange(self.n)

    def fiber(self, k, m):
        return [(x, y) for y in range(self.n)
                for x in self.sqrts[(m+k*y*y) % self.n]]


class Quad:
    def __init__(self, base, d):
        self.r, self.d = base, d
        self.zero = self.embed(base.zero)
        self.one = self.embed(base.one)

    def embed(self, a): return a, self.r.zero
    def rnd(self, rng): return self.r.rnd(rng), self.r.rnd(rng)
    def add(self, a, b): return self.r.add(a[0], b[0]), self.r.add(a[1], b[1])
    def neg(self, a): return self.r.neg(a[0]), self.r.neg(a[1])
    def bar(self, a): return a[0], self.r.neg(a[1])

    def mul(self, a, b):
        p, s, d = self.r.mul, self.r.add, self.d
        return s(p(a[0], b[0]), p(d, p(a[1], b[1]))), s(p(a[0], b[1]), p(a[1], b[0]))

    def norm(self, a): return self.mul(a, self.bar(a))[0]
    def unit(self, a): return self.r.unit(self.norm(a))
    def inv(self, a): return self.mul(self.embed(self.r.inv(self.norm(a))), self.bar(a))


def mix(E, a, rng):
    while True:
        u = E.rnd(rng)
        if E.unit(u):
            return E.mul(a, E.mul(u, E.inv(E.bar(u))))


def loose(S, k, m, rng):
    R = S.r
    mi = S.inv(m)
    def B(x, y): return S.mul(mi, S.mul(x, y))[1]
    while True:
        y = S.rnd(rng)
        T = S.mul(k, S.mul(mi, S.mul(y, y)))[1]
        if not R.unit(T):
            continue
        while True:
            l, v = S.rnd(rng), S.rnd(rng)
            f = B(l, l)
            det = R.add(R.mul(l[0], v[1]), R.neg(R.mul(l[1], v[0])))
            if R.unit(f) and R.unit(det):
                break
        fi = R.inv(f)
        v = S.add(v, S.neg(S.mul(S.embed(R.mul(B(l, v), fi)), l)))
        assert B(l, v) == R.zero
        s, t = solve(R, R.neg(R.mul(B(v, v), fi)), R.mul(T, fi), rng)
        x = S.add(S.mul(l, S.embed(s)), S.mul(v, S.embed(t)))
        h, imag = S.mul(mi, S.add(S.mul(x, x), S.neg(S.mul(k, S.mul(y, y)))))
        assert imag == R.zero
        if R.unit(h):
            return x, y, h


def solve(S, k, m, rng):
    if isinstance(S, Zmod):
        return rng.choice(S.fiber(k, m))
    R = S.r
    x, y, h = loose(S, k, m, rng)
    c = R.inv(h)
    a, b, j = loose(S, S.embed(c), k, rng)
    u, v = solve(R, c, R.inv(j), rng)
    C = Quad(S, S.embed(c))
    ab = C.mul((a, b), (S.embed(u), S.embed(v)))
    assert C.norm(ab) == k
    while True:
        a, b = mix(C, ab, rng)
        if S.unit(b):
            break
    bi = S.inv(b)
    K = Quad(S, k)
    out = mix(K, K.mul((x, y), (S.mul(a, bi), bi)), rng)
    assert K.norm(out) == m
    return out


class Multi:
    """Diagonal monomial basis; mask g flips generators selected by g."""
    def __init__(self, n, d):
        self.n, self.r, self.D = n, Zmod(n), 1 << len(d)
        self.rad = [prod(x for i, x in enumerate(d) if e >> i & 1) % n
                    for e in range(self.D)]
        self.one = (1,) + (0,) * (self.D-1)
        self.zero = (0,) * self.D

    def add(self, a, b): return tuple((x+y) % self.n for x, y in zip(a, b))
    def scale(self, c, a): return tuple(c*x % self.n for x in a)
    def act(self, g, a):
        return tuple((-x if (e&g).bit_count() % 2 else x) % self.n
                     for e, x in enumerate(a))

    def mul(self, a, b):
        z = [0] * self.D
        for e, x in enumerate(a):
            for f, y in enumerate(b):
                z[e^f] += self.rad[e&f]*x*y
        return tuple(x % self.n for x in z)

    def inv(self, a):
        num, den = self.one, a
        for i in range(self.D.bit_length()-1):
            t = self.act(1 << i, den)
            num, den = self.mul(num, t), self.mul(den, t)
        assert den[1:] == self.zero[1:]
        return self.scale(pow(den[0], -1, self.n), num)

    def norm(self, g, a): return self.mul(a, self.act(g, a))
    def put(self, e, a, b):
        z = [0] * self.D
        z[0], z[e] = a, b
        return tuple(z)


def simultaneous(K, targets, rng):
    # Fixture basis: standard coordinate flips, all prescribed. No hidden lift.
    I = [1 << j for j in range(K.D.bit_length()-1)]
    for i in I:
        assert K.act(i, targets[i]) == targets[i]
        for j in I:
            assert K.norm(j, targets[i]) == K.norm(i, targets[j])
    coeff = [K.one]
    for i in I:
        coeff.extend([K.mul(targets[i], K.inv(K.act(i, z))) for z in coeff])
    if any(coeff[g] != a for g, a in targets.items()):
        raise ValueError('failed redundant target')
    while True:
        u = tuple(rng.randrange(K.n) for _ in range(K.D))
        L = K.zero
        for h in range(K.D):
            if h.bit_count() % 2 == 0:
                L = K.add(L, K.mul(coeff[h], K.act(h, u)))
        try:
            inv = K.inv(K.norm(1, L))
        except ValueError:
            continue
        c = K.mul(targets[1], inv)
        assert c[1:] == K.zero[1:]
        e = K.D-1
        v = rng.choice(K.r.fiber(K.rad[e], c[0]))
        return K.mul(L, K.put(e, *v))


def primes():
    l, m, N = 73, 97, 101*113
    H = isqrt(N)
    assert H//2 < l < m <= H and pow(49, 2, m) == l and pow(43, 2, l) == m % l
    x, y, z = 47, 3, 4
    assert x*x == l*y*y + m*z*z and x*x < 2*l*m and y*y < 2*m and z*z < 2*l
    d, t = 16*l, 25*m
    for u in [a for a in range(N) if a*a % N == d*l % N]:
        for v in [a for a in range(N) if a*a % N == t*m % N]:
            scale = pow(v*z, -1, N) * t % N
            X, Y = scale*x % N, scale*u*pow(d, -1, N)*y % N
            assert (X*X-d*Y*Y) % N == t % N
    print('half-window 73,97: 47^2=73*3^2+97*4^2; all masks transport')


def shared():
    rng = Random(20261206)
    K = Multi(77, (3, 6, -1))
    secret = (2, 3, 5, 1, 0, 4, 2, 6)
    K.inv(secret)
    targets = {g: K.norm(g, secret) for g in (1, 2, 4, 7)}
    X = simultaneous(K, targets, rng)
    assert all(K.norm(g, X) == a for g, a in targets.items())
    bad = {**targets, 7: K.scale(-1, targets[7])}
    assert all(K.norm(j, a) == K.norm(i, b) for i, a in bad.items() for j, b in bad.items())
    try:
        simultaneous(K, bad, rng)
    except ValueError as exc:
        assert str(exc) == 'failed redundant target'
    else:
        raise AssertionError('pair consistency missed an even relation')
    third = Counter()
    hidden = K.norm(3, secret)
    ratios = set()
    Xi = K.inv(secret)
    joint = K.r.fiber(K.rad[7], 1)
    for a, b in joint:
        Z = K.mul(X, K.put(7, a, b))
        assert all(K.norm(g, Z) == norm for g, norm in targets.items())
        norm = K.norm(3, Z)
        third[norm] += 1
        if norm == hidden:
            ratio = K.mul(Z, Xi)
            assert ratio[1:] == K.zero[1:]
            ratios.add(ratio[0])
    assert len(joint) == 80 and len(third) == 20 and set(third.values()) == {4}
    assert ratios == {1, 34, 43, 76}
    assert {gcd(w-1, 77) for w in ratios} == {1, 7, 11, 77}
    print('four simultaneous norms: 80 completions; fifth norm: 20 fibers of size four; mixed gcds 7,11')
    print('inconsistent redundant norm rejected despite all pairwise tests passing')
    # Deliberately zero unrandomized Hilbert-90 parameter: alpha=2, beta=-2.
    J = Multi(49, (3, 6))
    hard = {1: J.scale(2, J.one), 2: J.scale(-2, J.one)}
    W = simultaneous(J, hard, rng)
    assert all(J.norm(g, W) == a for g, a in hard.items())
    print('opposite prescribed norms 2,-2 solved modulo 49')


def tower():
    rng = Random(20261207)
    R = Zmod(77)
    S = Quad(R, 3)
    rad = (2, 1)
    assert S.unit(rad)
    B = Quad(S, rad)
    k, m = ((2, 1), (1, 0)), ((4, 3), (0, 1))
    assert B.unit(k) and B.unit(m)
    x, y = solve(B, k, m, rng)
    assert Quad(B, k).norm((x, y)) == m
    print('rank-four coefficient tower: exact nonscalar norm target attained')


if __name__ == '__main__':
    primes()
    shared()
    tower()
