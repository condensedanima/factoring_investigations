"""Target an opaque cofactor by CRT and exact two-dimensional reduction.

Run: python3 checks/adaptive_regev_construction.py --help
Inputs, operation budgets, controls and expected output: see the companion log.
Only the fixture builder sees primes of N. All factoring routines take N alone.
"""
import argparse
from dataclasses import dataclass
from functools import cache
from math import gcd, isqrt
from random import Random
from sys import version

import sympy


@cache
def primes_upto(B):
    return tuple(int(p) for p in sympy.primerange(2, B+1))


def fixture(bits, seed):
    rng = Random(0xA7CF0000 + 1000*bits + seed)

    def draw():
        a = rng.randrange(1 << (bits-1), 1 << bits)
        while True:
            a = int(sympy.nextprime(a))
            if a % 4 == 3:
                return a

    p, q = draw(), draw()
    while q == p:
        q = draw()
    N = p*q
    assert min(p, q) > N.bit_length()**6
    return N


def dyadic(N, slack=0):
    """Try all y=1 vectors in a public dyadic shell; no factors of N needed."""
    n, lo = N.bit_length(), isqrt(N)+1
    t = 1 << max(1, (n+3)//4-slack*(n.bit_length()-1))
    roots, mod = [1], 2
    while roots and mod < t*t:
        roots = [a for r in roots for a in (r, r+mod) if (a*a-N) % (2*mod) == 0]
        mod *= 2
    tried = 0
    for r in roots:
        for m in range(lo+(r-lo) % mod, isqrt(4*N)+1, mod):
            tried += 1
            v = (m*m-N)//mod
            y = isqrt(v)
            if y*y == v and 1 < m-t*y < N and (m-t*y)*(m+t*y) == N:
                return t, tried, (m, y, m-t*y)
    return t, tried, None


def matched_fixture(bits):
    """Counted-class positive control; never called by the factorer."""
    rng = Random(0xCF20 + bits)
    p = int(sympy.nextprime((1 << (bits-1)) + rng.randrange(1 << (bits-3))))
    while p % 4 != 3:
        p = int(sympy.nextprime(p))
    stride = 2 << ((2*bits+3)//4)
    q = (7 << (bits-3)) + rng.randrange(1 << (bits-4))
    q += (p-q) % stride
    while not sympy.isprime(q):
        q += stride
    assert q < 1 << bits and (q-p) % stride == 0
    return p*q


class Split(Exception):
    def __init__(self, factor, how, root=None):
        self.factor, self.how, self.root = factor, how, root


def unit(a, N):
    g = gcd(a, N)
    if 1 < g < N:
        raise Split(g, 'nonunit')
    return g == 1


def reduced(D, M, r):
    """Return (X,Y,R,r1) with X^2-DY^2=M R, r1^2=D modulo |R|.

    The lattice is reduced in X^2+D Y^2; carry its unimodular companion.
    The strict tie test keeps a half-integral projection from cycling.
    """
    a, b, c, d = M, 0, r, 1
    A, C, E = M*M, r*r+D, M*r
    while True:
        if A > C:
            a, b, c, d = c, d, a, b
            A, C = C, A
        if 2*abs(E) <= A:
            break
        u = (2*E+A)//(2*A)
        c, d = c-u*a, d-u*b
        C, E = C-2*u*E+u*u*A, E-u*A
    R = (a*a-D*b*b)//M
    h = ((a*c-D*b*d)//M) % abs(R)
    assert b and a*a-D*b*b == M*R and 3*R*R <= 4*D
    assert (h*h-D) % abs(R) == 0
    return a, b, R, h


@dataclass(frozen=True, slots=True)
class Partial:
    c: int
    h: int
    mask: int
    x: int


START = Partial(1, 0, 0, 1)


class Rows:
    """Normalize x^2 = c * product(selected signed bases) (mod N)."""
    def __init__(self, N, B):
        self.N = N
        self.base = (-1, *primes_upto(B))
        self.pivots, self.opaque = {}, {}
        self.full = self.pairs = self.deps = self.trivial = self.steps = 0
        self.targeted = 0

    def decompose(self, R):
        n = abs(R)
        mask, y = int(R < 0), 1
        for j in range(1, len(self.base)):
            p = self.base[j]
            if n == 1:
                break
            if n % p == 0:
                n //= p
                odd = True
                while n % p == 0:
                    n //= p
                    odd = not odd
                    if not odd:
                        y *= p
                if odd:
                    mask |= 1 << j
        if n > 1:
            v = isqrt(n)
            if v*v == n:
                y *= v
                n = 1
        return n, mask, y

    def common(self, a, b):
        m = a & b
        z = 1
        while m:
            bit = m & -m
            z *= self.base[bit.bit_length()-1]
            m -= bit
        return z % self.N

    def compose(self, a, x, b, y, denominator=1):
        return a ^ b, x*y*pow(self.common(a, b)*denominator, -1, self.N) % self.N

    def record(self, c, mask, x):
        if c == 1:
            self.full += 1
        elif c not in self.opaque:
            self.opaque[c] = mask, x
            return
        else:
            self.pairs += 1
            m, y = self.opaque[c]
            mask, x = self.compose(mask, x, m, y, c)
        while mask:
            j = mask.bit_length()-1
            if j not in self.pivots:
                self.pivots[j] = mask, x
                return
            mask, x = self.compose(mask, x, *self.pivots[j])
        self.deps += 1
        assert x*x % self.N == 1
        if x in (1, self.N-1):
            self.trivial += 1
        else:
            g = gcd(x-1, self.N)
            assert 1 < g < self.N
            raise Split(g, 'dependency', x)


class Probes:
    def __init__(self, rows, seed):
        N = rows.N
        self.N, self.rows, self.rng = N, rows, Random(seed)
        self.threshold = 2*(isqrt(N)+1)
        self.lifts = {}
        self.split = []
        for p in self.rows.base[2:]:  # odd primes
            if not unit(p, N):
                continue
            a = N % p
            r = next((x for x in range(1, (p+1)//2) if x*x % p == a), None)
            if r is not None:
                self.split.append(p)
                self.lifts[p, 1] = r
            if len(self.split) == N.bit_length():
                break

    def root(self, p, e):
        if (p, e) not in self.lifts:
            u = self.root(p, (e+1)//2)
            q = p**e
            self.lifts[p, e] = (u - (u*u-self.N)*pow(2*u, -1, q)) % q
        return self.lifts[p, e]

    def step(self, state):
        c, h, m, x = state.c, state.h, state.mask, state.x
        p, q, w = self.rng.sample(self.split, 3)
        pe, e, s = p, 1, p*q*w
        while c*s*s < self.threshold:
            e += 1
            pe *= p
            s *= p
        M, r = c, h
        for f, v in ((pe*pe, self.root(p, 2*e)), (q*q, self.root(q, 2)),
                     (w*w, self.root(w, 2))):
            if self.rng.getrandbits(1):
                v = -v
            r += M*((v-r)*pow(M, -1, f) % f)
            M *= f
        X, _, R, h1 = reduced(self.N, M, r)
        self.rows.steps += 1
        self.rows.targeted += c != 1
        if not unit(X, self.N):
            return START
        b, k, y = self.rows.decompose(R)
        newm, newx = self.rows.compose(m, x, k, X, c*s*y)
        assert (newx*newx - b*self.rows.common(newm, newm)) % self.N == 0
        self.rows.record(b, newm, newx)
        return Partial(b, h1 % b, newm, newx) if b != 1 else START


def run(N, B, T, seed, mode):
    rows = Rows(N, B)
    split = None
    for p in rows.base[1:]:
        if p < N and N % p == 0:
            return rows, Split(p, 'trial')
    try:
        if mode in ('adaptive', 'first', 'reset'):
            probes = Probes(rows, seed)
            if len(probes.split) < 3:
                return rows, None
            state = START
            while rows.steps < T:
                children = [probes.step(state) for _ in range(min(3, T-rows.steps))]
                if mode == 'adaptive':
                    state = min(children, key=lambda u: u.c)
                elif mode == 'first':
                    state = children[0]
        elif mode == 'cf':
            a0 = isqrt(N)
            P, Q, a = 0, 1, a0
            prev, cur, sign = 0, 1, -1
            for _ in range(T):
                prev, cur = cur, (a*cur+prev) % N
                P = Q*a-P
                Q = (N-P*P)//Q
                a = (a0+P)//Q
                rows.steps += 1
                if unit(cur, N):
                    b, mask, y = rows.decompose(sign*Q)
                    rows.record(b, mask, cur*pow(y, -1, N) % N)
                sign = -sign
        elif mode == 'planted':
            # Every exponent row has the same nonsquare part; vary the integer
            # square and the global sign of its modular root on every call.
            x = isqrt(N)+1
            while isqrt(x*x-N)**2 == x*x-N:
                x += 1
            d = x*x-N
            for i in range(1, T+1):
                u = rows.base[1+i % (len(rows.base)-1)]
                b, m, y = rows.decompose(d*u*u)
                rows.steps += 1
                rows.record(b, m, (-1 if i % 2 else 1)*x*u*pow(y, -1, N) % N)
        else:
            raise ValueError(mode)
    except Split as result:
        split = result
    return rows, split


def shell(N, max_k):
    try:
        probes = Probes(Rows(N, N.bit_length()**2//3), 0)
    except Split as result:
        return [], 0, result.factor
    factors, s = [], 1
    for p in probes.split[:max_k]:
        if (s*p)**2 >= probes.threshold:
            break
        factors.append(p)
        s *= p
    if not factors:
        raise ValueError('empty shell')
    p = factors[0]
    e = 1
    while s*s < probes.threshold:
        s *= p
        e += 1
    blocks = [(p**(2*e), probes.root(p, 2*e))]
    blocks.extend((q*q, probes.root(q, 2)) for q in factors[1:])
    M = s*s
    if 16*M >= 3*N:
        raise ValueError('shell exceeds the cross-product height bound')
    vals = []
    for i in range(1 << (len(blocks)-1)):
        r, mod = 0, 1
        for j, (b, h) in enumerate(blocks):
            sign = -1 if j and i & (1 << (j-1)) else 1
            r += mod*((sign*h-r)*pow(mod, -1, b) % b)
            mod *= b
        X, Y, R, _ = reduced(N, M, r)
        assert 0 < abs(Y) < min(b for b, _ in blocks) and 0 < 2*abs(X) < N
        g = gcd(X, N)
        if g > 1:
            assert g < N
            return factors, len(vals)+1, g
        if R > 0 and isqrt(R)**2 == R:
            z = X*pow(s*isqrt(R), -1, N) % N
            assert z*z % N == 1 and z not in (1, N-1)
            return factors, len(vals)+1, gcd(z-1, N)
        for A, S in vals:
            if R*S > 0 and isqrt(R*S)**2 == R*S:
                # A*X/s² and sqrt(R*S) are roots of the same residue.
                z = A*X*pow(M*isqrt(R*S), -1, N) % N
                assert z*z % N == 1 and z not in (1, N-1)
                return factors, len(vals)+1, gcd(z-1, N)
        vals.append((X, R))
    return factors, len(vals), None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus', type=int, nargs='+', help='supply odd nonsquares instead of fixtures')
    parser.add_argument('--bits', type=int, nargs='+', default=[40, 48],
                        help='bits in each fixture prime (at least 40)')
    parser.add_argument('--fixtures', type=int, nargs='+', default=[0])
    parser.add_argument('--modes', nargs='+',
                        choices=['adaptive','first','reset','cf','planted','dyadic','shell'])
    parser.add_argument('--matched', action='store_true', help='use the dyadic-class fixture')
    parser.add_argument('--shell-k', type=int, default=9)
    parser.add_argument('--slack', type=int, default=0,
                        help='dyadic exponent slack in units of floor(log2 n)')
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--bound', type=int, help='default floor(n²/3)')
    parser.add_argument('--steps', type=int, help='default 4n²')
    args = parser.parse_args()
    print('CPython', version.split()[0], 'SymPy', sympy.__version__, 'probe-seed', args.seed)
    if args.slack < 0:
        parser.error('--slack must be nonnegative')
    if args.modulus:
        inputs = (('public', N) for N in args.modulus)
        modes = args.modes or ['dyadic','adaptive']
    else:
        inputs = ((f'bits={b} fixture={f}', matched_fixture(b) if args.matched else fixture(b, f))
                  for b in args.bits for f in args.fixtures)
        modes = args.modes or ['adaptive','first','reset','cf','planted','dyadic']
    for label, N in inputs:
        if N <= 1 or not N % 2 or isqrt(N)**2 == N:
            parser.error('the construction takes an odd nonsquare > 1')
        n = N.bit_length()
        B, T = args.bound or n*n//3, args.steps or 4*n*n
        print(f'{label} N={N} n={n} B={B} T={T}')
        for mode in modes:
            if mode == 'dyadic':
                t, tries, hit = dyadic(N, args.slack)
                print(f'  dyadic t={t} tries={tries} (m,y,factor)={hit}')
                if hit and args.modulus and args.modes is None:
                    break
                continue
            if mode == 'shell':
                ps, size, factor = shell(N, args.shell_k)
                print(f'  shell primes={ps} projective-rows={size} factor={factor}')
                continue
            r, s = run(N, B, T, args.seed, mode)
            result = f'{s.how}:{s.factor}:{s.root}' if s else '-'
            print(f'  {mode} steps={r.steps} targeted={r.targeted} opaque={len(r.opaque)} full={r.full} '
                  f'pairs={r.pairs} rank={len(r.pivots)} deps={r.deps} '
                  f'trivial={r.trivial} result={result}')


if __name__ == '__main__':
    main()
