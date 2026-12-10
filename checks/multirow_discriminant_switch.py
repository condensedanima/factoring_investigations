"""Exact reciprocal transports and untransported CRT cycles, without factoring labels.

python3 checks/multirow_discriminant_switch.py [N ...]
Use --discover to recover three distinguishing certificates on a small prime-pair grid.
Initial rows are rounded square roots at N, with denominators up to 32. Each
pair uses at most ten consecutive multipliers u^2-E and two orientations per
multiplier. The base-2 compositeness witness rejects primes without obtaining
any factors. Only a verified proper divisor of the original N counts as a split.
"""
from dataclasses import dataclass
from itertools import combinations
from math import gcd, isqrt, prod
from platform import python_version
import sys

import sympy

from adaptive_regev_construction import reduced
from paired_ideal_coupling_dec05 import crt
from selectable_reciprocal_rows import Row, setup


@dataclass(frozen=True)
class Source:
    x: int
    y: int
    e: int
    h: int


@dataclass(frozen=True)
class Pivot:
    u: int
    t: int
    flip: int
    x: int
    y: int
    q: int
    h: int


def sources(n):
    seen = set()
    for y in range(1, 33):
        s = isqrt(n*y*y)
        for x in (s, s+1):
            e = x*x-n*y*y
            m = abs(e)
            if m < 9 or m in seen or m % 2 == 0 or m*m > 16*n:
                continue
            if gcd(y, m) != 1 or gcd(m, n) != 1 or isqrt(m)**2 == m:
                continue
            if pow(2, m-1, m) == 1:
                continue
            seen.add(m)
            h = x*pow(y, -1, m) % m
            assert (h*h-n) % m == 0
            yield Source(x, y, e, h)


def combine(n, D, blocks, signs, u=1, t=1, pad=1):
    """Each triple is (signed label, slope at this label, modular root at n)."""
    E, H, slope, W = 1, 1, 0, 1
    for (e, h, w), s in zip(blocks, signs, strict=True):
        m = abs(e)
        assert m > 1 and gcd(E, m) == 1 and (u*u-t) % m == 0
        assert (h*h-D) % m == 0 and (w*w-e) % n == 0
        slope = crt(slope, E, s*u*h % m, m)
        E *= m
        H *= e
        W = W*w % n
    if pad > 1:
        step = 1
        while step < pad:
            for _ in range(2):
                m = 3*E
                slope = next(v for v in (slope+j*E for j in range(3)) if (v*v-t*D) % m == 0)
                E = m
            step *= 3
        assert step == pad
        H *= pad*pad
        W = W*pad % n
    if 3*E*E <= 4*t*D:
        return None
    x, y, q, h = reduced(t*D, E, slope)
    q = q if H > 0 else -q
    w = x*pow(W, -1, n) % n
    assert y and x*x-t*D*y*y == H*q and (w*w-q) % n == 0
    assert 3*(x*x+t*D*y*y)**2 <= 4*E*E*t*D
    return (x, y), (q, h, w)


def pivots(n, left, right):
    E = left.e*right.e
    m, l = abs(left.e), abs(right.e)
    assert E > 0 and gcd(m, l) == 1
    W = left.x*right.x % n
    assert (W*W-E) % n == 0
    a = left.x*right.x-n*left.y*right.y
    b = right.x*left.y-left.x*right.y
    assert a*a-n*b*b == E and a % n == W
    for u in range(isqrt(E)+1, isqrt(E)+11):
        t = u*u-E
        if gcd(t, E*n) != 1 or isqrt(t)**2 == t or 3*E*E <= 4*t*n:
            continue
        # The two ways to transport the old conic solution into the new
        # discriminant are checked independently of the Gauss minimization.
        for v in (1, -1):
            x, z = u*a+v*E, u+v*a
            assert x*x-t*n*b*b == E*z*z
            assert gcd(z, n) == 1 and (x-W*z) % n == 0
            assert gcd(u-v*W, n) == 1
            assert (x-W*z-(u-v*W)*(a-W)) % n == 0
        for flip in (1, -1):
            blocks = ((left.e, left.h, left.x), (right.e, right.h, right.x))
            (x, y), (q, h1, _) = combine(n, n, blocks, (1, flip), u, t)
            yield Pivot(u, t, flip, x, y, q, h1)


def couple(n):
    """Return the first short mixed equal-label cycle and failed back-switch."""
    cycle = obstruction = None
    for left, right in combinations(sources(n), 2):
        E = left.e*right.e
        if E <= 0 or gcd(left.e, right.e) != 1:
            continue
        previous = {}
        for row in pivots(n, left, right):
            q = abs(row.q)
            if gcd(q, n) != 1 or isqrt(q)**2 == q:
                continue
            if obstruction is None and q % 2 and sympy.jacobi_symbol(row.t, q) == -1:
                # h1^2 = tN (mod q), but t is provably not a square there.
                assert (row.h*row.h-row.t*n) % q == 0
                obstruction = (left, right, row)
            for old in previous.get(row.q, ()):
                if old.t == row.t or isqrt(old.t*row.t)**2 == old.t*row.t:
                    continue
                if old.flip == row.flip or abs(old.y) == abs(row.y):
                    continue  # Different old couplings and different old quotients.
                if abs(old.x)+abs(row.x) >= n:
                    continue
                g = gcd(old.x-row.x, n)
                assert 1 < g < n and n % g == 0
                if cycle is None:
                    cycle = (left, right, old, row, g)
                break
            previous.setdefault(row.q, []).append(row)
            if cycle and obstruction:
                return cycle, obstruction
    return cycle, obstruction


def independent(values):
    products = [1]
    for a in values:
        added = [a*b for b in products]
        if any(b > 0 and isqrt(b)**2 == b for b in added):
            return False
        products.extend(added)
    return True


def normalized(D, vector, inputs):
    a, b = 1, 0
    for c, d in inputs:
        a, b = a*c+D*b*d, b*c+a*d
    x, y = vector
    H = a*a-D*b*b
    A, r = divmod(x*a-D*y*b, H)
    B, s = divmod(y*a-x*b, H)
    assert not r and not s
    return A, B


def three(n):
    """Compare a direct three-row cancellation to two successive cancellations."""
    for src in combinations(sources(n), 3):
        if any(gcd(a.e, b.e) != 1 for a, b in combinations(src, 2)):
            continue
        blocks = tuple((a.e, a.h, a.x) for a in src)
        direct = {}
        for s in (1, -1):
            for t in (1, -1):
                out = combine(n, n, blocks, (1, s, t))
                if out:
                    v, (q, _, w) = out
                    direct.setdefault(q, []).append(((s, t), v, w))
        for k in range(3):
            two = tuple(b for j, b in enumerate(blocks) if j != k)
            for s in (1, -1):
                part = combine(n, n, two, (1, s))
                if not part:
                    continue
                _, child = part
                if abs(child[0]) <= 1 or gcd(child[0], n*blocks[k][0]) != 1:
                    continue
                for t in (1, -1):
                    end = combine(n, n, (child, blocks[k]), (1, t))
                    if not end:
                        continue
                    v, (q, _, w) = end
                    if gcd(q, n) != 1 or isqrt(abs(q))**2 == abs(q):
                        continue
                    for sd, vd, wd in direct.get(q, ()):
                        g = gcd(w-wd, n)
                        if 1 < g < n:
                            if not independent([*(b[0] for b in blocks), child[0], q]):
                                continue
                            assert n % g == 0
                            old = tuple(a for j, a in enumerate(src) if j != k)
                            a, b = normalized(n, part[0], ((old[0].x, old[0].y),
                                                          (old[1].x, s*old[1].y)))
                            if (a-child[1]*b) % abs(child[0]):
                                b = -b
                            assert (a-child[1]*b) % abs(child[0]) == 0
                            A, B = normalized(n, v, ((a, b), (src[k].x, t*src[k].y)))
                            C, F = normalized(n, vd, ((x.x, s0*x.y)
                                                      for x, s0 in zip(src, (1, *sd))))
                            assert (A % n, C % n) == (w, wd)
                            l, m = A*C-n*B*F, B*C-A*F
                            h = gcd(l, m, q)
                            assert l*l-n*m*m == q*q
                            ratio = (l//h, m//h, q//h)
                            return src, (sd, vd, wd), (k, s, t, child, v, w), q, g, ratio
    return None


def two_twists(E):
    u = isqrt(9*E)+1
    u += (1-u) % 3
    first = None
    while True:
        t = u*u-9*E
        if isqrt(t)**2 != t:
            if first is None:
                first = u, t
            elif isqrt(t*first[1])**2 != t*first[1]:
                return first, (u, t)
        u += 3


def crossed_pair(n):
    """Exact seed-denominator cancellation and a uniform, literal height test."""
    row = setup(n)
    assert isinstance(row, Row)
    D, r, m, k = row.D, row.r, row.m, row.k
    S = prod(row.primes)
    d, mod = r*S, row.M//S
    c, f = r*(m+2)+k*(m*m+2*m+D), r+2*k*(m+1)
    assert c*c-D*f*f == row.M*r*r
    words = []
    for i in range(min(16, 1 << len(row.primes))):
        x, y, e, h = reduced(D, row.M, row.slope(i))
        A, rem = divmod(x*c-D*y*f, mod)
        B, rem1 = divmod(y*c-x*f, mod)
        w = x*row.zinv % n
        assert not rem and not rem1 and A*A-D*B*B == d*d*e
        assert A % n == d*w % n and (A*A-D*B*B) % abs(e) == 0
        assert (A-h*B) % abs(e) == 0 or (A+h*B) % abs(e) == 0
        words.append((i, A, B, (e, h, w)))
    for (i, a, b, l), (j, c, f, m0) in combinations(words, 2):
        g = prod(p for k, p in enumerate(row.primes) if (i^j) >> k & 1)
        A, r0 = divmod(g*(a*c-D*b*f), d*d)
        B, r1 = divmod(g*(b*c-a*f), d*d)
        H = l[0]*m0[0]
        assert not r0 and not r1 and A*A-D*B*B == H*g*g
        assert (A-g*l[2]*m0[2]) % n == 0
        if min(abs(l[0]), abs(m0[0])) <= 1 or gcd(l[0], m0[0]) != 1 or gcd(H, n) != 1:
            continue
        E = abs(H)
        twists = two_twists(E)
        if any(gcd(t, n) != 1 for u, t in twists):
            continue
        dmax = D*max(t for u, t in twists)
        pad = 1
        while 3*(E*pad*pad)**2 <= 4*dmax:
            pad *= 3
        M = E*pad*pad
        upper_x = isqrt(isqrt(4*M*M*dmax//3))
        upper_s = isqrt(isqrt(4*dmax//3))
        height = g*upper_x+pad*abs(A)*upper_s
        if max(height, 2*upper_x) >= n:
            continue
        seen, factors = {}, set()
        # The two fields share both the CRT product and the square padding.
        for u, t in twists:
            for flip in (1, -1):
                (x, y), (q, _, w) = combine(n, D, (l, m0), (1, flip), u, t, pad)
                assert y and abs(x) <= upper_x
                if gcd(q, n) != 1:
                    f = gcd(q, n)
                    assert 1 < f < n and n % f == 0
                    factors.add(f)
                    continue
                if q > 0 and isqrt(q)**2 == q:
                    f = gcd(w-isqrt(q), n)
                    assert 1 < f < n and n % f == 0
                    factors.add(f)
                if q in seen and seen[q][0] != t:
                    f = gcd(x-seen[q][1], n)
                    assert 1 < f < n and n % f == 0
                    factors.add(f)
                seen[q] = t, x
        return i, j, d, g, E.bit_length(), dmax.bit_length(), pad, height.bit_length(), sorted(factors)
    return None


def main():
    print('Python', python_version(), 'SymPy', sympy.__version__)
    if sys.argv[1:] == ['--discover']:
        found_cycle = found_obstruction = found_three = False
        for p, q in combinations(sympy.primerange(37, 500), 2):
            if q > 2*p:
                continue
            n = p*q
            c, o = couple(n)  # Only the product reaches the calculation.
            if not found_three and (a := three(n)):
                print(f'N={n} direct and staged={a}')
                found_three = True
            if c and not found_cycle:
                print(f'N={n} cycle={c}')
                found_cycle = True
            if o and not found_obstruction:
                print(f'N={n} back-switch obstruction={o}')
                found_obstruction = True
            if found_cycle and found_obstruction and found_three:
                return
        raise AssertionError('certificate not found in grid')
    if not sys.argv[1:]:
        n = 109*181
        for blocks in (((4, 1, 2),), ((4, 1, 2), (9, 1, 3))):
            E = prod(e for e, h, w in blocks)
            twists = two_twists(E)
            pad = 1
            while 3*(E*pad*pad)**2 <= 4*n*max(t for u, t in twists):
                pad *= 3
            assert pad > 1
            for u, t in twists:
                combine(n, n, blocks, (1,)*len(blocks), u, t, pad)
        for u, v in ((127, 107), (521, 607)):
            n = ((1 << u)-1)*((1 << v)-1)
            pair = crossed_pair(n)
            if pair:
                print(f'{n.bit_length()} bits: crossed pair={pair}')
                break
        else:
            raise AssertionError('no crossed pair at the fixed height cutoffs')
    ns = list(map(int, sys.argv[1:])) or [1591, 12367, 110021]
    for n in ns:
        if n <= 1 or n % 2 == 0 or isqrt(n)**2 == n:
            raise ValueError('expected an odd positive nonsquare > 1')
        c, o = couple(n)
        print(f'N={n} cycle={c} back-switch obstruction={o}')
        print(f'N={n} direct and staged={three(n)}')


if __name__ == '__main__':
    main()
