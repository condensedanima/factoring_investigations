"""Exact finite check. Run: python3 checks/pooled_regev_rank.py

Inputs, conventions and expected stdout: log/2026-12-04-pooled-regev-rank-wave.md.
SymPy supplies exact integer nullspaces and nextprime; no factorization or order
oracle is used to build a lift matrix, select a relation, or extract a gcd.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import factorial, gcd, prod
from random import Random
from sys import version
from typing import NamedTuple

import sympy
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix


class Lift(NamedTuple):
    i: int
    j: int
    t: int
    A: int
    B: int


class DirectFactor(Exception):
    pass


def spacing(n, s, d):
    m = 4*s*d*(n+2)
    h = (m*(n+1))**m
    return (factorial(s)*(d*m*h)**s + 2).bit_length()  # K = 2**result


def dyadic_primes(n, s):
    a = n**6 // 2
    bases = []
    for _ in range(s):
        a = int(sympy.nextprime(a))
        bases.append(a)
    assert a <= n**6
    return bases


def blum_after(x):
    p = int(sympy.nextprime(x))
    while p % 4 != 3:
        p = int(sympy.nextprime(p))
    return p


def orbit(N, bases, d, k):
    K = 1 << k
    cells = []
    for i, a in enumerate(bases):
        assert gcd(a, N) == 1
        z = pow(a, 1 << N.bit_length(), N)
        for j in range(d):
            cells.append((i, j, z))
            if j+1 < d:
                z = pow(z, K, N)
    return cells


def lifts(N, cells):
    out = []
    for i, j, z in cells:
        a, b = z, N
        h0, h1, k0, k1 = 0, 1, 1, 0
        t = 0
        while b:
            q, r = divmod(a, b)
            a, b = b, r
            h0, h1 = h1, q*h1 + h0
            k0, k1 = k1, q*k1 + k0
            if k1 == N:
                break
            g = gcd(k1, N)
            if g != 1:
                raise DirectFactor(i, j, t, k1, g)
            A = k1*z - h1*N
            assert 0 < abs(A)*k1 <= N and gcd(A, k1) == gcd(A, N) == 1
            out.append(Lift(i, j, t, A, k1))
            t += 1
    return out


def valuations(cols):
    values = {v for c in cols for v in (abs(c.A), c.B)}
    # Replacing a,b by gcd, a/gcd, b/gcd retains products, reduces the
    # product of the pending/installed integers, and needs no primality test.
    blocks = set()
    for value in sorted(values):
        pending = [value]
        while pending:
            a = pending.pop()
            if a == 1 or a in blocks:
                continue
            for b in blocks:
                g = gcd(a, b)
                if g > 1:
                    blocks.remove(b)
                    pending.extend((g, a//g, b//g))
                    break
            else:
                blocks.add(a)
    blocks = sorted(blocks)
    dec = {}
    for value in values:
        n = value
        f = {}
        for b in blocks:
            if n == 1:
                break
            while n % b == 0:
                f[b] = f.get(b, 0) + 1
                n //= b
        assert n == 1
        dec[value] = f
    return [{**dec[abs(c.A)], **{b: -e for b, e in dec[c.B].items()}}
            for c in cols]  # A and B coprime


def peel(ids, V, colors=None):
    """Remove columns which cannot enter the stipulated kind of dependence."""
    ids = tuple(ids)
    while True:
        owner = {}
        shared = set()
        for h in ids:
            color = h if colors is None else colors[h]
            for b in V[h]:
                if owner.setdefault(b, color) != color:
                    shared.add(b)
        keep = tuple(h for h in ids if all(b in shared for b in V[h]))
        if len(keep) == len(ids):
            return keep
        ids = keep


def kernel(ids, V):
    ids = peel(ids, V)
    blocks = sorted({b for h in ids for b in V[h]})
    if not blocks:
        return [{h: 1} for h in ids], len(ids)
    rows = [[V[h].get(b, 0) for h in ids] for b in blocks]
    ws = []
    for w in DomainMatrix.from_list(rows, ZZ).nullspace().to_list():
        g = gcd(*w)
        ws.append({h: int(v//g) for h, v in zip(ids, w) if v})
    return ws, len(ids)


def images(ws, cols, s, d):
    out = []
    for w in ws:
        y = [[0]*d for _ in range(s)]
        for h, v in w.items():
            c = cols[h]
            y[c.i][c.j] += v
        out.append(y)
    return out


def rank_axes(ys, s, d):
    """Exact over Q(X) by the degree bound on every minor; no sampled ranks."""
    if not ys:
        return 0, ()
    ranks = [0]*(s+1)
    for x in range(2, s*(d-1)+3):
        powers = [x**j for j in range(d)]
        M = [[sum(v*t for v, t in zip(y[i], powers)) for y in ys] for i in range(s)]
        r = DomainMatrix.from_list(M, ZZ).rank()
        if r == s:
            return r, tuple(range(s))
        ranks[0] = max(ranks[0], r)
        for i in range(s):
            rows = M[:i] + M[i+1:]
            r = DomainMatrix.from_list(rows, ZZ).rank() if rows else 0
            ranks[i+1] = max(ranks[i+1], r)
    return ranks[0], tuple(i for i in range(s) if ranks[0] > ranks[i+1])


class Ranks(NamedTuple):
    m: int
    v: int
    core: int
    r: int
    individual: tuple
    axes: tuple


def ranks(cols, V, s, d):
    ws, core = kernel(range(len(cols)), V)
    r, axes = rank_axes(images(ws, cols, s, d), s, d)
    individual = []
    for i in range(s):
        w, _ = kernel([h for h, c in enumerate(cols) if c.i == i], V)
        if any(any(y[i]) for y in images(w, cols, s, d)):
            individual.append(i)
    return Ranks(len(cols), len(cols)-len(ws), core, r, tuple(individual), axes)


def overlap(N, cells, s):
    """Span of copy, reciprocal and unit tag vectors via signed level shifts."""
    first, pins = {}, set()
    adj = [[] for _ in range(s)]
    for i, j, z in cells:
        key = min(z, pow(z, -1, N))
        sign = 1 if z == key else -1
        if z == 1:
            pins.add(i)
        if key not in first:
            first[key] = i, j, sign
        else:
            u, l, sig = first[key]
            adj[u].append((i, sig*sign, l-j))
            adj[i].append((u, sig*sign, j-l))
    assigned, axes, rank = {}, [], 0
    for start in range(s):
        if start in assigned:
            continue
        assigned[start] = (1, 0)
        todo, component, forced = [start], [], False
        while todo:
            u = todo.pop()
            component.append(u)
            forced |= u in pins
            sig, l = assigned[u]
            for i, edge_sign, shift in adj[u]:
                want = sig*edge_sign, l+shift
                if i in assigned:
                    forced |= assigned[i] != want
                else:
                    assigned[i] = want
                    todo.append(i)
        rank += len(component) - (not forced)
        if forced:
            axes.extend(component)
    return len({z for _, _, z in cells}), len(first), rank, tuple(sorted(axes))


def selectors(cols, V, s, d):
    """Exact maxima for any one-per-cell selection, and span over all selections."""
    colors = [c[:2] for c in cols]
    seen, nonzero_images = set(), []
    best_r = best_a = 0

    def visit(ids):
        nonlocal best_r, best_a
        ids = peel(ids, V, colors)
        if ids in seen:
            return
        seen.add(ids)
        ws, _ = kernel(ids, V)
        if not ws:
            return
        used = sorted({h for w in ws for h in w})
        groups = defaultdict(list)
        for h in used:
            groups[colors[h]].append(h)
        group = max(groups.values(), key=len)
        if len(group) == 1:
            ys = images(ws, cols, s, d)
            nonzero_images.extend(ys)
            r, axes = rank_axes(ys, s, d)
            best_r, best_a = max(best_r, r), max(best_a, len(axes))
            return
        others = set(used).difference(group)
        for h in group:
            visit(tuple(sorted(others | {h})))

    visit(tuple(range(len(cols))))
    r, axes = rank_axes(nonzero_images, s, d)
    return (prod(Counter(colors).values()), len(seen), best_r, best_a, r, axes,
            bool(nonzero_images))  # last bit detects even tag-zero dependencies


def show_axes(axes):
    return ''.join(map(str, axes)) or '-'


def summary(t):
    return f'{t.m}/{t.v}/{t.core}/{t.r}/{show_axes(t.individual)}/{show_axes(t.axes)}'


def analyze(name, N, bases, d):
    s, n = len(bases), N.bit_length()
    k = spacing(n, s, d)
    cells = orbit(N, bases, d, k)
    distinct, inv, orank, oaxes = overlap(N, cells, s)
    raw = [Lift(i, j, 0, z, 1) for i, j, z in cells]
    raw_stats = ranks(raw, valuations(raw), s, d)
    prefix = (f'{name} N={N} n={n} k={k} distinct={distinct}/{inv} '
              f'O={orank}:{show_axes(oaxes)} raw={summary(raw_stats)}')
    try:
        cols = lifts(N, cells)
    except DirectFactor as hit:
        print(f'{prefix} CF=gcd{i_j_t_q_g(hit)}')
        return None
    V = valuations(cols)
    all_stats = ranks(cols, V, s, d)
    assert all_stats.r >= orank and set(oaxes) <= set(all_stats.axes)
    print(f'{prefix} CF={summary(all_stats)}')
    return cells, cols, V


def i_j_t_q_g(hit):
    return '(' + ','.join(map(str, hit.args)) + ')'


# (base, level, convergent index, coefficient), all zero-based. These short
# vectors were found with LLL; verification only multiplies the actual lifts.
CERT = (
    ((0,0,3,-1), (0,0,5,-2), (0,0,6,-1), (0,1,2,-1), (0,1,3,-1),
     (0,1,9,2), (0,1,10,2), (2,1,1,2), (2,1,2,1), (2,1,3,-1),
     (2,1,5,1), (2,2,0,1), (2,2,3,1), (2,2,7,1)),
    ((0,0,3,1), (0,0,5,1), (0,1,3,-1), (0,1,9,-1), (0,2,5,2),
     (2,0,6,-3), (2,1,2,-2), (2,1,4,-1), (2,2,2,2), (2,2,7,-2),
     (2,2,8,1), (2,2,10,-1)),
)


def certificate(N, bases, cells, cols):
    lookup = {c[:3]: h for h, c in enumerate(cols)}
    ws = [{lookup[i,j,t]: v for i,j,t,v in rel} for rel in CERT]
    signed = [prod(Fraction(cols[h].A, cols[h].B)**v for h, v in w.items()) for w in ws]
    assert signed == [1, 1]
    ys = images(ws, cols, 3, 3)
    assert ys == [[[-4,2,0], [0,0,0], [0,3,3]], [[2,-2,2], [0,0,0], [-3,-3,0]]]
    n, k = N.bit_length(), spacing(N.bit_length(), 3, 3)
    K, P = 1 << k, 1 << n
    tags = [[v[0]+v[1]*K+v[2]*K*K for v in y] for y in ys]
    modular = [prod(pow(pow(a, P, N), e, N) for a, e in zip(bases, y)) % N for y in tags]
    assert modular == [1, 1]
    D = abs(tags[0][0]*tags[1][2] - tags[1][0]*tags[0][2])
    assert D == 6*(K**4+K**2-2)
    E = 2*P*D
    nu = (E & -E).bit_length()-1
    root = pow(bases[2], E >> nu, N)
    residue = pow(bases[2], E, N)
    factors = gcd(root-1, N), gcd(root+1, N)
    assert residue == root*root % N == 1 and prod(factors) == N and min(factors) > 1
    print(f'certificate bases={bases} residues={[z for i,j,z in cells]}')
    print(f'certificate signed={list(map(int,signed))} modular={modular} '
          f'Ebits={E.bit_length()} v2={nu} a2^E={residue} root={root} gcds={factors}')


def mixed_line(N, bases, cols, V):
    [w], _ = kernel(range(len(cols)), V)
    signed = prod(Fraction(cols[h].A, cols[h].B)**v for h, v in w.items())
    assert signed == 1
    [y] = images([w], cols, 3, 3)
    if y[0][0] > 0:
        y = [[-c for c in row] for row in y]
    K = 1 << spacing(N.bit_length(), 3, 3)
    v = [a+b*K+c*K*K for a,b,c in y]
    assert gcd(*v) == 1
    root = prod(pow(a, e, N) for a, e in zip(bases, v)) % N
    symbol = int(sympy.jacobi_symbol(root, N))
    factors = gcd(root-1, N), gcd(root+1, N)
    assert root*root % N == 1 and symbol == -1 and min(factors) > 1 and prod(factors) == N
    print(f'  line bases={bases} coeffs={y} gcd(v)=1 Jacobi={symbol} '
          f'root={root} gcds={factors}')


def random_control(N, seed):
    rng = Random(seed)
    cells = []
    for i, j in product(range(3), repeat=2):
        u = rng.randrange(1, N)
        while gcd(u, N) != 1:
            u = rng.randrange(1, N)
        cells.append((i, j, u*u % N))
    try:
        cols = lifts(N, cells)
    except DirectFactor as hit:
        return f'g{hit.args[-1]}'
    ws, _ = kernel(range(len(cols)), valuations(cols))
    r, axes = rank_axes(images(ws, cols, 3, 3), 3, 3)
    return f'{len(ws)}/{r}/{show_axes(axes)}'


def main():
    print('CPython', version.split()[0], 'SymPy', sympy.__version__)
    print('k=log2(K); distinct=residues/inverse-classes; O=overlap-rank:axes; '
          'raw,CF=columns/rankV/core/rankC/individual-axes/pooled-axes')
    samples = {}
    for b in (5,6,7,8,9,10,11,12,20,40,50):
        p, q = blum_after(2**b), blum_after(3*2**(b-1))
        N = p*q
        samples[b] = N
        bases = dyadic_primes(N.bit_length(), 3)
        result = analyze(f'b{b}', N, bases, 3)
        if b in (8,9,10):
            cells, cols, V = result
            count, visited, br, ba, r, axes, dependent = selectors(cols, V, 3, 3)
            assert (br, ba, r, dependent) == ((1,0,3,True) if b == 9 else (0,0,0,False))
            print(f'  selectors={count} states={visited} any-dependence={int(dependent)} '
                  f'best-rank/axes={br}/{ba} union={r}:{show_axes(axes)}')
        if b == 8:
            pairs = []
            for i, j in combinations(range(3), 2):
                ids = [h for h, c in enumerate(cols) if c.i in (i, j)]
                t = ranks([cols[h] for h in ids], [V[h] for h in ids], 3, 3)
                pairs.append(f'{i}{j}:{t.m-t.v}/{t.r}/{show_axes(t.axes)}')
            print('  same-k pairs (nullV/rankC/axes)', *pairs)
            certificate(N, bases, cells, cols)
        if b == 10:
            mixed_line(N, bases, cols, V)
        if b in (40,50):
            assert p > N.bit_length()**6
    analyze('repeat', 77, [2], 2)
    N = samples[12]
    a = dyadic_primes(N.bit_length(), 1)[0]
    k = spacing(N.bit_length(), 2, 3)
    shifted = pow(a, 1 << k, N)
    analyze('shift', N, [a, shifted], 3)
    analyze('inverse-shift', N, [a, pow(shifted, -1, N)], 3)
    for b in (8,10,40):
        print(f'random-square b{b} seeds=0..7 nullV/rankC/axes:',
              ' '.join(random_control(samples[b], seed) for seed in range(8)))
    print('literal n=17 c=1 s=', int(sympy.primepi(17**6)-sympy.primepi(17**6//2)),
          ' d=17; tested s=3 d=3', sep='')


if __name__ == '__main__':
    main()
