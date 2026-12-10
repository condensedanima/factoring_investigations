"""Fixed tests for the indexed CRT norm construction and dyadic midpoint class.

Run from the repository root: python3 checks/crt_orientation_density.py
Uses adaptive_regev_construction.reduced/dyadic and its SymPy dependency.
Checks a square row, a pair collision, and the lack of any global-sign witness;
then samples specified rows at the n/32 prime cutoff. No density inference.
"""
from itertools import combinations
from math import gcd, isqrt, prod
from platform import python_version
from random import Random
from collections import Counter

from sympy import __version__ as sympy_version, primerange
from adaptive_regev_construction import dyadic, reduced
from pooled_regev_rank import Lift, valuations


def blocks_for(N, primes):
    blocks = []
    for p in primes:
        r = next((v for v in range(1, p) if v*v % p == N % p), None)
        if r is not None:
            blocks.append([p, p, r])
    if not blocks:
        return []
    s = prod(p for p, _, _ in blocks)
    bound = [p*p for p, _, _ in blocks]
    while s*s <= isqrt(4*N):
        s *= blocks[0][0]
        bound[0] *= blocks[0][0]**2
    for i, (p, mod, r) in enumerate(blocks):
        while mod < bound[i]:
            digit = ((N-r*r)//mod) * pow(2*r, -1, p) % p
            r += digit * mod
            mod *= p
        blocks[i] = (mod, r)
    return blocks


def at(N, blocks, mask):
    r, M = 0, 1
    for j, (m, h) in enumerate(blocks):
        signed = -h if j and mask >> (j-1) & 1 else h
        r += M*((signed-r)*pow(M, -1, m) % m)
        M *= m
    X, Y, R, _ = reduced(N, M, r)
    assert 0 < abs(Y) < min(m for m, _ in blocks)
    assert X and 0 < abs(R) and 3*R*R <= 4*N
    u = X*pow(isqrt(M), -1, N) % N
    assert (u*u-R) % N == 0
    return R, u


def witness(N, value, root):
    if value < 0 or (s := isqrt(value))**2 != value:
        return False
    z = root * pow(s, -1, N) % N
    assert z*z % N == 1 and 1 < gcd(z-1, N) < N
    return True


def class_stats(values):
    cols = [Lift(i, 0, 0, v, 1) for i, v in enumerate(values)]
    dec = valuations(cols)
    blocks = {b for f in dec for b in f if isqrt(b)**2 != b}
    positions = {b: i for i, b in enumerate(sorted(blocks), 1)}
    fibers, pivots = Counter(), {}
    for v, f in zip(values, dec):
        x = int(v < 0) | sum(1 << positions[b] for b, e in f.items() if b in blocks and e % 2)
        fibers[x] += 1
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots), max(fibers.values(), default=0)


def main():
    primes = list(map(int, primerange(31, 200)))
    single = pair = matched = 0
    for p, q in combinations(primes, 2):
        N = p*q
        if q < 2*p:
            for e in (0, 1):
                t, count, got = dyadic(N, e)
                if (q-p) % (2*t) == 0:
                    assert got and got[2] == p and (e or count <= 4)
                    matched += 1
        blocks = blocks_for(N, (3, 5, 7))
        if len(blocks) < 2:
            continue
        M = prod(m for m, _ in blocks)
        if 16*M >= 3*N or 4*M*M >= 3*N*min(m for m, _ in blocks)**4:
            continue
        rows = [at(N, blocks, j) for j in range(1 << (len(blocks)-1))]
        units = [(R, u) for R, u in rows if gcd(u, N) == 1]
        assert class_stats([R for R, _ in units])[1] <= 2
        single += sum(witness(N, R, u) for R, u in units)
        pair += sum(witness(N, R*S, u*v) for (R, u), (S, v) in combinations(units, 2))
    assert single and pair and matched
    # Independently test the theorem's actual prime schedule and random access
    # without listing all orientations. The modulus, not its construction, is used.
    N = ((1 << 1279)-1)*((1 << 2203)-1)
    n = N.bit_length()
    blocks = blocks_for(N, map(int, primerange(3, n//32+1)))
    size = 1 << (len(blocks)-1)
    indices = sorted({0, 1, size//3, size//2, size-2, size-1})
    assert size >= 8
    seen = []
    for j in indices:
        R, u = at(N, blocks, j)
        assert gcd(u, N) == 1
        witness(N, R, u)
        for S, v in seen:
            witness(N, R*S, u*v)
        seen.append((R, u))
    rng = Random(20261204)
    sample = [at(N, blocks, rng.randrange(size))[0] for _ in range(4*len(blocks))]
    rank, _ = class_stats(sample)
    assert rank >= len(blocks)-2
    assert class_stats([4, -9, 25, -1, 18, 2]) == (2, 2)
    print('Python', python_version(), 'SymPy', sympy_version)
    print('single square witnesses', single, 'pair witnesses', pair, 'dyadic matched cases', matched)
    print('indexed modulus bits', n, 'split primes', len(blocks), 'index size', size, 'tested indices', indices)
    print('rank among', len(sample), 'random-access draws with replacement:', rank)


if __name__ == '__main__':
    main()
