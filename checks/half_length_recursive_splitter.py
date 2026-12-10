"""Honest bounded half-length recursive splitter, standard library only.

Run: python3 checks/half_length_recursive_splitter.py
CLI: python3 checks/half_length_recursive_splitter.py N [budget]
Python >=3.10.

The only factoring primitives are a fixed trial-division base (all primes below
2**8), deterministic Miller--Rabin primality, exact perfect-square detection,
and the half-length recursive pivot.  There is no library factorisation: every
auxiliary factorisation call above the base is a recursive call into the same
splitter and every call is charged in the bit-operation model of Ctx.charge.

Given N, split_once tries a fixed small number of public shifts m and a fixed
small number of CRT sign patterns.  It never enumerates all roots.  With
recursive=True (the honest algorithm) it fully factors a=m^2-N, c=(m+2)^2-N,
each branch coefficient b, and every squarefree-stripping quotient e, through
factor_full.  With recursive=False (the no-recursion control) only the fixed
trial-division base is used: sign flips come from a coprime block split of a
found inside that base, the initial denominator is the unsimplified b*c, and
quotients are not square-stripped.  Both modes use exact integer Gauss
reduction of the lattice {x = r*y mod |d|} under x^2+N*y^2; no y enumeration.

Fixed inputs are the frozen 12/20/28/40-bit prime pairs below.  They are
verified in the fixture check, not by the splitter.  The fixed per-attempt
budget is 10**8 bit operations.  A run that cannot finish returns 'miss'.
These frozen runs are correctness and hidden-call controls at one fixed budget,
not an asymptotic test; log/2026-12-07-half-length-recursive-budget.md records
the symbolic recurrence and the barrier status.
"""
from collections import Counter, defaultdict
from math import gcd, isqrt
from random import Random
import sys

BASE_BOUND = 1 << 8
SMALL_PRIMES = tuple(p for p in range(2, BASE_BOUND)
                     if all(p % d for d in range(2, isqrt(p) + 1)))
BASE_SQUARE = BASE_BOUND * BASE_BOUND
MR_BASES = (2, 3, 5, 7, 11, 13, 17)       # deterministic below MR_LIMIT
MR_LIMIT = 341_550_071_728_321
BUDGET = 100_000_000
MAX_CHAIN_STEPS = 3

FROZEN = {
    12: ((4049, 2693), (2503, 2203), (3251, 2267), (3709, 2399),
         (2927, 2069), (3727, 3499), (2741, 4001), (3187, 3221)),
    20: ((940501, 965101), (742111, 832583), (1014229, 799553),
         (712781, 909481), (589241, 839873), (717967, 721613),
         (999809, 719297), (915757, 914117)),
    28: ((256939559, 252705269), (172184809, 243379387),
         (161013667, 217150573), (254642387, 258124079),
         (188126291, 254998307), (195762367, 146503913),
         (237580061, 202900433), (202567853, 204941333)),
    40: ((607415691191, 619214295757), (872751546091, 850877731727),
         (903609586027, 911658266293), (641959412071, 623650251899),
         (969979298131, 677122068809), (1019024325881, 650742586829),
         (664624873981, 998754224233), (997017076529, 825784923151)),
}


class OutOfBudget(Exception):
    pass


def nbits(x):
    return max(1, abs(x).bit_length())


class Ctx:
    """Bit-operation budget plus the call and failure counters."""

    __slots__ = ('budget', 'left', 'spent', 'fcalls', 'fail', 'gcd_checks',
                 'gcd_hits', 'comparisons', 'cmp_hits', 'steps',
                 'gcd_depth', 'cmp_depth', 'first_fail',
                 'fail_aux_bits', 'fail_plain_bits')

    def __init__(self, budget):
        self.budget = budget
        self.left = budget
        self.spent = 0
        self.fcalls = Counter()
        self.fail = Counter()
        self.gcd_checks = 0
        self.gcd_hits = 0
        self.comparisons = 0
        self.cmp_hits = 0
        self.gcd_depth = Counter()
        self.cmp_depth = Counter()
        self.first_fail = None
        self.fail_aux_bits = Counter()
        self.fail_plain_bits = Counter()
        self.steps = 0

    def charge(self, amount):
        self.spent += amount
        self.left -= amount
        if self.left < 0:
            raise OutOfBudget


def cgcd_n(x, n, ctx):
    """Count and charge a gcd against the modulus; returns the gcd."""
    x %= n
    ctx.gcd_checks += 1
    ctx.charge(max(1, nbits(x)) * nbits(n))
    return gcd(x, n)


def cgcd(x, y, ctx):
    """Charge a gcd of two auxiliary integers."""
    ctx.charge(max(1, nbits(x % y)) * nbits(y))
    return gcd(x, y)


def is_prime(n, ctx):
    """Deterministic Miller--Rabin on the tested range; charges every base."""
    assert n < MR_LIMIT, 'fixture range exceeds deterministic MR table'
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        ctx.charge(nbits(n))
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        ctx.charge(2 * nbits(n) ** 3)
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor_base(n, ctx):
    """Trial divide by the fixed base; return (Counter, cofactor)."""
    f, m = Counter(), n
    for p in SMALL_PRIMES:
        if p * p > m:
            break
        ctx.charge(nbits(m))
        while m % p == 0:
            ctx.charge(nbits(m))
            f[p] += 1
            m //= p
    return f, m


def factor_product(f):
    out = 1
    for p, e in f.items():
        out *= p ** e
    return out


def squarefree(f, sign, ctx):
    d, z = sign, 1
    for p, e in f.items():
        d *= p ** (e & 1)
        z *= p ** (e >> 1)
        ctx.charge(e * nbits(p) ** 2 + nbits(d) * nbits(p))
    return d, z


def factor_full(n, ctx, depth=0):
    """Complete factorisation of |n| by recursion, or None (a real miss)."""
    n = abs(n)
    if n <= 1:
        return Counter()
    L = nbits(n)
    ctx.fcalls[L] += 1
    f, m = factor_base(n, ctx)
    if m == 1:
        assert factor_product(f) == n
        return f
    if m < BASE_SQUARE:
        f[m] += 1
        assert factor_product(f) == n
        return f
    if is_prime(m, ctx):
        f[m] += 1
        assert factor_product(f) == n
        return f
    r = isqrt(m)
    ctx.charge(2 * L * L)
    if r * r == m:                      # exact square test, not a factoring API
        sub = factor_full(r, ctx, depth + 1)
        if sub is None:
            ctx.fail[L] += 1
            ctx.fail_aux_bits[L] += 1
            if ctx.first_fail is None:
                ctx.first_fail = (L, depth, 'aux')
            return None
        f.update({p: 2 * e for p, e in sub.items()})
        assert factor_product(f) == n
        return f
    g, sinfo = split_once(m, ctx, depth=depth)
    if g is None:
        ctx.fail[L] += 1
        kind = 'aux' if any(k.startswith('aux_') for k in sinfo) else 'plain'
        (ctx.fail_aux_bits if kind == 'aux' else ctx.fail_plain_bits)[L] += 1
        if ctx.first_fail is None:
            ctx.first_fail = (L, depth, kind)
        return None
    assert 1 < g < m and m % g == 0
    fa = factor_full(g, ctx, depth + 1)
    fb = factor_full(m // g, ctx, depth + 1)
    if fa is None or fb is None:
        ctx.fail[L] += 1
        ctx.fail_aux_bits[L] += 1
        return None
    f.update(fa)
    f.update(fb)
    assert factor_product(f) == n
    return f


def gauss_minima(n, d, r, ctx):
    """Exact Gauss/Lagrange reduction of {x = r y mod d} for x^2+n y^2.

    Two-dimensional integer arithmetic only: nearest-integer rounding and exact
    norm comparisons.  Returns a reduced first vector and, on a norm tie, the
    second basis vector as well.
    """
    d = abs(d)
    r %= d
    b1, b2 = (d, 0), (r, 1)

    def norm(v):
        return v[0] * v[0] + n * v[1] * v[1]

    def inner(u, v):
        return u[0] * v[0] + n * u[1] * v[1]

    for _ in range(200):
        ctx.charge(4 * nbits(d) ** 2 + 4)
        A = inner(b1, b1)
        B = inner(b1, b2)
        k = (2 * B + A) // (2 * A)       # nearest integer to B/A
        if k:
            b2 = (b2[0] - k * b1[0], b2[1] - k * b1[1])
        if norm(b2) < norm(b1):
            b1, b2 = b2, b1
        else:
            out = [b1]
            if norm(b2) == norm(b1):
                out.append(b2)
            return out
    raise RuntimeError('Gauss reduction did not terminate')


def crt_root(m, blocks, mask, ctx):
    """Centred root h of n=m^2-a modulo a=prod(blocks); block j sign-flipped.

    Local roots +-m modulo each prime power are known from the construction, so
    no root extraction is performed.  Returns h in (-a/2, a/2].
    """
    x, M = 0, 1
    for j, pe in enumerate(blocks):
        r = (-m) % pe if (mask >> j) & 1 else m % pe
        ctx.charge(nbits(M) * nbits(pe) + nbits(pe) ** 2)
        t = ((r - x) * pow(M % pe, -1, pe)) % pe
        x += M * t
        M *= pe
    a = M
    x %= a
    return x if 2 * x <= a else x - a


def masks_for(blocks, roots, seed):
    k = len(blocks)
    out = [0]
    if k and roots > 1:
        out.append(1 << (k - 1))         # flip the largest prime power
    if k > 1 and roots > 2:
        out.append(1)                    # flip the smallest
    rng = Random(seed)
    guard = 0
    while len(out) < roots and k and guard < 64:
        guard += 1
        mask = rng.getrandbits(k)
        if mask not in out:
            out.append(mask)
    return out[:max(1, roots)]


def chain(n, X, base, d, w, r, ctx, info, endpoints, recursive, depth):
    """Descend through the Gauss minima; return a factor or None.

    Every endpoint (d, t) satisfies t^2 * d = 1 mod n, where t = w/base and
    base is the branch's known square root of b*c.  That identity is asserted
    after each transition.
    """
    seen = set()

    def add_end(dd, ww):
        g = cgcd_n(base, n, ctx)
        if 1 < g < n:
            ctx.gcd_hits += 1
            ctx.gcd_depth[depth] += 1
            info['win'] = 'gcd'
            raise SplitFound(g)
        ctx.charge(4 * nbits(n) ** 2)
        t = ww * pow(base % n, -1, n) % n
        assert t * t % n * (dd % n) % n == 1
        if (dd, t) not in seen:
            seen.add((dd, t))
            endpoints.append((dd, t))

    try:
        add_end(d, w)
        for _ in range(MAX_CHAIN_STEPS):
            if abs(d) < X:
                break
            best = None
            for x, y in gauss_minima(n, abs(d), r, ctx):
                if y == 0:
                    continue
                skip = False
                for value in (x, y):
                    g = cgcd_n(value, n, ctx)
                    if 1 < g < n:
                        ctx.gcd_hits += 1
                        ctx.gcd_depth[depth] += 1
                        info['win'] = 'gcd'
                        raise SplitFound(g)
                    if g == n:
                        skip = True
                if skip:
                    continue
                ctx.charge(2 * nbits(n) ** 2)
                num = x * x - n * y * y
                assert num % d == 0
                ctx.charge(2 * nbits(n) ** 2)
                e = num // d
                if e == 0:
                    continue
                g = cgcd_n(e, n, ctx)
                if 1 < g < n:
                    ctx.gcd_hits += 1
                    ctx.gcd_depth[depth] += 1
                    info['win'] = 'gcd'
                    raise SplitFound(g)
                if g == n:
                    continue
                if recursive:
                    fe = factor_full(abs(e), ctx, depth + 1)
                    if fe is None:
                        info['aux_e'] += 1
                        continue
                    h_e, z = squarefree(fe, 1 if e > 0 else -1, ctx)
                    ctx.charge(nbits(h_e) * nbits(z))
                    den = h_e * z
                    g = cgcd_n(den, n, ctx)
                    if 1 < g < n:
                        ctx.gcd_hits += 1
                        ctx.gcd_depth[depth] += 1
                        info['win'] = 'gcd'
                        raise SplitFound(g)
                    if g == n:
                        continue
                    ctx.charge(2 * nbits(n) ** 2)
                    wnew = w * x % n * pow(den % n, -1, n) % n
                    dnew = h_e
                    add_end(dnew, wnew)
                    if abs(dnew) > 1:
                        mh = abs(dnew)
                        if cgcd(y, mh, ctx) != 1:
                            continue
                        rnew = (x % mh) * pow(y % mh, -1, mh) % mh
                    else:
                        rnew = 0
                else:
                    ctx.charge(2 * nbits(n) ** 2)
                    wnew = w * x % n * pow(e % n, -1, n) % n
                    dnew = e
                    add_end(dnew, wnew)
                    me = abs(dnew)
                    if me > 1:
                        if cgcd(y, me, ctx) != 1:
                            continue
                        rnew = (x % me) * pow(y % me, -1, me) % me
                    else:
                        rnew = 0
                ctx.steps += 1
                if best is None or abs(dnew) < abs(best[0]):
                    best = (dnew, wnew, rnew)
            if best is None or abs(best[0]) >= abs(d):
                break
            d, w, r = best
    except SplitFound as hit:
        return hit.args[0]
    return None


class SplitFound(Exception):
    pass


def split_once(n, ctx, *, shifts=2, roots=4, recursive=True, seed=0,
               info=None, depth=0):
    """One bounded split attempt for odd composite n; returns (factor|None, info)."""
    info = Counter() if info is None else info
    assert n % 2 == 1
    X = isqrt(n)
    ctx.charge(2 * nbits(n) ** 2)
    m0 = X + 2
    m0 += m0 & 1
    endpoints = []
    for sj in range(shifts):
        if ctx.left <= 0:
            break
        m = m0 + 2 * sj
        a = m * m - n
        c = (m + 2) * (m + 2) - n
        ctx.charge(2 * nbits(n) ** 2)
        info['shifts'] += 1
        for value in (m, m + 2, a, c):
            g = cgcd_n(value, n, ctx)
            if 1 < g < n:
                ctx.gcd_hits += 1
                ctx.gcd_depth[depth] += 1
                info['win'] = 'gcd'
                return g, info
        if recursive:
            fa = factor_full(a, ctx, depth + 1)
            fc = factor_full(c, ctx, depth + 1)
            if fa is None:
                info['aux_a'] += 1
            if fc is None:
                info['aux_c'] += 1
            branch_blocks = [] if fa is None else [p ** e for p, e in sorted(fa.items())]
        else:
            fsmall, cof = factor_base(a, ctx)
            if cof > 1:
                info['raw_cofactor'] += 1
            branch_blocks = [p ** e for p, e in sorted(fsmall.items())]
            if cof > 1:
                branch_blocks.append(cof)
            fc = None
        branches = {1: m}                # trivial root h=m gives b=1
        for mask in masks_for(branch_blocks, roots,
                              n ^ seed ^ (sj << 20) ^ (recursive << 28)):
            if mask == 0:
                continue
            h = crt_root(m, branch_blocks, mask, ctx)
            ctx.charge(2 * nbits(n) ** 2)
            b = (h * h - n) // a
            assert (h * h - n) % a == 0 and b != 0
            if b not in branches:
                branches[b] = h
            if len(branches) >= roots:
                break
        for b, h in sorted(branches.items(), key=lambda item: (abs(item[0]), item[0])):
            g = cgcd_n(b, n, ctx)
            if 1 < g < n:
                ctx.gcd_hits += 1
                ctx.gcd_depth[depth] += 1
                info['win'] = 'gcd'
                return g, info
            if g == n:
                continue
            g = cgcd_n(h, n, ctx)
            if 1 < g < n:
                ctx.gcd_hits += 1
                ctx.gcd_depth[depth] += 1
                info['win'] = 'gcd'
                return g, info
            if g == n:
                continue
            ctx.charge(4 * nbits(n) ** 2)
            base = h * (m + 2) % n * pow(m % n, -1, n) % n
            assert base * base % n == (b * c) % n
            if recursive:
                if fc is None:
                    info['blocked_c'] += 1
                    continue
                fb = Counter() if abs(b) == 1 else factor_full(abs(b), ctx, depth + 1)
                if fb is None:
                    info['aux_b'] += 1
                    continue
                fac = fb + fc
                d0, t0 = squarefree(fac, 1 if b > 0 else -1, ctx)
                w0 = t0 % n
                support = []
                for p, e in sorted(fac.items()):
                    if e & 1:
                        s = (h if fb.get(p, 0) & 1 else (m + 2)) % p
                        support.append((p, s))
                root_patterns = []
                for mask in masks_for([p for p, _ in support], roots,
                                      n ^ seed ^ (sj << 24) ^ (b & 0xffff)):
                    r, M = 0, 1
                    for j, (p, s) in enumerate(support):
                        rp = (-s) % p if (mask >> j) & 1 else s % p
                        ctx.charge(nbits(M) * nbits(p) + nbits(p) ** 2)
                        r += M * (((rp - r) * pow(M % p, -1, p)) % p)
                        M *= p
                    r = r % M if M > 1 else 0
                    r = min(r, (M - r) % M) if M > 1 else 0
                    if r not in root_patterns:
                        root_patterns.append(r)
                    if len(root_patterns) >= roots:
                        break
            else:
                if cgcd(b, c, ctx) != 1:
                    info['bc_skip'] += 1
                    continue
                ctx.charge(2 * nbits(n) ** 2)
                d0 = b * c
                w0 = 1
                mods = []
                if abs(b) > 1:
                    mods.append((abs(b), h))
                mods.append((c, (m + 2) % c))
                root_patterns = []
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        r, M = 0, 1
                        for mod, val in mods:
                            v = (s1 * val if mod != c else s2 * val) % mod
                            ctx.charge(nbits(M) * nbits(mod) + nbits(mod) ** 2)
                            r += M * (((v - r) * pow(M % mod, -1, mod)) % mod)
                            M *= mod
                        r %= M
                        r = min(r, M - r)
                        if r not in root_patterns:
                            root_patterns.append(r)
            for r0 in root_patterns:
                g = chain(n, X, base, d0, w0, r0, ctx, info, endpoints,
                          recursive, depth)
                if g is not None:
                    return g, info
    # Sign comparisons of all collected endpoints, grouped by signed kernel.
    groups = defaultdict(set)
    for d, t in endpoints:
        groups[d].add(t)
    for d, ts in groups.items():
        ts = sorted(ts)
        for i, t in enumerate(ts):
            if d == 1:
                ctx.comparisons += 1
                g = cgcd_n((t - 1) % n, n, ctx)
                if 1 < g < n:
                    ctx.cmp_hits += 1
                    ctx.cmp_depth[depth] += 1
                    info['win'] = 'comparison'
                    return g, info
            for u in ts[i + 1:]:
                ctx.comparisons += 1
                g = cgcd_n((t - u) % n, n, ctx)
                if 1 < g < n:
                    ctx.cmp_hits += 1
                    ctx.cmp_depth[depth] += 1
                    info['win'] = 'comparison'
                    return g, info
    return None, info


def attempt(n, budget=BUDGET, **kwargs):
    """One top-level bounded attempt; never raises OutOfBudget to the caller."""
    ctx = Ctx(budget)
    info = Counter()
    try:
        g, _ = split_once(n, ctx, info=info, **kwargs)
    except OutOfBudget:
        return 'miss_budget', None, ctx, info
    if g is not None:
        assert 1 < g < n and n % g == 0
        return 'split', g, ctx, info
    aux = sum(v for k, v in info.items() if k.startswith('aux_'))
    return ('miss_aux' if aux else 'miss_none'), None, ctx, info


def fixture_ok():
    for bits, pairs in FROZEN.items():
        for p, q in pairs:
            assert p != q and p.bit_length() == q.bit_length() == bits
            assert p < MR_LIMIT and q < MR_LIMIT
            for prime in (p, q):
                d, s = prime - 1, 0
                while d % 2 == 0:
                    d //= 2
                    s += 1
                for a in MR_BASES[:4] if prime < 3_215_031_751 else MR_BASES:
                    x = pow(a, d, prime)
                    if x in (1, prime - 1):
                        continue
                    for _ in range(s - 1):
                        x = x * x % prime
                        if x == prime - 1:
                            break
                    else:
                        raise AssertionError((prime, a))


def summarize(label, rows):
    wins = [r for r in rows if r[0] == 'split']
    costs = sorted(r[2].spent for r in rows)
    print(f'  {label}: {len(wins)}/{len(rows)} split, cost={sum(costs)} '
          f'(median {costs[len(costs)//2]}), '
          f'budget={sum(r[0]=="miss_budget" for r in rows)} '
          f'aux={sum(r[0]=="miss_aux" for r in rows)} '
          f'plain={sum(r[0]=="miss_none" for r in rows)}')
    calls, fails, auxf, plainf = Counter(), Counter(), Counter(), Counter()
    roles = Counter()
    for outcome, g, ctx, info in rows:
        calls.update(ctx.fcalls)
        fails.update(ctx.fail)
        auxf.update(ctx.fail_aux_bits)
        plainf.update(ctx.fail_plain_bits)
        roles.update({k: v for k, v in info.items() if k.startswith('aux_')})
    print('    factor_full calls by bits:',
          dict(sorted(calls.items())), 'total', sum(calls.values()))
    print('    factor_full failures:',
          dict(sorted(fails.items())), 'total', sum(fails.values()),
          '| aux-caused:', dict(sorted(auxf.items())),
          '| no-split:', dict(sorted(plainf.items())))
    print('    top-level aux roles:', dict(sorted(roles.items())))
    routes = Counter(r[3].get('win', '?') for r in rows if r[0] == 'split')
    print('    wins by route:', dict(sorted(routes.items())) or '{}')
    top_g = sum(r[2].gcd_depth[0] for r in rows)
    top_c = sum(r[2].cmp_depth[0] for r in rows)
    print('    gcd checks:', sum(r[2].gcd_checks for r in rows),
          ' hits all/top:', sum(r[2].gcd_hits for r in rows), '/', top_g,
          ' | comparisons:', sum(r[2].comparisons for r in rows),
          ' hits all/top:', sum(r[2].cmp_hits for r in rows), '/', top_c,
          ' | chain steps:', sum(r[2].steps for r in rows))


def run():
    fixture_ok()
    print(f'budget per attempt: {BUDGET} bit ops; base primes below {BASE_BOUND}')
    variants = (
        ('recursive shifts=1 roots=2', dict(shifts=1, roots=2, recursive=True)),
        ('recursive shifts=2 roots=4', dict(shifts=2, roots=4, recursive=True)),
        ('recursive S2R4 alt seed', dict(shifts=2, roots=4, recursive=True,
                                         seed=0x9E37)),
        ('recursive shifts=4 roots=8', dict(shifts=4, roots=8, recursive=True)),
        ('raw       shifts=2 roots=4', dict(shifts=2, roots=4, recursive=False)),
    )
    for bits, pairs in sorted(FROZEN.items()):
        ns = [p * q for p, q in pairs]
        print(f'== {bits}-bit factors, {2*bits}-bit N, {len(ns)} frozen inputs ==')
        per_variant = {}
        for label, kwargs in variants:
            rows = []
            for n in ns:
                outcome, g, ctx, info = attempt(n, BUDGET, **kwargs)
                rows.append((outcome, g, ctx, info))
            per_variant[label] = rows
            summarize(label, rows)
        rows = per_variant['recursive shifts=2 roots=4']
        print('    per input (main variant):')
        for i, (outcome, g, ctx, info) in enumerate(rows):
            detail = {k: v for k, v in info.items() if k != 'shifts'}
            print(f'      {i}: {outcome} spent={ctx.spent} calls='
                  f'{ctx.fcalls.total()} fails={ctx.fail.total()} '
                  f'first={ctx.first_fail} '
                  f'factor={g if g is not None else "-"} {detail}')
        print()
    print('All reported wins were verified by n % g == 0, 1 < g < n.')


def main(argv):
    if len(argv) == 1:
        run()
        return
    n = int(argv[1])
    budget = int(argv[2]) if len(argv) > 2 else BUDGET
    for label, kwargs in (
        ('recursive', dict(shifts=2, roots=4, recursive=True)),
        ('raw', dict(shifts=2, roots=4, recursive=False)),
    ):
        outcome, g, ctx, info = attempt(n, budget, **kwargs)
        print(label, outcome, 'factor', g, 'spent', ctx.spent,
              'left', ctx.left, 'calls', sum(ctx.fcalls.values()),
              'fails', sum(ctx.fail.values()), 'roles', dict(info),
              'gcd', (ctx.gcd_checks, ctx.gcd_hits),
              'cmp', (ctx.comparisons, ctx.cmp_hits))


if __name__ == '__main__':
    print('Python', sys.version.split()[0])
    main(sys.argv)
