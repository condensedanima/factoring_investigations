"""Exact signed, ordered shell samplers. Run: python3 checks/many_square_sampler.py

Uses the sibling uniform_hecke_shell.py (SageMath's proven primality test).
The controls compare integer rank tables and individual rational output masses;
they do not infer uniformity from observed frequencies.
"""
from bisect import bisect_right
from math import isqrt
from random import SystemRandom
from typing import NamedTuple

from uniform_hecke_shell import raw_four, sample_four


class Axis(NamedTuple):
    a: int
    q: int
    r: int  # a closest representative of the prescribed class modulo q

    def energy(self, t):
        x = self.r + self.q * t
        return self.a * (x*x - self.r*self.r)


UNIT = Axis(1, 1, 0)


def _bins(axis, budget, cap, direction, level):
    """Bucket index, left endpoint/count, right endpoint, total multiplicity."""
    start = direction * level
    base = axis.energy(start)
    old_lo, old_hi = start, start - 1  # empty interval before bucket zero
    out = []
    for j in range(cap + 1):
        energy = base + ((j+1)*budget - 1) // cap
        h = isqrt(axis.r**2 + energy // axis.a)
        lo, hi = -((h+axis.r) // axis.q), (h-axis.r) // axis.q
        if direction == 1:
            lo = max(lo, start)
        elif direction == -1:
            hi = min(hi, start)
        left = old_lo - lo
        size = left + hi - old_hi
        if size:
            out.append((j, lo, left, old_hi+1, size))
        old_lo, old_hi = lo, hi
    return out


class _Table:
    """Count and unrank coarse-energy prefixes, or exact energies if cap=budget."""
    def __init__(self, axes, budget, cap, tag=None, exact=False):
        self.cap = cap
        self.rows = [[1] + [int(not exact)] * cap]
        self.bins = []
        cache = {}
        for i, axis in enumerate(axes):
            direction, level = tag[1:] if tag is not None and tag[0] == i else (0, 0)
            key = axis, direction, level
            if key not in cache:
                cache[key] = _bins(axis, budget, cap, direction, level)
            bins = cache[key]
            self.bins.append(bins)
            prev = self.rows[-1]
            row = [0] * (cap + 1)
            for j, _, _, _, size in bins:
                for b in range(j, cap + 1):
                    row[b] += size * prev[b-j]
            self.rows.append(row)
        self.size = self.rows[-1][cap]

    def unrank(self, rank):
        b = self.cap
        t = [0] * len(self.bins)
        for i in reversed(range(len(t))):
            for j, lo, left, right, size in self.bins[i]:
                if j > b:
                    break
                stride = self.rows[i][b-j]
                block = size * stride
                if rank < block:
                    z, rank = divmod(rank, stride)
                    t[i] = lo+z if z < left else right+(z-left)
                    b -= j
                    break
                rank -= block
            else:
                raise IndexError('rank outside table')
        return tuple(t)


def _residual(axes, budget, t):
    return budget - sum(axis.energy(v) for axis, v in zip(axes, t))


def _reduced(n):
    """Remove exactly the forced factors of two in every four-square coordinate."""
    e = (n & -n).bit_length()-1 if n else 0
    shift = max(0, (e-1)//2)
    return n >> (2*shift), shift


class _Tagged:
    """Dyadic mixture for arbitrary prefix coefficients and prescribed classes."""
    def __init__(self, axes, budget):
        tags = [(None, budget, budget)]
        for i, axis in enumerate(axes):
            c = 2 * axis.a * axis.q**2
            for sign in (-1, 1):
                b = axis.energy(sign)
                for level, g in ((1, b), (2, c)):
                    room = budget-axis.energy(sign*level)
                    if g and room > 0:
                        tags.append(((i, sign, level), room, g))
        self.den = max(g & -g for _, _, g in tags)
        self.entries = []
        self.stops = []
        total = 0
        for tag, room, g in tags:
            weight = room * (self.den // (g & -g))
            table = _Table(axes, room, min(room, 8*len(axes)**2), tag)
            total += weight * table.size
            self.entries.append((tag, weight, table))
            self.stops.append(total)
        self.total = total

    def draw(self, rng):
        rank = rng.randrange(self.total)
        i = bisect_right(self.stops, rank)
        _, weight, table = self.entries[i]
        start = self.stops[i-1] if i else 0
        return table.unrank((rank-start)//weight)

    def weight(self, t):
        # Called only on a *feasible* prefix: then every active table contains it.
        return sum(w for tag, w, _ in self.entries
                   if tag is None or tag[1]*t[tag[0]] >= tag[2])


def _draw_axes(axes, budget, rng):
    """Return prefix indices t and four ordinary suffix coordinates."""
    s = len(axes)
    if budget == 0:
        t = tuple(-rng.randrange(2) if 2*ax.r == ax.q else 0 for ax in axes)
        return t, (0, 0, 0, 0)
    if s == 0:
        return (), sample_four(budget, rng)
    if budget < 16*s:
        table = _Table(axes + (UNIT,)*4, budget, budget, exact=True)
        t = table.unrank(rng.randrange(table.size))
        return t[:s], t[s:]
    if UNIT in axes:
        table = _Table(axes, budget, min(budget, 8*s*s))
        while True:
            t = table.unrank(rng.randrange(table.size))
            n = _residual(axes, budget, t)
            if n >= 0:
                y = raw_four(n, budget, rng)
                if y is not None:
                    return t, y
    mixture = _Tagged(axes, budget)
    bits = budget.bit_length()
    while True:
        t = mixture.draw(rng)
        n = _residual(axes, budget, t)
        if n < 0:
            continue
        reduced, shift = _reduced(n)
        bound = max(1, reduced)
        if rng.randrange(4*bits*mixture.weight(t)) >= bound*bound.bit_length()*mixture.den:
            continue
        y = raw_four(reduced, bound, rng)
        if y is not None:
            return t, tuple(v << shift for v in y)


def sample_many(m, k, rng=None):
    """Uniform signed, ordered representation of nonnegative m as k >= 4 squares."""
    if m < 0 or k < 4:
        raise ValueError('expected m >= 0 and k >= 4')
    t, y = _draw_axes((UNIT,)*(k-4), m, SystemRandom() if rng is None else rng)
    return t + y


def sample_diagonal(m, coefficients, classes=None, rng=None):
    """Uniform solutions of sum a_i x_i^2=m, with optional (residue, modulus) pairs.

    At least four coefficient-one directions must be unrestricted (modulus 1).
    Return None precisely when no solution exists. Output respects input order.
    """
    if m < 0:
        raise ValueError('expected nonnegative target')
    coefficients = tuple(coefficients)
    classes = ((0, 1),)*len(coefficients) if classes is None else tuple(classes)
    if len(coefficients) != len(classes):
        raise ValueError('expected one congruence per coefficient')
    axes = []
    for a, (r, q) in zip(coefficients, classes):
        if a <= 0 or q <= 0:
            raise ValueError('expected positive integral coefficients and moduli')
        r %= q
        axes.append(Axis(a, q, r if 2*r <= q else r-q))
    tail = [i for i, ax in enumerate(axes) if ax == UNIT][-4:]
    if len(tail) < 4:
        raise ValueError('four unrestricted unit coefficients are required')
    head = [i for i in range(len(axes)) if i not in tail]
    pref = tuple(axes[i] for i in head)
    budget = m - sum(ax.a * ax.r**2 for ax in pref)
    if budget < 0:
        return None
    t, y = _draw_axes(pref, budget, SystemRandom() if rng is None else rng)
    out = [0] * len(axes)
    for i, ax, v in zip(head, pref, t):
        out[i] = ax.r + ax.q*v
    for i, v in zip(tail, y):
        out[i] = v
    return tuple(out)


def controls():
    from collections import Counter
    from fractions import Fraction
    from itertools import product
    from math import gcd
    from platform import python_version
    from random import Random
    from sage.version import version
    from uniform_hecke_shell import signed_shell

    print('Python', python_version(), 'SageMath', version)
    rng = Random(50399)
    assert sample_many(0, 7, rng) == (0,)*7
    # Every rank of the exact branch, with conflicting parity and a tied minimum.
    axes = (Axis(2, 4, 2), Axis(3, 3, -1)) + (UNIT,)*4
    exact = _Table(axes, 7, 7, exact=True)
    points = {exact.unrank(i) for i in range(exact.size)}
    ref = {(u, v)+y for u, v in product(range(-2, 3), repeat=2)
           for n in (7-axes[0].energy(u)-axes[1].energy(v),) if n >= 0
           for y in signed_shell(n)}
    assert len(points) == exact.size and points == ref
    # Check all tagged prefix ranks and one-point masses, including zero residuals.
    for axes, budget in [((Axis(63, 1, 0),), 64), ((Axis(1, 4, 2), Axis(6, 1, 0)), 96),
                         ((Axis(2, 5, -2), Axis(7, 3, 1)), 126)]:
        mix = _Tagged(axes, budget)
        proposals = Counter()
        for _, weight, table in mix.entries:
            support = {table.unrank(i) for i in range(table.size)}
            assert len(support) == table.size
            for t in support:
                proposals[t] += weight
        assert sum(proposals.values()) == mix.total
        h = isqrt(budget) + 3
        feasible = {t for t in product(range(-h, h+1), repeat=len(axes))
                    if _residual(axes, budget, t) >= 0}
        assert feasible == {t for t in proposals if _residual(axes, budget, t) >= 0}
        for t in feasible:
            n = _residual(axes, budget, t)
            small, shift = _reduced(n)
            b = max(1, small)
            assert {tuple(v << shift for v in y) for y in signed_shell(small)} == signed_shell(n)
            coin = Fraction(b*b.bit_length()*mix.den, 4*budget.bit_length()*mix.weight(t))
            assert 0 < coin <= 1
            atom = Fraction(proposals[t], mix.total) * coin / (24*b.bit_length()*b)
            assert atom == Fraction(mix.den, 96*budget.bit_length()*mix.total)
    assert sample_diagonal(3, [1]*5, [(2, 4)]+[(0, 1)]*4, rng) is None
    assert abs(sample_diagonal(4, [1]*5, [(2, 4)]+[(0, 1)]*4, rng)[0]) == 2
    for m, k in [(9, 4), (11, 8), (80, 7), (2**67, 5)]:
        z = sample_many(m, k, rng)
        assert len(z) == k and sum(v*v for v in z) == m
    # Untagged common-scale rejection is exponentially sparse in the bit length here.
    m = 4**40
    coeffs = (1, m-1, 1, 1, 1)
    z = sample_diagonal(m, coeffs, rng=rng)
    assert sum(a*v*v for a, v in zip(coeffs, z)) == m
    # Mixed roots exist without any prime congruence assumption in the reduction.
    N = 15
    mod = N*N
    roots = [x for x in range(-mod, mod+1, 2) if (x*x-1) % mod == 0]
    # mod is odd, so the progression starting at -mod+1 has the even representatives.
    even = [x for x in range(-mod+1, mod+1, 2) if (x*x-1) % mod == 0]
    assert len({x % mod for x in roots}) == len(even) == 4
    assert sum(1 < gcd(x-1, N) < N for x in even) == 2
    print('Exact prefix ranks, equal output masses, ramified inputs and mixed roots passed.')


if __name__ == '__main__':
    controls()
