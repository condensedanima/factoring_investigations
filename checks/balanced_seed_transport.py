"""Finite arithmetic controls for the balanced curve-address menu (Python 3.10+).

The size-8 Margulis–Gabber–Galil walk is the multigraph in Hoory, Linial
and Wigderson, “Expander graphs and their applications”, section 8:
https://doi.org/10.1090/S0273-0979-06-01126-8 . Keep parallel edges and loops.

The fixed balanced fixture uses six CRT coordinates, two Toeplitz queries and
one walk step so both directions can be exhausted. It checks neither the
spectral bound nor the asymptotic prime/exception counts. In the theorem the
Toeplitz list has polynomial width in the bit length and the walk consumes all
remaining seed triples; neither walk labels nor target ranks are advice.
"""

from collections import Counter
from itertools import combinations, product
from math import gcd, prod


def public_moduli(n, primes):
    # X0 = largest power of two <= sqrt(n); no factor or shell endpoint used.
    x0 = 1 << ((n.bit_length() - 1) // 2)
    mods = []
    for ell in primes:
        m = ell
        while (m - m // ell) ** len(primes) < 4 * x0:
            m *= ell
        mods.append(m)
    return tuple(mods)


def unit(h, ell):
    a, b = divmod(h, ell - 1)
    return ell * a + b + 1


def rank(row, primes, sizes, skip=None):
    value = 0
    for i, (u, ell, size) in enumerate(zip(row, primes, sizes)):
        if i != skip:
            value = value * size + u - u // ell - 1
    return value


def unrank(value, primes, sizes):
    row = []
    for ell, size in zip(reversed(primes), reversed(sizes)):
        value, h = divmod(value, size)
        row.append(unit(h, ell))
    assert value == 0
    return tuple(reversed(row))


def mgg_step(x, y, label, mask):
    sign = -1 if label & 1 else 1
    offset = (label >> 1) & 1
    if label < 4:
        return (x + sign * (2 * y + offset)) & mask, y
    return x, (y + sign * (2 * x + offset)) & mask


def toeplitz(vertex, k, b, z):
    # Column c is the k-bit window of diagonals starting at bit c.
    word = vertex >> (k + b - 1)
    while z:
        bit = z & -z
        word ^= vertex >> (bit.bit_length() - 1)
        z -= bit
    return word & ((1 << k) - 1)


def offsets(seed, m, ell, size, b, step_limit=None):
    k = (size - 1).bit_length()
    half = (2 * k + b) // 2  # pad the 2k+b-1 initial bits to an even width
    assert m >= 2 * half
    seed &= (1 << m) - 1
    mask = (1 << half) - 1
    x, y = seed & mask, (seed >> half) & mask
    labels = seed >> (2 * half)
    steps = (m - 2 * half) // 3
    if step_limit is not None:
        assert steps >= step_limit
        steps = step_limit
    for t in range(steps + 1):
        vertex = x | (y << half)
        for z in range(1 << b):
            yield unit(toeplitz(vertex, k, b, z) % size, ell)
        if t < steps:
            x, y = mgg_step(x, y, labels & 7, mask)
            labels >>= 3


def paths(start, primes, mods, sizes, b, step_limit, inverse):
    """Endpoint multiplicities of the proof map, or its public inverse menu."""
    rows = Counter({start: 1})
    axes = range(len(mods))
    for i in reversed(axes) if inverse else axes:
        after = Counter()
        m = prod(sizes[:i] + sizes[i + 1:]).bit_length() - 1
        for row, count in rows.items():
            seed = rank(row, primes, sizes, skip=i)
            for u in offsets(seed, m, primes[i], sizes[i], b, step_limit):
                if inverse:
                    u = pow(u, -1, mods[i])
                out = row[:i] + (row[i] * u % mods[i],) + row[i + 1:]
                after[out] += count
        rows = after
    return rows


def check_sampler():
    assert [mgg_step(3, 5, i, 15) for i in range(8)] == [
        (13, 5), (9, 5), (14, 5), (8, 5), (3, 11), (3, 15), (3, 12), (3, 14)]
    for z, w in combinations(range(4), 2):
        # All 128 raw seeds; every ordered pair of three-bit outputs occurs twice.
        joint = Counter((toeplitz(v, 3, 2, z), toeplitz(v, 3, 2, w)) for v in range(128))
        assert joint == dict.fromkeys(product(range(8), repeat=2), 2)
    # A second label of 6 after label 3 moves (1,3)->(2,3)->(2,0) mod 4.
    # k=2, b=1: at each vertex (x,y) the two words are y and x XOR y.
    seed = 1 | (3 << 2) | (3 << 4) | (6 << 7)
    assert list(offsets(seed, 10, 2, 4, 1)) == [7, 5, 7, 3, 1, 5]


def check_balanced_menu():
    n = 1_022_117  # the address calculation takes n, not a proposed factor
    primes = (2, 3, 5, 7, 11, 13)
    mods = public_moduli(n, primes)
    assert mods == (8, 9, 5, 7, 11, 13)
    sizes = tuple(m - m // ell for m, ell in zip(mods, primes))
    # Independent lexicographic oracle, including first/last ordinals and skips
    # in the increasing list of units at higher prime powers.
    units = [tuple(u for u in range(m) if gcd(u, m) == 1) for m in mods[:3]]
    for j, row in enumerate(product(*units)):
        assert unrank(j, primes[:3], sizes[:3]) == row
        assert rank(row, primes[:3], sizes[:3]) == j
    nrow = tuple(n % m for m in mods)
    public = paths(nrow, primes, mods, sizes, 1, 1, inverse=True)
    addresses = {rank(row, primes, sizes): count for row, count in public.items()}
    assert (sum(addresses.values()), len(addresses)) == (4096, 574)
    # The single canonical nonunit target below p is reached twice. The factor
    # labels are used only for this oracle, not for selecting a shear or seed.
    p, q = 1009, 1013
    assert n == p * q and p < q <= 9 * p // 8
    assert {j: c for j, c in addresses.items() if j < p and gcd(j, prod(mods)) > 1} == {77: 2}
    target = unrank(77, primes, sizes)
    partners = paths(target, primes, mods, sizes, 1, 1, inverse=False)
    assert partners[nrow] == 2
    print(f"N={n}: 4096 paths, {len(addresses)} distinct addresses; rank 77 hits twice")


if __name__ == "__main__":
    check_sampler()
    check_balanced_menu()
