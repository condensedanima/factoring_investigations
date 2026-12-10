"""Finite direct counts for the spinor-content note; run with plain Python 3."""
from collections import Counter
from math import gcd, isqrt, prod
import sys


def roots(n):
    if n < 0:
        return ()
    a = isqrt(n)
    if a * a != n:
        return ()
    return (a, -a) if a else (0,)


def fg_counts(s):
    """Solve F and G for x, for every admissible y,z; count signed triples."""
    f, g = Counter(), Counter()
    for z in range(-(s // 4), s // 4 + 1):
        a = s * s - 16 * z * z
        for y in range(-isqrt(a), isqrt(a) + 1):
            for x in roots(a - y * y):
                f[gcd(x, y, z)] += 1
    for z in range(-(s // 2), s // 2 + 1):
        a = 2 * s * s - 8 * z * z
        for v in range(-isqrt(a), isqrt(a) + 1):
            if (v - z) % 2 == 0:
                y = (v - z) // 2
                for u in roots(a - v * v):
                    if (u - z) % 2 == 0:
                        x = (u - z) // 2
                        g[gcd(x, y, z)] += 1
    return f, g


def factor(n):
    factors = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            n //= d
            factors[d] = factors.get(d, 0) + 1
        d += 1
    if n > 1:
        factors[n] = 1
    return factors


def predicted_fg(s):
    fg = (Counter(), Counter())
    for d in range(1, s + 1):
        if s % d:
            continue
        t = s // d
        fg[t % 4 == 3][d] = 4 * prod(
            p ** (e - 1) * (p - (1 if p % 4 == 1 else -1))
            for p, e in factor(t).items()
        )
    return fg


def twist_shell(ell, radius):
    for z in range(-(radius // ell), radius // ell + 1):
        a = radius * radius - (ell * z) ** 2
        bound = isqrt(a // ell)
        for y in range(-bound, bound + 1):
            for x in roots(a - ell * y * y):
                yield x, y, z


def check_twist(ell, inert, split, c, root_at_split):
    """Check a mixed input and construct a nonempty sheared lattice from a witness."""
    n = inert * split
    assert (pow(inert, (ell - 1) // 2, ell), pow(split, (ell - 1) // 2, ell)) == (ell - 1, 1)
    assert all(pow(r, (ell - 1) // 2, ell) == 1 for r in factor(c))
    u, v = root_at_split
    assert u * u + ell * v * v == c * split
    # u+sqrt(-ell)*v squared gives a known, nontrivial solution at c*split.
    a, b = u * u - ell * v * v, 2 * u * v
    assert a and b and gcd(a, split) == gcd(b, split) == 1
    stats = Counter()
    # Use a small prime avoiding denominators to test the shear, independently of the counts.
    r = next(k for k in range(2, 100) if factor(k) == {k: 1} and gcd(k, c*n*b) == 1)
    h = (a * pow(b, -1, r)) % r
    hit = 0
    for x, y, z in twist_shell(ell, c * n):
        d = gcd(x, y, z, n)
        stats[d] += 1
        if (x - h * y) % r == 0:
            assert d == gcd((x - h * y) // r, y, z, n) == inert
            hit += 1
    assert set(stats) == {inert, n} and stats[n] == 2 and stats[inert] >= 4 and hit > 0
    return (ell, n, c, stats[inert], stats[n], r, h, hit)


def main():
    radii = list(range(1, 102, 2))
    for s in radii:
        f, g = fg_counts(s)
        assert (f, g) == predicted_fg(s)
        assert sum(f.values()) - sum(g.values()) == (4 if s % 4 == 1 else -4) * s
    print(f"Python {sys.version.split()[0]}; F,G exact content histograms at {len(radii)} odd radii (1..101)")
    for n in (21, 65, 77):
        f, g = predicted_fg(n)
        print(f"N={n}: F={dict(sorted(f.items()))}, G={dict(sorted(g.items()))}")
    # For ell=23 the split prime 13 is not represented by u²+23v², but 2*13
    # is not either. The reduced form [3,2,8] yields 3*13=4²+23 instead.
    cases = [(7, 3, 11, 1, (2, 1)), (23, 5, 13, 3, (4, 1)), (31, 3, 7, 5, (2, 1))]
    for args in cases:
        print("(ell,N,C,proper,axis,r,h,shear points) =", check_twist(*args))


if __name__ == '__main__':
    main()
