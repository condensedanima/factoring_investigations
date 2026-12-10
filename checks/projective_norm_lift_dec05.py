"""Exact small controls for ../log/2026-12-05-projective-norm-lift.md.

Run: python3 checks/projective_norm_lift_dec05.py (standard library).
The fixed moduli, word norm and expected identities are below. Factor pairs are
used only for exhaustive references, never as a proposed navigation algorithm.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from platform import python_implementation, python_version


def square_units(r):
    return {x * x % r for x in range(1, r)}


def chart_and_smaller_determinant():
    n = 77
    b, c, t = 9, 4, 15
    d = b * c + t
    assert d - b * c == 3 * 5 and t.bit_length() < n.bit_length()
    assert not (square_units(7) & {3, 5})
    roots = [u for u in range(n) if u * u % n == t]
    assert roots == [13, 20, 57, 64]
    # u^{-1} times the projective representative has determinant one.
    lifts = [tuple(pow(u, -1, n) * x % n for x in (1, b, c, d)) for u in roots]
    assert all((a * d0 - b0 * c0) % n == 1 for a, b0, c0, d0 in lifts)
    for lift in lifts:
        assert sorted(gcd((other[0] * pow(lift[0], -1, n) - 1) % n, n)
                      for other in lifts) == [1, 7, 11, 77]
    print(f'N={n} centered determinant={t}; roots={roots}; each lift splits 2/4')


def torus_labels(r):
    # [1:t] and [0:1] have local norm-square class precisely in this list.
    squares = square_units(r)
    return {t for t in range(r) if (1 + t * t) % r in squares} | {r}


def label(x, y, primes):
    return tuple(y * pow(x, -1, r) % r if x % r else r for r in primes)


def sums_of_two(k):
    for x in range(isqrt(k) + 1):
        y = isqrt(k - x * x)
        if x * x + y * y == k:
            yield x, y


def short_directions(primes):
    p, q = primes
    n = p * q
    targets = set(product(torus_labels(p), torus_labels(q)))
    directions, squares = {}, set()
    b = isqrt(n - 1)
    for x in range(0, b + 1):
        for y in range(-b, b + 1):
            k = x * x + y * y
            if not 0 < k < n or gcd(k, n) != 1 or (x == 0 and y < 0):
                continue
            v = label(x, y, primes)
            if v not in targets:
                continue
            g = gcd(x, y)
            u = (x // g, y // g)
            assert directions.setdefault(v, u) == u
            if isqrt(k) ** 2 == k:
                squares.add(v)
    print(f'N={n}: {len(targets)} torus targets, {len(directions)} with norm <N, '
          f'{len(squares)} with square norm <N; one primitive direction per hit')


def reverse_sphere():
    p, q = 13, 17
    n = p * q
    m = 5 ** 5
    norm = m * m
    targets = set(product(torus_labels(p), torus_labels(q)))
    primitive_targets, used = set(), set()
    small_j_targets = set()
    example = None
    for j in range(norm // (4 * n * n) + 1):
        zw = list(sums_of_two(j))
        if not zw:
            continue
        k = norm - 4 * n * n * j
        for x, y0 in sums_of_two(k):
            if not x % 2 or y0 % 2:
                continue
            for z, w in zw:
                # Keep the LPS parity and exclude a common letter prime.
                if not (x % 5 or y0 % 5 or z % 5 or w % 5):
                    continue
                for y in {y0, -y0}:
                    v = label(x, y, (p, q))
                    assert v in targets
                    primitive_targets.add(v)
                    used.add(j)
                    if j <= 4:
                        small_j_targets.add(v)
                    if example is not None or not j or gcd(x, n) != 1:
                        continue
                    t = y * pow(x, -1, n) % n
                    scales = [a for a in range(n) if (a * a * (1 + t*t) - norm) % n == 0]
                    assert len(scales) == 4 and x % n in scales
                    r0, r1 = x % (2*n), y % (2*n)
                    u0, u1 = (x-r0) // (2*n), (y-r1) // (2*n)
                    assert (norm-r0*r0-r1*r1) % (4*n) == 0
                    offset = (norm-r0*r0-r1*r1) // (4*n)
                    assert (r0*u0+r1*u1-offset) % n == 0
                    assert (norm-x*x-y*y) // (4*n*n) == z*z+w*w == j
                    example = (x, abs(y), 2*n*z, 2*n*w, j, tuple(scales))
    assert example is not None
    print(f'N={n}, M=5^10: {len(primitive_targets)}/{len(targets)} torus targets, '
          f'{len(used)} successful complementary indices; J<=4 covers {len(small_j_targets)}')
    print('sphere witness (x,|y|,z,w,J,scales):', example)


def scalar_height(p, q):
    n = p*q
    target = (p*p+q*q) // 2
    # Relax the last three coordinates to divisibility by N^2 to check the
    # lower bound; the witness at equality has one perpendicular coordinate N.
    for h in range(1, target + 1):
        if gcd(h, n) != 1:
            continue
        for a in range(h):
            if (h*h-a*a) % (n*n) or gcd(h-a, n) not in {p, q}:
                continue
            assert h == target and h*h-a*a == n*n
            return h, a
    raise AssertionError('equality witness missing')


def global_scalar_gap():
    first = []
    for n in (15, 35):
        global_height = (n*n+1) // 2
        for h in range(1, global_height+1):
            if gcd(h, n) != 1:
                continue
            for a in range(h):
                j, rem = divmod(h*h-a*a, n*n)
                if rem:
                    continue
                g = gcd(h-a, n)
                if g in (1, n):
                    assert h == global_height and j == 1
                    first.append(h)
                else:
                    assert n % g == 0 and 1 < g < n
    assert first == [113, 613]
    print('first noncentral global-sign heights at N=15,35:', first)


def rank_control(p, q, rank):
    n = p*q
    zs = [z for z in range(n) if pow(z, rank, n) == 1]
    split = sum(any(1 < gcd(pow(z, k, n) - 1, n) < n
                    for k in range(1, rank+1) if rank % k == 0) for z in zs)
    assert len(zs) == gcd(rank, p-1) * gcd(rank, q-1)
    return Fraction(split, len(zs))


def four_square_completion():
    n, m = 35, 3**8
    assert m // 3 < 4*n*n <= m
    checked = 0
    for active in ((5, 7), (-1, 1, 1, 1)):
        d = sum(a*a for a in active) % n
        roots = [u for u in range(n) if u*u % n == d]
        assert len(roots) == 4
        for u in roots:
            scale = m * pow(u, -1, n) % n
            r = [scale * a % n for a in active]
            r = [v if v % 2 == (i == 0) else v-n for i, v in enumerate(r)]
            k0, rem = divmod(m*m - sum(v*v for v in r), 4*n)
            assert rem == 0
            x = [v + 2*n*((k0*pow(m*m, -1, n)*v+n//2) % n-n//2) for v in r]
            j, rem = divmod(m*m-sum(v*v for v in x), 4*n*n)
            assert j >= 0 and rem == 0
            # Small exhaustive reference completion, not the cited fast algorithm.
            pair = {a*a+b*b: (a, b) for a in range(isqrt(j)+1)
                    for b in range(isqrt(j-a*a)+1)}
            s = next(s for s in pair if j-s in pair)
            word = x + [2*n*w for w in pair[s]+pair[j-s]]
            assert sum(w*w for w in word) == m*m
            lam = sum(a*v for a, v in zip(active, x))*pow(d, -1, n) % n
            assert lam == scale and m*pow(lam, -1, n) % n == u
            checked += 1
    print(f'N={n}, m=3^8: completed and inverted {checked} rank-6/8 sphere lifts')


def main():
    print(python_implementation(), python_version())
    chart_and_smaller_determinant()
    short_directions((13, 17))
    four_square_completion()
    global_scalar_gap()
    reverse_sphere()
    heights = [((p*q), *scalar_height(p, q)) for p, q in ((3, 5), (5, 13), (7, 11), (3, 29))]
    assert heights == [(15, 17, 8), (65, 97, 72), (77, 85, 36), (87, 425, 416)]
    print('first mixed scalar returns (N,h,|a|):', heights)
    ranks = [((p*q, r), rank_control(p, q, r)) for p, q, r in
             ((7, 11, 2), (5, 11, 3), (7, 11, 3), (7, 13, 3), (5, 13, 4))]
    assert [v for _, v in ranks] == [Fraction(1, 2), 0, Fraction(2, 3), Fraction(4, 9), Fraction(5, 8)]
    print('order-separation fractions:', ', '.join(f'{key}: {v}' for key, v in ranks))


if __name__ == '__main__':
    main()
