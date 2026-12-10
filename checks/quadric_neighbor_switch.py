"""Exact finite controls for log/2026-12-08-quadric-neighbor-switch.md.

Run: python3 checks/quadric_neighbor_switch.py (standard library, Python >=3.9).
The map and factor test take N, not its factors. The reference counts use the
labelled primes in FIXTURES. No random-number generator or lattice oracle.
Expected final line: all four residue cases and all three depths agree
"""

from itertools import product
from math import gcd
from platform import python_version


# (nonsplit prime, split prime, positive binary coefficient)
FIXTURES = ((3, 5, 1), (7, 5, 1), (5, 13, 3), (7, 11, 2))


def form(n, k, point):
    x, y, z, u, v = point
    return x*x + k*y*y + n*(z*z + u*v)


def primitive(point):
    d = gcd(*point)
    return tuple(a // d for a in point)


def move(n, k, point, tag, scale=1):
    """Cleared coordinates of (U,V)->(U/scale,scale*V) after n_tag."""
    x, y, z, u, v = point
    a, b, c = tag
    h = a*a + k*b*b + n*c*c
    return (n*scale*(x+v*a), n*scale*(y+v*b), n*scale*(z+v*c),
            n*u-2*(x*a+k*y*b+n*z*c)-v*h, n*scale*scale*v)


def factor_test(n, point):
    x, y, *_ = primitive(point)
    return gcd(n, x, y)


def check_neighbors(p, q, k):
    n = p*q
    assert pow(-k % p, (p-1)//2, p) == p-1
    root = next(a for a in range(q) if (a*a+k) % q == 0)
    # Last two inputs exercise depth >= 2 in V, with active slope nonzero
    # and zero respectively. The root is used to plant the former fixture.
    seeds = ((0, 0, 0, 0, 1), (n, 0, 0, 1, -n),
             (n*root, n, 0, 1, -n*(root*root+k)), (0, 0, n, 1, -n*n))
    counts = [0] * len(seeds)
    assert all(form(n, k, pt) == 0 and gcd(*pt) == 1 for pt in seeds)
    for a in range(n):
        for b in range(n):
            if gcd(n, a, b) != 1:  # ensure least matrix denominator N
                continue
            tag = (a, b, a-2*b)
            for j, pt in enumerate(seeds):
                raw = move(n, k, pt, tag)
                assert form(n, k, raw) == 0
                d = factor_test(n, raw)
                assert d in (p, n)
                counts[j] += d == p
    expected = [(p*p-1)*r for r in (2*(q-1), 2*(q-1), q, 0)]
    assert counts == expected, (p, q, k, counts, expected)
    # Standard terminal lattice: count smooth reductions of b(x)+U*V.
    # Its free z coordinate multiplies both counts by q and cancels.
    smooth = win = 0
    for a in range(q):
        for b in range(q):
            for u in range(q):
                for v in range(q):
                    if (a*a+k*b*b+u*v) % q or not (a or b or u or v):
                        continue
                    smooth += 1
                    win += not u and bool(a or b)
    assert smooth == (q-1)*(q+1)**2 and win == 2*(q-1)*q
    print(f'N={n}, k={k}: {counts} of {(p*p-1)*(q*q-1)} per seed; terminal {win}/{smooth}')


def check_depths():
    p, q, k = FIXTURES[0]
    n, pt = p*q, (0, 0, 0, 0, 1)
    assert primitive(move(n, k, pt, (1, 2, 0))) == (3, 6, 0, -1, 3)
    for h in range(3):
        mod, scale = q**(h+1), n**h
        count = total = 0
        for a in range(mod):
            for b in range(mod):
                if a % q == b % q == 0:
                    continue
                # Choose the lift so that the first active tag coordinate
                # is a unit also at p, without changing any q-adic digit.
                a_lift = a if a % p else a+mod
                raw = move(n, k, pt, (a_lift, b, 1), scale)
                count += factor_test(n, raw) == p
                total += 1
        assert total == (q*q-1)*q**(2*h)
        assert count == 2*(q-1)*q**h
        print(f'N={n}, denominator=N^{h+1}: {count}/{total}')


def check_target_lifts():
    p, q, k = FIXTURES[0]
    smooth = radical = 0
    for pt in product(range(q), repeat=5):
        value = form(p*q, k, pt)
        if not any(pt) or value % q:
            continue
        if pt[0] or pt[1]:
            smooth += q**4  # one linear condition on the five new digits
        elif value % (q*q) == 0:
            radical += q**5  # all first derivatives vanish
    assert smooth == 2*(q-1)*q**7 and radical == (q*q-1)*q**5
    print(f'target modulus {q*q}: smooth {smooth}, radical {radical}')


if __name__ == '__main__':
    print('Python', python_version())
    for fixture in FIXTURES:
        check_neighbors(*fixture)
    check_depths()
    check_target_lifts()
    print('all four residue cases and all three depths agree')
