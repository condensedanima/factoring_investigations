"""Exact checks for log/2026-12-05-batched-relation-cost.md (stdlib).

Run: python3 checks/batched_relation_cost_dec05.py
Tested with CPython 3.14.8. Inputs and expected output are fixed below.
The enumeration of roots is for auditing conditional probabilities only.
"""

from itertools import product
from math import gcd, prod


def kernel(a, d, k):
    """Return at least d-rows(a) kernel vectors independent mod 2, modulo 2**k."""
    m = 1 << k
    pivot = next(((i, j) for i, row in enumerate(a)
                  for j, value in enumerate(row) if value & 1), None)
    if k == 0 or not a:
        return [[int(i == j) for i in range(d)] for j in range(d)]
    if pivot is None:
        return kernel([[v // 2 for v in row] for row in a], d, k - 1)
    i, j = pivot
    p = [(v * pow(a[i][j], -1, m)) % m for v in a[i]]
    free = [c for c in range(d) if c != j]
    sub = [[(row[c] - row[j] * p[c]) % m for c in free]
           for h, row in enumerate(a) if h != i]
    vectors = []
    for v in kernel(sub, d - 1, k):
        full = v[:]
        full.insert(j, -sum(p[c] * t for c, t in zip(free, v)) % m)
        vectors.append(full)
    return vectors


def splits_alone(w, n):
    while w != 1:
        if 1 < gcd(w - 1, n) < n:
            return True
        w = w * w % n
    return False


def base_two_return(z, n):
    w = 1
    for t in range(1, n + 1):
        w = w * z % n
        if w & (w - 1) == 0:
            return t, w.bit_length() - 1
    raise AssertionError('a unit orbit must return to 1')


def matrix_control():
    # Lifting the mod-2 kernel naively fails here: (1,1,0,0) is not in
    # the kernel modulo 8. An even residual block follows the first unit pivot.
    a = [[1, 1, 0, 0], [2, 0, 2, 0]]
    vectors = kernel(a, 4, 3)
    parities = [tuple(t % 2 for t in v) for v in vectors]
    assert len(vectors) >= 2 and all(any(v) for v in parities)
    assert parities[0] != parities[1]
    for v in vectors:
        assert all(sum(x * y for x, y in zip(row, v)) % 8 == 0 for row in a)


def audit(n):
    # Input to the relation search is just n, smooth seed 1, bases z, cutoff 2.
    z = [n - 1, n - 1, 4]
    rows = [base_two_return(x, n) for x in z]
    assert rows == [(2, 0), (2, 0), (1, 2)]
    tau = max((t & -t).bit_length() - 1 for t, _ in rows)
    b = 2 << tau
    columns = [((1 << tau) // (t & -t)) * exponent for t, exponent in rows]
    v1, v2, *_ = kernel([[value % b for value in columns]], len(z), tau + 1)
    roots = [x for x in range(n) if x * x % n == n - 1]
    assert len(roots) == 4
    pair_splits = 0
    for x, y in product(roots, repeat=2):
        private = [x, y, 2]
        w = []
        for v in (v1, v2):
            numerator = sum(a * h for a, h in zip(columns, v))
            assert numerator % b == 0
            root = prod(pow(h, t // (t & -t) * j, n)
                        for h, (t, _), j in zip(private, rows, v))
            root = root * pow(2, -(numerator // b), n) % n
            assert pow(root, b, n) == 1
            w.append(root)
        assert not any(splits_alone(h, n) for h in w)
        # Here both roots square to -1, so the remaining digit test compares them.
        pair_splits += 1 < gcd(w[0] - w[1], n) < n
    assert pair_splits == 8
    print(f'N={n}: returns=2,2,1; individual splits 0/16, joint splits 8/16')


if __name__ == '__main__':
    matrix_control()
    audit(85)
    audit(425)
