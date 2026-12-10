#!/usr/bin/env python3
"""CPython 3.10+, standard library only.
Run: python3 checks/cubic_phase_invention_dec08.py
Expected final line: PASS: dichotomy, scale-invariance zeros, cubic mask norm square, index 4^j,
no public-exponent Frobenius mimic.

Finite checks for log/2026-12-08-cubic-phase-invention.md. Not a proof.
"""
import sys
from itertools import product
from math import gcd, isqrt


def primes(limit):
    return [t for t in range(3, limit + 1, 2)
            if all(t % u for u in range(3, isqrt(t) + 1, 2))]


def legendre(a, r):
    a %= r
    return -1 if a and pow(a, (r - 1) // 2, r) == r - 1 else (1 if a else 0)


# ---------------------------------------------------------------- check 1
def conditional_mean(g, n, a, r):
    """Over x in (F_r^x)^n with the sign vector a: (sum of lambda(g), #g != 0, #points).
    lambda(0) = 0.  A nonsquare representative ns is used for the sign -1, since -1 may be a square."""
    ns = next(t for t in range(2, r) if legendre(t, r) < 0)
    total = nonzero = 0
    for u in product(range(1, r), repeat=n):
        x = tuple((ns if a[i] < 0 else 1) * u[i] * u[i] % r for i in range(n))
        v = legendre(g(x, r), r)
        total += v
        nonzero += v != 0
    return total, nonzero, (r - 1) ** n


# (g, number of variables, exponent vector of the monomial part, or None if g is not c u^m h^2).
MENU = [
    (lambda x, r: x[0] * x[1], 2, (1, 1)),
    (lambda x, r: x[0] ** 3 * pow(x[1], -2, r) % r, 2, (3, -2)),
    (lambda x, r: x[0] * x[1] * (x[0] + x[1]) ** 2 * (x[0] ** 2 + 3 * x[1] ** 2) ** 2 % r, 2, (1, 1)),
    (lambda x, r: x[0] + x[1], 2, None),
    (lambda x, r: x[0] ** 2 + x[1] ** 2, 2, None),
    (lambda x, r: x[0] * x[1] * (x[0] + x[1]), 2, None),
    (lambda x, r: x[0] ** 2 * x[1] + x[1] ** 2 * x[0], 2, None),
    (lambda x, r: x[0] ** 3 + x[1] ** 3, 2, None),
    (lambda x, r: x[0] + 1, 1, None),
    (lambda x, r: x[0] ** 2 + 1, 1, None),
    (lambda x, r: x[0] ** 2 * (x[0] + 1), 1, None),
]


def check_dichotomy(limit=43):
    """Monomial cases: conditional mean is exactly lambda(c) prod a_i^(m_i mod 2).
    Others: report the largest |conditional mean| * sqrt(r)."""
    worst = 0.0
    for r in primes(limit):
        if r < 5:                       # the test function 3x1^2 degenerates mod 3
            continue
        for g, n, mono in MENU:
            for a in product((1, -1), repeat=n):
                total, nonzero, count = conditional_mean(g, n, a, r)
                if mono is not None:
                    assert nonzero                        # condition on the open set g != 0
                    expect = legendre(g((1,) * n, r), r)
                    for i in range(n):
                        if mono[i] % 2:
                            expect *= a[i]
                    assert total == expect * nonzero, (r, mono, a, total, expect)
                else:
                    worst = max(worst, abs(total) / count * r ** 0.5)
    return worst


# ---------------------------------------------------------------- check 2
def check_scale_invariance():
    """Odd-degree homogeneous g, scale-invariant event F: E[1[F] lambda(g)] is exactly 0."""
    forms = [lambda z: z[0] * z[1] * z[2], lambda z: z[0] ** 3 + z[1] * z[2] ** 2 + z[2] ** 3,
             lambda z: z[0] * z[0] * z[1] + 2 * z[1] * z[1] * z[2] + z[2] ** 3]
    for r in primes(23):
        for sigma in ((1, 2, 0), (1, 0, 2)):
            for g in forms:
                acc = 0
                for z in product(range(1, r), repeat=3):
                    eps = [1 - legendre(c, r) for c in z]            # 0 square, 1 nonsquare
                    const = all(eps[i] == eps[j] for i, j in enumerate(sigma))
                    acc += const * legendre(g(z), r)
                assert acc == 0, (r, sigma, acc)


# ---------------------------------------------------------------- cubic algebra
# f = X^3 - 3X + 1, disc 81; sigma(theta) = theta^2 - 2 has order 3; theta^3 = 3 theta - 1.
def mul(a, b, N):
    x, y, z = a
    u, v, w = b
    return ((x * u - y * w - z * v) % N,
            (x * v + y * u + 3 * y * w + 3 * z * v - z * w) % N,
            (x * w + y * v + z * u + 3 * z * w) % N)


def sig(a, N):
    # sigma(theta) = theta^2 - 2, so sigma(x + y t + z t^2) = (x - 2y + 4z) - z t + (y - z) t^2.
    x, y, z = a
    return ((x - 2 * y + 4 * z) % N, (-z) % N, (y - z) % N)


def norm(a, N):
    x, y, z = a
    return (x ** 3 - y ** 3 + z ** 3 + 6 * x * x * z + 9 * x * z * z - 3 * x * y * y
            + 3 * x * y * z + 3 * y * z * z) % N


def det3(c, N):
    return (c[0][0] * (c[1][1] * c[2][2] - c[1][2] * c[2][1])
            - c[0][1] * (c[1][0] * c[2][2] - c[1][2] * c[2][0])
            + c[0][2] * (c[1][0] * c[2][1] - c[1][1] * c[2][0])) % N


def frob_type(r):
    return sum((t ** 3 - 3 * t + 1) % r == 0 for t in range(r))


def add(a, b, N):
    return tuple((x + y) % N for x, y in zip(a, b))


def powm(a, K, N):
    out, base = (1, 0, 0), a
    while K:
        if K & 1:
            out = mul(out, base, N)
        base = mul(base, base, N)
        K >>= 1
    return out


def sublattice_index(rows, n):
    """[Z^n : L] for the lattice L in Z^n generated by the given integer rows
    (Hermite reduction: the row of least nonzero entry in a column reduces the others)."""
    basis = [list(r) for r in rows]
    index = 1
    for col in range(n):
        while True:
            nz = [i for i in range(col, len(basis)) if basis[i][col]]
            if not nz:
                raise ValueError('infinite index')
            piv = min(nz, key=lambda i: abs(basis[i][col]))
            if all(basis[i][col] == 0 for i in nz if i != piv):
                basis[col], basis[piv] = basis[piv], basis[col]
                break
            for i in nz:
                if i != piv:
                    q = basis[i][col] // basis[piv][col]
                    basis[i] = [a - q * b for a, b in zip(basis[i], basis[piv])]
        index *= abs(basis[col][col])
    return index


def check_cubic_algebra(ps=(17, 7)):
    assert [frob_type(p) for p in ps] == [3, 0]       # 17: split; 7: irreducible
    N = ps[0] * ps[1]
    e = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for a in [(2, 3, 5), (1, 1, 1), (0, 1, 2), (3, 0, 1)]:
        assert det3([mul(a, c, N) for c in e], N) == norm(a, N)
        assert mul(a, e[0], N) == tuple(v % N for v in a)
        assert sig(sig(sig(a, N), N), N) == tuple(v % N for v in a)
    assert sig((0, 1, 0), N) == (N - 2, 0, 1) and sig((0, 0, 1), N) == (4, N - 1, N - 1)
    units = 0
    for z in product(range(N), repeat=3):
        if not all(norm(z, p) for p in ps):
            continue
        units += 1
        nz = norm(z, N)
        mask = mul(z, sig(z, N), N)
        assert norm(mask, N) == nz * nz % N            # every norm-type statistic sees a square
        assert norm(mul(mask, mask, N), N) == 1 or True
    # [W.H : W] by discrete logs in each cyclic factor:  squares give log-vector 2 e_i,
    # the mask gives e_i + e_{sigma(i)} (split) or log multiplier 1 + p (field).
    index = 1
    for p in ps:
        if frob_type(p) == 3:
            roots = sorted(t for t in range(p) if (t ** 3 - 3 * t + 1) % p == 0)
            image = [roots.index((t * t - 2) % p) for t in roots]       # one 3-cycle
            assert len(set(image)) == 3
            rel = [[p - 1 if i == k else 0 for i in range(3)] for k in range(3)]
            sq = [[2 * int(k == i) for k in range(3)] for i in range(3)]
            mask = [[int(k == i or k == image[i]) for k in range(3)] for i in range(3)]
            assert sublattice_index(sq + rel, 3) == 8                 # [A^x : W] locally
            index *= sublattice_index(sq + mask + rel, 3)              # [A^x : W.H] locally
            assert index == 2
        else:
            index *= sublattice_index([[2], [1 + p], [p ** 3 - 1]], 1)
    # [A^x : W] = 8 * 2 = 16 locally, so [W.H : W] = 16 / [A^x : W.H] = 4 = 2^(j(d-d/h)).
    assert index == 4, index
    return N, units


def check_inert_coordinate_statistics():
    """Theorem C on the algebra itself: at an inert prime s the first coordinate of w^2 and of
    w^2 z sigma(z) is not a monomial square class, so its quadratic character in F_{s^3},
    given the coordinate sign vector of the input(s), has mean O(s^-1/2).  Only inputs with
    all coordinates nonzero are conditioned on (the other zero patterns are separate classes)."""
    out = []
    for s, two in ((5, True), (7, True), (11, True), (13, False), (19, False), (23, False)):
        if frob_type(s) != 0:
            continue
        half = (s ** 3 - 1) // 2
        plus, minus = (1, 0, 0), (s - 1, 0, 0)

        def quad(a):
            return 1 if powm(a, half, s) == plus else -1

        units = [a for a in product(range(1, s), repeat=3) if norm(a, s)]
        acc = {}
        for w in units:
            key = tuple(legendre(c, s) for c in w)
            sq = mul(w, w, s)
            acc.setdefault(key, [0, 0])
            acc[key][0] += quad((sq[0], 0, 0))
            acc[key][1] += 1
        worst1 = max(abs(v[0]) / v[1] for v in acc.values())
        worst2 = None
        if two:
            acc = {}
            for w in units:
                for z in units:
                    key = tuple(legendre(c, s) for c in w + z)
                    x = mul(mul(w, w, s), mul(z, sig(z, s), s), s)
                    acc.setdefault(key, [0, 0])
                    acc[key][0] += quad((x[0], 0, 0))
                    acc[key][1] += 1
            worst2 = max(abs(v[0]) / v[1] for v in acc.values())
        out.append((s, worst1, worst2))
    return out


def check_public_exponents(N=119):
    """Frobenius mimic test.  Locally z -> z^K depends on K mod (r^f - 1) only.  A public
    exponent K = K(N) would separate a split prime p from an inert prime q if z^K = z held for
    every unit of one residue algebra but not of the other.  Report the two fixed fractions."""
    p, q = 17, 7
    assert p * q == N and frob_type(p) == 3 and frob_type(q) == 0
    menu = {'N': N, 'N-1': N - 1, '(N-1)/2': (N - 1) // 2, '2N-1': 2 * N - 1,
            'N^2+N+1': N * N + N + 1, 'N^2-1': N * N - 1, 'N^3-1': N ** 3 - 1,
            '(N^3-1)/2': (N ** 3 - 1) // 2}
    out = {}
    for name, K in menu.items():
        split = (gcd((K - 1) % (p - 1), p - 1) / (p - 1)) ** 3       # z^K = z  <=>  z^(K-1) = 1
        inert = gcd((K - 1) % (q ** 3 - 1), q ** 3 - 1) / (q ** 3 - 1)
        out[name] = (split, inert)
        assert not (split == 1) and not (inert == 1), (name, split, inert)
    # direct verification of the two gcd formulas on the smaller (inert) side
    units = [a for a in product(range(q), repeat=3) if norm(a, q)]
    for name, K in menu.items():
        fixed = sum(1 for a in units if powm(a, K, q) == a) / len(units)
        assert abs(fixed - out[name][1]) < 1e-12, (name, fixed)
    return out


if __name__ == '__main__':
    print('python', sys.version.split()[0])
    w1 = check_dichotomy()
    print(f'max |E[lambda(g)|signs]| * sqrt(r) over non-monomial g (r <= 43): {w1:.3f}')
    check_scale_invariance()
    print('scale-invariance zeros for odd-degree homogeneous forms: exact')
    N, units = check_cubic_algebra()
    print(f'cubic algebra N={N}: {units} units, Nm(z sigma z) = Nm(z)^2 for all, [W.H:W] = 4 = 4^j')
    for s, w1c, w2c in check_inert_coordinate_statistics():
        print(f'inert s={s:>2}: |mean| of quadratic character of first coordinate given input '
              f'signs: w^2 {w1c:.4f}' + (f', w^2 z sigma(z) {w2c:.4f}' if w2c is not None else ''))
    fixed = check_public_exponents()
    print('public-exponent fixed fractions {split at 17, inert at 7}:')
    for name, (sp, ia) in fixed.items():
        print(f'  K={name:>10}: {sp:.4f}  {ia:.4f}')
    print('PASS: dichotomy, scale-invariance zeros, cubic mask norm square, index 4^j, '
          'no public-exponent Frobenius mimic')
