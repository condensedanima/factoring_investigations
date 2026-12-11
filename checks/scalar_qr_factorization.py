"""Run python3 checks/scalar_qr_factorization.py (CPython 3.14, standard library).

Finite example from the QR companion. A=253, labels given by -1 and 2.
Compute the six scalar answers in the actual cubic tensor fibres. For the
remaining rows supply exact two-coordinate subgroups from known primes;
this part tests the decoder, not an algorithm for deciding QR.
Expected: (False, True, False), (False, False, True); squares 121, 529.
"""
from itertools import product
from math import prod

from bounded_prime_threshold_szk import crt, elllog, pp, primitive
from character_to_factor_dec07 import Ring
from nonadaptive_prime_power_profile import linear


PRIMES = (11, 23)
# The first conductor for each order must work at both primes: the toy
# example skips trial division and only uses pairs with this first coordinate.
ROWS = {3: (7, 13, 31, 43), 9: (73, 19), 5: (31, 41), 7: (43, 29)}
TARGETS = (7, 19, 31, 43)


def cubic_tensor(p):
    # Fix x in F_{p^3}. Each choice of y gives one factor of the tensor.
    field = Ring(p, (-1, -2, 1))
    x = (0, 1, 0)
    assert all((a**3 + a*a - 2*a - 1) % p for a in range(p))

    def sub(a, b):
        return tuple((u - v) % p for u, v in zip(a, b))

    def tau(y):
        two_minus_2y = tuple(2 * (u - v) for u, v in zip(field.one, y))
        return sub(two_minus_2y, field.mul(y, y))

    def root(y):
        square = field.mul(y, y)
        cube = field.mul(square, y)
        return all((u + v - 4*w + c) % p == 0
                   for u, v, w, c in zip(cube, square, y, field.one))

    ys = [y for y in product(range(p), repeat=3) if root(y)]
    assert len(ys) == 3 and all(field.power(y, p) == tau(y) != y for y in ys)
    sx = sub(sub(field.one, x), field.mul(x, x))
    assert field.power(x, p) == (sx if p == 11 else sub(sub(field.one, sx), field.mul(sx, sx)))
    minus_one = (p - 1, 0, 0)
    half = (p**3 - 1) // 2
    norms = {field.power(sub(x, y), 1 + p + p*p) for y in ys}
    expected = (1, 8, 10) if p == 11 else (4, 13, 14)
    assert norms == {(a, 0, 0) for a in expected}
    assert {field.power(sub(x, y), half) for y in ys} == {field.one, minus_one}

    def square(j):
        # At the selected prime -1 is nonsquare, and the first quadratic
        # adjunction splits. The second must be a field in every component.
        for y in ys:
            sy = (y, tau(y), tau(tau(y)))[j]
            radicand = field.mul(sub(y, x), sub(sx, sy))
            if field.power(radicand, half) != minus_one:
                return False
        return True

    return tuple(square(j) for j in range(3))


def cubic_queries():
    local = {p: cubic_tensor(p) for p in PRIMES}
    answers = []
    for radicand in (-2, 2):
        split = [p for p in PRIMES if pow(radicand, (p - 1)//2, p) == 1]
        answers.append(tuple(all(local[p][j] for p in split) for j in range(3)))
    assert answers == [(False, True, False), (False, False, True)]
    print(*answers)
    return answers


def direction(d, rows, p, first_pair):
    def slopes(t, u):
        if (d, t, u) == (3, 7, 13):
            return [j for j, yes in enumerate(first_pair) if yes]
        a, b = elllog(t, d, p), elllog(u, d, p)
        return [i*b % d for i in range(d) if i*a % d == 1]

    t = rows[0]
    assert slopes(t, t) == [1], (p, d, t)
    result = []
    for u in rows:
        j, = slopes(t, u)
        result.append(j)
    return result


def decode(a, answers):
    values = {}
    for d, rows in ROWS.items():
        h = next(pp(d))[0]
        cols = [direction(d, rows, p, ans) for p, ans in zip(PRIMES, answers)]
        if d == 3:
            assert [v[:2] for v in cols] == [[1, 1], [1, 2]]
        matrix = list(map(list, zip(*cols)))
        scales = linear(matrix, [elllog(t, d, a) for t in rows], h, d)
        for t, row in zip(rows, matrix):
            values[t, d] = tuple(c*k % d for c, k in zip(row, scales))
    return values


def main():
    answers = cubic_queries()
    a = prod(PRIMES)
    values = decode(a, answers)
    assert values[7, 3] == (1, 2) and values[13, 3] == (1, 1)
    assert prod(TARGETS) > a*a
    for i, p in enumerate(PRIMES):
        residues = []
        for t in TARGETS:
            k = crt([(values[t, d][i], d) for _, d in pp((t - 1)//2)])
            residues.append((pow(primitive(t), 2*k, t), t))
        assert [x for x, _ in residues] == ([2, 7, 28, 35] if i == 0 else [4, 16, 2, 13])
        assert crt(residues) == p*p
        print(p, '->', crt(residues))

    # Same local tests, but e_11 = 3 annihilates the first cubic column.
    repeated = decode(11**3 * 23, answers)
    assert repeated[7, 3] == (0, 2)
    for (t, d), pair in repeated.items():
        assert pair == (elllog(t, d, 11**3), elllog(t, d, 23))


if __name__ == '__main__':
    main()
