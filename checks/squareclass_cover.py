"""Exact finite laws for claims/squareclass-cover-dual-rails.md.

Run: python3 checks/squareclass_cover.py (standard library, Python >= 3.8).
Expected: finite basis guards and mixed-exponent square-coset laws: OK.
"""
from collections import Counter
from itertools import product
from math import gcd
import platform


def span(vectors):
    out = {0}
    for v in vectors:
        out |= {a ^ v for a in out}
    return out


def check_bases():
    # Enumerate all ordered guesses, including repetitions, zeroes, wrong
    # dimensions, and vectors outside the guessed subspace.
    for d in range(4):
        space = range(1 << d)
        for k in range(d + 2):
            basis_count = 0
            for b in product(space, repeat=k):
                full = span(b)
                omit = [span(b[:j] + b[j + 1:]) for j in range(k)]
                independent = all(v not in s for v, s in zip(b, omit))
                assert independent == (len(full) == (1 << k))
                if len(full) == len(space) and independent:
                    basis_count += 1
                for u in space:
                    pos = u != 0
                    neg = all(v not in s and (v ^ u) not in s
                              for v, s in zip(b, omit))
                    if u in full and independent:
                        assert pos != neg
                    if not independent:
                        assert not neg
            if k == d:
                count = 1
                for j in range(k):
                    count *= (1 << d) - (1 << j)
                assert basis_count == count
                assert 4 * count > (1 << (d * k))


def check_cosets():
    # R = Z/(3^2*5). The Jacobi pairing ignores 3, but unit 11
    # is nonsquare there and square at 5. A second independent finite
    # algebra factor is Z/7. The direct-product law uses literal units.
    n = 45
    units = [w for w in range(n) if gcd(w, n) == 1]
    units7 = range(1, 7)
    def cls(pair):
        w, z = pair
        return ((w % 3 != 1) | ((w % 5 not in (1, 4)) << 1)
                | ((z % 7 not in (1, 2, 4)) << 2))
    u = (11, 1)
    assert cls(u) == 1
    generators = [(11, 1), (7, 1), (1, 3)]
    assert [cls(x) for x in generators] == [1, 2, 4]
    def law(mu, source, bit):
        out = Counter()
        for coeff in product((0, 1), repeat=len(source)):
            a, b = mu if bit else (1, 1)
            for (g, h), enabled in zip(source, coeff):
                if enabled:
                    a, b = a * g % n, b * h % 7
            for w, z in product(units, units7):
                out[a * w * w % n, b * z * z % 7] += 1
        return out
    for source in ([], generators, [generators[1], generators[2]],
                   [u, u], [generators[0], generators[2]]):
        for mu in [(1, 1), u, (7, 3), (8, 3)]:
            a, b = law(mu, source, 0), law(mu, source, 1)
            if cls(mu) in span(map(cls, source)):
                assert a == b
            else:
                assert a.keys().isdisjoint(b)


if __name__ == '__main__':
    check_bases()
    check_cosets()
    print('finite basis guards and mixed-exponent square-coset laws: OK',
          '(Python ' + platform.python_version() + ')')
