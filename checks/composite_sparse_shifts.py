"""Functional additive shifts over an unfactored squarefree integer, with exact controls.

Run: python3 checks/composite_sparse_shifts.py (stdlib plus sparse_shift_finite_fields).
Inputs, seed and expected cosets are in controls(). No factorization or probable-prime oracle.
"""
from collections import defaultdict
from itertools import combinations, product
from math import gcd, isqrt, lcm
from platform import python_version
from random import Random, SystemRandom

from sparse_shift_finite_fields import NonUnit, solve_bounded


def _is_prime(n):
    # Fixed small table range, one cheap compositeness witness, then AKS.
    if n < 65536:
        return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))
    if n % 2 == 0 or pow(2, n - 1, n) != 1:
        return False
    bits = n.bit_length()
    for k in range(2, bits + 1):
        lo, hi = 1, 1 << ((bits + k - 1) // k)
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if mid**k < n:
                lo = mid
            else:
                hi = mid
        if hi**k == n:
            return False
    r = 2
    while True:
        common = gcd(n, r)
        if 1 < common < n:
            return False
        if r == n:
            return True  # Already checked every smaller divisor.
        if common == 1:
            v = 1
            for _ in range(bits**2):
                v = v * n % r
                if v == 1:
                    break
            else:
                break
        r += 1

    def multiply(a, b):
        out = [0] * r
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    out[(i + j) % r] += x * y
        return [x % n for x in out]

    for a in range(1, (1 + isqrt(r)) * bits + 1):
        base = [a, 1] + [0] * (r - 2)
        val = [1] + [0] * (r - 1)
        j = n
        while j:
            if j & 1:
                val = multiply(val, base)
            j //= 2
            if j:
                base = multiply(base, base)
        val[0] -= a
        val[n % r] -= 1
        if any(x % n for x in val):
            return False
    return True


def exponent_witness(n, pairs):
    k = max(1, sum(len(f) + len(g) for f, g in pairs)) ** 2
    m = 1
    for j in range(2, k + 1):
        m = lcm(m, j)
    for i in range(n):
        powers = {a[i] for pair in pairs for poly in pair for a in poly}
        for v in powers:
            if v > k:
                for j in range(1, k + 1):
                    m = lcm(m, v - j)
        for a, b in combinations(powers, 2):
            m = lcm(m, abs(a - b))
    return k, m


def marked_blocks(N, m, rng):
    """Yield (modulus, is_known_prime); False means a gcd=1 certificate was seen."""
    todo = [N]
    v = (m & -m).bit_length() - 1
    while todo:
        a = todo.pop()
        if _is_prime(a):
            yield a, True
            continue
        if a % 2 == 0:
            yield 2, True
            todo.append(a // 2)
            continue
        while True:
            u = rng.randrange(1, a)
            d = gcd(u, a)
            if d == 1:
                y = pow(u, m >> v, a)
                d = gcd(pow(y, 1 << v, a) - 1, a)
                if d == 1:
                    yield a, False
                    break
                if d == a:
                    for _ in range(v):
                        d = gcd(y - 1, a)
                        if 1 < d < a:
                            break
                        y = y * y % a
            if 1 < d < a:
                todo.extend((d, a // d))
                break


def _local_poly(poly, modulus, known):
    result = {}
    for a, c in poly.items():
        c %= modulus
        if not c:
            continue
        if known:
            a = tuple(1 + (v - 1) % (modulus - 1) if v else 0 for v in a)
        else:
            d = gcd(c, modulus)
            if d != 1:
                raise NonUnit(d)
        result[a] = (result.get(a, 0) + c) % modulus
    return {a: c for a, c in result.items() if c}


def _local_shifts(modulus, known, n, pairs, k):
    pairs = [(_local_poly(f, modulus, known), _local_poly(g, modulus, known)) for f, g in pairs]
    if any(bool(f) != bool(g) for f, g in pairs):
        return None
    frozen = {i for pair in pairs for poly in pair for a in poly for i, v in enumerate(a) if v > k}
    active = [i for i in range(n) if i not in frozen]
    frozen = sorted(frozen)
    blocks = defaultdict(lambda: ({}, {}))
    for j, pair in enumerate(pairs):
        for side, poly in enumerate(pair):
            for a, c in poly.items():
                key = j, tuple(a[i] for i in frozen)
                blocks[key][side][tuple(a[i] for i in active)] = c
    result = solve_bounded(modulus, len(active), list(blocks.values()))
    if result is None:
        return None

    def unfreeze(vec):
        out = [0] * n
        for i, v in zip(active, vec, strict=True):
            out[i] = v
        return tuple(out)

    offset, basis = result
    return unfreeze(offset), [unfreeze(h) for h in basis]


def _join(N, n, blocks, run):
    offset, generators = [0] * n, []
    work = list(blocks)
    while work:
        modulus, known = work.pop()
        try:
            part = run(modulus, known)
        except NonUnit as exc:
            d = exc.divisor
            assert 1 < d < modulus and modulus % d == 0
            work.extend(((d, known), (modulus // d, known)))
            continue
        if part is None:
            return None
        a, basis = part
        cofactor = N // modulus
        idem = cofactor * pow(cofactor, -1, modulus)
        for i, x in enumerate(a):
            offset[i] = (offset[i] + idem * x) % N
        generators.extend(tuple(idem * x % N for x in h) for h in basis)
    return tuple(offset), generators


def functional_shifts(N, n, pairs, rng=None):
    """Return None or (offset, additive generators); N is promised squarefree."""
    k, m = exponent_witness(n, pairs)
    return _join(N, n, marked_blocks(N, m, SystemRandom() if rng is None else rng),
                 lambda a, known: _local_shifts(a, known, n, pairs, k))


def annihilator(N, n, generators):
    """Exact generators of the support of the coset-injective HSP Fourier measurement."""
    units = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    polynomials = [{u: x % N for u, x in zip(units, h, strict=True) if x % N} for h in generators]

    def kernel(modulus, known):
        forms = [{u: x % modulus for u, x in f.items() if x % modulus} for f in polynomials]
        return solve_bounded(modulus, n, [(f, f) for f in forms])

    return _join(N, n, [(N, False)], kernel)[1]


def sample_span(N, n, basis, rng=None):
    rng = SystemRandom() if rng is None else rng
    y = [0] * n
    for v in basis:
        t = rng.randrange(N)
        for i, x in enumerate(v):
            y[i] = (y[i] + t * x) % N
    return tuple(y)


def _span(N, n, result):
    if result is None:
        return set()
    a, basis = result
    points = {tuple(a)}
    for v in basis:
        points = {tuple((x + t * y) % N for x, y in zip(c, v)) for c in points for t in range(N)}
    return points


def _eval(poly, x, N):
    ans = 0
    for e, c in poly.items():
        for v, power in zip(x, e):
            c = c * pow(v, power, N) % N
        ans += c
    return ans % N


def controls():
    rng = Random(20261215)
    num = 0
    for N, n, cases in [(6, 2, 12), (10, 2, 6), (15, 1, 20), (21, 1, 16), (35, 1, 16)]:
        domain = list(product(range(N), repeat=n))
        for j in range(cases):
            def poly():
                return {tuple(rng.randrange(17) for _ in range(n)): rng.randrange(1, N) for _ in range(3)}
            f = poly()
            pairs = [(f, f if j % 2 else poly())]
            if j % 3 == 0:
                u = poly()
                pairs.append((u, u))
            lhs = {x: tuple(_eval(f, x, N) for f, _ in pairs) for x in domain}
            rhs = {x: tuple(_eval(g, x, N) for _, g in pairs) for x in domain}
            want = {a for a in domain if all(lhs[tuple((v + d) % N for v, d in zip(x, a))] == rhs[x] for x in domain)}
            assert _span(N, n, functional_shifts(N, n, pairs, rng)) == want, (N, pairs)
            num += 1
    f = {(5,): 1, (1,): -1}
    h = functional_shifts(35, 1, [(f, f)], rng)
    assert _span(35, 1, h) == {(x,) for x in range(0, 35, 7)}
    assert gcd(35, *(v[0] for v in h[1])) == 7
    assert _span(15, 1, functional_shifts(15, 1, [({(5,): 1}, {(1,): 1})], rng)) == {(0,)}
    # Cubing permutes both fields of Z/55: the cosets of x+3y have distinct labels.
    f = {(3, 0): 1, (2, 1): 9, (1, 2): 27, (0, 3): 27}
    h = functional_shifts(55, 2, [(f, f)], rng)
    assert _span(55, 2, h) == {(-3*t % 55, t) for t in range(55)}
    dual = annihilator(55, 2, h[1])
    assert _span(55, 2, ((0, 0), dual)) == {(t, 3*t % 55) for t in range(55)}
    for _ in range(10):
        a, b = sample_span(55, 2, dual, rng)
        assert b == 3*a % 55
    # 2 is a public certificate at both primes. Neither factor is supplied to the solver.
    N = 1019 * 2039
    huge = (1018 * 2038 << 240) + 100
    f = {(huge, 0): 1, (0, 1): 1}
    pairs = [(f, f | {(0, 0): 7})]
    _, m = exponent_witness(2, pairs)
    assert gcd(pow(2, m, N) - 1, N) == 1

    class BaseTwo:
        def randrange(self, start, stop):
            return 2

    assert list(marked_blocks(N, m, BaseTwo())) == [(N, False)]
    assert functional_shifts(N, 2, pairs, BaseTwo()) == ((0, 7), [])
    # All displayed coefficients are units, but the rank of the two forms differs locally.
    a = {(1, 0): 1, (0, 1): 1}
    b = {(1, 0): 1, (0, 1): 1020}
    offset, directions = functional_shifts(N, 2, [(a, a), (b, b)], BaseTwo())
    assert all((x+y) % N == (x+1020*y) % N == 0 for x, y in [offset, *directions])
    assert gcd(N, *(y for _, y in directions)) == 2039
    print(f'Python {python_version()}; seed 20261215: {num} complete residue-table comparisons passed.')
    print('Period gcd 7 modulo 35; all 55 Fourier support values; formal/functional distinction passed.')
    print(f'{huge.bit_length()}-bit exponent: certified unsplit block {N}, unique shift (0, 7); CRT pivot split passed.')


if __name__ == '__main__':
    controls()
