"""Exact finite controls for salie-single-power-moment-factoring.md.

Run: python3 checks/salie_power_moment.py (Python 3, SymPy; versions printed).
Inputs fixed below, no randomness. Expect all assertions to pass. The independent
oracle expands a cyclic group ring of size N; the larger fixtures use supplied
primes. Neither is proposed as an evaluator on arbitrary unfactored inputs.
"""

from functools import cache
from math import comb, gcd, prod
from sys import version

import sympy as sp

X = sp.Symbol("X")


def moment_degree(n):
    return 1 << n.bit_length().bit_length()


def v2(n):
    return (n & -n).bit_length() - 1


def local_moment(p, e, d):
    pk = p**e
    prev = pk // p

    def ram(j):
        return pk * (j % pk == 0) - prev * (j % prev == 0)

    return comb(2*d, d)*ram(0) + 2*sum(
        comb(2*d, d+j)*ram(4*j) for j in range(1, d+1)
    )


def cyclic_trace(n, shifts, d):
    """Sum over all primitive n-th roots of |sum_j shifts[j] z^j|^(2d)."""
    state = [0] * n
    state[0] = 1
    for sign in (1, -1):
        steps = [((sign*j) % n, c) for j, c in shifts.items() if c]
        for _ in range(d):
            nxt = [0] * n
            for j, c in steps:
                for i, a in enumerate(state):
                    if a:
                        k = i+j
                        nxt[k if k < n else k-n] += c*a
            state = nxt
    # Mobius inversion of the traces over all l-th roots for l | n.
    divisors = [l for l in range(1, n+1) if n % l == 0]
    mu = {1: 1}
    for l in divisors[1:]:
        mu[l] = -sum(c for b, c in mu.items() if l % b == 0)
    return sum(mu[n//l]*l*sum(state[j] for j in range(0, n, l)) for l in divisors)


def defining_moment(n, d):
    shifts = {}
    for x in range(1, n):
        if gcd(x, n) == 1:
            j = (x + pow(x, -1, n)) % n
            shifts[j] = shifts.get(j, 0) + int(sp.jacobi_symbol(x, n))
    value, remainder = divmod(cyclic_trace(n, shifts, d), n**d)
    assert remainder == 0
    return value


@cache
def roots_moment(n, d):
    # At unit t, I_N(t) = |sum_{w^2=1} e_N(2tw)|^2. Direct root enumeration.
    shifts = {2*w % n: 1 for w in range(1, n) if w*w % n == 1}
    return cyclic_trace(n, shifts, d)


def supplied_factorization(n, primes):
    result = []
    for p in primes:
        exponent = 0
        while n % p == 0:
            exponent += 1
            n //= p
        if exponent:
            result.append((p, exponent))
    assert n == 1
    return result


def decode_squarefree(v, n, b, radix):
    r = v2(v)
    if not 1 <= r <= n.bit_length():
        return None
    w = v >> r
    elementary = []
    for j in range(r+1):
        weight = (-1)**j * b**(r-j)
        digit = (w * pow(weight, -1, radix)) % radix
        if j == 0 and digit != n:
            return None
        w = (w-weight*digit) // radix
        elementary.append(digit)
    if elementary[-1] != 1 or w != 0:
        return None
    coefficients = [(-1)**j * e for j, e in enumerate(reversed(elementary))]
    polynomial = sp.Poly.from_list(coefficients, X, domain=sp.ZZ)
    roots = []
    for (lo, hi), multiplicity in polynomial.intervals(eps=sp.Rational(1, 3)):
        candidate = int(sp.ceiling(lo))
        if (multiplicity != 1 or candidate > hi or polynomial.eval(candidate) != 0
                or not sp.isprime(candidate)):
            return None
        roots.append(candidate)
    return roots if len(roots) == r and prod(roots) == n else None


def factor_with_moments(n, oracle):
    if not n % 2:
        e = v2(n)
        return [2]*e + factor_with_moments(n >> e, oracle)
    original = n
    d = moment_degree(n)
    small = []
    for p in range(3, d+1, 2):
        e = 0
        while n % p == 0:
            e += 1
            n //= p
        if e:
            small.append((p, e))
    factors = [p for p, e in small for _ in range(e)]
    if n == 1:
        return factors
    known = prod(local_moment(p, e, d) for p, e in small)
    v, remainder = divmod(oracle(original), known)
    assert remainder == 0 and v > 0
    b, radix = comb(2*d, d)//2, 1 << (2*d-1)
    roots = decode_squarefree(v, n, b, radix)
    if roots is not None:
        return sorted(factors + roots)
    for h in range(1, min(v2(v), n.bit_length())+1):
        digit = ((v >> h) * pow(b, -h, radix)) % radix
        g = gcd(n, digit)
        if 1 < g < n:
            return sorted(factors + factor_with_moments(g, oracle) + factor_with_moments(n//g, oracle))
    raise AssertionError((original, n, 'no valid squarefree polynomial or proper gcd'))


def main():
    print(f'Python {version.split()[0]}, SymPy {sp.__version__}')
    controls = 0
    for n in (3, 9, 15, 25, 27, 35, 45, 105):
        factors = supplied_factorization(n, (3, 5, 7))
        for d in (1, 2, moment_degree(n)):
            actual = defining_moment(n, d)
            assert actual == roots_moment(n, d) == prod(local_moment(p, e, d) for p, e in factors)
            controls += 1
    print(f'{controls} exact comparisons to the defining signed Salié sum')

    for ps, independent in [((17,), True), ((17, 19), True), ((5, 17, 19), True),
                            ((17, 19, 23), True), ((17, 17), True), ((17, 17, 19), True),
                            ((17, 17, 17), True), ((2, 2, 5, 17, 19), True),
                            ((37, 37, 149, 149), False), ((101, 1009, 10007), False)]:
        n = prod(ps)
        primes = sorted(set(ps))
        calls = []

        def oracle(m):
            calls.append(m)
            d = moment_degree(m)
            value = prod(local_moment(p, e, d) for p, e in supplied_factorization(m, primes))
            if independent:
                direct = roots_moment(m, d)
                assert direct == value
                return direct
            return value

        assert factor_with_moments(n, oracle) == list(ps)
        if len(ps) == len(primes):
            assert calls == [n]
        print(f'N={n}: factors={ps}; oracle moduli={calls}; '
              f'{"direct group ring" if independent else "supplied-prime oracle"}')

    n, d = 17**2 * 19, 16
    b, radix = comb(2*d, d)//2, 1 << (2*d-1)
    v = roots_moment(n, d)
    digit = (v//4 * pow(b, -2, radix)) % radix
    assert digit == 17*16*19 and gcd(n, digit) == 17*19
    print(f'mixed-exponent first digit {digit} gives gcd {gcd(n, digit)}; ALL PASS')


if __name__ == '__main__':
    main()
