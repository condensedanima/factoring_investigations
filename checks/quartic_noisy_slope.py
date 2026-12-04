"""Run: python3 checks/quartic_noisy_slope.py (fpylll, SymPy).
Oracle labels come from complete global character sums on small N. Only every
fourth prime keeps its label. The decoder sees N and the corrupted records,
not the clean traces, the good indices, the twists, or the factorization.
Expected: both prime divisors recovered separately for each of 65, 221, 1145;
a consistent but false unit slope gives no divisor. No randomness.
"""
from fractions import Fraction
from importlib.metadata import version as package_version
from math import prod
from sys import version

from fpylll import IntegerMatrix, LLL
from sympy import Poly, Symbol, primerange
from sympy.ntheory.modular import crt

from quartic_trace_ratio import jacobi, trace


def decode(n, primes, residues, d):
    b, mod = map(int, crt(primes, residues))
    basis = IntegerMatrix(d + 1, d + 1)
    basis[0, 0] = mod
    for j in range(1, d + 1):
        basis[j, 0] = -pow(b, j, mod) % mod
        basis[j, j] = 1
    LLL.reduction(basis, delta=0.75, method='proved')
    coeffs = list(basis[0])
    polynomial = Poly.from_list(coeffs[::-1], gens=Symbol('x'))
    factors = set()
    for root in polynomial.ground_roots():
        if root <= 0:
            continue
        num, den = map(int, root.as_numer_denom())
        if 1 < num + den < n and n % (num + den) == 0:
            factors.add(num + den)
    return factors


def check(p, q, primes, d):
    n = p * q
    baseline = trace(n, 1)
    recovered = []
    for r, other in ((p, q), (q, p)):
        a = next(i for i in range(2, n) if jacobi(i, r) == -1 and jacobi(i, other) == 1)
        slope = Fraction(trace(n, a), baseline)**2
        residues = []
        for i, ell in enumerate(primes):
            correct = slope.numerator * pow(slope.denominator, -1, ell) % ell
            if i % 4 == 0:
                guess = correct
            else:
                guess = 1 if i % 4 == 1 else pow(7, (ell + n) // 13, ell)
                if guess == correct:
                    guess = (guess + 1) % ell
            residues.append(guess)
        good = prod(primes[::4])
        power = 4 * (d + 1)
        assert good**power > ((d+1) * n**d)**power * 2**(d*(d+1)) * prod(primes)**4
        factors = decode(n, primes, residues, d)
        assert r in factors and not (factors - {p, q})
        recovered.append(r)
    return recovered


if __name__ == '__main__':
    print('Python', version.split()[0], 'fpylll', package_version('fpylll'), 'SymPy', package_version('sympy'))
    primes = list(primerange(1009, 2000))[:80]
    assert len(primes) == 80
    for pair in ((5, 13), (13, 17), (5, 229)):
        print(f'N={prod(pair)} good=20/80 recovered={check(*pair, primes, 8)}')
    assert not decode(65, primes, [1] * len(primes), 8)
    print('all-wrong unit slope: no divisor')
