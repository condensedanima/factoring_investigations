"""Finite test of an explicit local-to-auxiliary-prime conjecture, CPython + SymPy.
Run: python3 checks/quartic_hasse_predictor.py. For four fixed 5-mod-8
semiprimes, independently obtain the target from both local cubic traces.
Compare it with the public, formally cancelled Hasse quotient at every prime
in (n^4,2*n^4]. Expect fewer than 1/n of the labels right in each case.
"""
from fractions import Fraction
from importlib.metadata import version as pkg_version
from sys import version
from sympy import isprime, primerange
from quartic_trace_ratio import trace


def check(p, q):
    assert isprime(p) and isprime(q) and p % 8 == 5 and q % 8 == 1
    N = p*q
    n = N.bit_length()
    target = Fraction(trace(p, 2) * trace(q, 2), trace(p, 1) * trace(q, 1))**2
    assert target.numerator + target.denominator == p
    Q = n**4
    hits = count = 0
    for ell in primerange(Q+1, 2*Q+1):
        prediction = pow(2, (N-1)//2, ell)
        hits += (prediction * target.denominator - target.numerator) % ell == 0
        count += 1
    assert hits * n < count
    print(f'N={N} n={n} slope={target} hits={hits}/{count} required={(count+n-1)//n}')


if __name__ == '__main__':
    print('Python', version.split()[0], 'SymPy', pkg_version('sympy'))
    for pair in ((5, 17), (13, 17), (29, 73), (101, 113)):
        check(*pair)
