"""Run: python3 checks/quartic_reciprocity_filter.py. CPython 3, standard library.

Check split and inert auxiliary primes' local angular fiber sizes, including
both axes, and a concrete false negative for the Gaussian quartic-symbol rule
at N=37*409, ell=11, candidate j=2. No prime distribution inference.
"""
from collections import Counter
from math import isqrt
from sys import version

from quartic_trace_ratio import jacobi, trace


if __name__ == '__main__':
    print('Python', version.split()[0])
    for ell in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        sq = {x*x % ell for x in range(ell)}
        counts = Counter(x*x % ell for x in range(ell) for y in range(ell)
                         if (x*x+y*y) % ell == 1)
        assert sum(counts.values()) == ell-jacobi(-1, ell)
        for t in range(ell):
            expected = 2 if t in (0, 1) else 4 if t in sq and (1-t) % ell in sq else 0
            assert counts[t] == expected
    p, q, ell = 37, 409, 11
    n = p*q
    assert all(all(v % d for d in range(2, isqrt(v)+1)) for v in (p, q, ell))
    assert jacobi(p, ell) == 1 and jacobi(q, ell) == -1
    packet = q*(trace(p, 1)//2)**2 % ell
    assert packet == 2 and n % 17 == 3
    # Norm(1+4i)=17. Sun 2.3 gives ((1+4i)/N)_4=(N/(1+4i))_4.
    assert pow(n, (17-1)//4, 17) == 13
    print('10 conics: exact fibers; N=15133, ell=11, packet=2 rejected (3^4 mod 17 = 13)')
