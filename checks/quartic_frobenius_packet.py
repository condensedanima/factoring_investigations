"""Exact small cyclotomic check of untwisted-frobenius-packets, no random inputs.
Run: python3 checks/quartic_frobenius_packet.py (SymPy for Phi_N only).
Compute 4Z from a global cyclic autocorrelation. For all primes 17..97
coprime to each N with negative Jacobi sign, the squared Frobenius trace is
constant modulo Phi_N. The two actual integer constants must split N.
"""
from importlib.metadata import version as pkg_version
from math import gcd, prod
from sys import version
from sympy import Poly, Symbol, cyclotomic_poly, primerange
from quartic_trace_ratio import jacobi


def reduced(coeffs, monic):
    cs = list(coeffs)
    d = len(monic) - 1
    while len(cs) > d:
        v = cs.pop()
        if v:
            start = len(cs) - d
            for i, h in enumerate(monic[:-1]):
                cs[start+i] -= v*h
    return cs


def check(n):
    x = Symbol('x')
    phi = list(map(int, reversed(Poly(cyclotomic_poly(n, x), x).all_coeffs())))
    m = [0] * n
    for j in range(n):
        m[j*j % n] += jacobi(j, n)
    four_z = [0] * n
    nonzero = [(j, v) for j, v in enumerate(m) if v]
    for j, a in nonzero:
        for k, b in nonzero:
            four_z[(j-k) % n] += a*b
    records = {}
    for ell in primerange(17, 98):
        if jacobi(ell, n) != -1:
            continue
        s = four_z.copy()
        for j, v in enumerate(four_z):
            s[j*ell % n] += v
        s[0] -= 8*n
        nonzero_s = [(j, v) for j, v in enumerate(s) if v]
        square = [0]*n
        for j, a in nonzero_s:
            for k, b in nonzero_s:
                square[(j+k) % n] += a*b
        const, *rest = reduced(square, phi)
        assert not any(rest) and const % (64*n) == 0
        packet = const // (64*n)
        sq = {j*j % ell for j in range(ell)}
        candidates = {n*t % ell for t in sq if (1-t) % ell in sq}
        assert packet % ell in candidates and abs(4*len(candidates)-ell) <= 5
        divisor = gcd(packet, n)
        assert 0 < packet < n and 1 < divisor < n
        records.setdefault((packet, divisor), []).append(ell)
    return records


if __name__ == '__main__':
    print('Python', version.split()[0], 'SymPy', pkg_version('sympy'))
    for n in (65, 85, 221):
        records = check(n)
        assert len(records) == 2 and prod(d for _, d in records) == n
        print(f'N={n} (packet, gcd, prime count)={sorted((k,d,len(v)) for (k,d),v in records.items())}')
