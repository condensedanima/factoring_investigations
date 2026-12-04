"""Run: python3 checks/cubic_intensity_axes.py (CPython 3, standard library).

For N=35,55,65 compute the complete cubic sum directly for every twist, without
any CRT formula. Expect four nonunit coefficients of magnitude 2, four unit
coefficients of magnitude 1, DC 4, and unit-plus-DC projection RMS error 4.
Also check one known prime pad 11 on N=35 at twists 0,1,7,34 by summing
all 385^2 terms independently; expect the declared CRT gain at every twist.
"""

from cmath import exp
from math import cos, gcd, tau
from sys import version


def check_padding(n, values):
    ell = 11
    m, n2, ell2 = n*ell, n*n, ell*ell
    m2 = m*m
    gain = 1 + cos(tau/ell2)
    for t in (0, 1, 7, n-1):
        first = ell2 * (1 - n*t*pow(2, -1, n2)) % n2
        second = n2*pow(4, -1, ell2) % ell2
        a = first + n2*((second-first)*pow(n2, -1, ell2) % ell2)
        assert gcd(a, m) == 1
        amp = sum(exp(1j*tau*(a*x*(x*x-3) % m2)/m2) for x in range(m2))/m
        assert abs(abs(amp)**2/8 - gain*values[t]/4) < 1e-9


def check(n):
    n2 = n*n
    omega = [exp(1j*tau*k/n2) for k in range(n2)]
    # Group the n^2 direct terms by x mod n once; only the linear twist varies.
    sums = [0j]*n
    for x in range(n2):
        sums[x % n] += omega[(x*(x*x-3)) % n2]/n
    en = omega[::n]
    values = [abs(sum(a*en[t*r % n] for r, a in enumerate(sums)))**2 for t in range(n)]
    hats = [sum(y*en[-t*k % n] for t, y in enumerate(values))/n for k in range(n)]
    roots = {x for x in range(n) if x*x % n == 1}
    u = min(roots - {1, n-1})
    axes = {(s*u+j) % n for s in (-1, 1) for j in (-1, 1)}
    units = {(s*r) % n for s in (-2, 2) for r in (1, u)}
    for k, h in enumerate(hats):
        expected = 4 if k == 0 else 2 if k in axes else 1 if k in units else 0
        assert abs(abs(h)-expected) < 1e-10
    residual = sum(abs(h)**2 for k, h in enumerate(hats) if 1 < gcd(k, n) < n)**0.5
    assert abs(residual-4) < 1e-10
    if n == 35:
        check_padding(n, values)
    return sorted({gcd(k, n) for k in axes}), residual


if __name__ == '__main__':
    print('Python', version.split()[0])
    for n in (35, 55, 65):
        divisors, error = check(n)
        print(f'N={n} divisor gcds={divisors} projection RMS={error:.8f}')
    print('Padded N=35, prime 11: four full-sum CRT readings passed')
