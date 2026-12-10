"""Run python3 checks/shor_jacobi_coin.py. Python/NumPy versions printed; no seed.
Exhaust all unit shifts at the fixed moduli; finite FFT comparisons, not an asymptotic proof.
Expect each complete coefficient <= sqrt(N) and the direct single-coin score reproduced.
"""
from math import gcd, prod, sqrt
from sys import version
import numpy as np


def check(primes, a):
    n = prod(primes)
    b = pow(a, 1 << n.bit_length(), n)
    w, z = [], 1
    while not w or z != 1:
        w.append(z)
        z = z*b % n
    r = len(w)
    assert r > 1 and r % 2
    h = 1 << (r.bit_length()-1)
    s = 1 if 2*r <= 3*h else 3
    if s == 3:
        h *= 4
    R, q = s*r, 2*h
    jac = np.ones(n, dtype=np.int8)
    for p in primes:
        table = -np.ones(p, dtype=np.int8)
        table[0] = 0
        table[[j*j % p for j in range(1, p)]] = 1
        jac *= table[np.arange(n) % p]
    unit_shifts = [t for t in range(n) if gcd(n,t) == 1]
    wave = (1-R/q)*np.cos(2*np.pi*(R*np.arange(h) % q)/q)/h
    work = np.array(w)
    clock = np.arange(h)//s
    full = 0.
    best = [0.] * s
    for i in range(0, len(unit_shifts), 32):
        t = np.array(unit_shifts[i:i+32])
        values = jac[(work[None,:]+t[:,None]) % n]
        full = max(full, float(np.abs(np.fft.fft(values, axis=1)).max()))
        for c in range(s):
            scores = np.sum(values[:,clock[c::s]]*wave[None,c::s], axis=1)
            best[c] = max(best[c], float(np.abs(scores).max()))
    assert full <= sqrt(n)+1e-8 and 2*R <= 3*h
    # A separate direct computation of one predictor's agreement, zeros randomized.
    reported = jac[(work[clock]+1) % n]
    mean = 2*(1-R/q)*np.cos(2*np.pi*R*np.arange(h)/q)
    both = np.mean(((1+reported)*(1+mean)+(1-reported)*(1-mean))/4)
    assert abs(both-(.5+float(wave @ reported))) < 1e-10
    print(f'N={n} r={r} clock={s} shifts={len(unit_shifts)} max|complete|={full:.4f} '
          f'(sqrtN={sqrt(n):.4f}), bound from separately optimizing clock-column signs: {sum(best):.5f} excess')


if __name__ == '__main__':
    print('Python', version.split()[0], 'NumPy', np.__version__)
    for primes, a in (((7,11),2), ((5,7,11),2), ((47,59),2)):
        check(primes, a)
    print('ALL PASS')
