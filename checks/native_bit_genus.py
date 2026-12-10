"""Run python3 checks/native_bit_genus.py. Stdlib; prints Python version.

Public functions construct the class and select the candidate of the existing
sampler. The third Gaussian stage for N=7 mod 8 explicitly requires a sign;
there is no default guess. Factors occur only in finite reference controls.
"""
from math import fsum, gcd
from platform import python_version
from random import Random
from secrets import randbelow

from common_scale_bit_calibration import candidate_pair
from grh_mechanism_wave import class_stat, legendre, prime_sqrt, primes, reduced_forms
from paired_torus_gap import hilbert, jac, norm, power


def prime_chart_class(n, ell, random_below=randbelow):
    """Form at an odd known prime, for the mixed first torus D=-ell."""
    if ell == 2 or jac(-ell, n) != -1:
        raise ValueError('expected an odd prime defining a mixed chart')
    b = prime_sqrt(-n, ell, random_below)
    if b % 2 == 0:
        b += ell
    return ell, b, (b*b+n)//(4*ell)


def gaussian_candidate(n, level, genus_at_two=None):
    """0 means bit₁(U), 1 means bit₁(3U); level counts public squarings."""
    if n % 4 != 3 or level < 0:
        raise ValueError('expected a mixed semiprime and a nonnegative level')
    residue = (n-1)//2
    if level < 2 or (n % 8 == 3 and level == 2):
        return (residue >> (level+1)) & 1
    if n % 8 == 7 and level in (2, 3) and genus_at_two in (-1, 1):
        if genus_at_two == -1:
            residue -= 8*(1+(n+1)//4)
        return (residue >> (level+1)) & 1
    raise ValueError('level is not determined by the supplied arithmetic data')


def gaussian_batch(n, level, work, a, b, h, shots, rng, genus_at_two=None):
    choice = gaussian_candidate(n, level, genus_at_two)
    return candidate_pair(work, a, b, h, shots, rng)[choice]


def check_native_words(d, level, choice):
    residual = d >> level
    w = residual + 1-(residual % 2)
    for j in range(32):
        u = w*j % 32
        assert (((3 if choice else 1)*u % 32) >> 1) % 2 == (j >> 1) % 2


def main():
    ps = primes(89)
    mixed = charts = stages = 0
    rng = Random(7902)
    for p in (s for s in ps if s % 4 == 1):
        for q in (s for s in ps if s % 4 == 3):
            mixed += 1
            n, d = p*q, (q-p)//2
            for ell in (3, 5, 7, 11, 13, 17, 19, 23, 29):
                if jac(-ell, n) != -1:
                    continue
                a, b, c = prime_chart_class(n, ell, rng.randrange)
                assert b*b-4*a*c == -n
                sign = legendre(a, p)
                assert sign == legendre(a, q) == legendre(-ell, p)
                D = -ell
                for beta in ((2, 1), (3, 2), (1, 1)):
                    if gcd(norm(beta, D), n) == 1:
                        z = hilbert(beta, D, n)
                        assert power(z, (n-1)//2, D, n) == power(z, sign*d, D, n)
                check_native_words(sign*d, 0, ((sign*((n-1)//2)) >> 1) & 1)
                charts += 1
            for level in range(3 if n % 8 == 3 else 2):
                check_native_words(d, level, gaussian_candidate(n, level))
                stages += 1
            if n % 8 == 7:
                sign = legendre(2, p)
                assert sign == legendre(2, q)
                assert (2 in {x*x % n for x in range(n)}) == (sign == 1)
                for level in (2, 3):
                    check_native_words(d, level, gaussian_candidate(n, level, sign))
                    stages += 1
                try:
                    gaussian_candidate(n, 2)
                except ValueError:
                    pass
                else:
                    raise AssertionError('third stage guessed a missing genus')

    # Independent CM sign: average the eta statistic, rather than a residue formula.
    for p, q in ((5, 3), (5, 11), (17, 7), (17, 71)):
        n = p*q
        vals = {1: [], -1: []}
        for a, b, c in reduced_forms(n):
            vals[legendre(a if a % p else c, p)].append(class_stat(n, a, b))
        e = legendre(2, p)
        assert len(vals[1]) == len(vals[-1])
        centered = fsum(vals[-e])-fsum(vals[e])
        assert e*centered > 0
    # Same public dyadic residue, opposite genuine third-stage selectors.
    n0, n1 = 5*11, 17*71
    assert n0 % 64 == n1 % 64 and gaussian_candidate(n0, 2, -1) != gaussian_candidate(n1, 2, 1)
    # Same modulus mod 128 AND same genus; the next (sixth) log bit differs.
    assert 5*283 % 128 == 13*227 % 128 and legendre(2, 5) == legendre(2, 13)
    assert (((283-5)//2 ^ (227-13)//2) & 32) != 0
    # Use the actual coupled sampler on a native dyadic box. Work is a public
    # cyclic group here; the independent reference supplies native words for the check.
    n, d, a, b = 55, 3, 256, 16
    for level in range(4):
        m = a >> level
        parity = (d >> level) & 1
        work = lambda x, y: (2**level*x+(d-d % (2**level))*y) % 1009
        for seed in (1, 2, 7, 11):
            ref = Random(seed)
            ys = tuple(work(ref.randrange(m), ref.randrange(b)) for _ in range(7))
            u = ref.randrange(m)
            j = u*pow((d >> level)+1-parity, -1, m) % m
            rec = gaussian_batch(n, level, work, m, b, 4, 7, Random(seed), -1)
            assert rec[0] == ys and rec[3] == (j >> 1) & 1
    print(f'Python {python_version()}: {mixed} mixed inputs, {charts} prime charts, {stages} native stage checks; 4 CM signs, coupled batches, collision and no-guess controls OK')


if __name__ == '__main__':
    main()
