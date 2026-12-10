"""Small-discriminant compressed coefficient bits, with a separate Fourier check.

Run: python3 checks/theta_mod_eight_order_bit.py (Python standard library).
The coefficient evaluator below multiplies in the actual form group starting
with N and A, not a supplied order. Its support can grow to the class order.
"""
from cmath import exp, pi
from fractions import Fraction
from math import gcd
from platform import python_version

from salie_analytic_construction import (ambiguous_factor, coefficient_direct,
    power, product, small_class_order, small_prime_class)


def theta_bit(N, A, m):
    # Support mod 2 of B+B^2+...+B^t, together with B^t, for B=A^2.
    identity = power(N, A, 0)
    end, support, B = identity, set(), product(N, A, A)
    for bit in bin(m)[2:]:
        support ^= {product(N, end, f) for f in support}
        end = product(N, end, end)
        if bit == '1':
            end = product(N, end, B)
            support ^= {end}
    return int(identity in support)


def decode(N, A, bit):
    top, q = 2*N.bit_length()+1, 0
    for j in range(top+1):
        q = 2*q + bit(1 << j)
    e = (1 << top)//q
    return e if power(N, A, e)[0] == 1 else 2*e


def noisy_harmonic(e):
    D = 1 << (64*max(15, e)**2-1).bit_length()
    k = (D + e)//(2*e)
    values = [(1-2*((m//e) % 2))*exp(-2j*pi*((m*k) % D)/D) for m in range(D)]
    clean = sum(values)/D
    # Give the adversary the exact phase; flip the points with the greatest
    # projection on the clean coefficient. This is not random bit noise.
    phase = clean.conjugate()/abs(clean)
    adverse = sorted(values, key=lambda w: (w*phase).real, reverse=True)[:D//10]
    noisy = clean - 2*sum(adverse)/D
    assert abs(clean) > .39 and abs(noisy) > .19
    assert (D+k)//(2*k) == e
    return abs(noisy)


def weak_harmonic(e, divisor):
    # The predictor has a shorter period. It erases the fundamental and hides
    # the odd gcd in the reduced denominator, but still predicts the true bit.
    D = 1 << (64*e*e-1).bit_length()
    small = e//divisor
    k, k0 = (D+small)//(2*small), (D+e)//(2*e)
    def sign(m, a):
        return 1-2*((m//a) % 2)
    def coef(k):
        return abs(sum(sign(m, small)*exp(-2j*pi*((m*k) % D)/D) for m in range(D))/D)
    correlation = sum(sign(m, small)*sign(m, e) for m in range(D))/D
    assert abs(correlation-1/divisor) <= 2*e/D and coef(k0) < .01 and coef(k) > .4
    b = Fraction(k, D).limit_denominator(2*e).denominator
    assert b//2 != e and next((b//2)*s for s in range(1, 2*divisor, 2) if (b*s//2) % e == 0) == e
    return (1+correlation)/2


def main():
    cases = direct = splits = 0
    orders = set()
    for p, q in ((3, 5), (3, 13), (7, 17), (11, 29), (13, 23), (19, 53)):
        N = p*q
        for ell in (2, 3, 5, 7, 19):
            if gcd(ell, N) != 1 or (A := small_prime_class(N, ell)) is None:
                continue
            bit = lambda m: theta_bit(N, A, m)
            for m in range(4):
                count = coefficient_direct(N, ell**(2*m))
                assert count % 8 == 2+4*bit(m)
                direct += 1
            d = decode(N, A, bit)
            assert d == small_class_order(N, A)
            orders.add(d)
            cases += 1
            if ell == 2 and {p % 8, q % 8} == {3, 5}:
                assert d % 2 == 0 and ambiguous_factor(power(N, A, d//2)) in (p, q)
                splits += 1
            if N == 119 and ell == 2:
                assert d == 5
    assert 1 in orders and 5 in orders and splits
    smallest = min(noisy_harmonic(e) for e in (1, 2, 3, 5, 6, 7, 11, 17))
    print('Python', python_version(), 'direct coefficient bits:', direct, 'compressed decodes:', cases,
          'orders:', sorted(orders), 'forced-genus splits:', splits)
    print(f'8 noisy spectra; minimum measured target magnitude: {smallest:.6f}')
    print('shorter-period predictor agreements:', *(f'{weak_harmonic(e,h):.5f}' for e,h in ((15,3),(45,9))))


if __name__ == '__main__':
    main()
