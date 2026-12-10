"""Run python3 checks/mixed_hecke_native_digit.py. PARI's ellak supplies an
independent finite reference for the integer coefficient, not a poly(log N)
algorithm. Fixtures include both CRT orientations and both prime size orders.
"""
from importlib.metadata import version
from math import gcd
from platform import python_version

from cypari2 import Pari
from paired_torus_gap import jac, leg


def main():
    pari = Pari()
    curves = {b: pari.ellinit([0, 0, 0, -b, 0]) for b in range(1, 33)}
    count = fixed = 0
    local_patterns = set()
    for p, q in ((5, 3), (5, 11), (17, 7), (17, 71), (13, 19), (29, 3), (41, 31)):
        n = p*q
        for b, curve in curves.items():
            if gcd(b, n) != 1:
                continue
            a = int(pari.ellak(curve, n*n))
            assert int(pari.ellak(curve, n)) == 0
            lp, lq = leg(b, p), leg(b, q)
            local_patterns.add((lp, lq))
            assert (n-a) % 8 == 4*(lp == 1)
            if jac(b, n) == 1:
                assert ((n-a) % 8 == 4) == (b % n in {z*z % n for z in range(n)})
            if b == 1:
                assert gcd(a, n) == q and (n-a) % 32 == (4*q) % 32
            if b == 2 and n % 8 == 7:
                # Third peeled Gaussian stage (log digit 3), using only n and
                # the one supplied coefficient bit in the decoding expression.
                shift = int((n-a) % 8 == 0)
                assert ((((n-1)//2 >> 3) & 1) ^ shift) == (((q-p)//2 >> 3) & 1)
                fixed += 1
            count += 1
    assert len(local_patterns) == 4
    print(f'Python {python_version()}, cypari2 {version("cypari2")}, PARI {pari.version()}: {count} Hecke residues at N²; seven exact gcds and {fixed} fixed-twist Gaussian selectors OK')


if __name__ == '__main__':
    main()
