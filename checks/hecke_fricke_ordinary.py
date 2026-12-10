#!/usr/bin/env python3
"""Run: python3 checks/hecke_fricke_ordinary.py (requires PARI via cypari2).

Reference run: Python 3.14.8, cypari2 2.2.6, PARI 2.19.0 (31294-19e00f7164).
Four exact polclass pairs check the integer square, ordinary residue character,
full Frobenius degree mod 11, and reconstruction from a truncated 13-adic input.
This tests the reconstruction, not the jet evaluator: the input residue is cut
from PARI's exact C. The reference square root only sets the tight digit budget.

Expected rows (k, direct digits, lifted digits, C mod 11, F mod 11, character):
  1  26    17   4   3    1
  2  107   61   10  10  -1
  3  409   222  8   6   -1
  4  1507  781  3   5    1
For N = 59*11, both -2 and -6 are squares at 59. The three-field gcds are
(1,1,1) at conductor 1 and (1,59,1) at each of 3,9,27,81 (15 evaluations).
"""
from importlib.metadata import version
from math import gcd, isqrt
from platform import python_version

from cypari2 import Pari

P = 13
U, V = -3375, 16581375
EXPECTED = ((26, 17, 4, 3, 1), (107, 61, 10, 10, -1),
            (409, 222, 8, 6, -1), (1507, 781, 3, 5, 1))


def reconstruct(pari, residue, digits, degree, folded):
    """Recover C from P_k(0) mod 13^digits, its degree, and the signed F."""
    if not residue:
        raise ValueError('insufficient normalized precision to see a unit digit')
    excess = int(pari.valuation(residue, P))
    w = int(pari.valuation(folded, P))
    total = degree + excess + w
    if total % 2:
        raise ValueError('C*F has odd 13-adic valuation')
    t = digits - excess
    modulus = P**t
    square = ((residue // P**excess) * (folded // P**w)) % modulus
    root = int((pari(square) + pari(f'O(13^{t})')).sqrt().lift()) % modulus
    unit_root = min(root, modulus - root)
    recovered, remainder = divmod((P**(total // 2) * unit_root)**2, folded)
    if remainder:
        raise ArithmeticError('square root did not give an integral quotient')
    return recovered


def main():
    pari = Pari()
    pari.allocatemem(140_000_000, silent=True)
    print(f"Python {python_version()}, cypari2 {version('cypari2')}, PARI {pari('version()')}")
    print('k direct lifted C%11 F%11 character')
    for k, expected in enumerate(EXPECTED, 1):
        degree = 4 * 3**(k - 1)
        H = pari.polclass(-7 * 9**k)
        C = int(H(V))
        F = int(pari.polclass(-8 * 3**k)(U))
        root = isqrt(C * F)
        assert root**2 == C * F, f'non-square for k={k}'
        normalized, remainder = divmod(C, P**degree)
        assert not remainder and normalized, f'normalization for k={k}'
        excess = int(pari.valuation(normalized, P))
        root_unit = root // P**int(pari.valuation(root, P))
        # Direct counts digits of |P_k(0)|; t is minimal with 13**t > 2*root_unit.
        direct = 1 + int(pari.logint(abs(normalized), P))
        digits = excess + 1 + int(pari.logint(2 * root_unit, P))
        assert reconstruct(pari, normalized % P**digits, digits, degree, F) == C, k

        character = int(pari.kronecker(C, 11))
        assert character == int(pari.kronecker(F, 11)) != 0, k
        assert H.poldegree() == degree and pari.polisirreducible(H * pari.Mod(1, 11)), k
        row = (direct, digits, C % 11, F % 11, character)
        assert row == expected, (k, row, expected)
        assert gcd(F, 59 * 11) == 1, k
        print(k, *row)

    assert int(pari.kronecker(-7, 11)) == 1
    signs = tuple(int(pari.kronecker(d, 59)) for d in (-7, -2, -6))
    assert signs == (-1, 1, 1), signs
    print('symbols at 59 for (-7,-2,-6):', signs)
    for h in range(5):
        gcds = tuple(gcd(59 * 11, int(pari.polclass(-4 * b * 9**h)(U)))
                     for b in (2, 5, 70))
        assert gcds == ((1, 1, 1) if h == 0 else (1, 59, 1)), (h, gcds)
        print(f'conductor {3**h}: {gcds}')
    print('all Fricke controls passed')


if __name__ == '__main__':
    main()
