"""Run python3 checks/native_qr_calibration.py. The public calibration takes
only the modulus, a bounded score callable on Jacobi-positive units, and coins.
No factors needed. Exact finite controls cover positive, negative and zero
correlations, nonuniform scores on each coset and both prime size orderings.
"""
from fractions import Fraction
from math import gcd
from platform import python_version
from random import Random

from paired_torus_gap import jac, leg


def unit(n, rng, positive_only=False):
    while True:
        x = rng.randrange(1, n)
        if (jac(x, n) == 1) if positive_only else (gcd(x, n) == 1):
            return x


def contrast(n, score, trials, rng, b=1):
    """Estimate E score(b*z²)-E score(x). b=1 calibrates the score."""
    total = 0
    for _ in range(trials):
        z = unit(n, rng)
        total += score((b*z*z) % n)-score(unit(n, rng, positive_only=True))
    return total/trials


def controls():
    counts = 0
    for p, q in ((5, 3), (5, 11), (17, 7), (13, 19)):
        n = p*q
        units = [i for i in range(1, n) if gcd(i, n) == 1]
        pos = [i for i in units if jac(i, n) == 1]
        squares = [i*i % n for i in units]  # count multiplicities
        assert len(set(squares))*2 == len(pos)
        for score in (lambda u: int(u == 1), lambda u: -int(u == 1),
                      lambda u: (u % 5)-2, lambda u: 1, lambda u: leg(u, p)):
            avg = Fraction(sum(map(score, pos)), len(pos))
            c = Fraction(sum(map(score, squares)), len(units))-avg
            assert c == Fraction(sum(leg(u, p)*score(u) for u in pos), len(pos))
            for b in pos:
                twisted = Fraction(sum(score(b*s % n) for s in squares), len(units))-avg
                assert twisted == leg(b, p)*c
                counts += 1
        # The simulator output would be a possibly noisy sign on u. Here its
        # stand-in is visibly *not* a genus character: its errors vary within cosets.
        score = lambda u: leg(u, p) * (-1 if u % 5 == 3 else 1)
        rng = Random(n)
        assert contrast(n, score, 2000, rng) > 0.4
        other = next(u for u in pos if leg(u, p) == -1)
        assert contrast(n, score, 2000, rng, other) < -0.4
    print(f'Python {python_version()}: {counts} exact twisted score contrasts and 8 seeded calibration/decision controls OK')


if __name__ == '__main__':
    controls()
