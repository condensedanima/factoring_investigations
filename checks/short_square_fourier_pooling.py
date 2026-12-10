"""Exact square-fiber Fourier checks, CPython 3.14, standard library.

Run: python3 checks/short_square_fourier_pooling.py. Fixed balanced and
unbalanced semiprimes (including p=3). Gaussian integer coefficients count
ordered pairs before normalization; all comparisons are exact.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt


def check(p, q, target):
    n, h = p*q, isqrt(p*q)
    by_a = defaultdict(list)
    for r in range(n):
        a = r*r*pow(target,-1,n) % n
        if a <= h and a % 2 and gcd(a,n) == 1:
            by_a[a].append(r)
    size = len(by_a)
    assert size and all(len(rs) == 4 for rs in by_a.values())
    seen = set()
    for a,rs in by_a.items():
        difference = Counter((r-s) % n for r in rs for s in rs if r != s)
        assert difference and all(v == (1 if gcd(d,n) == 1 else 2)
                                  for d,v in difference.items())
        assert {gcd(d,n) for d in difference} == {1,p,q}
    for label in (lambda a,r:0, lambda a,r:(a+r)%3, lambda a,r:a):
        mass = Counter()
        coeff = defaultdict(Counter)
        for a,rs in by_a.items():
            for r in rs:
                c = label(a,r)
                mass[c] += 1
                for s in rs:
                    if label(a,s) != c:
                        continue
                    # Root- and center-dependent phases are powers of i.
                    e = ((r-s)*(a+2) + (r//3-s//3)) % 4
                    coeff[c][(r-s) % n] += (1,1j,-1,-1j)[e]
        for c, cs in coeff.items():
            assert cs[0] == mass[c]
            power = 0
            for d,z in cs.items():
                if d == 0:
                    continue
                g = gcd(d,n)
                seen.add(g)
                z2 = int(z.real)**2 + int(z.imag)**2
                cap = 1 if g == 1 else 2*(1+h//(n//g))
                assert z2 <= cap**2
                power += z2
            # Unnormalized Plancherel: (4L)^2 times the variance bound.
            assert power <= mass[c]*(5+Fraction(2*h,p)+Fraction(2*h,q))
    assert seen == {1,p,q}


if __name__ == '__main__':
    for p,q in [(3,43),(7,11),(19,31),(31,37),(43,53)]:
        for target in (1,4):
            check(p,q,target)
    print('10 fibers-of-centers fixtures: arbitrary phases and pooled classes satisfy the exact coefficient bounds.')
    print('Full center: every mixed difference has coefficient 2/4; all unit differences have coefficient 1/4.')
