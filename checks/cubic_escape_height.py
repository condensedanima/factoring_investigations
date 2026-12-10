"""Finite regular-class and short-point control for the cubic height argument.

Run python3 checks/cubic_escape_height.py (stdlib). N=5*13; a primitive
integral point on t^3+t*S+65*C=0, S=sum(u_i^2), C=sum(u_i^3). The nonzero
value t^2+S must have valuation one at BOTH primes on every regular lift of
the given mod-N class. Sizes 10,14,17,18 are fixtures, not height theorems.
Expected: original and normalized equations exact, unique next t-digit at
both primes for every tested direction; base sup height 130 in original chart.
"""
from math import gcd
from platform import python_version


def values(t, u, modulus):
    s = sum(x*x for x in u)
    c = sum(x**3 for x in u)
    return t*(t*t+s) + modulus*c, t*t+s, c


def main():
    modulus = 65
    for dimension in (10,14,17,18):
        t = 2
        u = [-1]*4 + [6,-6,5,-5] + [0]*(dimension-9)
        g, q, c = values(t, u, modulus)
        assert g == 0 and q == 130 and c == -4
        old_t = modulus*t
        assert old_t**3 + modulus**2*old_t*sum(x*x for x in u) + modulus**4*c == 0
        assert gcd(old_t, *u) == 1
        for p in (5,13):
            assert (3*t*t + sum(x*x for x in u)) % p != 0
            for j in range(p):
                moved = [x + p*j*(i+1) for i,x in enumerate(u)]
                roots = [t+p*h for h in range(p) if values(t+p*h, moved, modulus)[0] % (p*p) == 0]
                assert len(roots) == 1
                _, q1, c1 = values(roots[0], moved, modulus)
                assert q1 % p == 0 and q1 % (p*p) != 0 and c1 % p != 0
    print(f'Python {python_version()}; n=10,14,17,18: primitive height 130; '
          'both nonlinear-component valuations = 1, all 72 tested lifts regular')


if __name__ == '__main__':
    main()
