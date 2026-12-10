"""CPython 3.14, stdlib. Run python3 checks/tuned_cubic_binomial.py.
Every prime from 5 to 131, both tuned exponents: compare exact counts of
nonzeros and sums of signs on each coset, including the zero gaps at 5 and 7.
"""
from fractions import Fraction
from graph_readout_invention import legendre, primes


def check(p):
    n = (p-1)//2
    chi = [legendre(a, p) for a in range(p)]
    inverse = [0]+[pow(a, -1, p) for a in range(1, p)]
    ap = -sum(chi[(a*a*a-a) % p] for a in range(p))
    if p % 4 == 1:
        assert ap % 2 == 0
        h0, h1, d1 = n*n-3*n+3, n*(n-2), 1-(ap//2)**2
    else:
        h0, h1, d1 = n*n, (n-1)*(n-2), n-1
    expected = Fraction(3*(h1-d1), h0+3*h1)
    for e in (n, n-1):
        power = [pow(a, e, p) for a in range(p)]
        counts = {(s, t): [0, 0] for s in (-1, 1) for t in (-1, 1)}
        for x in range(1, p):
            for y in range(1, p):
                z = inverse[x*y % p]
                f = ((1+x)*(1+y)*(1+z)*(1+power[x]*inverse[z])
                     *(1+power[y]*inverse[x])*(1+power[z]*inverse[y])) % p
                row = counts[chi[x], chi[y]]
                if f:
                    row[0] += 1
                    row[1] += chi[f]
        assert counts.pop((1, 1)) == [h0, h0]
        assert all(row == [h1, d1] for row in counts.values())
    return expected


if __name__ == '__main__':
    gaps = {p: check(p) for p in primes(131)}
    assert {p for p, gap in gaps.items() if not gap} == {5, 7}
    assert gaps[11] == Fraction(24, 61) and gaps[13] == Fraction(32, 31)
    print(f'{len(gaps)} primes, both exponents, four cosets: all exact signed and unit counts agree')
    print('zero gaps at 5 and 7; split differences of means 24/61 at 11 and 32/31 at 13')
