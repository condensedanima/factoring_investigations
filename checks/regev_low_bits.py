"""CPython 3, stdlib. Exact Z[i] computation of the two-register length-4 QFT.
Run python3 checks/regev_low_bits.py. Expected: distinct primes uniform; repeated prime biased;
Blum squared/global-sign comparison identical; 77 mixed root confirmed. No asymptotic testing.
"""
from itertools import product
from math import prod
from sys import version


def marginal(n, bases, amps, squared):
    # Powers of i have exactly representable complex integer components at these sizes.
    xs = list(product(range(4), repeat=len(bases)))
    totals = {b: 0 for b in product(range(2), repeat=len(bases))}
    for k in xs:
        amps_by_label = {}
        for x in xs:
            u = prod(pow(b, t, n) for b,t in zip(bases,x)) % n
            label = u*u % n if squared else min(u, n-u)
            phase = (1, 1j, -1, -1j)[sum(i*j for i,j in zip(x,k)) % 4]
            amps_by_label[label] = amps_by_label.get(label,0) + amps[x]*phase
        mass = sum(round(z.real)**2+round(z.imag)**2 for z in amps_by_label.values())
        totals[tuple(t % 2 for t in k)] += mass
    assert sum(totals.values()) == 4**len(bases)*sum(v*v for v in amps.values())
    return totals


if __name__ == '__main__':
    print('CPython', version.split()[0])
    pts = list(product(range(4), repeat=2))
    for amps in ({x:1 for x in pts}, {x:1+((x[0]+2*x[1])%3)+x[0]*x[1] for x in pts}):
        for bases in ((2,3),(2,2)):
            out = marginal(77,bases,amps,True)
            assert out == marginal(77,bases,amps,False)
            assert (len(set(out.values())) == 1) == (bases == (2,3))
    assert pow(2,15,77) == 43 and 43**2 % 77 == 1
    print('N=77, both envelopes: distinct-base uniformity, repeated-base bias, sign comparison and mixed root PASS')
