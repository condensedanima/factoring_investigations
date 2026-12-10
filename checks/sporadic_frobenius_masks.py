"""CPython 3.14, standard library; python3 checks/sporadic_frobenius_masks.py.
Exact quotient-level test, not an implementation of the missing statistical
readout: a test surface deliberately misses all but one primitive inactive
coordinate and all but two of seven presentations. Its signed mean is zero.
The algorithm needs only absolute empirical gaps and public torsor operations.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


def main():
    for d in (2,3,4,8,9,25):
        primitive=d-1
        def gap(a,b,basis):
            if a%d or b%d!=primitive:
                return 0
            return {2:1,5:-1}.get(basis,0)
        assert sum(gap(0,primitive,k) for k in range(7))==0
        detectable=sum(abs(gap(0,b,k)) for b in range(d) if gcd(b,d)==1 for k in range(7))
        assert detectable==2
        hits=[(a,b) for a,b in product(range(d),repeat=2) if any(gap(a,b,k) for k in range(7))]
        assert hits==[(0,primitive)]
        # Include two separately found presentations of that generator and a
        # redundant zero: uniform coefficients, not uniform among distinct hits.
        pool=[hits[0],(0,0),hits[0]]
        masks=Counter((sum(c*x for c,(x,y) in zip(cs,pool))%d,
                       sum(c*y for c,(x,y) in zip(cs,pool))%d)
                      for cs in product(range(d),repeat=3))
        assert set(masks)=={(0,b) for b in range(d)} and len(set(masks.values()))==1
        # With re-encoding the probability of a hit is 2/(7d) everywhere on
        # the axis, even at targets with zero gap in every original encoding.
        for a,b in product(range(d),repeat=2):
            h=sum(w for (x,y),w in masks.items() for k in range(7) if gap(a+x,b+y,k))
            assert Fraction(h,7*d**3)==(Fraction(2,7*d) if not a else 0)
        print(f'd={d}: exact self-correction on all {d*d} target types')
    mask4={(0,2*j%4) for j in range(4)}
    assert all((1+y)%4 not in (0,2) for _,y in mask4)
    print('Imprimitive order-four pool misses every odd shift, as required.')
    # Three hidden primes, d=4: both chosen off-axis vectors are needed.
    hits=[(0,1,2),(0,2,1)]
    for s,t in ((1,0),(0,1),(1,1)):
        assert any((s*b+t*c)%2 for _,b,c in hits)
    H=Counter(tuple((i*a+j*b)%4 for a,b in zip(*hits)) for i,j in product(range(4),repeat=2))
    assert H==Counter({(0,b,c):1 for b,c in product(range(4),repeat=2)})
    # All 2-selector sign patterns on three distinct primes: simultaneous
    # survivors have the product probability, unaffected by a repeated prime.
    counts=Counter()
    for bits in product(range(2),repeat=6):
        flags=tuple(bits[j]==bits[j+3]==0 for j in range(3))
        counts[flags]+=1
    assert sum(c for v,c in counts.items() if v[0])==16
    assert sum(c for v,c in counts.items() if v[0] and v[1])==4
    print('Three-prime mask span and exact selector marginals passed.')


if __name__=='__main__':
    main()
