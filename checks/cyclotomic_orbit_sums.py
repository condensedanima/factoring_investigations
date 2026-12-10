"""Run: python3 checks/cyclotomic_orbit_sums.py (CPython 3.14, stdlib).
Integral tensor power basis 1<=i<p,1<=j<q (the constant is -sum in each).
Expected: full kernel orbits closed, including (5,13,d=4,j=2) -> (10,7,10,7).
"""
from collections import Counter
from itertools import product
from bounded_prime_threshold_szk import elllog


def expand(i,p):
    if i%p:
        return [(i%p,1)]
    return [(u,-1) for u in range(1,p)]


def spot(p,q,d,j):
    orbit=[[] for _ in range(d)]
    for u,v in product(range(1,p),range(1,q)):
        orbit[(elllog(p,d,u)-j*elllog(q,d,v))%d].append((u,v))
    assert {len(x)*d for x in orbit}=={(p-1)*(q-1)}
    table={}
    for b,c in product(range(d),repeat=2):
        coeff=Counter()
        for (r,s),(t,u) in product(orbit[b],orbit[c]):
            for (i,a),(k,z) in product(expand(r+t,p),expand(s+u,q)):
                coeff[i,k]+=a*z
        entry=[]
        for o in orbit:
            value,={coeff[v] for v in o}
            entry.append(value)
        table[b,c]=tuple(entry)
    if (p,q,d,j)==(5,13,4,2):
        assert table[1,3]==(10,7,10,7)
    for b in range(d):
        assert [sum(table[b,c][i] for c in range(d)) for i in range(d)]==[int(i==b) for i in range(d)]


if __name__=='__main__':
    for p,q,d in [(5,13,4),(7,13,3),(5,17,2)]:
        for j in range(d):
            spot(p,q,d,j)
    print('Full kernel orbits closed; nonunit test B1*B3=(10,7,10,7)')
