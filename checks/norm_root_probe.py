"""Run: python3 checks/norm_root_probe.py (CPython 3.14).
Exact subgroup indices: split/inert residues, prime powers, mixed products.
Expected: norm-root-tag and untagged Frobenius indices passed.
"""
from collections import Counter
from itertools import product
from math import gcd


def check(N,primes,a):
    base=[x for x in range(N) if gcd(x,N)==1]
    norm=lambda u,v:(u*u-a*v*v)%N
    ws=[(u,v) for u,v in product(range(N),repeat=2) if gcd(norm(u,v),N)==1]
    counts=Counter(norm(u,v) for u,v in ws)
    assert set(counts)==set(base) and len(set(counts.values()))==1
    W=set();H=set();WT=set();HT=set()
    for u,v in ws:
        p,q,t=(u*u+a*v*v)%N,2*u*v%N,norm(u,v)
        W.add((p,q));WT.add((p,q,t))
        for s in base:
            x=(s*p%N,s*q%N,s*t%N)
            H.add(x[:2]);HT.add(x)
            assert (2*x[0]+2*x[2]-s*(2*u)**2)%N==0
    split=sum(pow(a%p,(p-1)//2,p)==1 for p in primes)
    assert len(H)==len(W)*2**split
    assert len(HT)==len(WT)*2**len(primes)


if __name__=='__main__':
    for N,ps in [(7,[7]),(9,[3]),(15,[3,5]),(45,[3,5])]:
        for a in [1,2,7,11,14,19]:
            if gcd(N,a)==1:
                check(N,ps,a)
    print('Norm-root-tag and untagged Frobenius indices passed')
