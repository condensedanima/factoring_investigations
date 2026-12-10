"""Run: python3 checks/subgroup_interference_bit.py (CPython 3.14, stdlib).
Exact target Hadamard probabilities, not a statistical simulation or guess.
Expected: coherent 0/constant-gap and mixed-state readouts passed.
"""
from fractions import Fraction
from itertools import product
from math import gcd


def check(N,ps,a):
    T=[(u,v) for u,v in product(range(N),repeat=2) if gcd(u*u-a*v*v,N)==1]
    unit=(1,0)
    W={((u*u+a*v*v)%N,2*u*v%N) for u,v in T}
    yc={((u*u-a*v*v)%N,0) for u,v in T}
    overlap=[]; mixed=[]
    for y,_ in yc:
        overlap.append(Fraction(sum(((y*u)%N,(y*v)%N) in W for u,v in W),len(W)))
        mixed.append(Fraction(sum(((y*u)%N,(y*v)%N)==(u,v) for u,v in W),len(W)))
        assert overlap[-1]==((y,0) in W) and mixed[-1]==((y,0)==unit)
    j=sum(pow(a,(p-1)//2,p)==1 for p in ps)
    pminus=(1-sum(overlap)/len(yc))/2
    assert pminus==Fraction(2**j-1,2*2**j)
    assert (1-sum(mixed)/len(yc))/2==Fraction(len(yc)-1,2*len(yc))
    if j==0:
        assert pminus==0 and sum(mixed)<len(mixed)


if __name__=='__main__':
    for N,ps in [(7,[7]),(9,[3]),(15,[3,5]),(35,[5,7])]:
        for a in range(1,min(12,N)):
            if gcd(a,N)==1:
                check(N,ps,a)
    print('Coherent 0/constant-gap and mixed-state readouts passed')
