"""Run: python3 checks/anchor_box_moments.py (CPython 3.14, stdlib).
Test fourth moments for residue events under exact CRT and interval sampling.
Expected: exact CRT and incomplete-box moment bounds passed.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def main():
    T=(3,5,7)
    mod=prod(T)
    bits=lambda x,y,t:int(pow(x%t,(t-1)//2,t)==t-1 and pow(y%t,(t-1)//2,t)==1)
    ps=[F((t-1)**2,4*t*t) for t in T]
    mu=sum(ps)
    def moment(X,L):
        count=[0]*4
        for x in range(X,X+L):
            for y in range(X,X+L):
                count[sum(bits(x,y,t) for t in T)]+=1
        return sum(F(c,L*L)*(j-mu)**4 for j,c in enumerate(count))
    ref=sum(prod(p if z else 1-p for p,z in zip(ps,b))*(sum(b)-mu)**4 for b in product((0,1),repeat=3))
    assert moment(17,mod)==ref
    L=2*mod+17
    assert abs(moment(4,L)-ref)<=2*F(mod,L)*max(mu,3-mu)**4
    # Multiplicities of a moment term do not increase its CRT modulus.
    for X in [7,100]:
        for L in [37,211]:
            actual=sum(bits(x,y,3)*bits(x,y,5) for x in range(X,X+L) for y in range(X,X+L)) / F(L*L)
            assert abs(actual-ps[0]*ps[1])<=2*F(15,L)
    print('Exact CRT and incomplete-box moment bounds passed')


if __name__=='__main__':
    main()
