"""CPython 3.14 standard library. Run python3 checks/shanks_parameter_symbol.py.
Compare Shanks Frobenius by X^r with cubic reciprocity at the public integer N.
For an independent fixture implementation only, factor the SMALL numerator
norm, never N. Supplementary laws cover even t divisible by 3. The general
polynomial time assertion uses Damgard--Frandsen, not this trial division.
"""
from itertools import combinations
from math import gcd
from shanks_cubic_readouts import Shanks


def factor_small(v):
    ell=2
    while ell*ell<=v:
        e=0
        while v%ell==0:
            e+=1; v//=ell
        if e: yield ell,e
        ell+=1
    if v>1: yield v,1


def symbol(t,N):
    B=N if N%3==1 else -N
    m=(B-1)//3
    a,b=t+3,3   # t-3 omega^2
    j=0
    while (a+b)%3==0:
        a,b=(2*a-b)//3,(a+b)//3
        j+=1
    # Primary beta = sign * omega^k * v/(1-omega)^j.
    for k in range(3):
        if b%3==0: break
        a,b=-b,a-b
    assert b%3==0 and a%3
    if a%3==2: a,b=-a,-b
    assert gcd(a,b)==1
    total=(j+k)*m  # (1-omega/B)=omega^m and (omega/B)=omega^-m
    for ell,e in factor_small(a*a-a*b+b*b):
        w=-a*pow(b,-1,ell)%ell
        assert ell%3==1 and w!=1 and pow(w,3,ell)==1
        val=pow(B%ell,(ell-1)//3,ell)
        total+=e*[pow(w,i,ell) for i in range(3)].index(val)
    return total%3


def main():
    rs=(5,7,11,13,17,19,23,29,31,37)
    labels=set(); count=0; mixed=0
    for t in range(-9,49):
        delta=t*t+3*t+9
        local={r:Shanks(t%r,r).kind() for r in rs if delta%r}
        for p,q in combinations(local,2):
            a,b=local[p],local[q]
            labels.add((a,b))
            for e,f in ((1,1),(2,1),(3,2)):
                assert symbol(t,p**e*q**f)==(e*a+f*b)%3
                count+=1
            if (a==0)!=(b==0):
                assert symbol(t,p*q)==(a or b)
                mixed+=1
    assert labels=={(i,j) for i in range(3) for j in range(3)}
    print(f'{count} parameter-symbol comparisons; {mixed} mixed labels oriented correctly, including both cyclotomic residue degrees and all nine ordered types.')


if __name__=='__main__':
    main()
