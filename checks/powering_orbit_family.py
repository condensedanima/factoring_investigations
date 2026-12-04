"""CPython 3, stdlib. Construct small CRT examples of the long local-cycle theorem.
Expected: all stated group periods, excluded signed exponents and base-2 splits pass;
also checks a repeated auxiliary prime power, immediate success, and an outside input.
Primality by trial division is for these bounded examples, not the factoring method.
"""
from math import gcd, isqrt
from sys import version


def prime(n):
    return n==2 or (n>2 and n%2==1 and all(n%d for d in range(3,isqrt(n)+1,2)))


def orbit(N,H):
    x=2
    for j in range(1,H+1):
        x=pow(x,N,N)
        if j%2 and 1<(d:=gcd(x-2,N))<N: return j,d
    return None


def example(k,ell,p):
    assert prime(k) and prime(ell) and prime(p) and (ell-1)%k==0 and p%4==3
    t=1; m=(p-1)//2
    while m%ell==0: t*=ell; m//=ell
    assert t>=ell
    z=next(x for a in range(2,ell) if (x:=pow(a,(t//ell)*(ell-1)//k,t))%ell!=1)
    assert pow(z,k,t)==1
    w=next(w for w in range(p*p+2,2*p*p,2) if prime(w) and all(pow(p,2*i,w)!=1 for i in range(1,k+1)))
    rep,mod=5,8
    for residue,den in ((z,t),(1,m),(1,w)):
        if den!=1:
            rep+=mod*((residue-rep)*pow(mod,-1,den)%den); mod*=den
    q=rep
    while not prime(q): q+=mod
    N=p*q
    assert p<q and q%8==5 and gcd(q,p-1)==1
    assert next(i for i in range(1,k+1) if pow(q,i,p-1)==1)==k
    assert all(pow(N,i,ell) not in (1,ell-1) and pow(N,i,w) not in (1,w-1) for i in range(1,k))
    assert pow(N,k,p-1)==1 and pow(N,k,4)==3
    assert gcd(pow(2,N**k,N)-2,N)==p
    j,d=orbit(N,N.bit_length()); assert d in (p,q) and j<=k
    print(f'k={k}: p={p}, q={q}, ell-power={t}, w={w}; first base-2 split at j={j}')


if __name__=='__main__':
    print('CPython',version.split()[0]);
    for spec in ((3,7,43),(5,11,23),(7,29,59),(11,23,47),(3,7,491)): example(*spec)
    assert orbit(7*13,1)==(1,7) and orbit(17*257,17) is None
    print('immediate split and outside-class return checked')
