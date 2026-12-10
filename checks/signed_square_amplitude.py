"""Signed-amplitude primary fixtures. CPython 3 stdlib. Formula checks cover
all inputs/frequencies (both parities mod 4); pilot uses two disjoint-seed
batches, 512 uniform-unit draws per batch and the first bitlength(N)^2 unit
positive frequencies with their negatives. No tested cutoff is chosen by fit.
"""
from cmath import exp,pi
from math import cos,gcd,sin,sqrt,tau
from platform import python_version
from random import Random


def jacobi(a,n):
    sig=1; a%=n
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):sig=-sig
        if a%4==n%4==3:sig=-sig
        a,n=n%a,a
    return sig if n==1 else 0


def exact(r,s):
    n=r*s; tab=[exp(2j*pi*u/n) for u in range(n)]; eps=1 if n%4==1 else 1j
    L=[0j]*n
    for z in range(n):L[z*z%n]+=tab[z]
    phi=(r-1)*(s-1); assert abs(sum(abs(y)**2 for y in L)-phi)<1e-9
    for t in range(n):
        observed=sum(y*tab[-t*x%n] for x,y in enumerate(L))/n
        want=eps*jacobi(-t,n)*tab[pow(4*t,-1,n)]/sqrt(n) if gcd(t,n)==1 else 0
        assert abs(observed-want)<1e-12
    units=[z for z in range(n) if gcd(z,n)==1]
    for t in range(n):
        coef=sum(tab[(z+t*z*z)%n] for z in units)/phi
        assert abs(coef)<=1/((sqrt(r)-1)*(sqrt(s)-1))+1e-12
    print('exact full signed spectrum and unit-training bound, N=',n)


def pilot(p,q):
    n=p*q; count=n.bit_length()**2; modes=[]; t=1
    while len(modes)<count:
        if gcd(t,n)==1:modes.append((t,pow(4*t,-1,n),jacobi(-t,n)))
        t+=1
    wave=cos if n%4==1 else sin; orient=1 if n%4==1 else -1
    out=[]
    for seed in (381319,701911):
        rng=Random(seed+n); obs=[]
        while len(obs)<512:
            k=rng.randrange(1,n)
            if gcd(k,n)!=1:continue
            y=k*k%n
            v=orient*sum(sig*wave(tau*((t*y+i)%n)/n) for t,i,sig in modes)
            obs.append((1 if v>=0 else -1)*cos(tau*k/n))
        mean=sum(obs)/len(obs); se=sqrt(sum((z-mean)**2 for z in obs)/(len(obs)*(len(obs)-1)))
        out.append(f'{mean:+.4f} ({se:.4f})')
    print(f'N={n}, B={2*count}, signed correlations (SE): '+', '.join(out))


if __name__=='__main__':
    print('CPython',python_version())
    for pair in ((5,7),(5,13),(7,11)):exact(*pair)
    for pair in ((1009,1237),(65537,98323),(4194329,6291487)):pilot(*pair)
    for n in (35,77,143):
        m=4
        for slope in (1,2,n-1):
            # Deliberately includes tangencies/grid ties; use a closed half-line.
            for b in ((1,-2,0,0,1),(0,1,-1,1,-1),(0,0,0,0,0)):
                bits=[sum(b[t]*cos(tau*t*y/n) for t in range(m+1))>=-1e-12 for y in range(n)]
                signs=[bits[slope*y%n] for y in range(n)]
                inv=pow(slope,-1,n)
                assert sum(signs[y]!=signs[(y+inv)%n] for y in range(n))<=4*m
    print('clipped single-band interval geometry passed, including ties and constants')
