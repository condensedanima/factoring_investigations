"""CPython 3, stdlib. Exact integer sign/acceptance tests for every unit of
65,221,493; conditional sign bias with imperfect/off-support predictor; direct
Jacobi kernel and signed/absolute Fourier masses. Expected absolute mass at 221: 614/1547.
"""
from cmath import exp
from collections import Counter
from fractions import Fraction
from math import gcd, tau
from sys import version


def legendre(a,p):
    t=pow(a,(p-1)//2,p); return t if t<=1 else -1


def check(p,q):
    n=p*q; U=[t for t in range(n) if gcd(t,n)==1]
    J=lambda t:legendre(t,p)*legendre(t,q)
    H=lambda u:(u+1)**2*pow(4*u,-1,n)%n
    # Four times the acceptance probability; one factor of two per local endpoint.
    wt=lambda b: 4 if gcd(b*(b-1),n)==1 else 1 if gcd(b*(b-1),n)==n else 2
    A=[0]*n
    for z in range(n): A[z*z%n]+=J(z-1)
    mass=sum(a*a for a in A); assert mass==(p-3)*(q-3)
    counts=Counter(); roots={}
    for t in U:
        b=H(t*t%n); counts[b]+=wt(b); roots[t*t%n]=t
        assert A[b]*J(2*t)>0
    assert all(counts[b]==4*A[b]**2 for b in range(n))
    pred=[(1 if a>=0 else -1)*(-1 if b%7==2 else 1) for b,a in enumerate(A)]
    bias=Fraction(sum(v*v*pred[b]*(1 if v>=0 else -1) for b,v in enumerate(A)),mass)
    for a in U:
        s1=s0=0
        for s in U:
            b=H(a*s*s%n); w=wt(b); s0+=w; s1+=w*J(2*s)*pred[b]
        assert Fraction(s1,s0)==(bias*J(roots[a]) if a in roots else 0)
    wn=[exp(1j*tau*k/n) for k in range(n)]
    vals=[]
    for vec in (A,list(map(abs,A))):
        vals.append(sum(abs(sum(v*wn[k*b%n] for b,v in enumerate(vec)))**2 for k in range(n) if 1<gcd(k,n)<n)/(n*mass))
    zp,zq=(Fraction((r-1)**2,4*r*(r-3)) for r in (p,q)); target=zp+zq-2*zp*zq
    assert vals[0]<1e-20 and abs(vals[1]-float(target))<1e-10 and target>=Fraction(3,8)
    if n==221: assert target==Fraction(614,1547)
    if n==65:
        tauj=sum(J(h)*wn[h] for h in range(n))
        for k in (0,1,7):
            kernel=[sum(J(h)*wn[(z-k)*h%n] for h in range(n))/tauj for z in range(n)]
            assert all(abs(v-J(z-k))<1e-10 for z,v in enumerate(kernel))
    print(f'N={n}: all {len(U)} coset tests pass, signed axis mass 0, absolute {target}')


if __name__=='__main__':
    print('CPython',version.split()[0]);
    for p,q in ((5,13),(13,17),(17,29)): check(p,q)
