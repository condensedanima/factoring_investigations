"""python3 checks/salie_normalized_simulator.py. Fixed squarefree semiprimes and integer inverse errors below.
Check every frequency against the DFT of the directly formed Salié intensity. Expect error <= 1/K.
"""
from fractions import Fraction
from math import gcd
from sys import version
import numpy as np


def local(p,k):
    j = k%p
    return Fraction(1) if j==0 else Fraction(p-4 if j in (4%p,-4%p) else -4,2*p-4)


def simulate(n,k,K):
    for v in (k,k-4,k+4):
        d = gcd(n,v)
        if 1<d<n:
            return local(d,k)*local(n//d,k),'gcd'
    for d in range(3,min(4*K+4,n-1)+1,2):
        if n%d==0:
            return local(d,k)*local(n//d,k),'trial'
    j = k%n
    return (1 if j==0 else Fraction(1,4) if j in (4%n,-4%n) else 0),'approx'


def direct(p,q):
    n=p*q
    leg = [{x*x%v for x in range(1,v)} for v in (p,q)]
    graph = np.zeros(n)
    for x in range(1,n):
        if gcd(x,n)!=1: continue
        sign=(1 if x%p in leg[0] else -1)*(1 if x%q in leg[1] else -1)
        graph[(x+pow(x,-1,n))%n]+=sign
    intensity=abs(np.fft.fft(graph))**2/n
    vals=np.fft.fft(intensity)/intensity.sum()
    assert max(abs(vals.imag))<1e-12
    return vals.real


if __name__=='__main__':
    print('Python',version.split()[0],'NumPy',np.__version__)
    branches=set()
    for p,q,K in [(3,5,2),(7,11,3),(47,59,9),(107,167,16)]:
        exact=direct(p,q); n=p*q; worst=0.
        for k,z in enumerate(exact):
            a,branch=simulate(n,k,K); branches.add(branch)
            worst=max(worst,abs(float(a)-z))
        assert worst<=1/K
        print(f'N={n}, epsilon=1/{K}: worst error over all {n} frequencies {worst:.6f}')
    assert branches=={'gcd','trial','approx'}
    print('ALL PASS')
