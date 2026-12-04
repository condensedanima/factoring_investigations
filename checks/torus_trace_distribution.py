"""CPython 3, stdlib. Run python3 checks/torus_trace_distribution.py. Expected: PASS in both orientations.
Exhaust all seeds of the raw sampler for eight (N,D) instances, including endpoints and nonunits.
The DFT of square-root probabilities tests a hypothetical coherent state, not a state-preparation routine.
"""
from fractions import Fraction
from math import gcd, sqrt
from sys import version
from paired_torus_gap import leg
from salie_echo_readout import wav


def test(r,b):
    n=r*b; phi=(r-1)*(b-1)
    d=next(v for v in range(1,n) if leg(v,r)==1 and leg(v,b)==-1)
    raw=[0]*n; simple=[0]*n
    for x in range(n):
        for v in (x*x,d*x*x): simple[v%n]+=1
        for y in range(n):
            if gcd(x,n)==gcd(y,n)==1:
                raw[(x+pow(x,-1,n))%n]+=1
            a=x*x; z=d*y*y; v=(a-z)%n
            if gcd(v,n)==1:
                raw[(2*(a+z)*pow(v,-1,n))%n]+=1
    expected=[2*phi*(1+leg(s*s-4,r)) for s in range(n)]
    assert raw==expected and simple==[2*(1+leg(s,r)) for s in range(n)]
    total=sum(raw)
    assert total==2*phi*b*(r-1) and Fraction(total,2*n*n)>=Fraction(32,225)
    mass=[Fraction(x,total) for x in raw]
    assert sum(abs(v-Fraction(1,n)) for v in mass)/2==Fraction(r-1,2*r)
    assert next(t for t in range(1,n+1) if all(raw[s]==raw[(s+t)%n] for s in range(n)))==r
    amplitudes=[sqrt(v) for v in mass]
    powers=[abs(sum(v*wav(k*s,n) for s,v in enumerate(amplitudes)))**2/n for k in range(n)]
    assert abs(sum(powers)-1)<1e-10
    assert sum(powers[k] for k in range(1,n) if gcd(k,n)!=b)<1e-10
    assert sum(powers[b::b])>=1/3-1e-10


if __name__=='__main__':
    for p,q in ((3,5),(3,7),(5,7),(7,11)):
        test(p,q); test(q,p)
    print('CPython',version.split()[0],': exact raw trace and square sampler laws, TV, least period, and coherent-state Fourier support in 8 orientations PASS')
