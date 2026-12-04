"""CPython 3, stdlib. Direct slope QFT, folded binary measurement probabilities,
Fourier list support and signed CRT divisibility. Fixed inputs 35,55,77; every
unit square/twist tested. Uses exact small fibers for verification, not simulation.
"""
from cmath import exp
from math import gcd, sqrt, tau
from sys import version


def check(n):
    w=[exp(1j*tau*i/n) for i in range(n)]
    # Inverse QFT on the high digit of the ORIGINAL phase, not a prepared square oracle.
    for r in range(n):
        phase=[exp(1j*tau*((r+n*s)*((r+n*s)**2-3)%(n*n))/(n*n)) for s in range(n)]
        for k in range(n):
            value=sum(a*w[-k*s%n] for s,a in enumerate(phase))/n
            assert abs(abs(value)-int(k==3*(r*r-1)%n))<1e-10
    groups={}
    for r in range(n):
        if gcd(r,n)==1: groups.setdefault(r*r%n,set()).add(min(r,n-r))
    assert len(groups)*4==sum(gcd(r,n)==1 for r in range(n))
    qwin=(1+1/sqrt(2))/2
    modes=set()
    for y,pair in groups.items():
        a,b=sorted(pair)
        assert 1<gcd(a-b,n)<n and 1<gcd(a+b,n)<n
        bits=[]
        for t in range(n):
            ka,kb=int(2*(a*t%n)>n),int(2*(b*t%n)>n)
            bits.append((-1)**(ka^kb))
            # Every possible Hadamard outcome depends only on its xor parity.
            for parity in (0,1):
                q=[0,0]; q[ka]+=1; q[kb]+=(-1)**parity
                norm=q[0]**2+q[1]**2
                if not norm: continue
                for c in (0,1):
                    expected=(q[0]**2-q[1]**2+(-1)**c*2*q[0]*q[1])/(sqrt(2)*norm)
                    target=ka if ka==kb else parity^c
                    assert abs((1+(-1)**target*expected)/2-qwin)<1e-12
            modes.add(ka==kb)
        for i in (-2,-1,1,2):
            for j in (-2,-1,1,2):
                k=(i*a+j*b)%n
                assert 1<gcd(k*k-(i+j)**2*y,n)<n
        # Verify cyclic product frequencies by convolution for the ideal parity predictor.
        mask=[1 if 2*t<=n else -1 for t in range(n)]
        hat=[sum(v*w[-k*t%n] for t,v in enumerate(mask))/n for k in range(n)]
        hh=[sum(v*w[-k*t%n] for t,v in enumerate(bits))/n for k in range(n)]
        conv=[0j]*n
        for i in range(n):
            for j in range(n): conv[(i*a+j*b)%n]+=hat[i]*hat[j]
        assert max(abs(x-z) for x,z in zip(conv,hh))<1e-10
    assert modes=={True,False}
    print(f'N={n}: {len(groups)} folded fibers, both settings and Fourier identity pass')


if __name__=='__main__':
    print('CPython',version.split()[0]);
    for n in (35,55,77): check(n)
