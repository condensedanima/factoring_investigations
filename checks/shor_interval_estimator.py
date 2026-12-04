"""CPython 3, stdlib. Direct Shor distribution versus exact proposal means/variances.
Includes r not dividing the QFT length, an even order dividing it, order one,
wraparound intervals, rotated affine relabels, the Nyquist singleton band and Q=2.
No statistical tolerances from random trials; enumerate the proposal's finite law.
"""
from cmath import exp
from math import tau
from sys import version


def check(N,a,m):
    Q=1<<m; z=[exp(1j*tau*i/Q) for i in range(Q)]
    work=[pow(a,x,N) for x in range(Q)]; groups={g:[x for x in range(Q) if work[x]==g] for g in work}
    prob=[sum(abs(sum(z[y*x%Q] for x in xs))**2 for xs in groups.values())/Q**2 for y in range(Q)]
    bands=[[k for k in range(1,Q) if (1<<i)<=min(k,Q-k)<(2<<i)] for i in range(m)]
    assert all(bands) and abs(sum(prob)-1)<1e-11
    for s,l in ((0,0),(0,Q),(1,1),(0,max(1,Q//3)),(Q-1,Q//2),(Q//2,Q-1)):
        I={(s+i)%Q for i in range(l)}
        for b in {1,3%Q,Q-1}:
            for c in {0,Q-1}:
                actual=sum(p for y,p in enumerate(prob) if (b*y+c)%Q in I); base=len(I)/Q
                mean=base; variance_bound=0.; hit=0.
                for band in bands:
                    pi=1/(m*len(band))
                    for h in band:
                        k=b*h%Q; w=(1-k/Q)*(pow(a,k,N)==1)+(k/Q)*(pow(a,Q-k,N)==1)
                        coeff=sum(z[h*y%Q] for y in I)/Q*z[-h*c%Q]
                        value=coeff.real*w/pi
                        assert abs(coeff)/pi<=m+1e-11
                        mean+=pi*value; variance_bound+=pi*value**2; hit+=pi*(w>0)
                assert abs(mean-actual)<1e-11 and variance_bound<=m*m+1e-11
                assert abs(actual-base)<=m*hit+1e-11
    print(f'N={N}, a={a}, Q={Q}: interval means, envelope and nonzero-multiple bound')


if __name__=='__main__':
    print('CPython',version.split()[0]);
    for args in ((15,2,1),(15,2,4),(21,2,5),(35,2,6),(35,1,6),(55,2,7)): check(*args)
