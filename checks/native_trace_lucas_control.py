"""python3 checks/native_trace_lucas_control.py -- deterministic, CPython stdlib.
Replay the eight public moduli and seeds from 2026-12-07-even-native-quartic-trace.
On the same chart stream compare randomized trace, initial trace (-4x-2), and
that initial trace with no chart-sign screen. No splitter gets a factor.
"""
from collections import Counter
from math import gcd, prod
from platform import python_version
from random import Random
from native_even_quartic_trace import chebyshev, hilbert, jac, leg, mul, norm, odd_prime_powers, sign4

PANEL = (
    (24488554180249, 7672891444156519689, 5678957),
    (45564486159217, 719979346872289503, 5609129),
    (63393938559361, 16199680718252541585, 8190407),
    (29099076313471, 8995318679922421466, 6243187),
    (38899059942601, 9128691814154243567, 6211033),
    (23656480542053, 9644694537926243874, 4624441),
    (48922883416769, 6670242545064864043, 7624433),
    (32841922969099, 9850427386307857384, None),
)


def readout(s, k, n):
    h=chebyshev(s,k,n)
    for v in (h-2,h+2):
        g=gcd(n,v)
        if 1<g<n: return g
    return None


def paired(n, seed, k, trials):
    rng=Random(seed); marked=screened=plain=None
    for _ in range(trials):
        x=rng.randrange(n); y=-1-x; initial=(-4*x-2)%n
        if plain is None: plain=readout(initial,k,n)
        g=gcd(x*y,n)
        if 1<g<n:
            marked=marked or g; screened=screened or g
        if g!=1 or jac(x,n)!=-sign4(n) or jac(y%n,n)!=-sign4(n): continue
        if screened is None: screened=readout(initial,k,n)
        delta=-y*pow(x,-1,n)%n
        # Consume the very same unit draws even when one control finished.
        while True:
            w=rng.randrange(n),rng.randrange(n); g=gcd(norm(w,delta),n)
            if g==1: break
            if g<n: marked=marked or g
        if marked is None:
            a,b=mul((1,1),hilbert(w,delta,n),delta,n)
            marked=readout(-2*(x*a*a-y*b*b)%n,k,n)
        if marked and screened and plain: break
    for g in (marked,screened,plain): assert g is None or 1<g<n and n%g==0
    return marked,screened,plain


def controls():
    primes=(3,5,7,11,13,17,19,23,29,31,37,41)
    for p in primes:
        for x in range(1,p-1):
            y=-1-x; A=-y*pow(x,-1,p)%p; counts=Counter()
            for a in range(p):
                for b in range(p):
                    if (x*a*a+y*b*b+1)%p==0:
                        counts[-2*(x*a*a-y*b*b)%p]+=1
            assert sum(counts.values())==p-leg(A,p)
            for s in range(p):
                if s in (2,p-2):
                    assert counts[s] in (0,2)
                else:
                    cell=leg(s+2,p)==leg(-x,p) and leg(s-2,p)==leg(y,p)
                    assert counts[s]==4*cell
            assert counts[(-4*x-2)%p]==4
        for k in (1,3,5,9,15,45):
            want=(gcd(k,p-1)+gcd(k,p+1))//2
            hist=Counter(chebyshev(s,k,p) for s in range(p))
            assert hist[2]==hist[p-2]==want
    for p,q in ((5,7),(11,19),(13,17)):
        for k in (1,3,5,9,15,45):
            a=(gcd(k,p-1)+gcd(k,p+1))//2; b=(gcd(k,q-1)+gcd(k,q+1))//2
            assert sum(readout(s,k,p*q) is not None for s in range(p*q))==2*(a*q+b*p)-6*a*b


if __name__=='__main__':
    controls(); k=prod(odd_prime_powers(4096)); totals=[0,0,0]
    print('CPython',python_version(),'local fibers and exact CRT success counts OK')
    print('N: marked, screened plain trace, unscreened plain trace')
    for n,seed,original in PANEL:
        result=paired(n,seed,k,48)
        assert result[0]==original,(n,result,original)
        for i,g in enumerate(result): totals[i]+=g is not None
        print(n,*result)
    print('inputs split out of 8:',*totals)
