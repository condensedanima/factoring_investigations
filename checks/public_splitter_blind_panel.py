"""Independent unconditioned diagnostic; no constructed residue relations.
CPython + fpylll, cypari2. Run python3 checks/public_splitter_blind_panel.py.
Seed 781409. At each size take the first 24 distinct-prime pairs produced by
uniform rejection in the same binary shell. No filtering or fitted parameter.
The more expensive error-frontier routine at rho=1/8 runs on the first four pairs per shell.
These counts are descriptive only; they do not certify an asymptotic rate.
"""
from math import isqrt
from platform import python_version
from random import Random
from cypari2 import Pari
from direct_factor_construction import split as crt_split
from short_log_constructive import split as midpoint_split
from crt_error_frontier import factor as frontier_split


def panel(bits,rng,pari):
    def prime():
        while True:
            x=(1<<(bits-1)) | (rng.getrandbits(bits-2)<<1) | 1
            if pari.isprime(x): return x
    ctr=mid=both=fermat=frontier=0
    for i in range(24):
        p,q=prime(),prime()
        while p==q: q=prime()
        n=p*q
        f,_=crt_split(n); g=midpoint_split(n)
        assert (f is None or f in (p,q)) and (g is None or g in (p,q))
        ctr+=f is not None; mid+=g is not None; both+=f is not None and g is not None
        if i<4:
            h,_=frontier_split(n)
            assert h is None or h in (p,q)
            frontier+=h is not None
        fermat+=(p+q)//2-isqrt(n)<=4096
    return ctr,mid,both,fermat,frontier


if __name__=='__main__':
    rng=Random(781409); pari=Pari()
    print('CPython',python_version(),'PARI',pari.version(),'N-only blind panel, 24 per shell')
    for bits in (28,44,72):
        a,b,c,d,e=panel(bits,rng,pari)
        print(f'{bits}-bit primes: CRT={a}/24, midpoint={b}/24, both={c}/24, exact Fermat checks <=4096: {d}/24, frontier(1/8)={e}/4')
