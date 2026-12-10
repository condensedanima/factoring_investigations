"""Run python3 checks/weighted_hidden_crt_controls.py [--lattice|--fourier].
Fixtures are deterministic; generated primes and planted quantum roots are used
exclusively for ground truth. Libraries: CPython, fpylll, PARI/cypari2, mpmath.
"""
import argparse
from cmath import exp
from fractions import Fraction
from importlib.metadata import version
from math import gcd,isqrt,pi
from platform import python_version
from random import Random
from sympy import nextprime, isprime

from weighted_hidden_crt import cell_radius, factor_relation, mixed, mixed_arc, pari, small_mixed
from weighted_fourier_progression import progression_mean, sample_report


def fixture(d_bits,m_bits,skew=False):
    # If m | d^2+1 then q=(d^2+1)/m makes q | (q-d)^2+1. m is not given
    # to the splitter and is not fixed to a smooth number. No timed-out search.
    m = int(nextprime(2**m_bits+137))
    while m%4!=1: m=int(nextprime(m))
    u = int(pari.sqrt(pari.Mod(-1,m)).lift())
    if skew:
        # 3p=2q-d, 2m*q=d^2+9. Satisfy mod m, parity, and 3 separately.
        d=2**d_bits+(3*u-2**d_bits)%m
        m2=2*m
        while d%2==0 or d%3!=(2*m2)%3: d+=m
        step=6*m
    else:
        d=2**d_bits+(u-2**d_bits)%m
        if d%2: d+=m
        step=2*m
    while True:
        if skew:
            q=(d*d+9)//m2; p=(2*q-d)//3
        else:
            q=(d*d+1)//m; p=q-d
        if isprime(p) and isprime(q):
            assert pari.isprime(p) and pari.isprime(q)
            return p,q
        d+=step


def lattice():
    for n in (11*19,19*23):
        for center,rad,f,g in ((0,8,0,(-1,0)),(-7,19,9,(-9,0)),(n+2,17,-2,(4,-4)),(9,0,-9,(81,-18))):
            expected={x for x in range(center-rad,center+rad+1) if mixed(n,x,f,g)}
            assert mixed_arc(n,center-rad,center+rad,f,g)==expected
        # Make each signed endpoint the only admissible one in its exact cell.
        p=11 if n==209 else 19; q=n//p; w=cell_radius(n)
        for xn in (-w,w):
            g=(q-xn*xn,0); f=p-xn
            assert xn in small_mixed(n,0,w,f,g)
    assert factor_relation(101*127,all_balanced=True) is None
    found=False
    for q in range(65537,100000,4):
        if not isprime(q):continue
        root=int(pari.sqrt(pari.Mod(-1,q)).lift())
        p=max(root,q-root); n=p*q
        lim=isqrt(isqrt(isqrt(n**3)))
        if not isprime(p) or (q*q+1)%p==0: continue
        if min(abs(isqrt(n)-p),abs(isqrt(2*n//3)-p))<=lim: continue
        assert factor_relation(n) is None and factor_relation(n,all_balanced=True)==p
        print(f'far balanced sweep: N={n}, found={p}, q={q}, centered search misses'); found=True; break
    assert found
    for db,mb,skew in ((45,28,False),(55,34,False),(53,32,True)):
        p,q=fixture(db,mb,skew); n=p*q
        offset=abs((isqrt(2*n//3) if skew else isqrt(n))-p)
        assert q<2*p and (p*p+1)%q==0 and offset**3>n
        assert offset<=isqrt(isqrt(isqrt(n**3)))
        got=factor_relation(n)
        assert got and n%got==0 and {got,n//got}=={p,q}
        fermat=(p+q)//2-(isqrt(n)+1)
        print(f'{n.bit_length()} bits N={n}, factors={p},{q}, offset={offset}, Fermat increments={fermat}, outside monic cubic radius')
        if skew:
            assert 3*p<2*q and (2*q-3*p)**3>n and 10*(q-p)>isqrt(n)
            # 3p is odd and 2q even; do ordinary Fermat on 4*(6N)
            # with the two even factors instead.
            print('fractionally separated primes; 24N Fermat increments for (6p,4q):',3*p+2*q-isqrt(24*n)-1)
    print('weighted lattice: both endpoints, reversed/shifted cells, coalescing local roots, negative case and factorization passed')


def fourier():
    n=19*23; a=77**2%n; d=7; start=31; phase=lambda z: (1,1j,-1,-1j)[z%4]
    roots=[s for s in range(n) if s*s%n==a]
    assert len(roots)==4
    wave=[exp(2j*pi*(z/n)) for z in range(n)]
    dens=[abs(sum(phase(s)*wave[s*k%n] for s in roots))**2/4 for k in range(n)]
    mixed_modes={d*(s-t)%n for s in roots for t in roots if 1<gcd(s-t,n)<n}
    length=400; e=Fraction(1,3); target_unit=2*d*roots[0]%n
    for v,stride in ((0,d),(target_unit,d),(min(mixed_modes)+1,d),(n-1,d),(17,19)):
        val,f=progression_mean(n,a,stride,start,length,v,e,phase)
        truth=sum(dens[(start+j*stride)%n]*wave[-j*v%n] for j in range(length))/length
        assert abs(complex(val)-truth)<float(e)
        if v==min(mixed_modes)+1 or stride==19: assert f in (19,23) and abs(complex(val)-truth)<1e-11
        if v==0: assert f is None
    mod=5; target=[]; ref=[]; e=Fraction(1,2)
    for i in range(mod):
        count=1+(n-1-i)//mod; val,_=progression_mean(n,a,mod,i,count,0,e/4,phase)
        target.append(float(val.real)*count/n); ref.append(sum(dens[i::mod])/n)
    tot=sum(target)
    assert sum(abs(x/tot-y) for x,y in zip(target,ref))/2<float(e)
    rng=Random(149111); samples=[sample_report(n,a,mod,e,rng,phase) for _ in range(12)]
    assert len(set(samples))>1 and all(0<=x<mod for x in samples)
    print(f'prescribed square: phased modulated means, mixed-mode exact split, nonunit stride, wrapped arc and sampler passed; reports={samples}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('--lattice',action='store_true'); parser.add_argument('--fourier',action='store_true'); args=parser.parse_args()
    print('CPython',python_version(),'PARI',pari.version(),'fpylll',version('fpylll'),'cypari2',version('cypari2'),'mpmath',version('mpmath'))
    if args.lattice or not args.fourier: lattice()
    if args.fourier or not args.lattice: fourier()
