"""Synthetic signed-sum window diagnostic. CPython + cypari2/PARI.
Run python3 checks/one_pad_specified_window.py. Exact reference counts and
independent calls to the factor-free monic quadratic small-root routine.
"""
from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt, sqrt
from platform import python_version
from importlib.metadata import version
from random import Random
from cypari2 import Pari

pari=Pari(); X=pari('x')


def test(n,square,c,b,h):
    c=(c-b)%n
    if h==1:return (c*c-square)%n==0
    roots=pari.zncoppersmith((X-c)**2-square,n,h-1)
    return any(0<=int(z)<h for z in roots)


def check(p,q):
    n=p*q; h=isqrt(n)//4; phi=(p-1)*(q-1)
    by_square=defaultdict(list)
    for k in range(1,n):
        if gcd(k,n)==1:by_square[k*k%n].append(k)
    fs=[0]*n
    for roots in by_square.values():
        assert len(roots)==4
        for k in roots:
            accepted={(z+v-k)%n for v in roots for z in range(h)}
            for x in accepted: fs[x]+=1
    assert fs[:h]==[phi]*h and fs[h:2*h]==[h]*h
    sq=sum((sum(fs[(b+i)%n]-fs[(b+h+i)%n] for i in range(h)))**2 for b in range(n))
    rms2=Fraction(sq,n*(h*phi)**2); assert 0<rms2<=Fraction(16*h,n)
    rng=Random(129811+n)
    for b in (0,n-2):
        for x in (b,b+h-1,b+h,b+2*h-1,b+2*h):
            for k in (1,2,rng.choice(tuple(by_square.values()))[0]):
                square=k*k%n; c=(x+k)%n
                expected=any((c-v-b)%n<h for v in by_square[square])
                assert test(n,square,c,b,h)==expected
    print(f'N={n}, H={h}, specified gap={Fraction(phi-h,phi)}, undisclosed-origin RMS={sqrt(rms2):.5f}')


if __name__=='__main__':
    print('CPython',python_version(),'cypari2',version('cypari2'),'PARI',pari.version())
    for pair in ((5,7),(7,13),(19,23),(31,43)):check(*pair)
    p,q=1009,1237; n=p*q; h=isqrt(n)//4; k=136121; b=n-87
    assert test(n,k*k%n,(b+h-1+k)%n,b,h) and not test(n,k*k%n,(b+h+k)%n,b,h)
    print('larger modular quadratic: last inside and first outside at a wrapping origin passed')
