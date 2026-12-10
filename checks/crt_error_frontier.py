"""Deterministic polynomial splitter at a fixed log-error fraction. Input only N.
python3 checks/crt_error_frontier.py N [rho]   # rho rational in [0,1/4], default 1/8
python3 checks/crt_error_frontier.py --check   # seeded-by-constants constructions, misses
Proof: claims/local-residue-factoring-frontier.md. Libraries: fpylll, cypari2.
"""
from fractions import Fraction
from importlib.metadata import version
from math import gcd, log2, prod
from platform import python_version
from sys import argv

from direct_factor_construction import (PARI, blocks_for, certified, crt, encode_block,
                                       inverse_product_residues, rotate, signs_and_odd, split)


def parameters(n, rho):
    if not 0 <= rho <= Fraction(1, 4):
        raise ValueError('rho outside [0,1/4]')
    s=1-rho
    d=max(18,n.bit_length().bit_length())
    exponent=1/(4*s**2) if rho else Fraction(d+4,4*d)
    return (d,d//2,int(d*s)), (exponent.numerator,exponent.denominator)


def factor(n,rho=Fraction(1,8)):
    weights,power=parameters(n,rho)
    return split(n,*weights,modulus_power=power)


def controlled(rho):
    # Generate a prime pair in a prescribed orbit for ground truth. Only N goes
    # to factor(); the candidate classes and planted factor never leave this test.
    s=1-rho
    for bits in range(120,156):
        p=int(PARI.nextprime((1<<bits)+7309))
        guess=p*(7*p//5); weights,power=parameters(guess,rho)
        blocks,m=blocks_for(guess,*power); j=1
        full=(1<<len(blocks))-1
        # Exhausting subsets is ONLY for generating finite test cases. The
        # factorer tries six words, never subsets. Keep fixtures with the stated
        # wrong fraction for *both* factors and every public word.
        for mask in (range(1,full) if rho else (full,)):
            used=tuple(b for i,b in enumerate(blocks) if mask>>i&1)
            primes=tuple(ell for b in used for ell in b); g=prod(primes)
            if g**s.denominator>m**s.numerator or not certified(guess,p,m,g,*weights):continue
            residues=[]
            for block in used:
                signs,odd=signs_and_odd(p,block)
                residues.extend(encode_block(rotate(signs,j),odd,block))
            base=crt(residues,primes); first=7*p//5
            q=first+(base-first)%g
            for _ in range(1000):
                if q>=2*p:break
                v=gcd(m,q*q-p*p)
                if v**s.denominator<=m**s.numerator and PARI.isprime(q):
                    n=p*q
                    if parameters(n,rho)!=(weights,power) or blocks_for(n,*power)[1]!=m:break
                    a=crt(inverse_product_residues(n,blocks,j),tuple(ell for b in blocks for ell in b))
                    observed=gcd(p-a,m)
                    if not certified(n,p,m,observed,*weights):break
                    assert observed%g==0 and v%observed==0
                    r,k=factor(n,rho)
                    assert r in (p,q) and k
                    return n,r,k,1-log2(observed)/log2(m),1-log2(v)/log2(m)
                q+=g
    raise AssertionError('fixed fixture generator failed')


def check():
    print('CPython',python_version(),'fpylll',version('fpylll'),'PARI',PARI.version())
    for rho in (Fraction(0),Fraction(1,8),Fraction(1,4)):
        assert factor(7,rho)==(None,None) and factor(21,rho)==(3,0)
        n,r,j,wrong,minimum=controlled(rho)
        assert n%r==0
        print(f'rho={rho}, {n.bit_length()} bits, split j={j}, certified word wrong={wrong:.4f}, all words wrong >= {minimum:.4f}; {n} = {r} * {n//r}')
    try:parameters(15,Fraction(1,3))
    except ValueError:pass
    else:raise AssertionError('invalid error fraction accepted')


if __name__=='__main__':
    if argv[1:]==['--check']:check()
    elif len(argv) in (2,3):print(factor(int(argv[1]),Fraction(argv[2]) if len(argv)==3 else Fraction(1,8)))
    else:raise SystemExit(__doc__)
