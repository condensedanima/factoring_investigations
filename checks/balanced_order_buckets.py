"""CPython 3, stdlib. Arithmetic and counting identities, not evidence for prime distribution.
Expected: exact bucket multiplicities; distinct large marks where present; a known
shared-cofactor example split from N only; derivative and mixed-CRT rows both split.
"""
from collections import defaultdict
from itertools import combinations
from math import comb, gcd, isqrt
from sys import version


def prime_list(n):
    t=bytearray(b'\1')*(n+1); t[:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if t[i]: t[i*i::i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if t[i]]


def square_scan(N):
    n=(N-1).bit_length(); B=n*((n+1).bit_length())**2
    for u in range(1,B+1):
        for v in range(u+1,B+1):
            s=(u-v)**2+4*u*v*N; z=isqrt(s)
            if z*z==s:
                d,r=divmod(z-u-v,2*u*v)
                if r==0 and d>0 and (d*u+1)*(d*v+1)==N: return d*u+1,d*v+1
    return None


def balanced():
    X=65536; primes=prime_list(9*X//8); small=[a for a in primes if 23<=a<=4096]
    # Count a finite interval with multiple occupied buckets; these cutoffs do not test prime distribution.
    marks=[s for s in primes if 3<=s<=163]; buckets=defaultdict(list)
    for p in primes:
        if p<=X or sum((p+1)%s==0 for s in marks)<2: continue
        for a in small:
            if (p-1)%a: continue
            d=(p-1)//a
            if sum(d%s==0 for s in marks)>=2: buckets[d].append((p,a))
    unique=set()
    for d,items in buckets.items():
        for (p,a),(q,b) in combinations(items,2):
            if p>q: p,q,a,b=q,p,b,a
            assert 1<p<q and p*q not in unique and gcd(p-1,q-1)==d
            assert (b-a)*d==q-p and (2*d*a*b+a+b)**2==(a-b)**2+4*a*b*p*q
            assert (2*(b-a))%gcd(p+1,q+1)==0
            unique.add(p*q)
    assert len(unique)==sum(comb(len(v),2) for v in buckets.values()) and unique
    N=45152910385501; p,q=square_scan(N)
    assert (p,q)==(5619599,8034899) and gcd(p-1,q-1)==2*83*97
    assert gcd(pow(2,349*(N-1),N)-1,N)==p
    print(f'X={X}: {len(unique)} distinct rough-marked bucket pairs; public square scan factors {N}')


def row(N,g,E,u,V):
    s=pow(g,E+u,N); vs=set(pow(g,-v,N) for v in V); excluded=s in vs
    if excluded: vs.remove(s)
    value=1
    for v in vs: value=value*(s-v)%N
    d=gcd(value,N)
    if d==N:
        return next(gcd(s-v,N) for v in vs if gcd(s-v,N)>1),'mixed'
    return d,'derivative' if excluded else 'ordinary'


def gaps():
    assert row(35,2,17,0,[1,-17,-5])==(7,'derivative')
    assert row(35,2,17,0,[1,3]) in ((5,'mixed'),(7,'mixed'))
    assert pow(2,340,341)==1 and gcd(pow(2,85,341)-1,341) in (11,31)
    for h in range(1,9):
        for subset in combinations(range(8),h):
            assert any(sum((x-i)%8<4 for x in subset)==h//2 for i in range(8))
    print('global duplicates, mixed CRT zero, base-2 global liar, all 8-bit support rotations pass')


if __name__=='__main__':
    print('CPython',version.split()[0]); balanced(); gaps()
