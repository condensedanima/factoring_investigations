"""CPython 3, stdlib. Run: python3 checks/order_word_sieve.py. Expected: PASS.
Small analogue of the universal word sieve; uses the complete small rectangle, not LLSZ.
Tests extension-field cancellation, distinct prime carriers, prime powers and CRT offsets.
"""
from itertools import product
from math import gcd, isqrt, lcm, prod
from sys import version


def crt(rs, ms):
    n = prod(ms)
    return sum(r*(n//m)*pow(n//m,-1,m) for r,m in zip(rs,ms)) % n


def f4mul(x,y):
    v = (x if y&1 else 0) ^ ((x<<1) if y&2 else 0)
    return v ^ (7 if v&4 else 0)  # X^2=X+1


def local_rows(p):
    if p == 2:
        return [tuple((b & v).bit_count()%2 for v in (1,a,f4mul(a,a)))
                for a,b in product(range(4),repeat=2)]
    return [tuple(b*pow(a,j,p)%p for j in range(3)) for a,b in product(range(p),repeat=2)]


def run():
    # A nonzero polynomial A+A^2 vanishes everywhere over F2, but not over F4.
    assert all((x+x*x)%2==0 for x in range(2))
    R2,R3=local_rows(2),local_rows(3)
    assert sum((r[1]+r[2])%2 for r in R2) == 4
    ms=(16,27,17,19)
    E=prod(ms)
    forms=((0,1,1),(1,0,0),(0,1,0),(0,0,1))
    gs=[crt([a[j] for a in forms],ms) for j in range(3)]
    assert gcd(E,*gs)==1 and all(gcd(E,g)>1 for g in gs)
    passing=bad_large=0
    for a,b in product(R2,R3):
        if not ((a[1]+a[2])%2 and b[0]%3):
            continue
        u=[crt([v,w],[2,3]) for v,w in zip(a,b)]
        good=0
        for t in range(7):  # 7 > 2*3 excluded large-prime roots, 7 < min(17,19)
            e=[v+6*t**j for j,v in enumerate(u,1)]
            y=sum(x*g for x,g in zip(e,gs))
            order=E//gcd(y,E)
            assert order%16==0 and order%27==0
            good+=order==E
            bad_large+=order!=E
        assert good>=1
        passing+=1
    assert passing and bad_large
    assert {(r[0],r[1]) for r in R2} == set(product(range(2),repeat=2))
    for factors in (((3,1),(5,1)),((7,1),(11,1)),((3,2),(5,1)),
                    ((3,2),(5,1),(7,1)),((5,2),(17,1)),((23,1),(47,1))):
        n=prod(r**v for r,v in factors)
        exponent=lcm(*(r**(v-1)*(r-1) for r,v in factors))
        p=max((r for r,_ in factors),key=lambda r:(r-1)&-(r-1))
        q=next(r for r,_ in factors if r!=p)
        divisors=[d for d in range(1,exponent+1) if exponent%d==0]
        count=0
        for g in range(1,n):
            if gcd(g,n)!=1 or pow(g,(p-1)//2,p)!=p-1 or pow(g,(q-1)//2,q)!=1:
                continue
            if next(d for d in divisors if pow(g,d,n)==1)==exponent:
                assert 1<gcd(pow(g,exponent//2,n)-1,n)<n
                count+=1
        assert count
        # Choose actual small primes for the finite identity; existence in the
        # asymptotic dyadic h interval is analytic, not tested by this loop.
        primes=[v for v in range(2,n) if all(v%j for j in range(2,isqrt(v)+1))]
        def ordn(v):
            return next(d for d in divisors if pow(v,d,n)==1)
        g=next(v for v in primes if gcd(v,n)==1 and ordn(v)==exponent)
        h=next(v for v in primes if gcd(v,n)==1 and pow(v,(p-1)//2,p)==p-1 and pow(v,(q-1)//2,q)==1)
        bits=n.bit_length()
        K=prod(v for v in primes if 2<v<=2*bits)
        words=[pow(g,2*(1+K*t),n)*pow(h,K,n)%n for t in range(bits+1)]
        assert any(ordn(w)==exponent and 1<gcd(pow(w,exponent//2,n)-1,n)<n for w in words)
    print(f'CPython {version.split()[0]}: {passing} small-prime letters; full exponent {E}; {bad_large} large-prime cancellations; PASS')


if __name__=='__main__':
    run()
