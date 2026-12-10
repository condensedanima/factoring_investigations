"""CPython 3.14; python3 checks/bounded_prime_threshold_szk.py.
Reference for the SD truth table, not a statistical-distance algorithm. Test a
three-prime modulus with repeated exponent, mixed/empty selectors and strict
thresholds. Expected: all prime and threshold reconstruction controls passed.
"""
from functools import cache
from math import gcd, prod


def sieve(n):
    marks=bytearray(b'\1')*(n+1)
    for i in range(2,n+1):
        if not marks[i]:
            continue
        yield i
        for j in range(i*i,n+1,i):
            marks[j]=0


def pp(n):
    h=2
    while h*h<=n:
        a=1
        while n%h==0:
            a*=h
            n//=h
        if a>1:
            yield h,a
        h+=1
    if n>1:
        yield n,n


@cache
def primitive(t):
    hs=[h for h,_ in pp(t-1)]
    return next(g for g in range(2,t) if all(pow(g,(t-1)//h,t)!=1 for h in hs))


@cache
def logs(t,d):
    alpha=pow(primitive(t),(t-1)//d,t)
    return {pow(alpha,j,t):j for j in range(d)}


def elllog(t,d,x):
    return logs(t,d)[pow(x%t,(t-1)//d,t)]


def crt(pairs):
    m=prod(t for _,t in pairs)
    return sum(x*(m//t)*pow(m//t,-1,t) for x,t in pairs)%m


def main():
    factors=[13,17,23]
    n=13**2*17*23
    targets=[3,5,7,11,19,29]
    assert prod(targets)>n
    ts=[t for t in sieve(50000) if t>2 and gcd(t,n)==1]
    def selected(D):
        return tuple(r for r in factors if pow(D%r,(r-1)//2,r)==1)
    truelist=[next(D for D in ts if selected(D)==(r,)) for r in factors]
    calltypes=set()
    def recover(markers,i,e):
        groups=list(map(selected,markers))
        def Z(idx,L):
            return any(L(r)==0 for r in groups[idx])
        res=[]
        for l in targets:
            pieces=[]
            for h,d in pp(l-1):
                s=1
                while e%(s*h)==0:
                    s*=h
                dp=d*s
                t=next((t for t in ts if (t-1)%dp==0 and not Z(i,lambda r:elllog(t,h,r)) and all(Z(o,lambda r:elllog(t,dp,r)) for o in range(len(groups)) if o!=i)),None)
                if t is None:
                    return None
                cp=elllog(t,dp,n)
                if cp%s:
                    return None
                c=cp//s*pow(e//s,-1,d)%d
                if gcd(c,d)!=1:
                    return None
                if t==l:
                    value=c
                else:
                    hits=[j for j in range(d) if Z(i,lambda r:(elllog(l,d,r)-j*elllog(t,d,r))%d)]
                    if len(hits)!=1:
                        return None
                    value=hits[0]*c%d
                calltypes.add((e,h,s))
                pieces.append((value,d))
            res.append((pow(primitive(l),crt(pieces),l),l))
        x=crt(res)
        return x if 1<x<=n and n%x==0 else None
    trueout=[recover(truelist,i,e) for i,e in enumerate([2,1,1])]
    assert trueout==factors and (2,2,2) in calltypes
    false_lists=[truelist[::-1], [truelist[0]]*3,[1,truelist[1]], [next(D for D in ts if selected(D)==()),1]]
    candidates=set(trueout)
    for markers in false_lists:
        for i in range(len(markers)):
            for e in (1,2):
                x=recover(markers,i,e)
                if x is not None:
                    candidates.add(x)
    assert all(1<x<=n and n%x==0 for x in candidates)
    for bound in [1,2,13,14,17,18,n,n+1]:
        assert any(x<bound for x in candidates)==(13<bound)
    print('All prime and threshold reconstruction controls passed')


if __name__=='__main__':
    main()
