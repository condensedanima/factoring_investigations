"""CPython 3, standard library. Exact arc laws and large-integer aliases.
The arithmetic control uses four large periods and a second, accepted CRT integer
at a half-turn. No hidden-period verifier is used by decode().
"""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt, log2, prod
from platform import python_version
from random import Random


def near(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def dist(x,r):
    return min(x%r,(-x)%r)


def info(rows):
    def entropy(row):
        total=sum(row.values())
        return -sum((n/total)*log2(n/total) for n in row.values())
    p,q=rows
    return entropy(p+q)-(entropy(p)+entropy(q))/2


def opaque_arcs():
    rng=Random(891)
    for r in (1,5,8,11,12,31):
        names=[('opaque',i) for i in range(r)]
        rng.shuffle(names)
        for h in range(1,3*r+1):
            rows=[Counter(names[(z+u*h)%r] for z in range(h)) for u in (0,1)]
            tv=Q(sum(abs(rows[0][x]-rows[1][x]) for x in names),2*h)
            s=h%r
            assert tv==Q(min(s,r-s),h)
            I=info(rows)
            if h<=r:
                assert abs(I-float(tv))<1e-12
            else:
                assert I<float(tv)+1e-12 and tv<=Q(1,3)
    print('literal opaque circular intervals: exact TV and entropy scale guard passed')


def primes_through_product(limit):
    vals=[]; p=2; m=1
    while m<=limit:
        if all(p%q for q in vals if q<=isqrt(p)):
            vals.append(p); m*=p
        p+=1
    return vals


def decode(C,P,v,primes,I):
    a,mod=0,1
    for ell in primes:
        h=int(P/(8*ell))
        matches=[b for b in range(ell) if I(h,near((C-(b+v)*P)/ell))<Q(1,2)]
        if len(matches)!=1:
            return None
        a+=mod*((matches[0]-a)*pow(mod,-1,ell)%ell)
        mod*=ell
    return (a,near(Q(C,a))) if a else None


def large_periods():
    M=2**32; C=8*M*M; primes=primes_through_product(C+1); L=primes[-1]
    beta=Q(1,65536*L)
    extra=next(r for r in range(2**30+101,2**30+20000) if abs(Q(C,r)-near(Q(C,r)))>Q(49,100))
    for r in (2**31-1,2**31,2**31+123457,extra):
        assert r>2**24*L and prod(primes)>C+1
        target=Q(2*r,3); k=target.numerator.bit_length()-target.denominator.bit_length()
        if 2**k>target: k-=1
        step=Q(2**k)*beta/16
        j=(target-2**k)//step
        grid=int(2**k+j*step)
        assert abs(Q(r,grid)-Q(3,2))<beta/2
        alpha=Q(C,r)-near(Q(C,r)); v=Q(near(4096*alpha),4096)
        phases=sorted({v,Q(-1,2),Q(-1,4),Q(0),Q(1,4),Q(1,2)})
        aliases=set()
        def I(h,shift): return min(Q(1),Q(dist(shift,r),h))
        for H in (grid,int(target*(1-beta/2)),int(target*(1+beta/2))):
            assert abs(Q(r,H)-Q(3,2))<2*beta
            P=Q(3*H,2)
            assert decode(C,P,v,primes,I)==(near(Q(C,r)),r)
            for phase in phases:
                got=decode(C,P,phase,primes,I)
                if got is not None:
                    a,d=got
                    assert d==r and abs(a-Q(C,r))<Q(3,4)
                    aliases.add(a)
        if r==extra: assert len(aliases)==2
        print('opaque period',r,'accepted CRT integers',sorted(aliases))


if __name__=='__main__':
    print('CPython',python_version()); opaque_arcs(); large_periods()
