"""Exact finite screen, CPython 3.14 + standard library.
Run python3 checks/cubic_three_term_graph.py. Every unramified mixed pair of
primes 11 <= p < q <= 47, q < 2p, in the conductor-91 field is included.
Print the exact TV for the one Jacobi observation Norm(1+u+M(u)), M=u^N/deck(u).
No assumed lower bound for the ternary statistic. All probabilities use full
local norm-one groups, enumerated here with known primes only as a diagnostic.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from cubic_torus_orders import ONE, deck, multiply, phase, power, prime


def norm(x,r):
    a=multiply(multiply(x,deck(x),r),deck(deck(x)),r)
    assert a[0] == a[1] == a[2]
    return a[0]


@cache
def torus(r):
    points=[]
    for w in [(1,a,b) for a,b in product(range(r), repeat=2)]+[(0,1,b) for b in range(r)]+[(0,0,1)]:
        nw=norm(w,r)
        if not nw:
            continue
        # w/deck(w)=w^2*deck^2(w)/Norm(w); one representative per scalar orbit.
        u=multiply(multiply(w,w,r),deck(deck(w)),r)
        inv=pow(nw,-1,r)
        points.append(tuple(v*inv%r for v in u))
    assert len(set(points)) == len(points) == (r*r+r+1 if phase(r) else (r-1)**2)
    return points,{multiply(x,x,r) for x in points}


def local(r,N):
    T,T2=torus(r)
    laws=[Counter(),Counter()]
    h=r*r+r+1 if phase(r) else r-1
    for u in T:
        inv_deck=multiply(u,deck(deck(u)),r)
        m=multiply(power(u,N%h,r),inv_deck,r)
        def sign(v):
            t=pow(v,(r-1)//2,r)
            return -1 if t==r-1 else t
        # The analogous two-term candidate reduces to an ordinary single word.
        binomial=tuple((x+y)%r for x,y in zip(u,m))
        inv_u=multiply(deck(u),deck(deck(u)),r)
        ratio=multiply(m,inv_u,r)
        assert norm(binomial,r) == norm(tuple((a+1)%r for a in ratio),r)
        j=sign(norm(tuple((1+a+b)%r for a,b in zip(u,m)),r))
        laws[1][j]+=1
        if u in T2:
            laws[0][j]+=1
    return laws


def main():
    xs=[r for r in range(11,48) if prime(r) and r!=13]
    gaps=[]
    for p,q in combinations(xs,2):
        if q>=2*p or (phase(p)==0)==(phase(q)==0):
            continue
        C=[]
        for A,B in zip(local(p,p*q),local(q,p*q)):
            d=Counter()
            for a,h in A.items():
                for b,k in B.items():
                    d[a*b]+=h*k
            C.append({j:Fraction(d[j],sum(d.values())) for j in (-1,0,1)})
        tv=sum(abs(C[0][j]-C[1][j]) for j in (-1,0,1))/2
        assert 0<=tv<=Fraction(3,4)
        gaps.append((tv,p*q))
        print(f'{p}*{q}: {tv}')
    assert len(gaps)>=3
    print(f'{len(gaps)} mixed pairs; minimum, maximum (TV,N): {min(gaps)}, {max(gaps)}')


if __name__ == '__main__':
    main()
