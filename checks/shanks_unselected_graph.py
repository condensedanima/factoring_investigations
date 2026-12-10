"""CPython 3.14; stdlib. Run python3 checks/shanks_unselected_graph.py.
Exact laws on T^2 and T for Norm(1+u+u^N/sigma(u)). No chosen conductor
or extension selector. Check all types of random Shanks parameters at the
three semiprimes 11*17, 11*19, 17*19, including conditioning away zero norms.
The groups are enumerated using known primes for diagnostics, not factoring.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from shanks_cubic_readouts import Shanks


@cache
def params(r,kind):
    return [t for t in range(r) if (t*t+3*t+9)%r and Shanks(t,r).kind()==kind]


@cache
def torus(r,t):
    A=Shanks(t,r); T=[]
    reps=[(1,i,j) for i,j in product(range(r),repeat=2)]+[(0,1,j) for j in range(r)]+[(0,0,1)]
    for x in reps:
        y=A.deck(x); z=A.deck(y); m=A.mul(A.mul(x,y),z)
        assert m[1:]==(0,0)
        if not m[0]: continue
        inv=pow(m[0],-1,r)
        T.append(tuple(v*inv%r for v in A.mul(A.mul(x,x),z)))
    assert len(T)==len(set(T))==((r-1)**2 if A.kind()==0 else r*r+r+1)
    return T,{A.mul(u,u) for u in T}


def local(r,t,N):
    A=Shanks(t,r); T,T2=torus(r,t)
    ex=r-1 if not A.kind() else r*r+r+1
    counts=[Counter(),Counter()]
    for u in T:
        y=A.deck(u); z=A.deck(y)
        m=A.mul(A.power(u,N%ex),A.mul(u,z)); f=tuple((x+y+w)%r for x,y,w in zip(A.one,u,m))
        v=A.mul(A.mul(f,A.deck(f)),A.deck(A.deck(f)))
        assert v[1:]==(0,0)
        j=pow(v[0],(r-1)//2,r); j=-1 if j==r-1 else j
        counts[1][j]+=1
        if u in T2: counts[0][j]+=1
    return counts


def tv(P,Q,unit):
    def norm(C):
        K=[-1,1] if unit else [-1,0,1]
        total=sum(C[j] for j in K)
        return [Fraction(C[j],total) for j in K]
    return sum(abs(x-y) for x,y in zip(norm(P),norm(Q)))/2


def main():
    for p,q in combinations((11,17,19),2):
        N=p*q
        L={(r,k):local(r,params(r,k)[0],N) for r in (p,q) for k in range(3)}
        if N==187:
            for r in (p,q):
                for k in range(3):
                    assert L[r,k]==local(r,params(r,k)[-1],N)
        mixed={}
        for a,b in product(range(3),repeat=2):
            laws=[]
            for A,B in zip(L[p,a],L[q,b]):
                C=Counter()
                for j,v in A.items():
                    for k,w in B.items(): C[j*k]+=v*w
                laws.append(C)
            raw,units=(tv(*laws,cond) for cond in (False,True))
            if a and b: assert raw==units==0
            if (not a)!=(not b): mixed[a,b]=(raw,units)
        assert len(mixed)==4
        print(f'N={N}: (split/inert types): (full TV, TV conditioning away zero norms)')
        print(', '.join(f'{k}: {u}, {v}' for k,(u,v) in mixed.items()))


if __name__=='__main__':
    main()
