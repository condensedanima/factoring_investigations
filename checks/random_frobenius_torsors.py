"""CPython 3.14, standard library; python3 checks/random_frobenius_torsors.py.
Checks the small cyclotomic construction on all units at the listed small
primes. For d=9 at 7 one entire F_343^* component is varied, the other fixed;
each of nine translations must occur 38 times, not just multiples of 3.
A separate public-modulus check verifies descent equations before CRT projection.
"""
from collections import Counter
from itertools import product
from math import gcd


class Cyclo:
    def __init__(self,d,n):
        self.d,self.n=d,n
        self.mod={3:(1,1,1),4:(1,0,1),9:(1,0,0,1,0,0,1)}[d]
        self.k=len(self.mod)-1
        self.one=(1,)+(0,)*(self.k-1)
        self.z=(0,1)+(0,)*(self.k-2)
        self.group=[a for a in range(1,d) if gcd(a,d)==1]
        self.zpow=[self.pw(self.z,i) for i in range(d)]

    def mul(self,a,b):
        v=[0]*(2*self.k-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    v[i+j]+=x*y
        for i in range(len(v)-1,self.k-1,-1):
            x=v[i]
            for j,c in enumerate(self.mod[:-1]):
                if c:
                    v[i-self.k+j]-=x*c
        return tuple(x%self.n for x in v[:self.k])

    def pw(self,a,e):
        v=self.one
        assert e>=0
        while e:
            if e&1:
                v=self.mul(v,a)
            e//=2
            if e:
                a=self.mul(a,a)
        return v

    def act(self,a,u):
        out=[0]*self.k
        for i,c in enumerate(u):
            for j,h in enumerate(self.zpow[a*i%self.d]):
                out[j]+=c*h
        return tuple(v%self.n for v in out)

    def descend(self,u,inv,all_actions=True):
        d=self.d; G=self.group
        vs={a:self.act(a,u) for a in G}; ivs={a:self.act(a,inv) for a in G}
        assert self.mul(vs[1],ivs[1])==self.one
        m={a:pow(a,-1,d) for a in G}
        beta=self.one
        for a in G:
            beta=self.mul(beta,self.pw(vs[a],m[a]))
        def coeff(b):
            v=self.one
            for a in G:
                x=m[a*m[b]%d]-b*m[a]
                assert x%d==0
                if x:
                    v=self.mul(v,self.pw(vs[a] if x>0 else ivs[a],abs(x)//d))
            return v
        if not all_actions:
            return beta,coeff
        # Represent a monomial in C by its coefficient and exponent below d.
        def reduce(v,i):
            return self.mul(v,self.pw(beta,i//d)),i%d
        co={b:coeff(b) for b in G}
        def lift(b,v,i):
            return reduce(self.mul(self.act(b,v),self.pw(co[b],i)),b*i)
        for b in G:
            assert reduce(self.pw(co[b],d),b*d)==(self.act(b,beta),0)
            assert lift(b,self.z,1)==(self.mul(self.zpow[b],co[b]),b)
            for a in G:
                assert lift(b,co[a],a)==(co[a*b%d],a*b%d)
        return beta,coeff


def exponent(d,r):
    f=1
    while pow(r,f,d)!=1:
        f+=1
    return r**f-1


def run(d,r):
    S=Cyclo(d,r); e=exponent(d,r)
    if d==9:
        # F7[Z]/Phi9 splits at Z^3=2,4. Idempotent for the first is
        # (4-Z^3)/2; use u=1+idempotent*(v-1) to fix the other value at 1.
        def component(v):
            return S.mul((2,0,0,3,0,0),((v[0]-1)%7,*v[1:],0,0,0))
        us=(tuple((a+b)%r for a,b in zip(S.one,component(v)))
            for v in product(range(r),repeat=3) if any(v))
    else:
        us=product(range(r),repeat=S.k)
    counts=Counter()
    for u in us:
        inv=S.pw(u,e-1)
        if S.mul(u,inv)!=S.one:
            continue
        beta,co=S.descend(u,inv,all_actions=not counts)
        b=r%d
        lhs=S.pw(beta,r//d)  # coefficient of Y^(r mod d) in Y^r
        rhs=co(b)
        js=[j for j in range(d) if S.mul(rhs,S.zpow[(r*j)%d])==lhs]
        assert len(js)==1
        counts[js[0]]+=1
    assert set(counts)==set(range(d)) and len(set(counts.values()))==1
    if d==9:
        assert set(counts.values())=={38}
    print(f'd={d}, r={r}: {counts[0]} units per translation')


def main():
    # The construction itself asks for a unit inverse, not the factors.
    # Z is its own supplied unit witness via Z^(d-1), also over this semiprime.
    for d in (3,4,9):
        S=Cyclo(d,23*31)
        S.descend(S.z,S.zpow[-1])
    for d,r in ((3,7),(3,11),(4,7),(4,13),(9,7)):
        run(d,r)


if __name__=='__main__':
    main()
