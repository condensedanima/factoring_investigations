#!/usr/bin/env python3
"""Normalized CM Hecke ladder, without enumerating CM values. Python 3.

Default run also checks small levels independently with PARI via cypari2.
  python3 checks/algorithmic_crack.py K M Z   # P_K(Z) modulo 13**M
"""
from itertools import product
from math import gcd, isqrt
import sys

P = 13
U, V = -3375, 16581375
ZERO, ONE = (0, 0), (1, 0)


class Jets:
    """W[z]/z^d over W=(Z/M)[sqrt(2)]. Lists omit trailing zero terms."""
    def __init__(self, M, d):
        self.M, self.d = M, d

    def plus(self, a, b):
        M = self.M
        return ((a[0]+b[0]) % M, (a[1]+b[1]) % M)

    def times(self, a, b):
        M = self.M
        return ((a[0]*b[0]+2*a[1]*b[1]) % M, (a[0]*b[1]+a[1]*b[0]) % M)

    def neg(self, a):
        return ((-a[0]) % self.M, (-a[1]) % self.M)

    def inv(self, a):
        s = pow(a[0]*a[0]-2*a[1]*a[1], -1, self.M)
        return (a[0]*s % self.M, -a[1]*s % self.M)

    @staticmethod
    def trim(a):
        while a and a[-1] == ZERO:
            a.pop()
        return a

    def add(self, a, b):
        if len(a) < len(b):
            a,b=b,a
        c = a.copy()
        for i,x in enumerate(b):
            c[i] = self.plus(c[i], x)
        return self.trim(c)

    def mul(self, a, b):
        if not a or not b:
            return []
        c = [ZERO]*min(self.d,len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j in range(min(len(b),len(c)-i)):
                c[i+j] = self.plus(c[i+j], self.times(x,b[j]))
        return self.trim(c)

    def scale(self, a, w):
        return self.trim([self.times(v,w) for v in a])

    def const(self, a, h):
        return self.add(a,[(h % self.M,0)])

    def cube(self, a):
        return self.mul(a,self.mul(a,a))

    def compose(self, f, z):
        a = []
        for c in reversed(f):
            a = self.add(self.mul(a,z),[c])
        return a

    def reciprocal(self, a):
        h = self.inv(a[0]); b=[h]
        for i in range(1,self.d):
            s=ZERO
            for j in range(1,min(i+1,len(a))):
                s=self.plus(s,self.times(a[j],b[i-j]))
            b.append(self.times(self.neg(h),s))
        return self.trim(b)


def branches(m):
    # source j=(t+27)(t+243)^3/t^3; target j'=(t+27)(t+3)^3/t.
    F=Jets(P,1); G=Jets(P**(m+1),m+1)
    roots=[]; maps=[]; x=[(V % G.M,0),(P,0)]
    for t in product(range(P),repeat=2):
        if t==ZERO:
            continue
        a=F.const([t],27); b=F.const([t],243)
        if F.mul(a,F.cube(b)) != F.scale(F.cube([t]),(V,0)):
            continue
        df=F.add(F.cube(b),F.scale(F.mul(a,F.mul(b,b)),(3,0)))
        df=F.add(df,F.scale(F.mul([t],[t]),(-3*V,0)))
        A=F.neg(F.inv(df[0])); y=[t]
        for _ in range(m): # initially mod 13; constant inverse improves one digit
            err=G.add(G.mul(G.const(y,27),G.cube(G.const(y,243))),
                      G.scale(G.mul(x,G.cube(y)),(-1,0)))
            y=G.add(y,G.scale(err,A))
        w=G.mul(G.mul(G.const(y,27),G.cube(G.const(y,3))),G.reciprocal(y))
        w=G.const(w,-V)
        assert all(c%P==0 for h in w for c in h)
        maps.append([(a//P,b//P) for a,b in w]); roots.append(t)
    assert len(roots)==4
    dual=[roots.index(F.times((729,0),F.inv(t))) for t in roots]
    return maps,dual


class Ladder:
    def __init__(self,m):
        if m<1: raise ValueError('positive digit precision required')
        self.J=J=Jets(P**m,m); self.m=m
        maps,self.dual=branches(m)
        # Restrict to the orbit of the source disk (at most 13^2 disks).
        self.source=((U-V)//P) % P,0
        disks=[self.source]; seen=set(disks); self.edges={}
        for c in disks:
            row=[]
            for f in maps:
                shift=J.compose(f,[c,ONE][:m]); const=shift[0] if shift else ZERO
                to=const[0]%P,const[1]%P
                if to not in seen:
                    seen.add(to); disks.append(to)
                row.append((to,J.add(shift,[J.neg(to)])))
            self.edges[c]=row
        self.disks=disks

    def value(self,k,Z):
        """All sums/products are also gates for formal Z (no division by Z)."""
        if k<0: raise ValueError('nonnegative length required')
        J=self.J
        if k==0: return (Z-(U-V)//P)%J.M
        layer={}
        for c in self.disks:
            base=[J.plus((Z,0),J.neg(c)),J.neg(ONE)][:self.m]
            layer[c]=[base]*4
        for depth in range(1,k+1):
            new={}
            for c in (self.disks if depth<k else [self.source]):
                terms=[J.compose(layer[to][self.dual[i]],z) for i,(to,z) in enumerate(self.edges[c])]
                h0=J.mul(terms[0],terms[1]); h1=J.mul(terms[2],terms[3])
                if depth==k:
                    poly=J.mul(h0,h1)
                    arg=J.plus(((U-V)//P,0),J.neg(c))
                    value=J.compose(poly,[arg]); w=value[0] if value else ZERO
                    assert not w[1]
                    return w[0]
                new[c]=[J.mul(terms[1],h1),J.mul(terms[0],h1),J.mul(h0,terms[3]),J.mul(h0,terms[2])]
            layer=new


class UnitJets:
    """Explicit abelian generators, with relations allowed in exponent vectors."""
    def __init__(self, J):
        self.J=J; m=J.d; self.E=168*P**m
        F=Jets(P,1)
        for w in product(range(P),repeat=2):
            a=ONE; logs={}
            for e in range(168):
                if a in logs: break
                logs[a]=e; a=F.times(a,w)
            if len(logs)==168 and a==ONE: break
        else: raise ArithmeticError('residue generator')
        self.logs=logs; self.gens=[self.power([w],169**m)]; self.idx=[]
        for e in range(1,m):
            for j in range(e+1):
                a=e-j
                for b in (ONE,(0,1)):
                    self.gens.append(J.add([ONE],[ZERO]*j+[J.times((P**a,0),b)]))
                    self.idx.append((j,a,b))
        self.invs=[self.power(g,self.E-1) for g in self.gens]

    def power(self,f,n):
        J=self.J; out=[ONE]
        while n:
            if n%2: out=J.mul(out,f)
            f=J.mul(f,f); n//=2
        return out

    def encode(self,f):
        J=self.J
        a=self.logs[tuple(x%P for x in f[0])]
        out=[a]; f=J.mul(f,self.power(self.invs[0],a))
        for i,(j,a,b) in enumerate(self.idx,1):
            w=f[j] if j<len(f) else ZERO
            digit=((w[0]-(j==0)) if b==ONE else w[1])//P**a%P
            out.append(digit)
            if digit: f=J.mul(f,self.power(self.invs[i],digit))
        return out

    def decode(self,exponents):
        out=[ONE]
        for g,e in zip(self.gens,exponents):
            out=self.J.mul(out,self.power(g,e%self.E))
        return out


def fast_shifted(k,m,N):
    """Binary k; compute the unit resultant via finite-jet unit groups and PARI."""
    from cypari2 import Pari
    if k<1 or N%P==0: raise ValueError('k>=1 and 13 prime to N required')
    pari=Pari(); pari.allocatemem(256_000_000,silent=True)
    L=Ladder(m); J=L.J; G=UnitJets(J); E=G.E; b=len(G.gens)
    S=b*len(L.disks); ids={c:i*b for i,c in enumerate(L.disks)}
    rows=[{} for _ in range(S)]; v=[]
    for c in L.disks:
        v+=G.encode(J.const(J.cube([c,ONE][:m]),-2*N**3))
        for to,shift in L.edges[c]:
            for j,g in enumerate(G.gens):
                for i,e in enumerate(G.encode(J.compose(g,shift))):
                    if e:
                        r=rows[ids[c]+i]; col=ids[to]+j; r[col]=r.get(col,0)+e
    def apply(v):
        return [sum(e*v[j] for j,e in r.items())%E for r in rows]
    if k<=min(S,32):
        # Do not construct a large characteristic polynomial for a short input.
        prev=v; out=apply(v)
        for i in range(2,k+1):
            nxt=apply(out); a=4 if i==2 else 3
            prev,out=out,[(x-a*y)%E for x,y in zip(nxt,prev)]
    else:
        T=pari.matrix(S,S,[r.get(j,0) for r in rows for j in range(S)])
        ch=pari.charpoly(T); one=pari.Mod(1,E); X=pari.Mod(pari('x')*one,one*ch)
        a=X**0; b0=0*a # pair (S_0,S_{-1}), S_n=x*S_{n-1}-3*S_{n-2}
        for bit in bin(k-1)[2:]:
            ev=a*a-3*b0*b0; odd=b0*(2*a-X*b0)
            a,b0=(X*ev-3*odd,ev) if bit=='1' else (ev,odd)
        pol=(X*a-4*b0).lift()
        out=[0]*S
        if pol:
            for i in range(int(pol.poldegree()),-1,-1):
                h=int(pol.polcoef(i).lift()); out=[(h*y+x)%E for y,x in zip(v,apply(out))]
    start=ids[L.source]; f=G.decode(out[start:start+b])
    arg=J.plus(((U-V)//P,0),J.neg(L.source))
    y=J.compose(f,[arg])[0]
    assert y[1]==0
    return y[0]


def controls():
    from cypari2 import Pari
    pari=Pari(); pari.allocatemem(64_000_000,silent=True)
    for m in (1,2,4):
        A=Ladder(m); modulus=P**m
        print(f'{m} digits: {len(A.disks)} normalized residue disks')
        for k in (1,2,3):
            H=pari.polclass(-7*9**k); D=4*3**(k-1)
            # Scale the *integer* polynomial independently, then check all coefficients
            # of integrality and numeric evaluations (including nonunit hits).
            Z=pari('x'); F=H(V+P*Z)/P**D
            assert F.denominator()==1
            for z in (0,1,2,-3,31):
                assert A.value(k,z)==int(F(z))%modulus
            if m==4:
                print(f'k={k}, D={D}, v13(C_k)={int(pari.valuation(H(V),P))}, P_k(2)={A.value(k,2)} mod {modulus}')
    # Check a whole high-degree normalized polynomial mod 13 as a product of
    # linears over F_169 from finite disk histograms, with a genuinely unit test:
    # product [(c)^3-2*N^3] over every endpoint, by count-matrix propagation.
    A=Ladder(1); F=A.J; N=187; k=8*N.bit_length(); D=4*3**(k-1)
    counts={(A.source,-1):1}
    for _ in range(k):
        out={}
        for (c,back),num in counts.items():
            for i,(to,_) in enumerate(A.edges[c]):
                if i!=back:
                    state=to,A.dual[i]; out[state]=out.get(state,0)+num
        counts=out
    assert sum(counts.values())==D
    unit=ONE; extra=0
    for (c,_),n in counts.items():
        b=F.plus(F.times(F.times(c,c),c),(-2*N**3,0)); assert b!=ZERO
        a=ONE; e=n%168
        while e:
            if e%2: a=F.times(a,b)
            b=F.times(b,b); e//=2
        unit=F.times(unit,a)
        if c==ZERO: extra+=n
    assert unit[1]==0 and unit[0]!=0
    assert fast_shifted(k,1,N)==unit[0]
    Z=pari('x'); H=pari.polclass(-7*9**2); F2=H(V+P*Z)/P**12
    assert fast_shifted(2,2,N)==int(pari.polresultant(F2,Z**3-2*N**3))%169
    # Check the non-Teichmuller coordinates without a dense characteristic
    # polynomial: reconstruct a local unit and compare at a 13-divisible input.
    J=Jets(13**4,4); G=UnitJets(J); f=J.const(J.cube([(4,1),ONE]),-2*N**3)
    assert J.compose(G.decode(G.encode(f)),[(13,26)])==J.compose(f,[(13,26)])
    print(f'k={k}, D={D}, hits mod 169={extra}; normalized shifted resultant unit={unit[0]} mod 13')
    # B: the scalar pivot alone splits by the first nonunit. Entire numerator
    # product cannot be divided by the denominator once both primes are covered.
    for N in (35,91,187):
        d=1
        for j in range(1,N):
            d=(2*j*d)%N; g=gcd(d,N)
            if g>1: break
        assert g==min(x for x in range(2,isqrt(N)+1) if N%x==0)
        assert (N-1)>=max(g,N//g)
    # Two semiprimes with identical residue mod 100 and different Witt data mod 25.
    def witt(p,q):
        N=p*q; g=lambda n:1+pow(2,n,25)-pow(3,n,25)
        return (g(N)-p*pow(g(p)*pow(p,-1,25),q,25)-q*pow(g(q)*pow(q,-1,25),p,25))*pow(N,-1,25)%25
    cases=[(p,q) for p in (13,17,29,37,41) for q in (7,11,19,23,31,43)]
    a,b=next((a,b) for a in cases for b in cases if (a[0]*a[1]-b[0]*b[1])%100==0 and witt(*a)!=witt(*b))
    print('Witt control:',a,witt(*a),b,witt(*b)); print('all controls passed')


if __name__=='__main__':
    if len(sys.argv)==1: controls()
    elif len(sys.argv)==5 and sys.argv[1]=='--unit':
        k,m,n=map(int,sys.argv[2:]); print(fast_shifted(k,m,n))
    elif len(sys.argv)==4:
        k,m,z=map(int,sys.argv[1:]); print(Ladder(m).value(k,z))
    else: raise SystemExit('usage: algorithmic_crack.py [K M Z | --unit K M N]')
