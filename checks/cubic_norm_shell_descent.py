#!/usr/bin/env python3
"""Exact cyclotomic shell counts. Run: python3 checks/cubic_norm_shell_descent.py.

Inputs and observed output are in ../log/2026-12-09-cubic-norm-shell-descent.md.
Uses cypari2/PARI for certified ideals/units, Sage MPFI for real enclosures,
and NumPy for integer comparisons. The known factorization is an input here.
"""
from functools import cache
from itertools import combinations, count, product
from math import gcd, lcm
import sys
from types import SimpleNamespace

import numpy as np
from cypari2 import Pari
from sage.all import AA, GF, QQ, ZZ, PolynomialRing, RealIntervalField, matrix
from sage.version import version as sage_version

P = Pari()
P.allocatemem(128_000_000, silent=True)
I = RealIntervalField(192)
SCALE = 2**45


def coeffs(f, d):
    f = f.lift()
    return [QQ(int(c.numerator())) / int(c.denominator())
            for c in (f.polcoef(i) for i in range(d))]


class Field:
    def __init__(self, ell, d):
        self.ell, self.d = ell, d
        self.f = P.polsubcyclo(ell, d)[0]
        self.b = P.bnfinit(self.f, 1)
        assert P.bnfcertify(self.b) == 1
        assert int(P.nfdisc(self.f)) == ell**(d-1)
        fq = PolynomialRing(QQ, 't')(coeffs(self.f, d+1))
        self.roots = [I(x) for x in fq.roots(AA, multiplicities=False)]
        assert len(self.roots) == d
        self.sigma = next(s for s in P.nfgaloisconj(self.b) if s != P('x'))
        self.units = [u * int(P.nfeltnorm(self.b, u)) for u in self.b.bnf_get_fu()]
        assert len(self.units) == d-1 and all(P.nfeltnorm(self.b,u)==1 for u in self.units)
        cols = [self.logs(u) for u in self.units]
        self.L = list(map(list,zip(*cols)))
        self.inv = matrix(I, self.L[:-1]).inverse()

    def embeddings(self, f):
        a = [I(c) for c in reversed(coeffs(f, self.d))]
        def horner(x):
            v = a[0]
            for c in a[1:]:
                v = v*x + c
            return v
        return [horner(x) for x in self.roots]

    def logs(self, f, scale=1):
        return [(abs(x)/scale).log() for x in self.embeddings(f)]

    def reps(self, p, m):
        """One generator per cyclic orbit of principal norm-p^(dm) ideals."""
        b,d = self.b,self.d
        dec = P.idealprimedec(b,p)
        assert len(dec)==d
        J = P.idealhnf(b,dec[0]); primes = []
        for _ in range(d):
            primes.append(J); J = P.nfgaloisapply(b,self.sigma,J)
        assert J==primes[0] and len({str(x) for x in primes})==d
        powers = [[P.idealpow(b,j,k) for k in range(d*m+1)] for j in primes]
        # Stars and bars; rotations have size d except the central allocation.
        for breaks in combinations(range(d*m+d-1),d-1):
            cuts = (-1,)+breaks+(d*m+d-1,)
            e = tuple(y-x-1 for x,y in zip(cuts,cuts[1:]))
            if any(e[i:]+e[:i]<e for i in range(1,d)):
                continue
            if min(e)==m:
                yield (1,P(p**m)); continue
            J=P.idealhnf(b,1)
            for k,pw in zip(e,powers):
                if k: J=P.idealmul(b,J,pw[k])
            cl,t=P.bnfisprincipal(b,J,3)
            if any(cl): continue
            g=P.nfbasistoalg(b,t); n=int(P.nfeltnorm(b,g))
            assert abs(n)==p**(d*m)
            yield (d,g if n>0 else -g)


@cache
def field(ell,d):
    return Field(ell,d)


def rounded(x):
    y=x*SCALE+I(1)/2
    a,b=int(y.lower().floor()),int(y.upper().floor())
    assert a==b
    return a


def sum_zero_round(v):
    w=[rounded(x) for x in v[:-1]]
    return w+[-sum(w)]


def projected_rows(C, bounds):
    """Exact half-spaces of each prefix projection, by positive elimination."""
    d,r=len(C),len(C[0]); rows=[(v,b,1<<i) for i,(v,b) in enumerate(zip(C,bounds))]
    stages={r:rows}
    for k in range(r,1,-1):
        pos=[x for x in rows if x[0][-1]>0]; neg=[x for x in rows if x[0][-1]<0]
        new=[(a[:-1],b,s) for a,b,s in rows if not a[-1]]
        seen=set()
        for a,b,s in pos:
            for c,h,t in neg:
                mask=s|t
                # An extreme nonnegative dependence on r-k+1 eliminated
                # columns has support at most r-k+2; the rest are redundant.
                if mask.bit_count()>r-k+2: continue
                v=tuple(a[-1]*y-c[-1]*x for x,y in zip(a[:-1],c[:-1])); z=a[-1]*h-c[-1]*b
                g=gcd(*v,z) or 1; key=(tuple(x//g for x in v),z//g,mask)
                if key not in seen:
                    seen.add(key); new.append(key)
        rows=new; stages[k-1]=rows
    return stages


def master_vectors(C,bounds,cap):
    """Integer points in C z <= bounds and |z|_inf <= cap (short last strips)."""
    r=len(C[0]); stages=projected_rows(C,bounds); slabs=[]
    def visit(prefix):
        lo,hi=-cap,cap; k=len(prefix)+1
        for a,b,_ in stages[k]:
            rem=b-sum(x*y for x,y in zip(a,prefix)); c=a[-1]
            if c>0: hi=min(hi,rem//c)
            elif c<0: lo=max(lo,-((-rem)//c))
            elif rem<0: return
            if lo>hi: return
        if k==r:
            slabs.append((prefix,lo,hi)); return
        for z in range(lo,hi+1): visit(prefix+(z,))
    visit(())
    result=np.empty((sum(hi-lo+1 for _,lo,hi in slabs),r),dtype=np.int64); start=0
    for row,lo,hi in slabs:
        stop=start+hi-lo+1; result[start:stop,:-1]=row
        result[start:stop,-1]=np.arange(lo,hi+1); start=stop
    return result


def count_shell(K,p,m,B):
    d=K.d; r=d-1; L=K.L; inv=K.inv; h=I(B).log()
    hq=rounded(h); C=list(map(list,zip(*(sum_zero_round(col) for col in zip(*L)))))
    cosets=[]; max_a=0
    for weight,g in K.reps(p,m):
        a=K.logs(g,p**m)
        shift=[-int(sum(inv[i,j]*a[j] for j in range(r)).center().round()) for i in range(r)]
        a=[v+sum(x[j]*shift[j] for j in range(r)) for x,v in zip(L,a)]
        for x in a: max_a=max(max_a,int(abs(x).upper().ceil()))
        cosets.append((weight,sum_zero_round(a),g,shift))
    # sum(log |embedding|)=0, so coordinates <= h are also >= -(d-1)h.
    cap=1+max(sum(int(abs(inv[i,j]).upper().ceil()) for j in range(r)) for i in range(r)) * (r*int(h.upper().ceil())+max_a)
    eps=1+r+r*r*cap  # last rounded coordinate has error at most r, in scaled units
    assert max(sum(abs(x)*cap for x in row) for row in C) < 2**62
    bounds=[hq+eps-min(a[i] for _,a,_,_ in cosets) for i in range(d)]
    Z=master_vectors(C,bounds,cap); W=np.ascontiguousarray(np.array(C,dtype=np.int64) @ Z.T)
    on=off=off_ideals=0; checked=False
    for weight,a,g,shift in cosets:
        upper=np.ones(len(Z),dtype=bool); lower=upper.copy()
        for i in range(d):
            lower &= W[i]<=hq-a[i]-eps; upper &= W[i]<=hq-a[i]+eps
        assert np.array_equal(lower,upper), 'increase SCALE/precision to resolve a near-boundary point'
        n=int(np.count_nonzero(lower))
        if weight==1: on=n
        else:
            off+=weight*n; off_ideals+=weight
            if n and not checked:
                z=Z[np.flatnonzero(lower)[0]]; beta=P.nfalgtobasis(K.b,g)
                for u,v,s in zip(K.units,z,shift):
                    beta=P.nfeltmul(K.b,beta,P.nfeltpow(K.b,u,int(v)+s))
                assert P.nfeltnorm(K.b,beta)==p**(d*m)
                assert gcd(p**m,*map(int,beta))<p**m
                assert all(abs(x).upper()<B*p**m for x in K.embeddings(P.nfbasistoalg(K.b,beta)))
                checked=True
    return off_ideals,off,on


def tangent_count(K,p,m,B):
    b=K.b; basis=b.nf_get_zk(); trace=lambda x:P.nfelttrace(b,x)
    T=P.matrix(1,3,[trace(x) for x in basis])
    G=P.matrix(3,3,[trace(x*y) for x in basis for y in basis])
    split=P.idealprimedec(b,p)[0]; ram=P.idealprimedec(b,K.ell)[0]; hits=0
    # A primitive trace-zero h can meet just one of the three primes over p.
    # Enumerate one of its three translates and use the exact ideal norm.
    for e in range(3):
        for t in range(1,m+1):
            J=P.idealmul(b,P.idealpow(b,split,t),P.idealpow(b,ram,e))
            norm=K.ell**e*p**t; ker=J*P.matkerint(T*J); Q=ker.mattranspose()*G*ker
            bound=3*(1+int(P.sqrtnint((B*norm)**2,3)))
            n,_,reps=P.qfminim(Q,bound,None,2); assert int(n)==2*reps.ncols()
            for z in reps:
                v=ker*z; n=int(P.nfeltnorm(b,v))
                if abs(n)!=norm or gcd(*map(int,v))!=1: continue
                u=P.nfeltpow(b,v,3)/n
                assert P.nfelttrace(b,u)==3 and P.nfeltnorm(b,u)==1
                assert int(P.denominator(u))==p**t
                en=K.embeddings(P.nfbasistoalg(b,u))
                if all(abs(x).upper()<B for x in en): hits+=3
                else: assert any(abs(x).lower()>B for x in en)
    return hits


def pipeline(N,ell,d,m=1):
    factors=list(map(int,P.factor(N)[0])); assert len(factors)==2
    s,q=sorted(factors,key=lambda z: pow(z,(ell-1)//d,ell)!=1)
    assert ell not in factors and pow(s,(ell-1)//d,ell)==1!=pow(q,(ell-1)//d,ell)
    K=field(ell,d); B=8*ell
    orbits,off,on=count_shell(K,s,m,B)
    tan=tangent_count(K,s,m,B) if d==3 else '-'
    print(N,d,ell,s,int(K.b.bnf_get_no()),m,orbits,off,on,tan,flush=True)


def grid_control(N,ell,s):
    # Only the known split prime, maximal order and shortest vectors, no bnf.
    f=P.polsubcyclo(ell,3)[0]; nf=P.nfinit(f); basis=nf.nf_get_zk()
    G=P.matrix(3,3,[P.nfelttrace(nf,x*y) for x in basis for y in basis])
    p0,p1,p2=P.idealprimedec(nf,s); A=[P.idealdiv(nf,j,p2) for j in (p0,p1)]
    seen={}
    for L in count():
        for e in product(range(L+1), repeat=2):
            if max(e)!=L: continue
            J=P.idealmul(nf,P.idealpow(nf,A[0],e[0]),P.idealpow(nf,A[1],e[1]))
            Q=J.mattranspose()*G*J; Q=Q*P.denominator(Q)
            a=J*P.qfminim(Q,None,1,2)[2][0]
            small=P.idealdiv(nf,P.idealhnf(nf,a),J); key=str(small)
            if key not in seen:
                seen[key]=(e,a); continue
            prev,b=seen[key]; u=P.nfeltdiv(nf,a,b)
            if sum(e)>sum(prev): u=P.nfeltpow(nf,u,-1)
            u=u*int(P.nfeltnorm(nf,u)); den=int(P.denominator(u)); m=0
            while den%s==0: den//=s; m+=1
            assert den==1 and 1<=m<=L and P.nfeltnorm(nf,u)==1
            alpha=u*N**m
            assert P.denominator(alpha)==1 and gcd(N**m,*map(int,alpha))<N**m
            assert all(abs(z).upper()<8*ell for z in field(ell,3).embeddings(P.nfbasistoalg(nf,u)))
            print('grid: N ell L m norm-of-colliding-ideal=',N,ell,L,m,int(P.idealnorm(nf,small)))
            return


def controls():
    K=field(7,3); b=K.b; x=P('x'); basis=b.nf_get_zk(); alpha=88*x*x+319*x+308; u=alpha/143
    assert P.nfeltnorm(b,alpha)==143**3
    # Invert Hilbert 90 by linear algebra, then normalize its unique rational line.
    A=P.matconcat([P.nfalgtobasis(b,P.nfgaloisapply(b,K.sigma,t))-P.nfalgtobasis(b,P.nfeltmul(b,u,t)) for t in basis]); V=P.matkerint(A)
    v=V[0]; assert gcd(*map(int,v))==1 and V.ncols()==1
    nv=abs(int(P.nfeltnorm(b,v))); den=int(P.denominator(P.nfalgtobasis(b,u)))
    print('143 control: numerator gcd, reduced denominator, primitive |Nm(v)|, norm gcd:',gcd(143,*map(int,P.nfalgtobasis(b,alpha))),den,nv,gcd(143,nv))
    assert (den,gcd(143,nv))==(13,13)
    assert len(P.idealprimedec(b,1013))==1 and len(P.bnfisintnorm(b,1013**3))==1
    assert len(P.idealprimedec(b,13))==3 and len(P.bnfisintnorm(b,13**3))==10
    print('prime controls: N=1013 inert, N=13 split; norm-p^3 ideal orbits:',1,10)
    # Trace-zero directions in the integral maximal-order lattice, mod each prime.
    H=P.matkerint(P.matrix(1,3,[P.nfelttrace(b,t) for t in basis])); counts=[]
    for s in (11,13):
        roots=sum(int(P.nfeltnorm(b,H*P.Col([a,c])))%s==0 for a,c in [(j,1) for j in range(s)]+[(1,0)])
        counts.append(roots); assert roots==(0 if s==11 else 3)
    print('trace-zero norm roots on P^1(F_11), P^1(F_13):',*counts)
    for s in (11,13):
        hist=[0]*s
        for a in product(range(s),repeat=3):
            hist[int(P.nfeltnorm(b,P.Col(a)))%s]+=1
        assert hist[0]==(1 if s==11 else s**3-(s-1)**3)
        assert len(set(hist[1:]))==1
        print('residue norms: prime, zero fiber, each nonzero fiber:',s,hist[0],hist[1])
    # F: Nm(X)=N*Y*W^2, on the affine chart W=1. Both are primitive points.
    for test in (x+3,P(143)):
        # x+3 has norm 13, so use X=11*(x+3) on the exposing branch.
        X=11*test if test==x+3 else test; Y=P.nfeltnorm(b,X)/143
        assert Y.denominator()==1
        g=gcd(143,*map(int,P.nfalgtobasis(b,X)))
        print('padded chart: X, Y, gcd=',str(X),int(Y),g)
    # A rational section for the less trivial F=Nm(X)+N*(Nm(Y)+Nm(Z)).
    h=x-P.nfgaloisapply(b,K.sigma,x); s2=-P.nfelttrace(b,h*h)/2; nh=P.nfeltnorm(b,h)
    assert P.nfelttrace(b,h)==0 and s2==-7
    for X in (P(1),x+3):
        t=(-P.nfeltnorm(b,X)/143-nh)/s2
        assert P.nfeltnorm(b,X)+143*(P.nfeltnorm(b,t+h)+P.nfeltnorm(b,-t))==0
        D=int(t.denominator()); g=gcd(143,*map(int,P.nfalgtobasis(b,D*X)))
        assert g==(143 if X==1 else 11)
        print('two-norm section: X, t, primitive X-block gcd=',str(X),str(t),g)


def prime_norm(K,s):
    pri=P.idealprimedec(K.b,s); assert len(pri)==3
    for e in range(1,int(K.b.bnf_get_no())+1):
        cl,g=P.bnfisprincipal(K.b,P.idealpow(K.b,pri[0],e),3)
        if any(cl): continue
        assert e%3 and abs(P.nfeltnorm(K.b,g))==s**e
        if P.nfeltnorm(K.b,g)<0: g=-g
        u=pow(e,-1,3); a=P.nfeltpow(K.b,g,u)*P(s)**((1-e*u)//3)
        assert P.nfeltnorm(K.b,a)==s
        return e,P.nfalgtobasis(K.b,a)
    raise AssertionError('no principal power')


def norm_and_trace2(K,V,S):
    if getattr(K,'power_basis',False):
        x=P('x'); basis=[1,x,x*x]
        mult=[[coeffs(P.Mod(a*b,K.f),3) for b in basis] for a in basis]
    else:
        basis=K.b.nf_get_zk()
        mult=[[P.nfalgtobasis(K.b,P.nfeltmul(K.b,a,b)) for b in basis] for a in basis]
    M=matrix(S,3,3,lambda i,j:sum(int(mult[h][j][i])*V[h] for h in range(3)))
    return M.det(),(M*M).trace()


def split_matrix(K,t):
    k=GF(t); A=PolynomialRing(k,'w')
    vs=A(coeffs(K.f,4)).roots(multiplicities=False); assert len(vs)==3
    bs=[A.one(),A.gen(),A.gen()**2] if getattr(K,'power_basis',False) else [A(coeffs(w,3)) for w in K.b.nf_get_zk()]
    E=matrix(k,[[b(v) for b in bs] for v in vs])
    assert E.det()
    return E


def smooth_control(N,ell,ell2,s):
    K,L=field(ell,3),field(ell2,3); r=N//s
    assert len(P.idealprimedec(K.b,r))==1 and len(P.idealprimedec(L.b,s))==1
    e,X=prime_norm(K,s); e2,b=prime_norm(L,r); Y=P.nfalgtobasis(L.b,P.nfeltpow(L.b,b,-1))
    smooth_pair(N,K,L,X,Y,r,f'complementary: N K L prime-ideal-orders primitive (X,Y)= {N} {ell} {ell2} {e} {e2}')


def smooth_pair(N,K,L,X,Y,r,label):
    D=lcm(*(int(c.denominator()) for c in list(X)+list(Y)))
    raw=[int(D*c) for c in list(X)+list(Y)]; g=gcd(*raw); point=[v//g for v in raw]
    assert gcd(*point)==1 and gcd(N,*point[:3])==r
    # Splitting t is unnecessary for construction; use it for a literal
    # finite-field Jacobian diagonalization in the printed examples.
    t=5
    while (gcd(t,6*N*int(P.poldisc(K.f))*int(P.poldisc(L.f)))!=1
           or any(len(P.factormod(v.f,t)[0])!=3 for v in (K,L))):
        t=int(P.nextprime(t+1))
    k=GF(t); EK,EL=split_matrix(K,t),split_matrix(L,t)
    print(label,tuple(point))
    for n in (8,9):
        S=PolynomialRing(ZZ,n,'v'); X,Y,Z=S.gens()[:3],S.gens()[3:6],S.gens()[6:]
        nx,tx=norm_and_trace2(K,X,S); ny,ty=norm_and_trace2(L,Y,S)
        nz,_=norm_and_trace2(L,Z+(S.zero(),)*(3-len(Z)),S)
        f0=nx-N*ny-N*N*nz
        target6=6*(nx-N*ny)+3*Z[0]*tx+Z[0]**3-N*(3*Z[1]*ty+Z[1]**3)
        if n==9: target6+=6*Z[2]**3
        inv=pow(6*N**3,-1,t); diff=(target6-6*f0).dict()
        H=S({v:(int(c)*inv)%t for v,c in diff.items()})
        assert all(any(v[6:]) for v in H.dict())
        F=f0+N**3*H
        assert F(*(point+[0]*(n-6)))==0 and all(int(c)%t==0 for c in (6*F-target6).coefficients())
        R=PolynomialRing(k,n,'v'); U=R.gens(); Fbar=R(F); M=matrix(k,n,n)
        for shift,E,j in ((0,EK,6),(4,EL,7)):
            q=0 if not shift else 3
            for i in range(4):
                M[shift+i,j]=1
                for h in range(3):
                    tr=sum(E[a,h] for a in range(3))
                    M[shift+i,q+h]=tr if i==0 else 2*E[i-1,h]-tr
        if n==9: M[8,8]=1
        assert M.det(); T=M.transpose().inverse(); grad=[Fbar.derivative(z) for z in U]
        diagonal=[k(1)/24]*4+[-k(N)/24]*4+([k(1)] if n==9 else [])
        for i,c in enumerate(diagonal):
            linear=sum(M[i,j]*U[j] for j in range(n))
            assert c and sum(T[i,j]*grad[j] for j in range(n))==3*c*linear**2
        print('smooth Jacobian: variables, t, det(change) mod t, X-block gcd=',n,t,int(M.det()),gcd(N,*point[:3]))


def shanks_control():
    for v in (5,7,11,13,1009,1013):
        fibers=[0]*v
        for x in range(1,v-1):
            a=(x**3-3*x-1)*pow(x*x+x,-1,v)%v; fibers[a]+=1
        h=2 if v%3==1 else 0
        out=(fibers.count(3),fibers.count(0),fibers.count(1))
        assert out==((v-2-h)//3,v-h-(v-2-h)//3,h)
        assert all((c==1)==((a*a+3*a+9)%v==0) for a,c in enumerate(fibers))
        print('Shanks parameters: prime split inert ramified=',v,*out)
    x=P('x'); f=x**3-13*x*x-16*x-1; g=x**3-3*x-1; s,r,u=11,17,19
    K=SimpleNamespace(f=f,power_basis=True); L=SimpleNamespace(f=g,power_basis=True)
    assert gcd(217,9)==1 and P.nfdisc(f)==217**2 and P.nfdisc(g)==9**2
    assert [len(P.factormod(v,t)[0]) for v in (f,g) for t in (s,r)]==[3,1,1,3]
    assert pow(s,2,7)!=1   # s itself is not a norm at the ramified prime 7.
    a=P.Mod(-x*x+13*x+11,f); v=P.Mod(3*x*x+x+13,g)
    assert a.norm()==s*u and v.norm()==r*u*u
    smooth_pair(s*r,K,L,coeffs(a,3),coeffs(u/v,3),r,'Shanks 187: a=13 b=0 repair-prime=19 primitive (X,Y)=')


if __name__=='__main__':
    print('Python',sys.version.split()[0],'PARI','.'.join(str(x) for x in P('version()')[:3]),'Sage',sage_version,'NumPy',np.__version__)
    print('N d ell split h m off-principal-ideals off-points on-points tangent-off')
    for N,ell in [(1009*1013,7),(667,61),(323,73),(221,7),(143,19),(143,7),(667,7)]:
        pipeline(N,ell,3)
    for m in (1,2): pipeline(1009*1013,163,3,m)
    for N,ell in [(1009*1013,101),(667,11),(323,101),(221,61),(143,191)]: pipeline(N,ell,5)
    for N,ell in [(1009*1013,379),(667,211),(323,29),(221,421),(143,379)]: pipeline(N,ell,7)
    controls()
    for ell in (7,163): grid_control(1009*1013,ell,1009)
    for s,r,ell,ell2 in [(1009,1013,163,67),(23,29,61,7),(17,19,73,97),(13,17,7,73),(11,13,19,7)]:
        smooth_control(s*r,ell,ell2,s)
    shanks_control()
