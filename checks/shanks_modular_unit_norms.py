"""Run python3 checks/shanks_modular_unit_norms.py (SymPy, fpylll, mpmath).
Exercises the known-prime norm move and semilocal pole repair. The imported
maximal-order check uses short IRS candidates only on these fixtures. Expected:
a prescribed noncube scalar represented as a norm modulo composite m, a
forced pole removed, exact fiber counts, and exact M² valuations.
"""
from collections import Counter
from itertools import product
from math import gcd, lcm
import platform
from random import Random

import sympy as S
from sympy.matrices.normalforms import hermite_normal_form
from shanks_local_patch_points import CrossedProduct, polynomial


def sample_unit(m, rng):
    while True:
        x = rng.randrange(m)
        if gcd(x, m)==1:
            return x


def move(t, m, u, rng):
    d = (t*t+3*t+9)**6
    md = m*d
    bound = 64*md  # Fixture window; the proof uses the larger uniform bound.
    while True:
        s, c = sample_unit(m, rng), sample_unit(d, rng)
        r = u*pow(s, 3, m)%m
        r += m*((pow(c, 3, d)-r)*pow(m, -1, d)%d)
        ell = r+md*rng.randrange((bound-r)//md+1)
        if S.isprime(ell):
            return ell, s, c


def mult(K, b):
    return b[0]*S.eye(3)+b[1]*K.T+b[2]*(K.T**2)


def denom(v):
    return lcm(*(int(S.denom(x)) for x in v))


def remove_poles(K, h, m, rng):
    T = mult(K,h)*K.sig
    assert T**3 == K.a*S.eye(3)
    cols = S.eye(3).row_join(mult(K,h)).row_join(mult(K,T*h))
    d = denom(cols)
    J = hermite_normal_form((d*cols).applyfunc(int))/d
    Ji = J.inv()
    while True:
        b = J*S.Matrix([rng.randrange(m) for _ in range(3)])
        idx = (Ji*mult(K,b)).det()
        assert idx.is_Integer
        if gcd(int(idx),m)==1:
            break
    h0 = mult(K,b).inv()*T*b
    assert K.norm(h0)==K.a and gcd(denom(h0),m)==1
    return h0


def residue(z,m):
    return S.Matrix([int(x.p)*pow(int(x.q),-1,m)%m for x in z])


def uniform_check(m):
    K = CrossedProduct(0,1)
    pts, ratios = set(), Counter()
    for w in product(range(m), repeat=3):
        v = S.Matrix(w)
        if int(K.norm(v))%m==1:
            pts.add(w)
        if gcd(int(K.norm(v)),m)==1:
            ratios[tuple(residue(mult(K,K.sig*v).inv()*v,m))] += 1
    assert set(ratios)==pts and set(ratios.values())=={S.totient(m)}
    print(f'm={m}: {len(pts)} norm-one values, every ratio fiber size {S.totient(m)}')


def coupled_count(p, q):
    def local(r):
        counts=Counter()
        for x,y in product(range(1,r),repeat=2):
            first=(1+x+y)%r==0
            second=(x+y+x*y)%r==0
            counts[first,second]+=1
        common=sum((x*x+x+1)%r==0 for x in range(r))
        assert counts[True,True]==common
        assert counts[True,False]==counts[False,True]==r-2-common
        return counts
    a,b=local(p),local(q)
    accepted=(sum(a.values())-a[False,False])*(sum(b.values())-b[False,False])
    mixed=a[True,False]*b[False,True]+a[False,True]*b[True,False]
    print(f'M={p*q}: {accepted} of {((p-1)*(q-1))**2} meet both norms; {mixed} strictly mixed')


def main():
    print(f'Python {platform.python_version()}, SymPy {S.__version__}')
    t,m,u=0,25*17*19,2
    rng=Random(23019)
    # t=0 is split at 17 and 19; 5 is inert. The scalar 2 is not a
    # cube modulo 19, so taking a scalar cube root cannot solve this test.
    assert pow(u,6,19)!=1
    ell,s,c=move(t,m,u,rng)
    X=S.symbols('X')
    roots=S.Poly(polynomial(t,X),X,modulus=ell).ground_roots()
    root=int(next(iter(roots)))%ell
    K=CrossedProduct(t,ell)
    h=K.norm_witness(K.order(c,root))
    # Force a bad denominator if the returned witness does not already have
    # one. Norm(theta-3)=-17, concentrated at just one of the split sheets.
    if gcd(denom(h),m)==1:
        w=S.Matrix([-3,1,0]); h=mult(K,w).inv()*mult(K,K.sig*w)*h
    assert K.norm(h)==ell and gcd(denom(h),m)>1
    h0=remove_poles(K,h,m,rng)
    x=residue(h0/s,m)
    assert int(K.norm(x))%m==u
    print(f'm={m}, unit target {u}, prime bits {ell.bit_length()}, pole gcd {gcd(denom(h),m)}: norm check passed')
    # Inert prime power, split prime, and characteristic 3 unramified
    # (use K of t=-1 for char 3 separately).
    uniform_check(4)
    uniform_check(5)
    K3=CrossedProduct(-1,1); m3=9; cnt=Counter()
    for w in product(range(m3),repeat=3):
        cnt[int(K3.norm(S.Matrix(w)))%m3]+=1
    assert len({cnt[u] for u in range(m3) if gcd(u,m3)==1})==1
    print(f'm=9: each unit norm has {cnt[1]} preimages')
    coupled_count(17,19)
    # A layer that unit lifting does not produce. Build a control answer from
    # known roots, then decode using only its power-basis coefficients.
    for M in (115,575):
        t=6; m2=M*M; roots=[]; vals=[]
        for r in (5,23):
            roots.append([a for a in range(r) if polynomial(t,a)%r==0])
        for r5,r23 in zip(*roots):
            k=next(y for y in range(M) if polynomial(t,y)%M==0 and y%5==r5 and y%23==r23)
            derivative=3*k*k-2*t*k-t-3
            vals.append((k-polynomial(t,k)*pow(derivative,-1,m2))%m2)
        V=S.Matrix([[1,r,r*r] for r in vals]); det=int(V.det())
        b=(V.adjugate()*S.Matrix([M,1,1])*pow(det,-1,m2)).applyfunc(lambda x:x%m2)
        K2=CrossedProduct(t,1)
        assert int(K2.norm(b))%m2==M
        # The three private roots aligned only globally give no split;
        # a mixed one matched against the returned sheet gives a proper gcd.
        recovered=next(r for r in vals if (b[0]+r*b[1]+r*r*b[2])%M==0)
        y=next(y for y in range(M) if polynomial(t,y)%M==0 and y%5==recovered%5 and y%23!=recovered%23)
        assert 1<gcd(y-recovered,M)<M
        print(f'M={M}: nonunit control gave gcd {gcd(y-recovered,M)}')


if __name__=='__main__':
    main()
