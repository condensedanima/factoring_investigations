"""CPython 3, standard library. Exact integer probability numerators at small primes.
Validates mixed X/Z, endpoint and infinity branches, projective fibers over 35,
the residue-valued correlation and the triangle failure of the gradient rule.
"""
from collections import Counter
from itertools import product
from math import gcd, prod
from sys import version


def chi(a,p):
    z=pow(a%p,(p-1)//2,p); return -1 if z==p-1 else z


def local(p,roots,readz):
    n=len(roots); masks=tuple(product((0,1),repeat=n)); infinity=p
    vals={m:tuple((a if b==0 else -a)%p for b,a in zip(m,roots)) for m in masks}
    # A bipartite star plus one unary phase, with signs specified on the root grid.
    phase={m:(-1)**(m[0]+sum(m[0]*b for b in m[1:])) for m in masks}
    opts=[(a%p,-a%p) if i in readz else range(p+1) for i,a in enumerate(roots)]
    total=0
    for out in product(*opts):
        quantum=klass=0
        for mask in masks:
            z=vals[mask]; a=b=1
            for i,k in enumerate(out):
                if i in readz: a*=int(k==z[i]); b*=int(k==z[i]); continue
                a*=1 if k==infinity else chi(z[i]-k,p)
                if k!=infinity and (k*k-roots[i]**2)%p==0: b*=int(k==(-z[i])%p); continue
                grad=phase[mask]*phase[mask[:i]+(1-mask[i],)+mask[i+1:]]
                sign=1 if k==infinity else chi(k*k-roots[i]**2,p)
                b*=2*int(sign==grad)
            quantum+=phase[mask]*a; klass+=b
        assert quantum*quantum==klass,(p,out,quantum,klass); total+=klass
    assert total==(2**n)*p**(n-len(readz))
    print(f'p={p}, roots={roots}, measured directly={sorted(readz)}: full table agrees')


def projective():
    p,q=5,7; N=p*q; y=4
    c,d=next((c,d) for c,d in product(range(N),repeat=2) if chi(c*c-y*d*d,p)*chi(c*c-y*d*d,q)==-1)
    seen=Counter()
    for x,z in product(range(N),repeat=2):
        norm=(x*x-y*z*z)%N
        if gcd(norm,N)!=1: continue
        inv=pow(norm,-1,N); h=(x*x+y*z*z)*inv; l=2*x*z*inv
        C,E=(c*h+y*d*l)%N,(d*h+c*l)%N
        pts=tuple(C*pow(E,-1,r)%r if E%r else r for r in (p,q)); seen[pts]+=1
    options=lambda r:[k for k in range(r+1) if (1 if k==r else chi(k*k-y,r))==chi(c*c-y*d*d,r)]
    assert set(seen)==set(product(options(p),options(q))) and len(set(seen.values()))==1
    # A publicly certified entangling two-variable sign table; compare the two possible roots z2.
    def norm1(c,z,r):
        a,b,d,e=c; return ((a+d*z)**2-(b+e*z)**2)%r
    J=lambda x:chi(x,p)*chi(x,q)
    for coeff in product(range(5),repeat=4):
        if J(norm1(coeff,1,N)*norm1(coeff,-1,N))==-1: break
    else: raise AssertionError('missing gate')
    assert J(norm1(coeff,1,N))==-J(norm1(coeff,-1,N))
    signs=[(-1)**(a*b+b*c+c*a) for a,b,c in product((0,1),repeat=3)]
    assert sum(signs)==0 and all((a+b+b+c+c+a)%2==0 for a,b,c in product((0,1),repeat=3))
    # On a triangle gradient always even; Walsh coefficient at odd label (1,0,0) is nonzero.
    assert sum(h*(-1)**m[0] for h,m in zip(signs,product((0,1),repeat=3)))!=0
    print('N=35: projective cell fibers, entangling norm parity, triangle exclusion pass')


if __name__=='__main__':
    print('CPython',version.split()[0]);
    for p,roots in ((3,(1,1)),(5,(1,2,1)),(7,(2,3,1))):
        for z in (set(),{1},set(range(len(roots)))): local(p,roots,z)
    projective()
