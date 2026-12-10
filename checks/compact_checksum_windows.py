"""CPython 3 stdlib. Check the nuisance-energy inequality by exact integer
averaging, true support leakage, signed polynomial elimination and RMS control.
The inactive sign experiment grants the selected orientation to the score.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, cos, pi, sqrt
from platform import python_version


def crt(a,b,r,s): return a+r*((b-a)*pow(r,-1,s)%s)


def energies(r=5,s=7):
    n=r*s; reps=range(1,(s+1)//2)
    for t in (1,2,3,4):
        fs=[0]*n; energy=0; sides=0
        for roots in product(reps,repeat=t):
            sides+=1
            # The chosen-prime pad projection is fixed. This conditions on information
            # which the factor-free score is not even entitled to know.
            salt=sum((i+1)*z*z for i,z in enumerate(roots))
            test=[int((v*v+salt*v+salt)%n<n//2) for v in range(n)]
            energy+=sum(test)
            shifts=[crt(t,sum(sgn*z for sgn,z in zip(sign,roots))%s,r,s) for sign in product((1,-1),repeat=t)]
            for x in range(n): fs[x]+=sum(test[(x+a)%n] for a in shifts)
        fc=[Q(x,sides*2**t) for x in fs]
        projection=[sum(fc[a::r])/s for a in range(r)]
        off=sum((v-projection[i%r])**2 for i,v in enumerate(fc))/n
        rho=Q(s-2,2*(s-1))
        assert 0<off<=rho**t*Q(energy,n*sides)
        for H in (1,2):
            def window(v,b): return sum(v[(b+i)%n]-v[(b+H+i)%n] for i in range(H))/H
            bad=[v-projection[i%r] for i,v in enumerate(fc)]
            assert sum(window(bad,b)**2 for b in range(n))/n<=4*off
        print('pads',t,'off-axis energy',float(off),'upper',float(rho**t*Q(energy,n*sides)))


def multiply(a,b,n):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): out[i+j]=(out[i+j]+x*y)%n
    return out


def signpoly(keys,n):
    p=[0,1]
    for key in keys:
        a=[0]*len(p); b=[0]*len(p)
        for j,coef in enumerate(p):
            for z in range(j+1):
                dst=b if z%2 else a
                dst[j-z]=(dst[j-z]+coef*comb(j,z)*pow(key,z//2,n))%n
        p=[(x-key*y)%n for x,y in zip(multiply(a,a,n),multiply(b,b,n))]
    return p


def value(p,x,n):
    w=0
    for a in reversed(p): w=(w*x+a)%n
    return w


def roots_and_leakage():
    r,s=31,43; n=r*s; scalars=(17,3,21,7,29); x=319
    for t in (1,3,5):
        ks=scalars[:t]; out=signpoly([k*k%n for k in ks],n); c=(x+sum(ks))%n
        assert len(out)==2**t+1 and out[-1]==1 and value(out,c-x,n)==0
        signs=list(product((1,-1),repeat=t))
        possible=lambda m:{sum(a*k for a,k in zip(u,ks))%m for u in signs}
        local1,local2=possible(r),possible(s)
        assert all(value(out,crt(a,b,r,s),n)==0 for a,b in product(local1,local2))
        assert {v for v in range(n) if value(out,v,n)==0}=={crt(a,b,r,s) for a,b in product(local1,local2)}
        count=Counter(sum(a*k for a,k in zip(u,ks))%s for u in signs)
        mean=sum(abs(count[v]-count[(v-d)%s]) for d in range(s) for v in range(s))*Q(1,2*s*len(signs))
        assert mean>=1-Q(2**t,s)
        print('root degree',2**t,'CRT roots',len(local1)*len(local2),'average inactive TV',float(mean))


def positive():
    for n,r in ((31*43,31),(31*43,43),(43*59,43),(43*59,59)):
        H=int(sqrt(n))//4; assert r/8<=H<=r/2
        f=[.5+3/8*cos(2*pi*x/r) for x in range(r)]
        rms=sqrt(sum((sum(f[(a+i)%r]-f[(a+H+i)%r] for i in range(H))/H)**2 for a in range(r))/r)
        assert rms>3/(8*sqrt(2)*pi)
    print('four balanced choices, including selection of the larger prime: RMS calibration passed')


def maskless_and_jacobi():
    from cmath import exp
    r,s=5,7; n=r*s; fs=[0]*n
    units=[k for k in range(n) if k%r and k%s]
    for k in units:
        for l in units:
            for x in range(n):
                c=(x+k+l)%n
                # Identical side data for all four CRT orientations of each pad.
                fs[x]+=((k*k+2*l*l)*c+c*c+3*l*l)%n<n//2
    mean=Q(sum(fs),n)
    var=sum((v-mean)**2 for v in fs)/(n*len(units)**4)
    assert 0<var<Q(1,4)
    def chi(x,p):
        v=pow(x%p,(p-1)//2,p)
        return -1 if v==p-1 else v
    r,s=31,43; n=r*s
    for a in (0,3,17):
        def poly(x): return (x-a)**2*(x+1)
        word=[chi(poly(c),r)*chi(poly(c),s) for c in range(n)]
        for j in (1,r//2,r-1):
            amp=abs(sum(v*exp(-2j*pi*j*i/r) for i,v in enumerate(word)))/n
            other=abs(sum(chi(poly(c),s) for c in range(s)))/s
            assert amp<=other*(sqrt(r)+1)/r+1e-11
    print('two hidden sign coordinates and packet-dependent polynomial Jacobi controls passed')


if __name__=='__main__':
    print('CPython',python_version()); energies(); roots_and_leakage(); positive(); maskless_and_jacobi()
