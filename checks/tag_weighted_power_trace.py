"""CPython 3 stdlib. Factor-free candidate and independent split-algebra checks.
Run python3 checks/tag_weighted_power_trace.py. Deterministic seed 917221. Keys
and the primes are used ONLY to make synthetic samples and measure exact Fourier
coefficients, never by score(). No empirical success assertion is made.
"""
from cmath import exp, pi
from itertools import product
from math import gcd
from platform import python_version
from random import Random


def score(n,ksquares,pack,c):
    # Tensor product of R[Z_i]/(Z_i^2-K_i), with square-free monomial basis.
    m=1<<len(ksquares); one=[1]+[0]*(m-1)
    repeats=[1]*m
    for i,k in enumerate(ksquares):
        for j in range(1<<i): repeats[j+(1<<i)]=repeats[j]*k%n
    def mul(a,b):
        out=[0]*m
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b): out[i^j]+=x*y*repeats[i&j]
        return [x%n for x in out]
    def power(a,e):
        out=one
        while e:
            if e&1: out=mul(out,a)
            e//=2
            if e: a=mul(a,a)
        return out
    E=(n-1)//2; shift=[0]*m; shift[0]=c; weight=one
    for i,row in enumerate(pack):
        shift[1<<i]=-1
        for a,w in row:
            z=[0]*m; z[0]=a*w%n; z[1<<i]=w
            z=power(z,E); z[0]+=1; weight=mul(weight,z)
    # Multiplication by a nonconstant square-free monomial has zero diagonal.
    trace=m*mul(weight,power(shift,E))[0]%n
    return int(2*trace<n)


def chi(x,r): return (lambda z:-1 if z==r-1 else z)(pow(x%r,(r-1)//2,r))


def make(n,r,s,t,rng):
    def unit():
        while True:
            w=rng.randrange(1,n)
            if gcd(w,n)==1:return w
    D=next(v for v in range(2,n) if chi(v,r)==1 and chi(v,s)==-1)
    ks=[unit() for _ in range(t)]; gam=[unit(),unit()]; pack=[]
    for k in ks:
        row=[]
        for ga in gam:
            while True:
                u=unit()
                if gcd(u*u-ga,n)==1:break
            a=k*(u*u+ga)*pow(u*u-ga,-1,n)%n
            w=(a+k)*pow(D,rng.randrange(2),n)*unit()**2%n
            row.append((a,w))
        pack.append(row)
    return ks,pack,any(chi(g,r)==-1 for g in gam)


def run(r,s,t=3,draws=120):
    rng=Random(917221+1000*r+s); n=r*s; E=(n-1)//2
    powers=[pow(z,E,n) for z in range(n)]
    freq=[exp(-2j*pi*z/r) for z in range(r)]
    batches=[]; goodrates=[]
    for batch in range(2):
        amps=[]; good=0
        for trial in range(draws//2):
            ks,pack,dec=make(n,r,s,t,rng); good+=dec
            # Fast exact sweep using the sampled lifts solely on the evaluation
            # bench. Test the actual factor-free evaluator separately below.
            terms=[]
            for ss in product((1,-1),repeat=t):
                root=[a*k for a,k in zip(ss,ks)]; w=1
                for z,row in zip(root,pack):
                    for a,tag in row:w=w*(1+powers[tag*(a+z)%n])%n
                terms.append((sum(root)%n,w))
            bit=[int(2*(sum(w*powers[(c-z)%n] for z,w in terms)%n)<n) for c in range(n)]
            if trial<2:
                for c in (0,n//2,n-1,rng.randrange(n)):
                    assert bit[c]==score(n,[k*k%n for k in ks],pack,c)
            amp=sum(b*freq[(c-sum(ks))%r] for c,b in enumerate(bit))/n
            amps.append(amp)
        batches.append(sum(amps)/len(amps))
        goodrates.append(good/(4*len(amps)))  # Cosine score: coefficient 1/4 on a successful packet.
    print(f'r={r},s={s}: first-harmonic estimates ({batches[0].real:+.5f}{batches[0].imag:+.5f}i, {batches[1].real:+.5f}{batches[1].imag:+.5f}i); factor-aware ({goodrates[0]:.3f},{goodrates[1]:.3f})')


if __name__=='__main__':
    print('CPython',python_version(),'t=3, 60 keys per disjoint batch, exact sum over each c')
    for r,s in ((17,23),(31,43),(43,31),(61,79)):run(r,s)
