"""CPython 3 stdlib. Exact finite CRT membership with a real residue threshold,
and transparent planted nonprimitive phases. Exhaust small subgroup logs;
the planted score is a control for the reduction, not an efficient predictor.
"""
from cmath import exp, phase, pi
from fractions import Fraction as Q
from math import gcd, lcm
from platform import python_version


def powlist(a,n):
    vals=[1]; y=a%n
    while y!=1:
        vals.append(y); y=y*a%n
    return vals


def crt(a,b,p,q): return a+p*((b-a)*pow(p,-1,q)%q)


def near(x): return (2*x.numerator+x.denominator)//(2*x.denominator)


def unwrap(r,js,bs):
    m=[near(2*x-y) for x,y in zip(bs,bs[1:])]
    s=bs[-1]/2**len(m)+sum(Q(v,2**(k+1)) for k,v in enumerate(m))
    rhs=near(r*s)%r; d=gcd(r,js)
    assert rhs%d==0
    mod=r//d
    y=rhs//d*pow(js//d,-1,mod)%mod
    return [y+k*mod for k in range(d)]


def spectral_logs(p,q,ell,a,b):
    n=p*q; g=crt(a,b,p,q); group=powlist(g,n); ix={z:i for i,z in enumerate(group)}; r=len(group)
    primitive=next(v for v in range(2,p) if len(powlist(v,p))==p-1)
    u=pow(primitive,(p-1)//ell,p)
    base=crt(u,1,p,q); assert base in ix
    # This score is an actual arithmetic threshold on the integer residue. Select
    # one harmonic on the tiny instance only; assume no asymptotic advantage.
    raw=[int(z<n//3) for z in group]
    nonprimitive=[j for j in range(2,min(12,r)) if gcd(j,r)>1 and r//gcd(j,r)>2]
    def weights(j): return [exp(-2j*pi*j*t/r) for t in range(r)]
    def coeff(score,w): return sum(x*y for x,y in zip(score,w))/r
    j0=max(nonprimitive,key=lambda j:abs(coeff(raw,weights(j))))
    assert abs(coeff(raw,weights(j0)))>1e-4
    plant=[int((j0*t)%r<r//2) for t in range(r)]
    for score in (raw,plant):
        w=weights(j0); ref=coeff(score,w); assert abs(ref)>1e-4
        recovered=[]
        for x in range(ell):
            h=crt(pow(u,x,p),1,p,q); phases=[]
            for k in range(1+(8*r-1).bit_length()):
                mult=pow(h,2**k,n)
                # Shift actual input values, not supplied logarithms.
                measured=coeff([score[ix[mult*z%n]] for z in group],w)
                angle=phase(measured/ref)/(2*pi)
                phases.append(Q(round(128*angle)%128,128))
            choices=unwrap(r,j0,phases)
            possible=[v for v in choices if pow(g,v,n)==h]
            assert len(possible)==1
            recovered.append(possible[0])
        step=r//ell; Lu=recovered[1]
        assert all(v%step==0 for v in recovered) and gcd(Lu//step,ell)==1
        assert [v//step*pow(Lu//step,-1,ell)%ell for v in recovered]==list(range(ell))
    print(f'p={p}, q={q}, subgroup={ell}, cyclic order={r}, j={j0}, gcd(j,r)={gcd(j0,r)}: all logs')


def coverage(p,q,ell):
    primitive=next(z for z in range(2,p) if len(powlist(z,p))==p-1)
    u=pow(primitive,(p-1)//ell,p); target=crt(u,1,p,q)
    count=separating=miss=0
    for a in range(1,p):
        ap=len(powlist(a,p))
        for b in range(1,q):
            bq=len(powlist(b,q)); r=lcm(ap,bq); g=crt(a,b,p,q)
            has=ap%ell==0
            if (q-1)%ell:
                assert has==(r%ell==0 and target in powlist(g,p*q))
            miss+=not has; count+=1; separating+=(ap & -ap)!=(bq & -bq)
    e=p-1; divisor=1
    while e%ell==0: divisor*=ell; e//=ell
    assert Q(miss,count)==Q(1,divisor) and 2*separating>=count
    print(f'balanced base coverage ({p},{q}): miss={miss}/{count}, separating={separating}/{count}')


if __name__=='__main__':
    print('CPython',python_version())
    coverage(23,31,11)
    # Same prime squared divides p-1: the lifting proof must not assume valuation one.
    coverage(19,23,3)
    spectral_logs(23,31,11,5,3)
    spectral_logs(19,23,3,2,5)
    # Excluding q=1 mod ell is necessary: local ell-torsion can be diagonal.
    p,q,u,b=11,31,3,2
    assert len(powlist(u,p))==len(powlist(b,q))==5
    assert crt(u,1,p,q) not in powlist(crt(u,b,p,q),p*q)
    print('diagonal torsion rejected; target exponent zero and nonprimitive harmonics passed')
