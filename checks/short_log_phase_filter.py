"""CPython 3, stdlib. Small injective orbit (N=35,g=2,A=8,u=1,K=4).
Direct seed arrays check translated-state identities and Fejer autocorrelations
for H and a planted phase predictor; affine-support and sine taper boundary cases.
The planted function is computed by enumeration; it is not an efficient predictor.
"""
from cmath import exp
from math import cos, pi, sin, sqrt, tau
from sys import version


def orbit():
    n,g,A,u,K=35,2,8,1,4; x=pow(g,u,n)
    en=[exp(1j*tau*i/n) for i in range(n)]; ea=[exp(1j*tau*j/A) for j in range(A)]
    ys=[pow(g,a,n) for a in range(A)]; seeds=[(s,v) for s in range(n) for v in range(n)]
    H={(j,s,v):sum(ea[j*a%A]*en[(s*y+v*y*y)%n] for a,y in enumerate(ys))/sqrt(A)
       for j in range(A) for s,v in seeds}
    F={k:h/abs(h) if abs(h)>1e-12 else 1 for k,h in H.items()}
    size=A*n*n
    assert abs(sum(abs(h)**2 for h in H.values())/size-1)<1e-12
    eta=abs(sum(F[k].conjugate()*h for k,h in H.items())/size)
    assert eta>=.5
    for f in (H,F):
        diag=sum(abs(a)**2 for a in f.values())/size
        n1=0.; corr=[0j]*K
        for (j,s,v),z in f.items():
            shift=[]
            for h in range(K):
                xh=pow(x,h,n); zprime=f[j,s*xh%n,v*xh*xh%n]
                zh=ea[j*h*u%A]*zprime
                shift.append(zh); corr[h]+=z.conjugate()*zh/size
            n1+=abs(sum(shift)/K)**2/size
        n2=diag/K+sum(2*(K-h)*corr[h].real/K**2 for h in range(1,K))
        assert abs(n1-n2)<1e-10
        if f is H:
            for h,ch in enumerate(corr): assert abs(ch-(1-h*u/A))<1e-10
        else: assert max(z.real for z in corr[1:])>.1
    # Polynomial phases of rank 0,1,2 and different local ranks; independent choices of j.
    maxcorr=0.
    for j in range(A):
        for aa,bb,cc,dd,ee in ((0,0,0,1,1),(1,0,0,1,j),(5,0,7,1,0),(1,j,1,j,3)):
            c=abs(sum(en[-(aa*s*s+bb*s*v+cc*v*v+dd*s+ee*v)%n]*H[j,s,v] for s,v in seeds))/len(seeds)
            assert c<=1/sqrt(A)+1e-10; maxcorr=max(c,maxcorr)
    assert abs(maxcorr-1/sqrt(A))<1e-10  # a matching affine phase attains the bound
    print(f'N={n} A={A}: Fejer identity, planted overlap {eta:.4f}, quadratic limit {maxcorr:.4f}')


def taper():
    for a in (4,8,16,31):
        w=[sqrt(2/(a+1))*sin(pi*(t+1)/(a+1)) for t in range(a)]
        for u in range(1,a):
            c=sum(w[t+u]*w[t] for t in range(a-u))
            l=(a+u-1)//u; opt=cos(pi/(l+1))
            assert c<=opt+1e-12 and 1-c<=u*u*(1-cos(pi/(a+1)))+1e-12
            # Longest residue-class chain attains the single-shift optimum.
            v=[0.]*a
            for i in range(l): v[u*i]=sqrt(2/(l+1))*sin(pi*(i+1)/(l+1))
            assert abs(sum(v[t+u]*v[t] for t in range(a-u))-opt)<1e-12
            for j in (0,1,a-1):
                off=sum(w[t+u]*w[t]*exp(1j*tau*j*(t+u)/a)*exp(-1j*tau*j*t/a) for t in range(a-u))
                ideal=exp(1j*tau*j*u/a)
                assert abs(abs(off-ideal)/2-(1-c)/2)<1e-12
    print('Uniform labels: all nonzero shifts for lengths 4,8,16,31 obey the sharp path bound')


if __name__=='__main__':
    print('CPython',version.split()[0]); orbit(); taper()
