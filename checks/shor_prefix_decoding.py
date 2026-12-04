"""CPython 3, standard library. Exact rational prefix constraints, not an IP solver.
Expected: recover order 180 on nearest-output tuples with joint gcd 1, reject
aliased denominators; a fine noncommensurate Fourier marginal is far from uniform.
"""
from math import gcd, pi, sin, sqrt
from sys import version


def nearest_prefix(h, r, Q, T):
    return (((2*Q*h+r)//(2*r)) % Q)*T//Q


def min_denominator(N, bins, T):
    # Exhaustive search is solely a finite reference for fixed-dimensional optimization.
    for d in range(1, N+1):
        rem = [(d*(2*b+1))%(2*T) for b in bins]
        if all(min(x, 2*T-x) <= 2*d for x in rem): return d
    return None


def main():
    N, g, Q, T, r = 31*37, 2, 2**21, 2**19, 180
    assert N*N<=Q<2*N*N and T**3>24**3*N**4 and Q%T==0
    assert pow(g,r,N)==1 and all(pow(g,r//p,N)!=1 for p in (2,3,5))
    for hh in ((1,37,112),(9,10,179),(0,0,1),(2,84,178),(0,0,0)):
        d=min_denominator(N,[nearest_prefix(h,r,Q,T) for h in hh],T)
        assert d==r//gcd(r,*hh)
        assert (pow(g,d,N)==1)==(d==r)
    # Marginal mixture with Q not a multiple of r; substantial TV lower bound.
    r, Q, T = 3, 8192, 256
    masses=[0.]*T
    for h in range(r):
        for j in range(Q):
            u=j/Q-h/r
            prob=1. if u==0 else (sin(pi*Q*u)/(Q*sin(pi*u)))**2
            masses[j*T//Q]+=prob/r
    tv=sum(abs(p-1/T) for p in masses)/2
    assert abs(sum(masses)-1)<1e-10 and tv>=1-2*r/T-6*sqrt(r/Q)>0.85
    print(f'CPython {version.split()[0]}: exact candidate and alias checks pass; fine-bin marginal TV={tv:.6f}')


def beatty(r, Q, T):
    ideal = [0.]*T
    measured = [0.]*T
    leak = 0.
    for h in range(r):
        b = T*h//r
        ideal[b] += 1/r
        for j in range(Q):
            delta = ((r*j-Q*h+r*Q//2) % (r*Q))-r*Q//2
            prob = (1. if delta==0 else 0. if delta%r==0 else
                    (sin(pi*delta/r)/(Q*sin(pi*delta/(Q*r))))**2)
            measured[T*j//Q] += prob/r
            if T*j//Q != b: leak += prob/r
    m = r//gcd(r,T)
    tv = sum(abs(x-y) for x,y in zip(measured,ideal))/2
    assert abs(sum(measured)-1)<1e-11
    assert tv <= leak+1e-11 and leak <= 8*T/Q*sum(1/i for i in range(1,m//2+1))+1e-11
    rem = r%T
    assert abs(sum(abs(x-1/T) for x in ideal)/2-rem*(T-rem)/(r*T))<1e-11
    stride = T//gcd(r,T)
    assert all(abs(measured[i]-measured[(i+stride)%T])<1e-11 for i in range(T))
    if Q%r==0: assert tv<1e-11
    if r%T==0: assert all(abs(x-1/T)<1e-11 for x in measured)


if __name__=='__main__':
    main()
    for inp in ((12,2048,4),(12,2048,8),(9,1024,16),(8,512,32),(15,1024,1),(1,512,8)):
        beatty(*inp)
    print('Beatty coupling, Fourier bin period and exact occupancy distance agree')
