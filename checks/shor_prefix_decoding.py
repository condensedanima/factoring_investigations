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


if __name__=='__main__':
    main()
