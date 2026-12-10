"""Bit algorithms for the two-slice transition in the padded Blum form.
Run: python3 checks/two_slice_blum.py. The search output need not be uniform.
"""
from itertools import combinations
from math import gcd,isqrt
from platform import python_version
from random import Random,SystemRandom

from spinor_padding_sampler import direct_shell,form,unchart
from ternary_class_sampler import TernaryTrial,small_points
from uniform_hecke_shell import sample_four


def hard_padding(n):
    # Largest even k with 4*(k²+1)² < 3*n². n is an odd Blum semiprime.
    b = isqrt(3*n*n-1)//2
    k = isqrt(b-1)//2*2
    s = k*k+1
    return n*n-s*s,s


def factor_collision(n,i,j,mi,mj):
    """Inputs are the radii divided by their common scaling (1 or n)."""
    g = gcd(mi,mj)
    u,v = isqrt(mi//g),isqrt(mj//g)
    if u*u*g!=mi or v*v*g!=mj:
        return None
    for m in (j*u-i*v,j*u+i*v):
        d = gcd(n,m)
        if 1<d<n:
            return d
    return None


def split_witness(n,d,rng):
    # For a Blum prime d, every integral quaternion of norm d has three odd
    # coordinates. Its Hopf image is primitive and both even entries are 2 mod 4.
    a,b,c,e = sample_four(d,rng)
    v = (a*a+b*b-c*c-e*e,2*(b*c+a*e),2*(b*e-a*c))
    t = unchart(*v)
    assert t is not None
    return (*(x*(n//d) for x in t),0)


def plan(n,h):
    if h<=0 or h%4 or 4*h>n*n:
        raise ValueError('requires 4 | h, h > 0 and two feasible positive slices')
    for d in (gcd(n,6),gcd(n,h),gcd(n,h//n) if h%n==0 else 1):
        if 1<d<n:
            return d,[]
    a = n if h%n==0 else 1
    radii = [(i,n*n-h*i*i) for i in range(1,4) if h*i*i<n*n]
    for (i,mi),(j,mj) in combinations(radii,2):
        d = factor_collision(n,i,j,mi//a,mj//a)
        if d:
            return d,[]
    return None,[(i,m) for i,m in radii if isqrt(m)**2!=m]


def find_witness(n,h,rng=None):
    rng = SystemRandom() if rng is None else rng
    d,slices = plan(n,h)
    if d:
        return split_witness(n,d,rng)
    trials = []
    for i,m in slices:
        if m<=1024:
            for point in small_points(m):
                t = unchart(*point)
                if t is not None:
                    return (*t,i)
        trials.append((i,m,TernaryTrial(m)))
    assert trials
    while True:
        for i,m,trial in trials:
            point = trial(m,trial.cap,rng)
            if point is not None:
                t = unchart(*point)
                if t is not None:
                    return (*t,i)


def controls():
    from sage.version import version
    print('Python',python_version(),'SageMath',version)
    rng = Random(774105)
    for n in (21,33,77,209):
        h,s = hard_padding(n)
        assert 4*h>n*n>h and s*s==n*n-h
        for x,y,z,w in direct_shell(n*n,h):
            assert w==0 and 1<gcd(n,x,y,z)<n
    large_n = ((1<<521)-1)*((1<<607)-1)
    h,s = hard_padding(large_n)
    assert h.bit_length()>2000 and h<large_n**2<4*h
    for n in (21,77,133,209):
        for h in range(4,n*n//4+1,4):
            d,S = plan(n,h)
            assert (d is not None and 1<d<n and n%d==0) or S
    n,h = 77,77**2-67**2
    # Construct the same-type collision directly from p² and 3q² at n=7*11.
    # 3*7² and 11² have sum 268 and difference 26, giving u=67,v=13.
    assert n*n-4*h==13**2 and factor_collision(n,1,2,67**2,13**2) in (7,11)
    point = find_witness(n,h,rng)
    assert point[3]==0 and form(*point[:3])==n*n
    # At 2 < n/sqrt(h) < 3 only the second residual remains nonsquare.
    n,h=301,301**2-261**2
    assert h%4==0 and 4*h<n*n<9*h
    point=find_witness(n,h,rng)
    assert point[3]==2 and form(*point[:3])+h*point[3]**2==n*n
    # The actual positive residuals have the same nonsquare class 209.
    n,h=209,209*40
    assert (n*n-h,n*n-4*h)==(n*13**2,n*7**2)
    d,_ = plan(n,h)
    assert d in (11,19)
    print('Hard paddings (including two Mersenne primes), all small two-slice plans, square collision, nonsquare witness and common-class divisor passed.')


if __name__=='__main__':
    controls()
