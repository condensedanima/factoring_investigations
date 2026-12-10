"""Sampling G(x,y,z)+h*w²=n at arbitrary binary positive h divisible by 4.

Run python3 checks/spinor_padding_sampler.py. Promise for the uniform polynomial
time bound: n=1 mod 4 and sqrt(n/h) exceeds a universal constant. Outside that
promise the same code remains exact and detects empty shells, but may be slow.
"""
from collections import Counter
from math import isqrt
from platform import python_version
from random import Random, SystemRandom

from ternary_class_sampler import TernaryTrial, small_points


def form(x,y,z):
    return (x+y+z)**2+(x-y)**2+4*z*z


def unchart(a,b,c):
    if (c-2*(a-b))%4:
        return None
    z = c//2
    return ((a+b-z)//2,(a-b-z)//2,z)


def direct_shell(n,h):
    for w in range(-isqrt(n//h),isqrt(n//h)+1):
        for point in small_points(n-h*w*w):
            v = unchart(*point)
            if v is not None:
                yield (*v,w)


def sample_padding(n,h,rng=None):
    if h<=0 or h%4 or n%4!=1:
        raise ValueError('positive h divisible by four and n=1 mod 4 required')
    if n<0:
        return None
    rng = SystemRandom() if rng is None else rng
    if n<=256:
        count = 0
        result = None
        for point in direct_shell(n,h):
            count += 1
            if not rng.randrange(count):
                result = point
        return result
    width = isqrt(n//h)
    trial = TernaryTrial(n)
    # The slow scanner proves emptiness outside the promise. Its first point
    # must never be returned as a uniform output. Each scan step is bounded:
    # increment a candidate, not a search generator that skips all failures.
    B = isqrt(n)+1
    scan = ((w,a,b) for w in range(-width,width+1)
            for a in range(-B,B+1) for b in range(-B,B+1))
    while True:
        w = rng.randrange(-width,width+1)
        point = trial(n-h*w*w,trial.cap,rng)
        if point is not None:
            v = unchart(*point)
            if v is not None:
                return (*v,w)
        if scan is not None:
            step = next(scan,None)
            if step is None:
                return None
            w,a,b = step
            e = n-h*w*w-a*a-b*b
            if e>=0 and (c:=isqrt(e))**2==e and (unchart(a,b,c) is not None or unchart(a,b,-c) is not None):
                scan = None


def controls():
    from spinor_content_factor import fg_counts
    from sage.version import version
    print('Python',python_version(),'SageMath',version)
    for n in range(1,181,4):
        r3 = list(small_points(n))
        got = sum(unchart(*p) is not None for p in r3)
        s = isqrt(n)
        unary = 0 if s*s!=n else (2 if s%4==1 else -2)*s
        assert 3*(got+unary)==len(r3)
    for n,h in ((1,4),(9,12),(25,28),(45,4),(77**2,77**2+3),(77**2,24*4)):
        by_w = Counter()
        for x,y,z,w in direct_shell(n,h):
            assert form(x,y,z)+h*w*w==n
            by_w[w]+=1
        if n==77**2 and h>n:
            assert by_w=={0:sum(fg_counts(77)[1].values())}=={0:80}
        if n<=256:
            point = sample_padding(n,h,Random(42))
            assert (point is None)==(not by_w)
            assert point is None or form(*point[:3])+h*point[3]**2==n
    # Exact squareclass comparisons on dilates. This is a local certificate,
    # not a numerical estimate or attempt to determine the Faltings constant.
    for n,h in ((10001,4),((1<<200)+1,4*((1<<170)+1))):
        vals = [n-h*j*j for j in range(1,12)]
        assert all(v>0 for v in vals)
        reps = []
        for v in vals:
            if all(isqrt(v*r)**2!=v*r for r in reps):
                reps.append(v)
        assert len(reps)>2
    print('Odd-level theta identity, exact padding fibers, zero-width boundary and binary-coefficient squareclass controls passed.')


if __name__=='__main__':
    controls()
