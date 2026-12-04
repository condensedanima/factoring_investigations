"""Known-exponent calibration of the quadratic-torus lift cocycle. CPython 3, stdlib.
Reproduce: python3 checks/torus_section_bias.py. Fixed seed, 1024 held-out even/odd pairs per bit.
This reports finite signed means (integer numerator / 2048), not an estimator for a hidden prime.
Exact checks: each selected lift maps back to its input and each section quotient is scalar.
"""
import json
from math import gcd, isqrt
from random import Random
from sys import version
from paired_torus_gap import hilbert, jac, leg, mul, norm, power


def first_prime(a, b):
    x = a + (b-a) % 8
    while any(x % d == 0 for d in range(3, isqrt(x)+1, 2)):
        x += 8
    return x


def section(w, d, n):
    """Shortest vector in the lattice z=w*conj(z), with a deterministic sign and ties."""
    u,v = w
    f = gcd(1+u, n)
    if 1 < f < n:
        return None
    if f == n:
        assert w == (n-1,0)
        return (0,1)
    a,b = (1, v * pow(1+u,-1,n) % n),(0,n)
    while True:
        if norm(a,d) > norm(b,d):
            a,b = b,a
        den = norm(a,d)
        dot = a[0]*b[0] - d*a[1]*b[1]
        if 2*abs(dot) <= den:
            break
        k = (1 if dot>0 else -1) * ((2*abs(dot)+den)//(2*den))
        b = (b[0]-k*a[0],b[1]-k*a[1])
    if a < (0,0):
        a = (-a[0],-a[1])
    if gcd(norm(a,d),n) != 1:
        return None
    assert hilbert(a,d,n) == w
    return a


def cocycle(lh, lw, lhw, d, n):
    if any(v is None for v in (lh,lw,lhw)):
        return 0
    a,b = lhw
    s,t = mul(mul(lh,lw,d,n),(a,-b),d,n)
    assert t == 0
    return jac(s * pow(norm(lhw,d),-1,n),n)


def trial():
    p,q = first_prime(10**7,5), first_prime(18*10**6,3)
    n,seed,count = p*q,20261204,1024
    specs = ((-1,(2,1)),(-2,(1,1)))
    assert [leg(d,p) for d,_ in specs] == [1,-1] and [leg(d,q) for d,_ in specs] == [-1,1]
    g = [hilbert(a,d,n) for d,a in specs]
    report = dict(python=version.split()[0], p=p, q=q, N=n, seed=seed,
                  paired_draws=count, discriminants=[d for d,_ in specs], rows=[])
    for i in (1,3,8):
        rng = Random(seed+i)
        h = [power(w,2**i,d,n) for w,(d,_) in zip(g,specs)]
        lifts = [section(w,d,n) for w,(d,_) in zip(h,specs)]
        T = 2**(29-i)
        acc = early = 0
        for _ in range(count):
            t = 2*rng.randrange(T//2)
            signs = [1,1]
            for w,lw,(d,_) in zip(h,lifts,specs):
                z0 = power(w,t,d,n); z1 = mul(z0,w,d,n); z2 = mul(z1,w,d,n)
                a,b,c = (section(z,d,n) for z in (z0,z1,z2))
                signs[0] *= cocycle(lw,a,b,d,n)
                signs[1] *= cocycle(lw,b,c,d,n)
            early += signs.count(0)
            acc += signs[0]-signs[1]
        report['rows'].append(dict(bit=i, window=T, signed_numerator=acc,
                                   denominator=2*count, undefined=early))
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    trial()
