"""Run with CPython 3 (standard library); prints interpreter version and test inputs.

Compare the actual two-arm work-state inner product, seeded orbit cross-products,
and signed collision formula. Test a nonwrapping interior, zero shift, aliasing,
CRT fourth-moment multiplicities, and dyadic recovery including a top bucket digit.
Finite checks only; the character sums in this file are evaluated by enumeration.
"""
from cmath import exp
from collections import Counter
from math import gcd, isqrt, sqrt, tau
from sys import version


def roots(m):
    return [exp(1j*tau*k/m) for k in range(m)]


def direct(n, g, x, a, j):
    # Two unnormalized branch vectors after the index QFT; their inner product / A is K.
    ab, cd = [0j]*n, [0j]*n
    w = roots(a)
    for t in range(a):
        y = pow(g, t, n)
        ab[y] += w[j*t % a]
        cd[x*y % n] += w[j*t % a]
    norm = sum(abs(z)**2 for z in ab)/a
    return sum(z*y.conjugate() for z, y in zip(ab, cd))/a, norm


def seeds(n, g, x, a, j):
    en, ea = roots(n), roots(a)
    orbit = [pow(g, b, n) for b in range(a)]
    vals = {(s,v):sum(ea[j*b % a]*en[(s*y+v*y*y) % n] for b,y in enumerate(orbit))/sqrt(a)
            for s in range(n) for v in range(n)}
    cross = sum(z*vals[s*x % n, v*x*x % n].conjugate() for (s,v),z in vals.items())/n**2
    moment4 = sum(abs(z)**4 for z in vals.values())/n**2
    return cross, moment4


def quantum_checks(n, g, a, u):
    x = pow(g, u, n)
    for j in range(a):
        z, norm = direct(n, g, x, a, j)
        c, moment4 = seeds(n, g, x, a, j)
        w = roots(a)
        by_shifts = sum((1-abs(h)/a)*w[j*h % a] for h in range(1-a,a) if pow(g,h,n)==x)
        assert abs(z-c)<1e-10 and abs(z-by_shifts)<1e-10
        assert moment4 <= 4*norm**2+1e-9
        if len({pow(g,i,n) for i in range(a+u)})==a+u:
            assert abs(norm-1)<1e-12 and abs(z-(1-u/a)*w[j*u % a])<1e-10
    print(f'N={n} g={g} A={a} u={u}: all {a} labels, all {n*n} seeds agree')


def decode(n,g):
    e=(n-1)//2
    B=1
    while B<=n:
        for t in range(4,8):
            c=t*B
            if c>e: continue
            a,x,b=2*B,pow(g,e-c,n),0
            for k in range(1,a.bit_length()):
                m=1<<k
                z,_=direct(n,g,x,a,a//m)
                z+=(-1 if k%2 else 1)*(0.12+0.12j)  # adverse complex error < 1/4
                if (z*exp(-1j*tau*b/m)).real<0: b+=m//2
            d=c+b
            h=(d+1)**2-n
            if h<0: continue
            f=d+1-isqrt(h)
            if 1<f<n and n%f==0: return f,n//f
        B*=2
    raise AssertionError('no factor')


if __name__=='__main__':
    print('CPython',version.split()[0])
    for args in ((35,2,4,0),(35,2,4,3),(35,34,4,1),(55,2,8,3)):
        quantum_checks(*args)
    n=35
    bins=Counter(((u+v)%n,(u*u+v*v)%n) for u in range(n) for v in range(n))
    assert set(bins.values())=={1,2,4}
    print('CRT parabola fiber sizes:',sorted(set(bins.values())))
    for n,g,expected in ((65,2,(5,13)),(203,2,(7,29)),(205,2,(5,41)),(407,2,(11,37))):
        assert gcd(g,n)==1 and decode(n,g)==expected
        print(f'N={n} g={g}: dyadic recovery {expected}')
