"""Finite exact tests for fixed-positive-shell-sampler.md, CPython standard library.
Run: python3 checks/fixed_order_shell.py. Exhaust the two maximal orders
Z[1,i,(1+j)/2,i(1+j)/2] in (-1,-d), d=3,11 (ramified at d and infinity).
Small-range searches for a splitting and for all norm vectors are references,
not the bit-polynomial modular conic / shortest-vector calls in the theorem.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import isqrt
from platform import python_version


@cache
def vectors(d, k):
    out, pairs = [], defaultdict(list)
    h = isqrt(4*k)
    for a, c in product(range(-h,h+1), range(-isqrt(4*k//d),isqrt(4*k//d)+1)):
        n = ((2*a+c)**2+d*c*c)//4
        if n <= k:
            pairs[n].append((a,c))
    for t, ac in pairs.items():
        for a,c in ac:
            out.extend((a,b,c,e) for b,e in pairs.get(k-t,()))
    return out


@cache
def splitting(d, m):
    # i maps to [0,-1;1,0], eta=(1+j)/2 maps to [u,v;v,1-u].
    return next((u,v) for u,v in product(range(m),repeat=2)
                if (u*(1-u)-v*v-(1+d)//4) % m == 0)


def rows(v, s):
    a,b,c,e = v
    u,t = s
    return ((a+c*u-e*t, -b+c*t-e*(1-u)), (b+c*t+e*u, a+c*(1-u)+e*t))


def labels(d, k):
    m = k
    while m % d == 0:
        m //= d
    hnfs = [(m//e,b,e) for e in range(1,m+1) if m%e==0 for b in range(m//e)]
    out = Counter()
    for point in vectors(d,k):
        table = rows(point, splitting(d,m))
        matched = [(a,b,e) for a,b,e in hnfs
                   if all(not y%e and not (x-b*(y//e))%a for x,y in table)]
        assert len(matched) == 1
        out[matched[0]] += 1
    w = len(vectors(d,1))
    assert set(out.values()) <= {w}
    return len(hnfs),len(out),w


def controls():
    print('CPython',python_version())
    for d,tests in ((3,(1,2,3,4,6,9,15,18,27,33)), (11,(1,2,3,4,7,11,15,22,33,121))):
        for k in tests:
            total, principal, w = labels(d,k)
            assert len(vectors(d,k)) == principal*w
            if k == 2 and d == 11:
                assert (total,principal,w)==(3,1,4)
            if k in (d,d*d):
                assert total==1
        print('d=%s: %d exact split/ramified fibers; units=%d' % (d,len(tests),w))
    # Rank-five fixed non-Hamilton form Q(a,b,c,e,z)=nrd(a+bi+c eta+ei eta)+z².
    # Enforce a nondiagonal sublattice in the new coordinates: z-a=0 mod 3.
    for n in (0,1,2,8,12,36):
        slots = {(a,b,c,e,z) for z in range(-isqrt(n),isqrt(n)+1)
                 for a,b,c,e in vectors(3,n-z*z) if (z-a)%3==0}
        ref = set()
        for z in range(-isqrt(n),isqrt(n)+1):
            k = n-z*z
            h = isqrt(4*k)
            for c,e in product(range(-isqrt(4*k//3),isqrt(4*k//3)+1), repeat=2):
                for a in range(-h,h+1):
                    if (z-a)%3: continue
                    r = 4*k-(2*a+c)**2-3*c*c-3*e*e
                    if r<0 or isqrt(r)**2!=r: continue
                    for v in {isqrt(r),-isqrt(r)}:
                        if (v-e)%2==0: ref.add((a,(v-e)//2,c,e,z))
        assert slots==ref
    print('Nonprincipal norm-2 slots at discriminant 11: 2 of 3; coupled rank-five fibers passed.')


if __name__ == '__main__':
    controls()
