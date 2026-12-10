"""Run python3 checks/torus_prefix_projection.py (CPython 3, stdlib). Each line must say PASS.
Exhaust raw coins and seeds, not pre-normalized local group samples. Factors below are
only for the comparison, choice of controls, and labeling the resulting frequencies.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod, sqrt
from sys import version

from paired_torus_gap import jac, leg
from salie_echo_readout import wav


@cache
def seeds(n, e):
    tags = [jac(v, n) for v in range(n)]
    inv = [pow(v, -1, n) if tags[v] else 0 for v in range(n)]
    mass, signed = [0]*n, [0]*n
    sq = [x*x % n for x in range(n)]
    for yy in sq:
        z = e*yy % n
        for xx in sq:
            v = (xx-z) % n
            if inv[v]:
                s = 2*(xx+z)*inv[v] % n
                mass[s] += 1
                signed[s] += tags[v]
    return mass, signed


def law(n, ds, c, phi):
    mass, signed = [0]*n, [0]*n
    for bits in product(range(2), repeat=len(ds)):
        e = c * prod(d for bit, d in zip(bits, ds) if bit) % n
        u, w = seeds(n, e)
        for s in range(n):
            mass[s] += u[s]
            signed[s] += w[s]
    h = (1 << len(ds))*phi
    assert all(z % h == 0 for z in mass+signed)
    return [z//h for z in mass], [z//h for z in signed]


def projection(primes, ds, m, c):
    n = prod(primes)
    mass, signed = law(n, ds, c, prod(p-1 for p in primes))
    eps = jac(c, m)
    a = next(s for s in range(n) if (s-2) % m == (s+2) % (n//m) == 0)
    assert mass == [1+eps*jac(s*s-4, m) for s in range(n)]
    assert signed == [jac(s+2, n)+eps*jac(s-a, n) for s in range(n)]
    assert sum(mass) == n + (n//m)*eps*(-1)**sum(m%p == 0 for p in primes)
    assert next(h for h in range(1, n+1) if all(mass[s] == mass[(s+h)%n] for s in range(n))) == m
    roots = [wav(i, n) for i in range(n)]
    for t in range(1, n):
        if gcd(t, n) == 1:
            amp = sum(v*roots[t*s % n] for s,v in enumerate(signed))
            power = 2+2*eps*roots[(a+2)*t % n].real
            assert abs(abs(amp)**2/n-power) < 1e-10
            assert abs(amp)/sum(mass) <= 3/sqrt(n) + 1e-12
    assert gcd(a+2, n) == n//m
    return mass, signed


def joint(mass, signed):
    den = 2*sum(mass)
    return {(s,h): Fraction(u+h*w, den) for s,(u,w) in enumerate(zip(mass, signed)) for h in (-1,1)}


def decision(r, b, d):
    n = r*b
    assert leg(d,r) == 1 and leg(d,b) == -1
    plus = joint(*projection((r,b), [d], r, 1))
    c = next(x for x in range(2,n) if gcd(x,n) == 1 and leg(x,r) == -1)
    minus = joint(*projection((r,b), [d], r, c))
    ref = joint([1]*n, [jac(s+2,n) for s in range(n)])
    assert all((r-1)*plus[k]+(r+1)*minus[k] == 2*r*ref[k] for k in ref)
    for c in range(1,n):
        if gcd(c,n) == 1:
            dist = joint(*law(n, [d], c, (r-1)*(b-1)))
            assert dist == (plus if leg(c,r) == 1 else minus)
            if jac(c,n) == 1:
                assert (dist == plus) == any(z*z % n == c for z in range(n))
    chosen = [k for k in ref if leg(k[0]*k[0]-4,r) != -1]
    assert sum(plus[k]-ref[k] for k in chosen) == Fraction(r-1,2*r)
    # A two-draw equality event checks the hybrid with all masses, signs and endpoints.
    def buckets(dist):
        out = Counter()
        for (s,h), v in dist.items():
            out[(s % r,h)] += v
        return out
    p,q,m = map(buckets, (plus,ref,minus))
    def dot(x,y):
        return sum(v*y[k] for k,v in x.items())
    def test(x):
        return (dot(x,q)+dot(p,x))/2
    gap = dot(p,p)-dot(q,q)
    assert gap != 0 and 2*(test(p)-test(q)) == gap
    assert 2*r*(test(p)-test(q)) == (r+1)*(test(p)-test(m))
    print(f'N={n} split={r} tag/mixture, all unit decisions and 2-sample hybrid PASS')


if __name__ == '__main__':
    print('CPython', version.split()[0])
    for case in [(3,5,7), (5,3,11), (7,5,2)]:
        decision(*case)
    # The duplicated generator stalls the rank. The good prefix isolates 3*5, not a prime.
    ds = [31,31,2]
    for c in (1,11):
        projection((3,5,7), ds, 15, c)
    full, signed = law(105, ds+[11], 1, 2*4*6)
    assert full == [1]*105 and signed == [jac(s+2,105) for s in range(105)]
    print('N=105 repeated prefix, composite period 15, opposite twists and full-span control PASS')
