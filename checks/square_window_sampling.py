"""Exact finite checks for square-root-window-modular-square-sampling.md.

Run: python3 checks/square_window_sampling.py (CPython 3.14, stdlib).
Inputs and expected sets are explicit below. No timing or distribution fit.
The factors in fixtures provide an independent truth set; shortest_row only
receives N,D, explicitly known ideals and the available mask.
"""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt


@cache
def factors(n):
    ans = {}
    d = 2
    while d*d <= n:
        while n % d == 0:
            n //= d
            ans[d] = ans.get(d, 0) + 1
        d = 3 if d == 2 else d+2
    if n > 1:
        ans[n] = 1
    return ans


def chi(d, p):
    if p == 2:
        return 1 if d % 8 in (1, 7) else -1 if d % 2 else 0
    x = pow(d % p, (p-1)//2, p)
    return -1 if x == p-1 else x


def quadratic(d, m):
    r = 1
    for p, e in factors(m).items():
        r *= chi(d, p)**e
    return r


def local_pairs(d, u, v):
    fu, fv = factors(u), factors(v)
    for p in fu.keys() | fv.keys():
        c, i, j = chi(d, p), fu.get(p, 0), fv.get(p, 0)
        if (c == -1 and i != j) or (c == 0 and j):
            return False
    return True


def hyperbola(d, n, z=256):
    # Both the dyadic proposal mass and the prime-ideal coefficient are exact.
    assert z & (z-1) == 0
    counts = Counter()
    for i in range(z.bit_length()):
        lo, top = 1 << i, z >> i
        assert lo * top == z
        for u in range(lo, 2*lo):
            for v in range(1, top+1):
                j = u*v
                if j <= z and gcd(j, n) == 1 and local_pairs(d, u, v):
                    counts[j] += 1
    for j in range(1, z+1):
        # Coefficients of zeta(s)L(s,chi_D), including 2 and repeated primes.
        expected = sum(quadratic(d, t) for t in range(1, j+1) if j % t == 0)
        assert counts[j] == (expected if gcd(n, j) == 1 else 0)


def reduced_counts(d, p, q, k):
    n, h = p*q, isqrt(p*q)
    counts, seen = Counter(), set()
    for a in range(1, isqrt((-d)//3)+1):
        for b in range(-a, a+1):
            c, r = divmod(b*b-d, 4*a)
            if r or a > c or (a == c or abs(b) == a) and b < 0:
                continue
            assert gcd(a, gcd(b, c)) == 1
            if a <= h and gcd(a, 2*k*n) == 1 and chi(a, p) == chi(a, q) == 1:
                counts[a] += 1
    for a in range(1, h+1, 2):
        if gcd(a, n) != 1:
            continue
        f = factors(a)
        want = prod(1+chi(d, l) for l in f)
        expansion = sum(quadratic(d, t) for t in range(1, a+1)
                        if a % t == 0 and all(e == 1 for e in factors(t).values()))
        assert want == expansion
        if k in f or chi(a, p) != 1 or chi(a, q) != 1:
            want = 0
        assert counts[a] == want
        if want and a > 1:
            seen.add('nontrivial')
            if any(e > 1 for e in f.values()):
                seen.add('prime power')
            if len(f) > 1:
                seen.add('several primes')
    return seen


def prod(xs):
    r = 1
    for x in xs:
        r *= x
    return r


def egcd(x, y):
    if not y:
        return abs(x), (1 if x >= 0 else -1), 0
    g, a, b = egcd(y, x % y)
    return g, b, a-(x//y)*b


def basis(vs):
    det = gcd(*(abs(a*d-b*c) for (a,b),(c,d) in combinations(vs, 2)))
    x, g = 0, 0
    for u, v in vs:
        h, i, j = egcd(g, v)
        x, g = i*x+j*u, h
    a = det//g
    assert a*g == det
    return ((a, 0), (x % a, g))


def ideal_mul(b, e, c):
    return basis([(x*u-c*y*v, x*v+y*u+y*v) for (x,y),(u,v) in product(b, e)])


def ideals_at(prime, c):
    return [((prime, 0), (-r, 1)) for r in range(prime) if (r*r-r+c) % prime == 0]


def shortest_row(n, d, b, m, j, v):
    c = (1-d)//4
    def dot(z, s):
        x,y = z
        a,h = s
        return 2*x*a+x*h+y*a+2*c*y*h
    u, z = b
    while True:
        if dot(u,u) > dot(z,z):
            u,z = z,u
        g, off = dot(u,u), dot(u,z)
        if 2*abs(off) <= g:
            break
        t = (2*off+g)//(2*g)
        z = (z[0]-t*u[0], z[1]-t*u[1])
    a, rem = divmod(dot(u,u), 2*m*j*j)
    assert a and rem == 0
    w = ((u[0]+u[1]*pow(2,-1,n))*pow(v*j,-1,n)) % n
    return a,w


def masked_rows(n, k, target=4):
    d, c = -k*n, (1+k*n)//4
    units = [x for x in range(n) if gcd(x,n) == 1]
    lookup = {}
    for v in units:
        lookup.setdefault(target*v*v % n, []).append(v)
    split = [(l, ideals_at(l,c)) for l in range(3, 93, 2)
             if factors(l) == {l:1} and chi(d,l) == 1]
    cases, nrows = set(), 0
    for (l, ll), (r, rr) in combinations(split, 2):
        m = l*r
        if m % n not in lookup:
            continue
        masks = lookup[m % n]
        assert len(masks) == 2**len(factors(n))
        for b, e in product(ll, rr):
            orig = ideal_mul(b,e,c)
            for j, ideals in [(1,[((1,0),(0,1))])]+split[:2]:
                for f in ideals:
                    ij2 = ideal_mul(orig,ideal_mul(f,f,c),c)
                    assert ij2[0][0]*ij2[1][1] == m*j*j
                    results = [shortest_row(n,d,ij2,m,j,v) for v in masks]
                    a = results[0][0]
                    assert all(aa == a and (w*w-target*a) % n == 0 for aa,w in results)
                    if a <= isqrt(n) and gcd(a,2*k*n) == 1:
                        roots = {w for aa,w in results}
                        assert roots == {x for x in units if (x*x-target*a) % n == 0}
                        if 2*a > isqrt(n) and factors(a) == {a:1}:
                            cases.add('prime window')
                        if a > 1:
                            cases.add('nontrivial')
                        cases.add('retained')
                    else:
                        cases.add('rejected')
                    nrows += 1
    assert nrows
    return cases


def order_twist(n, k, target):
    d, h = -k*n, isqrt(n)
    assert d % 4 == 1 and gcd(target, n) == 1
    counts = Counter()
    for a in range(1, h+1, 2):
        if gcd(a, k*n) != 1:
            continue
        for b in range(-a+1, a+1):
            c, rem = divmod(b*b-d, 4*a)
            if rem or c <= a:
                continue
            assert gcd(a, gcd(b, c)) == 1
            if all(chi(a, r) == chi(target, r) for r in factors(n)):
                counts[a] += 1
        roots = {w for w in range(n) if (w*w-target*a) % n == 0}
        assert len(roots) in (0, 2**len(factors(n)))
        multiplicity = prod(1+chi(d, r) for r in factors(a))
        assert counts[a] == (multiplicity if roots else 0)
    return bool(sum(counts.values()))


if __name__ == '__main__':
    coverage = set()
    for p,q,ks in [(3,5,[13,17]),(7,11,[19,23,31]),(3,109,[13,17,29]),
                   (47,59,[7,11,19,23]),(101,109,[7,11,19])]:
        for k in ks:
            d = -k*p*q
            assert d % 4 == 1
            hyperbola(d,p*q)
            coverage |= reduced_counts(d,p,q,k)
    assert coverage == {'nontrivial','prime power','several primes'}
    # On 77 the only admissible label is 1; on 327, -29*327 is a square mod 7.
    cases = (masked_rows(77,19) | masked_rows(327,29) | masked_rows(221,7)
             | masked_rows(315,13,2) | masked_rows(121,7,3))
    # At N=11², t=2 the only eligible prime in the upper half-window is 7.
    # The fixture compares the actual transported roots to enumeration mod 121.
    prime_fixture = masked_rows(121,19,2)
    assert 'prime window' in prime_fixture
    assert cases | prime_fixture == {'retained','rejected','nontrivial','prime window'}
    assert not order_twist(15,13,2)  # no odd unit label for this twist
    assert all(order_twist(n,k,t) for n,k,t in
               [(121,7,1), (225,7,1), (315,13,1), (315,13,2**2)])
    for n,k,t in [(121,7,2), (315,13,2), (1001,19,3)]:
        order_twist(n,k,t)
    print('15 discriminants: exact hyperbola ideal counts, reduced leading coefficients and multiplier identities.')
    print('Masked ideal-square products: determinant, norm, all four roots, retained and rejected labels verified.')
    print('Prime powers, nonmaximal orders, nonsquare twists and an empty target checked.')
