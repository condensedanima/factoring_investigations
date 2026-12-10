"""Finite controls for log/2026-12-06-genus-root-transport.md (Python 3, stdlib).
Run: python3 checks/genus_root_transport.py. The two square fibers have sizes
2 and 4; precisely half of each discloses a factor of 259. The two Gaussian
components give the same norm sign; 44 of 304 projective parameters flip at
exactly one prime in the rational norm-one parametrization.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import count, product
from math import gcd, isqrt


def reduced(a, b, d):
    while True:
        b = a - (a - b) % (2 * a)
        assert (b * b - d) % (4 * a) == 0
        c = (b * b - d) // (4 * a)
        if a <= c:
            return a, abs(b) if a == c else b, c
        a, b = c, -b


def compose(f, g, d):
    # Move the leading coefficients apart, then use ordinary concordant CRT.
    a, b, _ = f
    u, v, w = g
    j = next(j for j in count() if gcd(a, u + v*j + w*j*j) == 1)
    u, v = u + v*j + w*j*j, v + 2*w*j
    lift = ((v-b)//2 * pow(a, -1, u)) % u
    return reduced(a*u, b + 2*a*lift, d)


def private_squares(n, k):
    d = -k*n
    forms = set()
    for a in range(1, isqrt(-d//3)+1):
        for b in range(-a+1, a+1):
            if (b*b-d) % (4*a) == 0:
                forms.add(reduced(a, b, d))
    fibers = defaultdict(list)
    for f in sorted(forms):
        fibers[compose(f, f, d)].append(f)
    half_count = 2 if k == 1 else 4
    for target, roots in fibers.items():
        assert len(roots) == half_count
        # All possible public answers, rather than just a preferred branch.
        for a0, b0, c0 in roots:
            found = 0
            for private in roots:
                a, b, c = compose(private, (a0, -b0, c0), d)
                assert b == a or a == c
                z = a if b == a else 2*a-b
                assert (-d) % z == 0
                found += 1 < gcd(z, n) < n
            assert 2*found == half_count
    print(f'D={d}: h={len(forms)}, {len(fibers)} square fibers, {half_count//2}/{half_count} splitting')


def ham(p, q):
    a,b,c,d = p
    u,v,w,t = q
    return (a*u-b*v-c*w-d*t, a*v+b*u+c*t-d*w,
            a*w+c*u+d*v-b*t, a*t+d*u+b*w-c*v)


def line_check():
    n, m = 259, 127
    q, v, w = (-7,7,2,5), (0,15,5,3), (0,13,-3,9)
    assert ham(q,v) == ham(w,q) and sum(e*e for e in q) == m
    assert all(sum(e*e for e in t) == n for t in (v,w))
    assert len([s for s in range(n) if s*s % n == m]) == 4
    def mul(f,g):
        a,b = f; c,d = g
        return ((a*c-b*d) % n, (a*d+b*c) % n)
    def add(f,g):
        return tuple((a+b) % n for a,b in zip(f,g))
    def inv(f):
        a,b = f
        return mul((a,-b), (pow(a*a+b*b,-1,n),0))
    _, x,y,z = v; _, X,Y,Z = w; a,b,c,d = q
    u, U = (y,z), (Y,Z)
    r = mul(add(mul((a,b),u), mul((c,d),(0,-x))), inv(U))
    assert mul(r,r) == mul((m,0), mul(u,inv(U)))
    assert mul(r,(0,-X)) == add(mul((-c,d),u), mul((a,-b),(0,-x)))
    assert (r[0]**2+r[1]**2)*X % n == m*x % n
    print(f'Hecke norm {m}: r={r} in (Z/{n})[i], descended norm sign +1')

    # A prescribed positive border, unlike the unrestricted Hecke move,
    # reads the root itself. The base plane has Gram [[34,9],[9,10]]
    # and its unit-volume third vector has pairings (-13,-3).
    av, bv, a = 17, 9, m
    rv = 2*av*(-3)-bv*(-13)
    assert (rv*rv+2*av) % n == 0
    b = next(j for j in range(1,2*a,2) if (j*j+n) % (4*a) == 0)
    A = a*av
    B = bv+2*av*(((b-bv)//2*pow(av,-1,a)) % a)
    C = (B*B+n)//(4*A)
    assert 4*A*C-B*B == n
    roots = {s for s in range(n) if s*s % n == a}
    recovered = set()
    for s in roots:
        entry = s*rv*pow(2*A,-1,n) % n
        diag = (1+2*A*entry*entry)//n
        assert n*diag-2*A*entry*entry == 1
        recovered.add(2*A*entry*pow(rv,-1,n) % n)
    assert len(recovered) == 4 and recovered == roots
    print(f'Matched positive borders recover exactly {sorted(recovered)}')


def rational_directions():
    p, q, n = 7, 37, 259
    def crt(x,y): return (x+p*((y-x)*pow(p,-1,q) % q)) % n
    def p1(l): return [(s,1) for s in range(l)] + [(1,0)]
    split = 0
    for (s1,t1),(s2,t2) in product(p1(p),p1(q)):
        s,t = crt(s1,s2),crt(t1,t2)
        h = gcd(s,t); s,t = s//h,t//h
        den = s*s+n*t*t
        a,b = Fraction(s*s-n*t*t,den),Fraction(2*s*t,den)
        assert a*a+n*b*b == 1 and gcd(a.denominator*b.denominator,n) == 1
        c = a.numerator*pow(a.denominator,-1,n) % n
        assert c*c % n == 1 and gcd(c+1,n) == gcd(s,n)
        split += 1 < gcd(c+1,n) < n
    assert split == p+q
    print(f'Norm-one direction flips: {split}/{(p+1)*(q+1)}')


if __name__ == '__main__':
    for k in (1,17):
        private_squares(259,k)
    line_check()
    rational_directions()
