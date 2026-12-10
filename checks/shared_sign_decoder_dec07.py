"""CPython 3.14.8, stdlib only. Run: python3 checks/shared_sign_decoder_dec07.py

All inputs are fixed below. Expected last line: sign fusion, local covers, Gaussian four-cover: OK
Conics are enumerated on these small instances. The multiplication and Gaussian
reciprocity routines use only the modulus; primes enter the independent checks.
"""
from functools import cache
from itertools import combinations, product
from math import gcd, prod


def jac(a, n):
    s, a = 1, a % n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                s = -s
        if a % 4 == n % 4 == 3:
            s = -s
        a, n = n % a, a
    return s if n == 1 else 0


def units(n):
    return tuple(x for x in range(1, n) if gcd(x, n) == 1)


@cache
def section(n, b, a):
    if a == 1:
        half = pow(2, -1, n)
        return (1+b)*half % n, (1-b)*half % n
    return next((u, v) for u, v in product(range(n), repeat=2)
                if (u*u-a*v*v-b) % n == 0)


def gate(n, b, x):
    u, v = section(n, b, x*x % n)
    return jac(u+v*x, n)


@cache
def cocycle(n, b, a, c):
    fac = (1, a, c, a*c % n)

    def mul(z, w):
        ret = [0]*4
        for i, x in enumerate(z):
            for j, y in enumerate(w):
                ret[i ^ j] += x*y*fac[i & j]
        return tuple(x % n for x in ret)

    def flip(z, g):
        return tuple(-x if (i & g).bit_count() % 2 else x for i, x in enumerate(z))

    u, v = section(n, b, a)
    f = (u, v, 0, 0)
    u, v = section(n, b, c)
    g = (u, 0, v, 0)
    u, v = section(n, b, a*c % n)
    h = (u, 0, 0, v)
    P = mul(mul(f, g), h)
    ib = pow(b, -1, n)
    ds = [(1, 0, 0, 0)] + [tuple(x*ib % n for x in t) for t in (mul(f,h),mul(g,h),mul(f,g))]
    # The four twisted traces of basis elements span the invariant line locally.
    basis = []
    for j in range(4):
        e = tuple(int(i == j) for i in range(4))
        terms = [mul(ds[k], flip(e, k)) for k in range(4)]
        basis.append(tuple(sum(col) % n for col in zip(*terms)))
    for inds in (*combinations(range(4), 1), *combinations(range(4), 2)):
        z = tuple(sum(basis[j][i] for j in inds) % n for i in range(4))
        adj = mul(mul(flip(z,1), flip(z,2)), flip(z,3))
        norm = mul(z, adj)
        assert norm[1:] == (0,0,0)
        if gcd(norm[0], n) != 1:
            continue
        iz = tuple(x*pow(norm[0], -1, n) % n for x in adj)
        r = mul(mul(P, iz), iz)
        assert r[1:] == (0,0,0)
        return jac(r[0], n)
    raise AssertionError('no unit twisted trace')


def norm(z):
    return z[0]**2 + z[1]**2


def gm(z, w):
    x, y = z
    a, b = w
    return x*a-y*b, x*b+y*a


def conj(z):
    return z[0], -z[1]


def mod(z, n):
    return z[0] % n, z[1] % n


def primary(z):
    for k in range(4):
        a, b = z
        if a % 2 and (a+b) % 4 == 1:
            return z, -k % 4  # original = i^(-k) primary
        z = -b, a
    raise AssertionError('nonodd input')


def rem(z, w):
    a, b = gm(z, conj(w))
    m = norm(w)
    q = ((2*a+m)//(2*m), (2*b+m)//(2*m))
    t = gm(q, w)
    return z[0]-t[0], z[1]-t[1]


def quartic(z, n):
    """Exponent of i in the Gaussian quartic Jacobi symbol (z/(n))."""
    w = primary((n, 0))[0]
    k = 0
    while norm(w) != 1:
        z = rem(z, w)
        assert z != (0, 0)
        a, b = w
        while (z[0]-z[1]) % 2 == 0:
            x, y = z
            z = (x+y)//2, (y-x)//2
            k += (a-b-b*b-1)//4
        z, j = primary(z)
        k += j*((norm(w)-1)//4)
        k += 2*((norm(z)-1)//4)*((norm(w)-1)//4)
        z, w = w, z
    return k % 4


def gp(z, e, n):
    out = (1, 0)
    while e:
        if e % 2:
            out = mod(gm(out,z), n)
        z = mod(gm(z,z), n)
        e //= 2
    return out


def local_quartic(z, r):
    a, b = z
    if r % 4 == 3:
        v = gp(z, (r*r-1)//4, r)
        return ((1,0),(0,1),(r-1,0),(0,r-1)).index(v)
    i = next(x for x in range(r) if x*x % r == r-1)
    return sum(next(k for k in range(4) if pow(t,k,r) == pow((a+b*t)%r,(r-1)//4,r))
               for t in (i, -i)) % 4


def spin4(t, n):
    for w in ((1,0),(0,1),(1,1)):
        h = gm(t,conj(w))
        z = mod((w[0]+h[0],w[1]+h[1]), n)
        if gcd(norm(z),n) == 1:
            assert mod(gm(t,conj(z)),n) == z
            return quartic(z,n)
    raise AssertionError('no unit Hilbert 90 representative')


def cover_tests():
    for p,q in ((3,5),(3,7),(5,7),(5,13)):
        n = p*q
        us = units(n)
        reps = {(jac(b,p),jac(b,q)):b for b in us}
        for b in reps.values():
            # All root orientations; all centers, including nonsquares, on the diagonal.
            for x in us:
                assert cocycle(n,b,x,x) == gate(n,b,x)
                for y in us:
                    s = cocycle(n,b,x*x%n,y*y%n)
                    assert s == gate(n,b,x)*gate(n,b,y)*gate(n,b,x*y%n)
            subset = us if n <= 35 else us[::5] + (n-1,)
            for a,c,d in product(subset,repeat=3):
                assert cocycle(n,b,a,c) == cocycle(n,b,c,a)
                assert (cocycle(n,b,a,c)*cocycle(n,b,a*c%n,d) ==
                        cocycle(n,b,c,d)*cocycle(n,b,a,c*d%n))
            for t in (1,-1):
                ns = [x for x in us if x*x%n == 1 and gate(n,b,x) == t]
                neg = int(jac(b,p)<0) + int(jac(b,q)<0)
                assert len(ns) == (2 if neg else 4*int(t==1))
                if neg == 1 and t == 1:
                    v, = (x for x in ns if x != 1)
                    assert 1 < gcd(v-1,n) < n
        positive = [b for b in reps.values() if jac(b,n) == 1]
        h = tuple(jac(b,p) for b in positive)
        image = {tuple(gate(n,b,x) for b in positive) for x in us if x*x%n == 1}
        assert image == {tuple(1 for _ in positive),h}
    for r in (3,5,7,13,17):
        for b in units(r):
            primitive = next(g for g in units(r) if len({pow(g,j,r) for j in range(r-1)}) == r-1)
            a,s = 1,1
            for _ in range(r-1):
                s *= cocycle(r,b,a,primitive)
                a = a*primitive%r
            assert a == 1 and s == jac(b,r)


def gaussian_tests():
    for p,q in ((3,5),(3,7),(5,7),(5,13)):
        n = p*q
        torus_values = {}
        for w in product(range(n),repeat=2):
            if gcd(norm(w),n) != 1:
                continue
            k = quartic(w,n)
            assert k == (local_quartic(w,p)+local_quartic(w,q))%4
            assert (-1)**k == jac(norm(w),n)
            if w[1] == 0:
                assert k == 0
            # t = w/bar(w) = w^2/Nm(w). The sign only uses t afterwards.
            inv = pow(norm(w),-1,n)
            t = mod(tuple(v*inv for v in gm(w,w)),n)
            assert torus_values.setdefault(t,k) == k
        for t,k in torus_values.items():
            assert spin4(t,n) == k and quartic(t,n) == 2*k%4
        assert set(torus_values.values()) == set(range(4))
        # Remove the original b=-1 nuisance from a single classical witness.
        for x in units(n):
            for v in units(n):
                for u in range(n):
                    if (u*u-(v*x)**2+1)%n == 0:
                        k = quartic((1,u),n)
                        assert k % 2 == 0
                        assert jac(u+v*x,n) == jac(v*x,n)*(-1)**(k//2)
        # Check the full four-cover, not only its local character values.
        us = units(n)
        sec = {a:next(z for z in product(range(n),repeat=2) if norm(z)%n == a) for a in us}
        def law(a,c):
            z = gm(gm(sec[a],sec[c]),conj(sec[a*c%n]))
            return torus_values[mod(tuple(x*pow(a*c,-1,n) for x in z),n)]
        table = {(a,c):law(a,c) for a,c in product(us,repeat=2)}
        for a,c,d in product(us,repeat=3):
            assert (table[a,c]+table[a*c%n,d]-table[c,d]-table[a,c*d%n])%4 == 0


if __name__ == '__main__':
    cover_tests()
    gaussian_tests()
    print('sign fusion, local covers, Gaussian four-cover: OK')
