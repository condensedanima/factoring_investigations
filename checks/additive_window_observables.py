"""Finite controls on specified primes. CPython 3.14.8, standard library.
Run: python3 checks/additive_window_observables.py
Expected: for ell=11,m=4 the mean chi-square, TV to uniform, and TV to a
unit shift are 6561/16000, 119/440, 3461/10000; final line 'controls passed'.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from sys import version


def chi(x, p):
    c = pow(x, (p - 1) // 2, p)
    return -1 if c == p - 1 else c


def fingerprints(p):
    supports = [{(a, b, chi((a+x)*(b+x), p)) for a, b in product(range(p), repeat=2)
                 if a != b and (a+x)*(b+x) % p} for x in range(p)]
    for x, s in enumerate(supports):
        assert len(s) == (p-1)*(p-2)
        assert sum(v for _, _, v in s) == -(p-1)
        for other in supports[:x]:
            assert 2*len(s & other) == (p-3)**2


def noise(ell, m):
    reps = range(1, (ell+1)//2)  # One element of each {z,-z} unit pair.
    squares = tv = shifted = 0
    for roots in product(reps, repeat=m):
        counts = [1] + [0]*(ell-1)
        for z in roots:
            counts = [counts[(v-z) % ell] + counts[(v+z) % ell] for v in range(ell)]
        squares += sum(c*c for c in counts)
        tv += sum(abs(ell*c-2**m) for c in counts)
        shifted += sum(abs(counts[v]-counts[v-1]) for v in range(ell))
    num = len(reps)**m
    chisq = Fraction(ell*squares, num*4**m)-1
    assert chisq == (ell-1)*Fraction(ell-2, 2*(ell-1))**m
    return chisq, Fraction(tv, num*2*ell*2**m), Fraction(shifted, num*2*2**m)


# Local components of E=(Z/77)[s]/(s^2-2); split at 7, inert at 11.
D = 2


def scale(t, z, p):
    return (t*z[0] % p, t*z[1] % p)


def mul(v, z, p):
    return ((v[0]*z[0]+D*v[1]*z[1]) % p, (v[0]*z[1]+v[1]*z[0]) % p)


def norm(v, p):
    return (v[0]**2-D*v[1]**2) % p


def local_controls(p):
    units = [z for z in product(range(p), repeat=2) if norm(z, p)]
    inverse = {z: scale(pow(norm(z, p), -1, p), (z[0], -z[1]), p) for z in units}
    square = {z: mul(z, z, p) for z in units}
    roots = [z for z in range(1, p) if z*z % p == D]
    # All original one-pad seeds and the bijection for public (t,v)=(3,4).
    t, v = 3, 4
    it = pow(t, -1, p)
    for k, b, a in product(range(1,p), range(1,p), range(p)):
        h = ((a+k)**2-D*b*b) % p
        hp = ((t*a+t*k)**2-D*(t*b)**2) % p
        assert bool(h) == bool(hp)
        if not h:
            continue
        for w in units:
            assert scale(h, square[w], p) == scale(hp, square[scale(it,w,p)], p)
    for x, k1, k2 in product(range(p), range(1,p), range(1,p)):
        assert ((t*k1)**2 % p, (t*k2)**2 % p) == (t*t*k1*k1 % p, t*t*k2*k2 % p)
        c = (x+k1+k2) % p
        assert (t*c+v) % p == (t*x+v+t*k1+t*k2) % p

    # Common scalar gamma: the joint law of a,W and its public affine map.
    for gamma in range(1,p):
        laws = {}
        for k in range(1,p):
            law = Counter()
            for u in range(1,p):
                d = (u*u-gamma) % p
                if not d:
                    continue
                z = (u*u+gamma)*pow(d,-1,p) % p
                a = k*z % p
                assert (a+k)*(a-k) % p == gamma*(2*k*u*pow(d,-1,p))**2 % p != 0
                k2 = t*k % p
                a2 = k2*z % p
                for ww in square.values():
                    wtag = scale(a+k,ww,p)
                    law[a,wtag] += 1
                    assert (k2*k2 % p, a2, scale(a2+k2,ww,p)) == (
                        t*t*k*k % p, t*a % p, scale(t,wtag,p))
            laws[k] = law
        for k, law in laws.items():
            other = laws[-k % p]
            if roots and chi(gamma,p) == -1:
                assert law.keys().isdisjoint(other)
            else:
                assert law == other

    # Compressed tag: examine every shared Gamma and all private U at this place.
    for g in units:
        zs = Counter()
        for u in units:
            d = ((square[u][0]-g[0]) % p, (square[u][1]-g[1]) % p)
            if d not in inverse:
                continue
            n = ((square[u][0]+g[0]) % p, (square[u][1]+g[1]) % p)
            z = mul(n, inverse[d], p)
            if z[1] == 0:
                continue
            zs[z] += 1
            f = mul(scale(2,u,p), inverse[d], p)
            left = norm(((z[0]+1) % p,z[1]),p)
            right = norm(((z[0]-1) % p,z[1]),p)
            assert left*right % p == norm(g,p)*norm(f,p)**2 % p != 0
            if roots and chi(norm(g,p),p) == -1:
                # Decode the actual k from its square and one observed component.
                droot = roots[0]
                for k in range(1,p):
                    a, b = scale(k,z,p)
                    w = units[k % len(units)]
                    y = scale(k*k*left,square[w],p)
                    sign = chi(y[0]+droot*y[1],p)
                    candidates = [j for j in range(p) if (j*j-k*k) % p == 0
                                  and chi((a+j)**2-D*b*b,p) == sign]
                    assert candidates == [k]
        assert zs and all(c == zs[scale(-1,z,p)] for z,c in zs.items())
        assert 27*sum(zs.values()) >= 2*len(units)
    if roots:
        assert 2*sum(chi(norm(g,p),p) == -1 for g in units) == len(units)


def scalar_crt():
    # One shared masking bit e across the two CRT places; not two local coin flips.
    from math import gcd, isqrt
    n, r, s, gamma = 77, 7, 11, 3
    units = [w for w in range(n) if gcd(w, n) == 1]
    mask = Counter(pow(D, e, n)*w*w % n for e in (0, 1) for w in units)
    assert len(set(mask.values())) == 1
    assert set(mask) == {w for w in units if chi(w, r) == 1}
    assert {w % s for w in mask} == set(range(1, s))
    keys, roots, scaled_roots = (10, 13, 18), [], []
    for k in keys:
        u = 1
        a = k*(u*u+gamma)*pow(u*u-gamma, -1, n) % n
        tag = (a+k)*D*13**2 % n
        candidates = [j for j in range(r) if (j*j-k*k) % r == 0 and chi(a+j,r) == chi(tag,r)]
        assert candidates == [k % r]
        roots.append(candidates[0])
        new_square, new_a, new_tag = 9*k*k % n, 3*a % n, 3*tag % n
        scaled = [j for j in range(r) if j*j % r == new_square % r and chi(new_a+j,r) == chi(new_tag,r)]
        assert len(scaled) == 1
        scaled_roots.append(scaled[0])
    width = isqrt(n)//4
    assert 2*width <= min(r,s)
    for x in range(2*width):
        c = (x+sum(keys)) % n
        assert (c-sum(roots)) % r == x
        assert (3*c+4-sum(scaled_roots)) % r == (3*x+4) % r


if __name__ == '__main__':
    print('CPython', version.split()[0])
    for p in (3,5,7,13,17):
        fingerprints(p)
    for m in (1,2,3,4):
        vals = noise(11,m)
        print('ell=11', f'm={m}:', *(str(x) for x in vals))
    assert vals == (Fraction(6561,16000), Fraction(119,440), Fraction(3461,10000))
    for p in (7,11):
        local_controls(p)
    scalar_crt()
    print('controls passed')
