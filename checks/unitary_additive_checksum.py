"""CPython 3, standard library. Prime-power checksum fixtures at 25*7*121;
all eight selectors, not a factoring algorithm. Expected: 8 correct partial CRT
outputs, exact collision moments at 5,25,49, and sign-blind local side data.
"""
from fractions import Fraction
from itertools import product
from math import gcd, prod
from platform import python_version
from random import Random


def crt(moduli, values):
    m = prod(moduli)
    return sum(v * (m // q) * pow(m // q, -1, q) for q,v in zip(moduli, values)) % m


def legendre(x,p):
    return pow(x, (p-1)//2, p)


def unit(n,rng):
    while True:
        a = rng.randrange(n)
        if gcd(a,n) == 1:
            return a


def tags(n,D,k,gamma,rng):
    u = unit(n,rng)
    while gcd(u*u-gamma,n) != 1:
        u = unit(n,rng)
    a = k*(u*u+gamma)*pow(u*u-gamma,-1,n) % n
    conjugated = gamma*pow(u,-1,n) % n
    assert (-k*(conjugated**2+gamma)*pow(conjugated**2-gamma,-1,n)) % n == a
    while True:
        v, z = rng.randrange(n), rng.randrange(n)
        if gcd(v*v-D*z*z,n) == 1:
            break
    return a, ((a+k)*(v*v+D*z*z) % n,(a+k)*2*v*z % n)


def decode(parts,D,squares,records,gs,c):
    result, mods = [], []
    for p,e in parts:
        rootD = next((x for x in range(p) if x*x%p == D%p),None)
        if rootD is None:
            continue
        j = next(j for j,g in enumerate(gs) if legendre(g,p) == p-1)
        q = p**e
        keys = []
        for sq, rec in zip(squares,records):
            a,(v,z) = rec[j]
            sig = legendre(v+rootD*z,p)
            candidates = [y for y in range(q) if y*y%q == sq%q and legendre(a+y,p) == sig]
            assert len(candidates) == 1
            keys.append(candidates[0])
        mods.append(q)
        result.append((c-sum(keys)) % q)
    return prod(mods),crt(mods,result)


def decryption():
    rng = Random(209)
    parts = [(5,2),(7,1),(11,2)]
    qs = [p**e for p,e in parts]
    n = prod(qs)
    nonres = [next(i for i in range(2,p) if legendre(i,p)==p-1) for p,_ in parts]
    # One different nonresidue row per prime: no common good gamma is required.
    gs = [crt(qs,[t if j == i else 1 for j,t in enumerate(nonres)]) for i in range(len(parts))]
    for mask in product((False, True),repeat=len(parts)):
        D = crt(qs,[1 if on else t for on,t in zip(mask,nonres)])
        m = prod(q for on,q in zip(mask,qs) if on)
        keys = [unit(n,rng) for _ in range(5)]
        squares = [k*k % n for k in keys]
        rows = [[tags(n,D,k,g,rng) for g in gs] for k in keys]
        x = 5*11+7
        c = (x+sum(keys)) % n
        assert decode(parts,D,squares,rows,gs,c) == (m,x%m)
        v,b = 3,-17
        rows2 = [[(v*a%n,(v*z[0]%n,v*z[1]%n)) for a,z in row] for row in rows]
        assert decode(parts,D,[v*v*K%n for K in squares],rows2,gs,(v*c+b)%n) == (m,(v*x+b)%m)
    print('8 CRT selectors on 25*7*121: primary digits and all affine outputs correct')


def collision():
    for p,e in ((5,1),(5,2),(7,2)):
        q = p**e
        units = [k for k in range(q) if k%p]
        # Difference between two independent signs on one common random pad.
        one = [Fraction(0) for _ in range(q)]
        for k in units:
            for a,b in product((-1,1),repeat=2):
                one[(a-b)*k%q] += Fraction(1,4*len(units))
        law = [Fraction(int(h==0)) for h in range(q)]
        for t in range(1,6):
            law = [sum(law[i]*one[(h-i)%q] for i in range(q)) for h in range(q)]
            expected = (p-1)*Fraction(p-2,2*(p-1))**t+(q-p)*Fraction(1,2)**t
            assert q*law[0]-1 == expected <= Fraction(q-1,2**t)
    print('exact collision moments: t=1..5 at 5,25,49 (primitive and imprimitive characters)')


if __name__ == '__main__':
    print('CPython',python_version())
    decryption()
    collision()
