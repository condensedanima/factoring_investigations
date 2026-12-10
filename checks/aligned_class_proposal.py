"""Factor-free raw class proposal for an imaginary quadratic order.

Run python3 checks/aligned_class_proposal.py (SageMath certified primality).
The control exhausts all prime-to-D ideals through norm 100 independently
against representations by reduced forms, then checks the exact box and band
weights at eleven discriminants. Only the finite reference factors integers.
"""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from platform import python_version
from random import Random, SystemRandom

from sage.all import ZZ
from sage.version import version


def prime(n):
    return ZZ(n).is_prime(proof=True)


def factored(top, rng):
    while True:
        j, value, fac = top, 1, Counter()
        while j > 1:
            j = rng.randrange(1, j+1)
            if prime(j):
                value *= j
                if value > top:
                    break
                fac[j] += 1
        if value <= top and rng.randrange(top) < value:
            return value, fac


def sqrt_prime(z, p, rng):
    if p % 4 == 3:
        return pow(z, (p+1)//4, p)
    q = p-1
    s = (q & -q).bit_length()-1
    q >>= s
    while True:
        d = rng.randrange(1, p)
        if pow(d, (p-1)//2, p) != 1:
            break
    c, r, t = pow(d, q, p), pow(z, (q+1)//2, p), pow(z, q, p)
    while t != 1:
        i, v = 0, t
        while v != 1:
            v = v*v % p
            i += 1
        b = pow(c, 1 << (s-i-1), p)
        c = b*b % p
        r, t, s = r*b % p, t*c % p, i
    return r


def reduced_point(a, b, c, x, y):
    while True:
        k = (a-b)//(2*a)
        c, b, x = c+k*b+k*k*a, b+2*k*a, x-k*y
        if a < c or (a == c and b >= 0):
            return (a, b, c), (x, y)
        a, b, c, x, y = c, -b, a, y, -x


def ideal_point(D, fu, fv, rng):
    """Represent the conjugate ideal by the norm form of its reduced inverse class."""
    t = D % 2
    z = (t*t-D)//4  # tau²-t*tau+z = 0
    scalar, a, root = 1, 1, 0
    for p in fu.keys() | fv.keys():
        if D % p == 0:
            return None
        i, j = fu.get(p, 0), fv.get(p, 0)
        scalar *= p**min(i, j)
        k = abs(i-j)
        if not k:
            continue
        if p == 2:
            if D % 8 != 1:
                return None
            first = 0
        else:
            if pow(D, (p-1)//2, p) != 1:
                return None
            b = sqrt_prime(D % p, p, rng)
            first = min((t+b)*pow(2, -1, p) % p, (t-b)*pow(2, -1, p) % p)
        r, m = first if i > j else (t-first) % p, p
        der = pow(2*r-t, -1, p)
        for _ in range(1, k):
            r += m*(-((r*r-t*r+z)//m)*der % p)
            m *= p
        root += a*((r-root)*pow(a, -1, m) % m)
        a *= m
    b = (-root) % a
    return reduced_point(a, 2*b+t, (b*b+t*b+z)//a, scalar, 0)


def associates(D, x, y):
    if D == -3:
        pts = []
        for _ in range(6):
            pts.append((x, y))
            x, y = -y, x+y
        return pts
    if D == -4:
        return ((x, y), (-x, -y), (-y, x), (y, -x))
    return ((x, y), (-x, -y))


def box(D, a, Z):
    d = -D
    return d*(isqrt(Z//(8*a))//d), d*(isqrt(Z*a//(8*d))//d)


def class_proposal(D, Y, K, rng=None, L=None):
    """One slot; returns the reduced norm form, or None. P_Y is not computed."""
    if rng is None:
        rng = SystemRandom()
    d = -D
    if d < 3 or D % 4 not in (0, 1) or not 4 <= Y or d > Y:
        raise ValueError('negative order discriminant of absolute size <= Y required')
    L = 8+4*Y.bit_length() if L is None else L
    Z = 1 << L
    if Z < 256*Y**4 or not 1 <= K <= Z//(64*(1+isqrt(d-1))):
        raise ValueError('box or slot outside the guaranteed range')
    h = (2*Y+d-1)//d
    while True:
        v = rng.randrange(1, h*d+1)
        if gcd(v, d) == 1:
            break
    if not Y < v <= 2*Y or not prime(v) or rng.randrange(3*Y) >= h*d:
        return None
    j = rng.randrange(L+1)
    lo = 1 << j
    while True:
        u, fu = factored(2*lo-1, rng)
        if u >= lo:
            break
    v, fv = factored(Z//lo, rng)
    if u*v > Z:
        return None
    data = ideal_point(D, fu, fv, rng)
    if data is None:
        return None
    form, xy = data
    orbit = associates(D, *xy)
    x, y = rng.choice(orbit)
    U, V = box(D, form[0], Z)
    if 1 <= x <= U and 1 <= y <= V and rng.randrange(6*U*V) < K*len(orbit):
        return form
    return None


def controls():
    from functools import cache
    from itertools import product
    from sympy import factorint

    @cache
    def ref_factors(v):
        return {int(p): int(e) for p, e in factorint(v).items()}

    rng = Random(20261208)
    lim, Y = 100, 97
    L = 8+4*Y.bit_length()
    Z = 1 << L
    print('Python', python_version(), 'SageMath', version)
    for D in (-3, -4, -12, -15, -20, -23, -27, -32, -63, -80, -95):
        # Integer positive definite reduced forms and full small represented disks.
        d = -D
        forms = []
        for a in range(1, isqrt(d//3)+1):
            for b in range(1-a, a+1):
                c, rem = divmod(b*b+d, 4*a)
                if rem == 0 and a <= c and (a != c or b >= 0) and gcd(a,b,c) == 1:
                    forms.append((a,b,c))
        actual = Counter()
        for u in range(1, lim+1):
            for v in range(1, lim//u+1):
                data = ideal_point(D, ref_factors(u), ref_factors(v), rng)
                if data is not None:
                    f, pt = data
                    for x, y in associates(D, *pt):
                        assert f[0]*x*x+f[1]*x*y+f[2]*y*y == u*v
                        actual[f,x,y] += 1
        # F(x,y)>=a*(x²+y²)/2 for reduced positive forms.
        width = isqrt(2*lim)
        expected = {(f,x,y) for f in forms for x,y in product(range(-width,width+1), repeat=2)
                    if 1 <= (n := f[0]*x*x+f[1]*x*y+f[2]*y*y) <= lim and gcd(n,d)==1}
        assert actual.keys() == expected and set(actual.values()) == {1}
        H = (2*Y+d-1)//d
        units = sum(gcd(v,d)==1 for v in range(1,H*d+1))
        prime_slots = sum(prime(v) and gcd(v,d)==1 for v in range(Y+1,2*Y+1))
        K = Z//(64*(1+isqrt(d-1)))
        for a,b,c in forms:
            U,V = box(D,a,Z)
            assert a*U*U+abs(b)*U*V+c*V*V <= Z and K <= U*V
            good = sum(gcd(a*x*x+b*x*y+c*y*y,d)==1 for x,y in product(range(d),repeat=2))
            box_count = good*(U//d)*(V//d)
            mass = Fraction(box_count*K, 6*U*V*(L+1)*Z)*Fraction(prime_slots*H*d,units*3*Y)
            assert mass == Fraction(K*prime_slots,18*(L+1)*Z*Y)
        print('D=%3d classes=%d represented slots=%d' % (D, len(forms), len(expected)))
    # Exercise Kalai draws and the full public trial; success frequency is not a test.
    for top in (1, 2, 20, 1009):
        for _ in range(8):
            n, fac = factored(top, rng)
            assert 1 <= n <= top and fac == ref_factors(n)
    # Here Y=|D| is prime; that prime must not enter the common P_Y band.
    for _ in range(64):
        out = class_proposal(-7, 7, 1, rng)
        assert out is None or out == (1,1,2)
    print('Complete ideal-to-point fibers, common prime-band masses and inclusive boundary passed.')


if __name__ == '__main__':
    controls()
