"""Factor by matching norms in two translated real quadratic windows.

CPython, standard library. With no arguments: distant-window and N-only controls.
With N: uncapped public search. With N t A b: one window of width b*b*bitlen(tN)
in binary principal-power indices, starting at A. Returns only a verified divisor.
"""
from bisect import bisect_left
from itertools import pairwise
from math import gcd, isqrt
from platform import python_version
import sys

from compact_infrastructure_power import Row, evaluate, lift_square
from mixed_twist_pell import factor as simple_exit, menu
from tilted_ideal_catalog import catalog


def trial(n):
    return next((v for v in range(3, isqrt(n)+1, 2) if n % v == 0), None)


def anchor(n, t):
    d = n*t
    u = 2*(1+t*(isqrt(d)//t+1))
    g = gcd(u, n)
    if g != 1:
        assert g < n
        return g, u, None
    m = u*u-d
    assert gcd(2*u, m) == 1
    return None, u, Row(m*m, lift_square(d, m, u % m), m % n)


def state(n, d, base, k):
    return evaluate(n, d, k, base) if k else (None, Row(1, 0, 1))


def translated(n, d, row):
    # If I=(beta), delta in bar(I) represents the integer delta/bar(beta).
    inv = pow(row.w, -1, n)
    for x, y in catalog(d, abs(row.e), -row.h, 2, 3*d.bit_length()+8):
        yield (x*x-d*y*y)//row.e, (x*inv) % n


def collide(n, x, y):
    if x == y or x+y == n:
        return None
    g = gcd(x-y, n)
    assert 1 < g < n and (x*x-y*y) % n == 0
    return g


def window(n, t, start, b):
    if n < 3 or n % 2 == 0 or t < 1 or b < 1 or start < 0:
        raise ValueError('expected odd N >= 3, t,b positive and start nonnegative')
    if n <= 16*(t+1):
        return trial(n), 'small relative to multiplier'
    d = t*n
    if gcd(t, n) != 1 or d % 4 != 1 or isqrt(d)**2 == d:
        raise ValueError('expected a coprime multiplier and nonsquare tN = 1 mod 4')
    g, _, base = anchor(n, t)
    if g:
        return g, 'seed gcd'
    s = d.bit_length()
    baby = []
    for i in range(b):
        g, row = state(n, d, base, i*s)
        if g:
            return g, 'baby gcd'
        baby.append((row.e, row.w))
    baby.sort()
    for (e, x), (f, y) in pairwise(baby):
        if e == f and (g := collide(n, x, y)):
            return g, 'baby collision'
    for j in range(b+1):
        g, row = state(n, d, base, start+j*b*s)
        if g:
            return g, 'giant gcd'
        for e, w in translated(n, d, row):
            i = bisect_left(baby, (e,))
            if i < b and baby[i][0] == e and (g := collide(n, w, baby[i][1])):
                return g, 'matched signed norm'
    return None, 'no collision in window'


def hunt(n):
    if n < 4:
        return None, 'no proper divisor'
    hit = simple_exit(n, 0, 0)
    if hit:
        return hit[0], 'even or perfect power'
    limit = max(10**9, (40*(4*n).bit_length()+100)**2)
    b = 1
    while b < isqrt(n):
        for t, g in menu(n, min(2*b+1, limit)):
            if g:
                return g, 'auxiliary prime gcd'
            g, how = window(n, t, 0, b)
            if g:
                return g, how
        b *= 2
    return trial(n), 'trial fallback'


def reference_unit(d):
    # Independent expanded coordinates in the small test fields only.
    a0 = isqrt(d)
    m, q, a = 0, 1, a0
    x0, x, y0, y = 0, 1, 1, 0
    while True:
        x0, x = x, a*x+x0
        y0, y = y, a*y+y0
        if x*x-d*y*y == 1:
            return x, y
        m = q*a-m
        q = (d-m*m)//q
        a = (a0+m)//q


def controls():
    from decimal import Decimal, localcontext
    print('Python', python_version())
    for n, t in ((1009, 1), (4097, 57)):
        d = n*t
        g, u, base = anchor(n, t)
        assert g is None
        x, y = reference_unit(d)
        a = isqrt(d)
        e = a*a-d
        assert e != 1 and gcd(e, n) == 1
        with localcontext() as ctx:
            ctx.prec = 130
            theta = Decimal(d).sqrt()
            omega = ((u+theta)/(u-theta)).ln()
            regulator = (x+y*theta).ln()
            ta = ((a+theta)/(theta-a)).ln()/2
            j = 2**128+1
            k = int((j*regulator+ta)/omega)
            start = int(j*regulator/omega)-d.bit_length()
        hit, row = state(n, d, base, k)
        if hit:
            assert 1 < hit < n and n % hit == 0
            print('distant intermediate divisor', n, hit)
        else:
            want = a*pow(x, j, n) % n
            assert any(label == e and w in (want, n-want)
                       for label, w in translated(n, d, row))
            print('distant signed norm', n, 'index bits', k.bit_length(), 'norm', e)
        hit, how = window(n, t, start, 2)
        if n == 1009:
            assert hit is None
        else:
            assert hit in (17, 241)
        print('offset window', n, hit, how)
    for n in (3, 103, 65, 77, 45, 539, 4097, 1463, 11**3, 46):
        g, how = hunt(n)
        if n in (3, 103):
            assert g is None
        else:
            assert 1 < g < n and n % g == 0
        print('N-only', n, g, how)


if __name__ == '__main__':
    if len(sys.argv) == 5:
        print(window(*map(int, sys.argv[1:])))
    elif len(sys.argv) == 2:
        print(hunt(int(sys.argv[1])))
    else:
        controls()
