"""Run: python3 checks/quartic_padding.py, CPython 3, standard library only.

Direct global CRT check at 65*17*29. At N=221 construct a 128n-prime pool,
verify all retained signs and the gain, supply both integer roundings of the
reading using disclosed factors *only in the oracle*, and recover a divisor
from both. N=85 exercises a pad prime shared with the input. No random seeds.
"""
from cmath import exp
from decimal import Decimal as D, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import gcd, isqrt, prod, tau
from sys import version

from quartic_trace_ratio import jacobi, trace


def coordinate(r):
    for w in range(2, isqrt(r)+1, 2):
        u = isqrt(r-w*w)
        if u*u+w*w == r:
            return u if (2*u+r+1) % 8 == 0 else -u  # -2C = r+1 mod 8
    raise ValueError(r)


def pool(k):
    selected = []
    r = 21
    while len(selected) < k:
        if all(r % d for d in range(3, isqrt(r)+1, 2)):
            c = coordinate(r)
            if 4*c*c >= r:
                selected.append((r, c))
        r += 4
    return selected


def odd_factors(h):
    out = []
    d = 3
    while d*d <= h:
        parity = 0
        while h % d == 0:
            h //= d
            parity ^= 1
        if parity:
            out.append(d)
        d += 2
    if h > 1:
        out.append(h)
    return out


def even_side(rs):
    k = len(rs)
    rows = [0]*k
    for i, r in enumerate(rs):
        for j in range(i):
            if jacobi(r, rs[j]) == -1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
    for i, row in enumerate(rows):
        if row.bit_count() & 1:
            rows[i] ^= 1 << i | 1 << k
    pivots = {}
    mask = (1 << k)-1
    for row in rows:
        while row & mask:
            j = ((row & mask) & -row).bit_length()-1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
        else:
            assert row == 0
    x = 1 << k
    for j, row in sorted(pivots.items(), reverse=True):
        if (row & x).bit_count() & 1:
            x |= 1 << j
    color = (x & mask).bit_count()*2 >= k
    return [r for i, r in enumerate(rs) if bool(x & (1 << i)) == color]


def build(n, primes):
    for r, _ in primes:
        if n % r == 0:
            return r
    for t in range(1, 16*primes[-1][0]+1):
        hstar = 4*t*t+1
        good = [r for r,c in primes if c*jacobi(n*hstar, r) > 0]
        if 3*len(good) >= len(primes):
            break
    else:
        raise AssertionError('no correcting multiplier')
    hs = odd_factors(hstar)
    for s in hs:
        if n % s == 0:
            return s
    vs = even_side(good)
    assert 6*len(vs) >= len(primes) and not set(vs).intersection(hs)
    pad = prod(hs)*prod(vs)
    assert all(coordinate(r)*jacobi(n*(pad//r), r) > 0 for r in vs)
    return hs+vs, pad


def local_mean(r, u):
    return 1 + D(coordinate(r)*jacobi(u, r))/D(r).sqrt()


def direct(m, count, v):
    roots = [exp(1j*tau*t/m) for t in range(m)]
    total = sum(jacobi(x, m)*roots[v*x*x % m] for x in range(m))
    return abs(total)**2 / (2**count*m)


def decode(n, z):
    beta = Fraction(2*z/D(n).sqrt())
    gamma = Fraction((z-n)**2/n)
    num, den = beta.as_integer_ratio()
    h0, h1, s0, s1 = 0, 1, 1, 0
    while s1*s1 <= 16*n:
        a, rem = divmod(num, den)
        num, den = den, rem
        h0, h1 = h1, a*h1+h0
        s0, s1 = s1, a*s1+s0
    j = round(s1*gamma)
    b = j*pow(h1, -1, s1) % s1
    if 2*b > s1:
        b -= s1
    d = (j-b*h1)//s1 + b*b
    discr = d*d-4*n*b*b
    root = isqrt(discr)
    assert root*root == discr
    factor = gcd((d+root)//2, n)
    assert 1 < factor < n
    return factor


if __name__ == '__main__':
    print('Python', version.split()[0])
    n, p0 = 65, 17*29
    g0 = prod(local_mean(r, n*(p0//r)) for r in (17,29))
    assert abs(direct(n*p0, 4, 1) - float(g0)*direct(n, 2, pow(p0, -1, n))) < 1e-8
    n = 221
    primes = pool(128*n.bit_length())
    assert all(2*c == trace(r,1) for r,c in primes[:12])
    assert build(85, primes) == 5
    rs, pad = build(n, primes)
    with localcontext() as ctx:
        ctx.prec = len(rs)+100
        gain = prod(local_mean(r, n*(pad//r)) for r in rs)
        assert gain > 2**40*n**4
        # Factor-supplied finite oracle only; construction and decoder do not use 13 or 17.
        target = local_mean(13, 17*pad)*local_mean(17, 13*pad)
        results = []
        for mode in (ROUND_FLOOR, ROUND_CEILING):
            y = (gain*target).to_integral_value(rounding=mode)
            z = D(n)*y/gain
            assert abs(z-D(n)*target) < D(2)**-32/D(n)**3
            results.append(decode(n, z))
        print(f'N=221 pool={len(primes)} pad_primes={len(rs)} pad_bits={pad.bit_length()} gain_bits={int(gain).bit_length()} gcds={results}')
    print('direct CRT and shared-pad divisor controls passed')
