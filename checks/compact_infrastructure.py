"""Exact controls for log/2026-12-07-compact_infrastructure.md.

python3 checks/compact_infrastructure.py           # arithmetic and public-input controls
python3 checks/compact_infrastructure.py --raw N   # single ternary ideal-power path
python3 checks/compact_infrastructure.py --compact N  # two routes to each fourth power
python3 checks/compact_infrastructure.py --fixture    # regenerate the large test input
The searches use only N. Only --fixture uses SymPy or generates primes.
"""
from dataclasses import dataclass
from math import gcd, isqrt
from platform import python_version
import sys

from paired_label_coupling_dec05 import gauss
from salie_analytic_construction import xgcd


@dataclass(frozen=True, slots=True)
class Row:
    e: int      # signed ideal norm
    h: int      # I=(|e|, h+sqrt(D))
    w: int      # w^2=e mod N


def proper(x, n):
    g = gcd(x, n)
    return g if 1 < g < n else None


def invertible(d, m, h):
    c, r = divmod(h*h-d, m)
    return not r and gcd(m, 2*h, c) == 1


def multiply(n, d, row, other):
    """Product, divided by its rational content; inputs may coincide or overlap."""
    m, h = abs(row.e), row.h
    t, s = abs(other.e), other.h
    assert invertible(d, m, h) and invertible(d, t, s)
    g, i, j = xgcd(m, t)
    c, k, l = xgcd(g, h+s)
    M = (m//c)*(t//c)
    v = ((k*(i*m*s+j*t*h) + l*(h*s+d))//c) % M
    H = (row.e//c)*(other.e//c)
    w = row.w*other.w*pow(c, -1, n) % n
    assert (v*v-d) % M == 0 and (w*w-H) % n == 0
    # Every generator lies on the slope after dividing BOTH coordinates by c.
    for x, y in ((m*t, 0), (m*s, m), (t*h, t), (h*s+d, h+s)):
        assert x % c == y % c == 0 and ((x-v*y)//c) % M == 0
    return Row(H, v, w)


def reduce_row(n, d, row):
    """Use the conjugate of the coideal so this reduction preserves the class."""
    m = abs(row.e)
    (x, y), (z, b) = gauss(m, row.h, d)
    det = (x*b-y*z)//m
    assert abs(det) == 1
    e, rem = divmod(x*x-d*y*y, row.e)
    assert not rem and e and 3*e*e <= 4*d
    j, rem = divmod(x*z-d*y*b, m)
    assert not rem
    h, w = det*j % abs(e), x*pow(row.w, -1, n) % n
    assert invertible(d, abs(e), h) and (w*w-e) % n == 0
    # bar(beta) times each original basis vector, divided by m.
    for a, f in ((x, -y), ((x*row.h-d*y)//m, (x-y*row.h)//m)):
        assert (a-h*f) % abs(e) == 0
    return Row(e, h, w), x, y


def lift_square(d, m, h):
    """Unique simple lift, I^2=(m^2, v+sqrt(D)); m need not be prime."""
    return h + m*((d-h*h)//m*pow(2*h, -1, m) % m)


def ternary_rows(n):
    if n % 3 != 1:
        return
    m, h, cap = 1, 0, n**3
    while (3*m)**10 <= cap:
        # Lift the chosen branch by two ternary digits, from m^2 to (3m)^2.
        for C in (m*m, 3*m*m):
            if C == 1:
                h = 1
            else:
                h += C*((n-h*h)//C*pow(2*h, -1, 3) % 3)
        m *= 3
        if 3*m**4 <= 4*n:
            continue
        out, x, y = reduce_row(n, n, Row(m*m, h, m))
        yield m, out, x, y


def raw_split(n):
    if n % 3 == 0:
        return (3, 0, 0, 0, 0) if n > 3 else None
    s = isqrt(n)
    if s*s == n:
        return (s, 0, 0, 0, 0) if s > 1 else None
    for m, row, x, y in ternary_rows(n):
        if row.e <= 0:
            continue
        t = isqrt(row.e)
        if t*t == row.e:
            g = proper(row.w-t, n) or proper(row.w+t, n)
            if g:
                return g, m, x, y, t
    return None


def compact_split(n):
    """Compare one reduction of I^4 with two reduced squares; retain all masks."""
    s = isqrt(n)
    if s*s == n:
        return ('square input', s) if s > 1 else None
    seeds = [Row(u*u-n, u % abs(u*u-n), u % n) for u in (s, s+1)]
    if n % 3 == 1:
        seeds.append(Row(9, lift_square(n, 3, 1), 3 % n))
    bank = []

    def examine(r):
        g = proper(r.e, n)
        if g:
            return 'norm gcd', g
        if r.e > 0:
            t = isqrt(r.e)
            if t*t == r.e and (g := proper(r.w-t, n)):
                return 'square', g
        for old in bank:
            if (r.e > 0) != (old.e > 0):
                continue
            c = gcd(r.e, old.e)
            a, b = abs(r.e)//c, abs(old.e)//c
            i, j = isqrt(a), isqrt(b)
            if i*i == a and j*j == b and (g := proper(j*r.w-i*old.w, n)):
                return 'square ratio', g
        bank.append(r)
        return None

    for seed in seeds:
        if (g := proper(seed.w, n)):
            return 'initial gcd', g
        if gcd(seed.w, n) != 1:
            continue
        r, seen = seed, set()
        for _ in range(n.bit_length()):
            hit = examine(r)
            if hit:
                return hit
            if (r.e, r.h) in seen:
                break  # the next square uses r.w^2, already fixed by r.e
            seen.add((r.e, r.h))
            rr = multiply(n, n, r, r)
            half, _, _ = reduce_row(n, n, rr)
            direct, _, _ = reduce_row(n, n, multiply(n, n, rr, rr))
            if (hit := examine(half)) or (hit := examine(direct)):
                return hit
            r, _, _ = reduce_row(n, n, multiply(n, n, half, half))
    return None


def fixture():
    # Generating a test input only. These parameters are never passed to raw_split.
    from sympy import isprime, nextprime
    X, a, b, m = 1 << 256, 67, 83, 1
    while m < 16*64**2*isqrt(X):
        m *= 3
    p = int(nextprime(X+12345))
    q = 3*X//2
    q += (a*a*p*pow(b*b, -1, m)-q) % m
    while not isprime(q):
        q += m
    assert q <= 2*X and (a*a*p-b*b*q) % m == 0
    print('public N:', p*q)
    print('control factors:', p, q)
    print('weight certificate:', a, b, 'm:', m)


def winding_control():
    """Expand just the two small principal routes, independently of the masks."""
    n = 12367

    def product(a, b):
        return a[0]*b[0]+n*a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    def square(state):
        r, u = state
        p = multiply(n, n, r, r)
        c = isqrt(r.e**2//p.e)
        a, b = product(u, u)
        assert a % c == b % c == 0
        return p, (a//c, b//c)

    def short(state):
        r, u = state
        p, x, y = reduce_row(n, n, r)
        a, b = product((x, -y), u)
        assert a % r.e == b % r.e == 0
        a, b = a//r.e, b//r.e
        assert a*a-n*b*b == p.e and a % n == p.w
        return p, (a, b)

    seed = Row(-46, 19, 111), (111, 1)
    base = short(square(short(square(seed))))
    middle = square(base)
    left, right = short(middle), short(square(middle))
    a, b = product(left[1], right[1])
    e = left[0].e
    assert e == right[0].e == -47 and (left[0].h+right[0].h) % e == 0
    assert a % e == b % e == 0
    x, y = a//e, b//e
    assert x*x-n*y*y == 1 and proper(x-1, n) == 83
    print('principal rows:', left[0], right[0], 'unit residue:', x % n)


def controls():
    n = 12367
    odd = Row(177, 112, 112)
    even = Row(-22, 17, 3225)
    square = multiply(n, n, odd, odd)
    assert square.e == 177**2 and square.h == lift_square(n, 177, 112)
    assert square.w == 177 and multiply(n, n, odd, Row(177, -112, 112)) == Row(1, 0, 1)
    two = multiply(n, n, even, even)
    assert two.e == 11**2 and two.w == -11 % n
    assert not invertible(5, 2, 1)  # true square has the extra index two here
    print('opaque square:', square, 'ramified-content square:', two)
    # Small prime input: no split. On a class-preserving reduced square its
    # formal ideal exponent doubles, but neither the labels nor masks grow.
    n, row = 1009, Row(9, lift_square(1009, 3, 1), 3)
    for _ in range(160):
        row, _, _ = reduce_row(n, n, multiply(n, n, row, row))
    print('160 reduced squarings:', row)
    for n in (101*107, 12367, 110021):
        print('compact', n, compact_split(n))
    winding_control()
    n = 20111711894913895649361037497308793875204492672094899948377650217559398773507158717714838125015208498784525401998408306331713986456573254730631596072782073
    g, m, x, y, t = raw_split(n)
    assert 1 < g < n and n % g == 0 and 3*m**4 > 4*n
    assert abs(y) == 67*83 and x*x-n*y*y == (m*t)**2
    assert {abs(x-m*t), abs(x+m*t)} == {67**2*g, 83**2*(n//g)}
    print('weighted bits:', n.bit_length(), 'm:', m, 'y:', y, 'factor:', g)


if __name__ == '__main__':
    if sys.argv[1:] == ['--fixture']:
        fixture()
    elif len(sys.argv) == 3 and sys.argv[1] in ('--raw', '--compact'):
        n = int(sys.argv[2])
        print((raw_split if sys.argv[1] == '--raw' else compact_split)(n))
    else:
        print('Python', python_version())
        controls()
