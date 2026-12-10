"""Evaluate a raw ideal power at binary index without expanding its modulus.

python3 checks/compact_infrastructure_power.py [N k]
python3 checks/compact_infrastructure_power.py --principal N k
python3 checks/compact_infrastructure_power.py --sample N
A nonunit along the path is reported as a verified divisor, not an inverse.
The choices of the compact evaluation use only N, the radicand, and k.
"""
from math import gcd, isqrt
from platform import python_version
from secrets import randbelow
import sys

from compact_infrastructure import Row, invertible, lift_square, multiply, proper
from paired_label_coupling_dec05 import gauss


def qfloor(a, b, d):
    """floor(a+b*sqrt(d)), d nonsquare."""
    s = isqrt(d*b*b)
    return a+s if b >= 0 else a-s-1


def wgauss(d, m, h, l, s):
    """Exact Gauss comparison for weight l/s on the squared plus embedding."""
    g = gcd(l, s)
    l, s = l//g, s//g
    f, t = l*l+s*s, l*l-s*s

    def dot(v, w):
        a, b = v
        c, e = w
        return f*(a*c+d*b*e), t*(a*e+b*c)

    v, w = (m, 0), (h, 1)
    while True:
        a, b = dot(v, v)
        c, e = dot(w, w)
        if qfloor(c-a, e-b, d) < 0:
            v, w, a, b = w, v, c, e
        c, e = dot(v, w)
        if qfloor(a-2*c, b-2*e, d) >= 0 and qfloor(a+2*c, b+2*e, d) >= 0:
            return v, w
        # floor((2 dot(v,w)+dot(v,v))/(2 dot(v,v))) by conjugation.
        p, q = 2*c+a, 2*e+b
        j = qfloor(p*a-d*q*b, q*a-p*b, d)//(2*(a*a-d*b*b))
        w = w[0]-j*v[0], w[1]-j*v[1]


def evaluate(n, d, k, base):
    """Return (factor, None) or (None, signed row) at the requested raw index."""
    assert k >= 1 and d % n == 0 and isqrt(d)**2 != d
    grid = 1 << (d.bit_length()+k.bit_length()+12)
    seed = base, grid
    state = Row(1, 0, 1), grid

    def join(left, right):
        r, a = left
        s, b = right
        raw = multiply(n, d, r, s)
        m, l, v = abs(raw.e), a*b, grid*grid
        (x, y), (z, t) = wgauss(d, m, raw.h, l, v)
        norm = x*x-d*y*y
        e = norm//raw.e
        det = (x*t-y*z)//m
        h = det*((x*z-d*y*t)//m) % abs(e)
        w = x*pow(raw.w, -1, n) % n
        assert abs(det) == 1 and e*raw.e == norm and 3*e*e <= 4*d
        assert invertible(d, abs(e), h) and (w*w-e) % n == 0
        numerator = grid*l
        weight = qfloor(numerator*(x*x+d*y*y), numerator*2*x*y, d)//(v*abs(norm))
        assert weight > 0
        return Row(e, h, w), weight

    for digit in bin(k)[2:]:
        state = join(state, state)
        if (g := proper(state[0].w, n)):
            return g, None
        if digit == '1':
            state = join(state, seed)
            if (g := proper(state[0].w, n)):
                return g, None
    return None, state[0]


def power(n, d, k):
    assert d % 3 == 1 and n % 3
    return evaluate(n, d, k, Row(9, lift_square(d, 3, 1), 3))


def principal(n, k):
    d = n
    u = isqrt(4*d)+1
    u += (u-d) % 2 == 0
    if (g := proper(u, n)):
        return g, None
    m = u*u-d
    return evaluate(n, d, k, Row(m*m, lift_square(d, m, u % m), m % n))


def square_factor(n, result):
    g, row = result
    if g or row.e <= 0:
        return g
    z = isqrt(row.e)
    if z*z == row.e:
        return proper(row.w-z, n) or proper(row.w+z, n)
    return None


def native(n):
    return n if n % 3 == 1 else 2*n


def controls():
    # Compare to literal raw powers where affordable, without supplying their masks.
    for n in (1009, 12367):
        d, checked = native(n), 0
        for k in range(1, 73):
            result = power(n, d, k)
            if result[0]:
                assert n % result[0] == 0
                continue
            row = result[1]
            m = 3**k
            u, C = 1, 3
            while C < m*m:
                u = lift_square(d, C, u)
                C *= C
            (x, y), _ = gauss(m*m, u % (m*m), d)
            # Check the actual returned direction up to sign on these inputs.
            assert row.e == (x*x-d*y*y)//(m*m)
            assert (row.w*m-x) % n == 0 or (row.w*m+x) % n == 0
            checked += 1
        print('literal comparisons:', n, checked)
    n = 12367
    for k in ((1 << 128)+1, (1 << 128)+5, (1 << 80)+14):
        result = power(n, native(n), k)
        print('binary index:', k, 'result:', result, 'factor:', square_factor(n, result))
    assert result == (None, Row(1, 0, 11621)) and square_factor(n, result) == 83
    print('principal grid:', n, sum(square_factor(n, principal(n, k)) is not None
                                   for k in range(1, 129)), 'out of 128')


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == '--principal':
        n, k = map(int, sys.argv[2:])
        result = principal(n, k)
        print(result, 'factor:', square_factor(n, result))
    elif len(sys.argv) == 3 and sys.argv[1] == '--sample':
        n = int(sys.argv[2])
        k = 1+randbelow(n*n)
        result = principal(n, k)
        print('k:', k, result, 'factor:', square_factor(n, result))
    elif len(sys.argv) == 3:
        n, k = map(int, sys.argv[1:])
        result = power(n, native(n), k)
        print(result, 'factor:', square_factor(n, result))
    else:
        print('Python', python_version())
        controls()
