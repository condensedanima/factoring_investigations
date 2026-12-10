"""Exact controls for log/2026-12-08-rademacher-winding.md. Run without arguments."""
from fractions import Fraction
from math import gcd, isqrt, prod
from platform import python_version

from sympy import jacobi_symbol

from compact_infrastructure import Row, lift_square, multiply
from compact_infrastructure_power import qfloor, wgauss


def mul(d, a, b, c, f):
    return a*c+d*b*f, a*f+b*c


def positive(d, a, b):
    """Sign of the nonzero first embedding, without an approximation."""
    if a*b >= 0:
        return a+b > 0
    return (a*a > d*b*b) == (a > 0)


def path(d, k):
    """Record one small integral numerator and exact divisor per binary digit."""
    u = isqrt(4*d)+1
    u += (u-d) % 2 == 0
    if (g := gcd(u, d)) > 1:
        raise ArithmeticError(f'seed gcd: {g}')
    m = u*u-d
    grid = 1 << (d.bit_length()+k.bit_length()+12)
    seed = Row(m*m, lift_square(d, m, u % m), m % d), grid
    state = Row(1, 0, 1), grid

    def join(left, right):
        r, a = left
        s, b = right
        raw = multiply(d, d, r, s)
        content = gcd(r.e, s.e, r.h+s.h)
        h, l, v = abs(raw.e), a*b, grid*grid
        (x, y), (z, t) = wgauss(d, h, raw.h, l, v)
        norm = x*x-d*y*y
        e = norm//raw.e
        slope = (x*t-y*z)//h*((x*z-d*y*t)//h) % abs(e)
        w = x*pow(raw.w, -1, d) % d
        if gcd(w, d) > 1:
            raise ArithmeticError(f'earlier gcd: {gcd(w, d)}')
        a = qfloor(grid*l*(x*x+d*y*y), grid*l*2*x*y, d)//(v*abs(norm))
        return (Row(e, slope, w), a), (x, -y, content*h)

    steps = []
    for bit in bin(k)[2:]:
        state, (a, b, div) = join(state, state)
        if bit == '1':
            state, (c, f, div2) = join(state, seed)
            a, b = mul(d, a, b, c, f)
            a, b = mul(d, a, b, u*u+d, 2*u)
            div *= div2
        if not positive(d, a, b):
            a, b = -a, -b
        g = gcd(a, b, div)
        steps.append((a//g, b//g, div//g))
    return state[0], steps


def evaluate(d, steps, modulus=0):
    """Zero modulus requests literal expansion, used only as a control."""
    guard = modulus*prod(m for _, _, m in steps)
    x, y = 1, 0
    for a, b, m in steps:
        x, y = mul(d, a, b, *mul(d, x, y, x, y))
        if guard:
            x, y = x % guard, y % guard
        assert x % m == y % m == 0
        x, y, guard = x//m, y//m, guard//m
    return x, y


def jac(a, b):
    return int(jacobi_symbol(a, b))


def spin(x, y):
    return jac(y, abs(x)) if x % 2 else jac(x, abs(y))


def square_spin(d, a, b):
    # a,b represent positive primitive coordinates modulo 8d (d=1 mod 4).
    j = jac(a, d)
    if a*b % 2 == 0:
        return j*(jac(2, d) if a % 2 == 0 else 1)
    u = (a*a+d*b*b)//2
    return j*jac(2, a*b % 8)*(-1)**(((a*b-1)//2*((u-1)//2)) % 2)


def forms_bound(d, a, b):
    """Bound row coefficients throughout a triangular factorization of C(a+b√d)."""
    x, z, y, w = a, d*b, b, a
    bound = 1
    while y:
        q = x//y
        x, z, y, w = y, w, x-q*y, z-q*w
        bound *= 1+abs(q)
    return bound*(1+abs(x))*(1+abs(z))*(1+abs(w))


def surrogate(d, u, v, modulus, bound):
    """A primitive lift in the same real sign chamber and residue class."""
    y = v % modulus or modulus
    t = y
    while (g := gcd(t, modulus)) > 1:
        t //= g
    x = u % modulus + modulus*((1-u % modulus)*pow(modulus, -1, t) % t)
    h = 8*(d+1)*bound*bound
    s = isqrt(d*h*h)
    k = modulus*abs(x*h-y*s)
    return x+k*s, y+k*h


def frame(d, row, x, y):
    h = abs(row.e)
    sign = 1 if row.e > 0 else -1
    a, b = x-row.h*y, d*y-row.h*x
    assert a % h == b % h == 0
    return sign*(a//h), sign*(b//h), y, x


def eta_mod24(a, b, c, d, lower_spin):
    # Input spin prefers denominator d when d odd. Actual c,d are positive.
    value = (a+d)*c-b*d*(c*c-1)
    if c % 2:
        if d % 2 and c % 4 == d % 4 == 3:
            lower_spin = -lower_spin
        value -= 3*c
    else:
        value += 3*d-3-3*c*d
    return (value+12*(lower_spin == -1)) % 24


def compact(d, k, row, steps):
    a, b, _ = steps[-1]
    det = abs(a*a-d*b*b)
    mod = 8*det*det
    bound = forms_bound(d, a, b)
    if k//2 <= 4*(bound.bit_length()+d.bit_length()+5):
        x, y = evaluate(d, steps)
        assert min(x, y) > 0
        return eta_mod24(*frame(d, row, x, y), spin(x, y))
    old_x, old_y = evaluate(d, steps[:-1], 2*mod*d)
    u, v = old_x*old_x+d*old_y*old_y, 2*old_x*old_y
    g = 2 if old_x*old_y % 2 else 1
    sx, sy = surrogate(d, u//g, v//g, mod, bound)
    tx, ty = mul(d, a, b, sx, sy)
    g = gcd(tx, ty)
    j = square_spin(d, old_x, old_y)*spin(sx, sy)*spin(tx//g, ty//g)
    x, y = evaluate(d, steps, 24*abs(row.e))
    return eta_mod24(*frame(d, row, x, y), j)


def dedekind12(h, k):
    v, sign, h = Fraction(), 1, h % k
    while h:
        v += sign*(Fraction(h, k)+Fraction(k, h)+Fraction(1, h*k)-3)
        k, h, sign = h, k % h, -sign
    assert k == 1
    return v


def argument(a, b, c, d):
    assert a*d-b*c == 1 and c > 0
    v = Fraction(a+d, c)-dedekind12(d, c)-3
    assert v.denominator == 1
    return int(v)


def pell(d):
    m, s, a = 0, 1, isqrt(d)
    p0, p1, q0, q1 = 0, 1, 1, 0
    while True:
        p0, p1, q0, q1 = p1, a*p1+p0, q1, a*q1+q0
        if p1*p1-d*q1*q1 == 1:
            return p1, q1
        m = s*a-m
        s = (d-m*m)//s
        a = (isqrt(d)+m)//s


def controls():
    count = skipped = 0
    for d in (77, 989, 1541, 2369, 2461, 3953, 4309, 6313):
        x, y = pell(d)
        period = argument(x, d*y, y, x)
        assert period % 12 == 6
        for k in (512, 733, 1024, 1025):
            try:
                row, steps = path(d, k)
            except ArithmeticError:
                skipped += 1
                continue
            a, b = evaluate(d, steps)
            direct = argument(*frame(d, row, a, b))
            assert compact(d, k, row, steps) == direct % 24
            c, f = mul(d, a, b, x, y)
            assert argument(*frame(d, row, c, f)) == direct+period
            count += 1
    print('Expanded comparisons:', count, 'earlier gcds:', skipped)
    d, k = 3953, 2**80+14
    row, steps = path(d, k)
    x, y = pell(d)
    period = argument(x, d*y, y, x)
    marks = []
    for j in range(4):
        marks.append(compact(d, k, row, steps))
        assert (marks[-1]-marks[0]-j*period) % 24 == 0
        a, b, m = steps[-1]
        steps[-1] = *mul(d, a, b, x, y), m
    print('D, k, signed norm, four eta marks:', d, k, row.e, marks)
    row, steps = path(437, 6)
    x, y = pell(437)
    mark = argument(*frame(437, row, *evaluate(437, steps))) % 24
    assert (row.e, row.w, mark) == (4, 2, argument(x, 437*y, y, x) % 24)
    assert argument(83, 944, 8, 91) == 18  # Maximal order of Q(sqrt(473)).
    x, y = pell(473)
    assert argument(x, 473*y, y, x) == 42
    print('Python', python_version())


if __name__ == '__main__':
    controls()
