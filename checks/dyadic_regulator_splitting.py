"""Finite controls for log/2026-12-06-dyadic-regulator-splitting.md.

Run: python3 checks/dyadic_regulator_splitting.py (Python >= 3.11, stdlib).
Two actual quadratic fields test the extractor *after* valuation cancellation.
They do not test existence of smooth relations in the source schedule. The
projector must split 29*61, and the separate Hensel control must recover 62.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import gcd, prod
import sys


ONE = (1, 0)
GEN = (0, 1)


def mul(s, x, y, modulus=None):
    # Z[t] with t^2 = s*t+1.
    a, b = x
    c, d = y
    u, v = a*c + b*d, a*d + b*c + s*b*d
    return (u, v) if modulus is None else (u % modulus, v % modulus)


def power(s, x, e, modulus=None):
    if e < 0:
        a, b = x
        norm = a*(a+s*b) - b*b
        assert abs(norm) == 1
        x, e = ((a+s*b)*norm, -b*norm), -e
    z = ONE
    while e:
        if e & 1:
            z = mul(s, z, x, modulus)
        x, e = mul(s, x, x, modulus), e >> 1
    return z


def neg(x):
    return -x[0], -x[1]


def projected_log(s, x, bits):
    mod = 1 << bits
    guard_mod = mod << bits.bit_length()
    a, b = power(s, x, 4*(2**2-1), guard_mod)
    y = ((a-1) % guard_mod, b)
    assert all(c % 4 == 0 for c in y)
    term, answer = ONE, 0
    for j in range(1, bits+1):
        term = mul(s, term, y, guard_mod)
        two = j & -j
        assert term[1] % two == 0
        sign = 1 if j % 2 else -1
        answer += sign*(term[1]//two)*pow(j//two, -1, mod)
    return answer % mod  # drop the rational coordinate


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def determinant(v, w):
    return v[0]*w[1] - w[0]*v[1]


def field_root(s, gens, exps, K):
    """Try both embedding signs separately; accept only the exact square chain."""
    assert all(0 <= e < 1 << K for e in exps)
    with localcontext() as ctx:
        ctx.prec = 140
        disc = Decimal(s*s+4).sqrt()
        roots = [(s+disc)/2, (s-disc)/2]
        images = [[a+b*r for a, b in gens] for r in roots]
        logs = [[abs(x).ln() for x in xs] for xs in images]
        assert all(sum(e for x, e in zip(xs, exps) if x < 0) % 2 == 0 for xs in images)

        def candidate(level, signs):
            m = 1 << (K-level)
            vals = []
            for h in range(2):
                sign = signs[h] if not level else (-1)**(sum(
                    e//m for x, e in zip(images[h], exps) if x < 0) % 2)
                vals.append(sign*(sum(x*(e % m) for x, e in zip(logs[h], exps))/m).exp())
            t0, t1 = round(sum(vals)), round(sum(a*b for a, b in zip(vals, roots)))
            det = s*s+4
            return (Fraction((s*s+2)*t0-s*t1, det), Fraction(2*t1-s*t0, det))

        for signs in product((1, -1), repeat=2):
            first = current = candidate(0, signs)
            for j in range(K):
                rhs = nxt = candidate(j+1, signs)
                for g, e in zip(gens, exps):
                    if (e >> (K-j-1)) & 1:
                        rhs = mul(s, rhs, g)
                if mul(s, current, current) != rhs:
                    break
                current = nxt
            else:
                if current == ONE:
                    return first, signs
    raise ArithmeticError('no verified field root')


def quadratic_certificate():
    N, ell, E0 = 29*61, 19, 6
    n = N.bit_length()
    shape, at = (1, 3), (227, 330)
    free = ((4, 36, 8), (-2, -12, 44))  # fixture only: target and two kernel units
    units = [[neg(power(s, GEN, row[0])), *(power(s, GEN, e) for e in row[1:])]
             for s, row in zip(shape, free)]

    def image(x, r):
        return int((x[0]+x[1]*r).numerator * pow((x[0]+x[1]*r).denominator, -1, N) % N)

    for s, r in zip(shape, at):
        assert (r*r-s*r-1) % N == 0 and gcd(2*r-s, N) == 1
        a0, a = (0, -1), (2, -1)
        ratio = mul(s, a, power(s, a0, -1))
        assert (projected_log(s, a, 37)-projected_log(s, a0, 37)
                - projected_log(s, ratio, 37)) % (1 << 37) == 0
    for j in range(3):
        x, y = (image(row[j], r) for row, r in zip(units, at))
        assert x == y*(pow(ell, E0, N) if j == 0 else 1) % N

    def columns(bits):
        return [tuple(projected_log(s, row[j], bits) for s, row in zip(shape, units))
                for j in range(3)]

    _, b, c = columns(64)
    det = determinant(b, c) % (1 << 64)
    t = valuation(det)
    _, b_low, c_low = columns(t)
    assert determinant(b_low, c_low) % (1 << t) == 0  # precision cap must reject
    e = valuation(E0)
    k = t+e+n
    a, b, c = columns(k+t)
    det = determinant(b, c) % (1 << (k+t))
    assert valuation(det) == t
    inv = pow(det >> t, -1, 1 << k)
    z = [d*inv % (1 << k) for d in (determinant(neg(a), c), determinant(b, neg(a)))]
    for row in free:  # independent cross-check, not used to find z or the roots
        assert ((row[0] << t) + row[1]*z[0]+row[2]*z[1]) % (1 << k) == 0
    exps = [1 << (t+1), 2*z[0], 2*z[1]]
    field = [field_root(s, row, exps, k+1) for s, row in zip(shape, units)]
    u = (E0 >> e) % (1 << n)
    h = image(field[0][0], at[0])*pow(image(field[1][0], at[1]), -1, N) % N
    assert pow(h, 1 << (k+1), N) == pow(ell, u << (t+1+e), N)
    w = pow(ell, u, N)*pow(h, -(1 << n), N) % N
    v = pow(u, -1, 1 << n)
    pi, y = pow(w, v, N), pow(h, v, N)*pow(ell, -((u*v-1) >> n), N) % N
    assert pow(pi, 1 << n, N) == 1 and pi*pow(y, 1 << n, N) % N == ell
    g = next(g for j in range(n+1) if 1 < (g := gcd(pow(pi, 1 << j, N)-1, N)) < N)
    assert N % g == 0
    print(f'N={N} ell={ell} t={t} k={k} cramer={z} signs={[ss for _, ss in field]}')
    print(f'projector={pi} root_of_odd_part={y} gcd={g}')


def bad_denominator():
    # z^3-7z+3=0, eta=z^2-z, z=(-eta^2+8eta+6)/9.
    N, x, D = 99, 20, 9
    P = lambda a: a**3-14*a*a+33*a+9
    derivative = lambda a: 3*a*a-28*a+33
    A = lambda a: -a*a+8*a+6
    assert gcd(91449, N) > 1 and gcd(derivative(x), N) == 1 and P(x) % N == 0
    xx = (x-P(x)*pow(derivative(x), -1, N*N)) % (N*N)
    v = A(xx) % (N*D)
    assert P(xx) % (N*N) == 0 and v % D == 0
    z = v//D
    assert z == 62 and (z**3-7*z+3) % N == 0 and (z*z-z) % N == x
    assert A(x)//D % N != z  # ordinary division at the unlifted point is wrong
    print(f'discriminant=91449 N={N} lifted_evaluation={z}')


def heights_control():
    # Count in the actual unit group, including non-squarefree moduli.
    for prime_powers in ((3, 5), (9, 5), (5, 17), (7, 11, 19), (9, 25, 7)):
        primes = [next(p for p in range(2, q+1) if q % p == 0) for q in prime_powers]
        N = prod(prime_powers)
        s = [valuation(p-1) for p in primes]
        def height(a, p, e):
            u, h = pow(a, (p-1) >> e, p), 0
            while u != 1:
                u, h = u*u % p, h+1
            return h
        hs = [tuple(height(a, p, e) for p, e in zip(primes, s))
              for a in range(N) if gcd(a, N) == 1]
        count = sum(len(set(row)) == 1 for row in hs)
        numerator = 1+((1 << (len(s)*min(s)))-1)//((1 << len(s))-1)
        assert Fraction(count, len(hs)) == Fraction(numerator, 1 << sum(s))
    print('exact height fractions: 5 CRT moduli')


if __name__ == '__main__':
    print('Python', sys.version.split()[0])
    quadratic_certificate()
    bad_denominator()
    heights_control()
    root, signs = field_root(1, [power(1, GEN, 8)], [1], 3)
    assert signs == (1, -1) and power(1, root, 8) == power(1, GEN, 8)
    print('mixed real signs required:', signs)
