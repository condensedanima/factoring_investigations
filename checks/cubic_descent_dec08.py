"""Cubic descent fixture. Run: python3 checks/cubic_descent_dec08.py (Python 3, stdlib).

Expected: H quartic (1,0,50,8,641), no root mod 11, sole root 11 mod 17;
W quartic (1,0,-122,-216,337), roots 1,5,7,9 mod 11 and 1 mod 17.
The conditional trace check compares exact fiber counts, without any Hasse estimate.
The small known primes are fixture data, not inputs to a proposed factoring test.
"""
from collections import Counter
from itertools import product


def logarithms(p, g):
    return {pow(g, e, p): e % 3 for e in range(p - 1)}


def expand(i, p):
    return [(i % p, 1)] if i % p else [(j, -1) for j in range(1, p)]


def period_invariants():
    l7, l13 = logarithms(7, 3), logarithms(13, 2)
    orbits = [[] for _ in range(3)]
    for a, b in product(range(1, 7), range(1, 13)):
        orbits[(l7[a] - l13[b]) % 3].append((a, b))

    def multiply(i, j):
        coeff = Counter()
        for (a, b), (c, d) in product(orbits[i], orbits[j]):
            for (h, s), (k, t) in product(expand(a + c, 7), expand(b + d, 13)):
                coeff[h, k] += s * t
        result = []
        for orbit in orbits:
            value, = {coeff[v] for v in orbit}
            result.append(value)
        return tuple(result)

    # B0+B1+B2=1; the deck action rotates the three periods.
    b01 = multiply(0, 1)
    assert b01 == (-9, -12, -9)
    by_b2 = [multiply(j, 2) for j in range(3)]
    triple = tuple(sum(b01[j] * by_b2[j][k] for j in range(3)) for k in range(3))
    assert len(set(triple)) == 1
    return 1, sum(b01), triple[0]


def quartic(trace, second, d):
    return 1, 0, -2 * trace, -8 * d, trace * trace - 4 * second


def value(coeff, t):
    result = 0
    for a in coeff:
        result = result * t + a
    return result


def worked_quartics():
    a, b, c = period_invariants()
    assert (a, b, c) == (1, -30, 27)
    # W: w=B0.  H: z=B0+1, w=1, x=z*sigma(z).
    qw = quartic(a * a - 2 * b, b * b - 2 * a * c, c)
    za, zb, zc = a + 3, b + 2 * a + 3, c + b + a + 1
    qh = quartic(zb, zc * za, zc)
    for q, expected in [(qw, [[1, 5, 7, 9], [1]]), (qh, [[], [11]])]:
        roots = [[t for t in range(r) if value(q, t) % r == 0] for r in (11, 17)]
        print(q, 'roots modulo 11, 17:', roots)
        assert roots == expected
    assert qh == (1, 0, 50, 8, 641) and qw == (1, 0, -122, -216, 337)
    assert all((value(qh, t) - (t*t+5*t+7)*(t*t+6*t+2)) % 11 == 0 for t in range(11))


def conditional_traces(r):
    units = range(1, r)
    squares = {x * x % r for x in units}
    chi = [0] + [1 if x in squares else -1 for x in units]
    for d, a in product(units, [(1, 1, 1), (1, 2, 3), (2, 2, 2)]):
        c = a[0] * a[1] * a[2] * d * d % r
        delta = [0] * r
        for x, y in product(units, repeat=2):
            z = d * d * pow(x*y, -1, r) % r
            s = (a[0]*x + a[1]*y + a[2]*z) % r
            # Equal common denominator (r-1)^2 for both probabilities.
            delta[s] += 4 * (x in squares and y in squares) - 1
        for s, count in enumerate(delta):
            cubic_sum = sum(chi[(t*(s-t)**2 - 4*c) % r] for t in units)
            assert count == sum(chi[h] for h in a) * cubic_sum


def worked_twist():
    from math import gcd

    n = 187
    # B_i B_{i+1}=-9-3B_{i+1}; sum B_i=1 gives B_i^2=18+4B_i+3B_{i+1}.
    def mul(a, b):
        d = [a[i]*b[i] for i in range(3)]
        e = [a[i]*b[(i+1) % 3] + a[(i+1) % 3]*b[i] for i in range(3)]
        base = 18*sum(d) - 9*sum(e)
        return tuple((base + 4*d[i] + 3*d[i-1] - 3*e[i-1]) % n for i in range(3))

    # P=(B0+sqrt(2))(B1-sqrt(2))=c+e*sqrt(2); Q=bar(P).
    c, e = (-11, -14, -11), (-1, 1, 0)
    a, b = (1, 1, 1), (0, 0, 0)
    for k in range(1, 13):
        a, b = (tuple((s+2*t) % n for s, t in zip(mul(a, c), mul(b, e))),
                tuple((s+t) % n for s, t in zip(mul(a, e), mul(b, c))))
        if k in (6, 12):
            # P^k-Q^k has zero scalar part; no division and no hidden prime.
            coeff = tuple(2*t % n for t in b)
            g = gcd(n, *coeff)
            print(f'k={k}: beta coefficients {coeff}, gcd {g}')
            assert (coeff, g) == (((7, 12, 88), 1) if k == 6 else ((165, 88, 143), 11))


if __name__ == '__main__':
    worked_quartics()
    worked_twist()
    for prime in (5, 7, 11, 17):
        conditional_traces(prime)
    print('Conditional trace counts agree with the cubic sums.')
