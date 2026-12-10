"""Independent principal-cycle controls. Run: python3 checks/principal_cycle_control.py

Standard library only. The factor searches take N, not its prime factors.
Expected splits: 83 at CF index 3 for 12367; 13 from two joins for 4667.
"""
from itertools import combinations
from math import gcd, isqrt
from platform import python_version


def cf(n, count):
    a0 = isqrt(n)
    m, d, a = 0, 1, a0
    p0, p, q0, q = 0, 1, 1, 0
    for j in range(count):
        p0, p, q0, q = p, a*p+p0, q, a*q+q0
        yield j, (p, q), p*p-n*q*q
        m = d*a-m
        d = (n-m*m)//d
        a = (a0+m)//d


def bar(z):
    return z[0], -z[1]


def mul(n, z, w):
    a, b = z
    c, d = w
    return a*c+n*b*d, a*d+b*c


def norm(n, z):
    a, b = z
    return a*a-n*b*b


def quotient(n, z, w):
    a, b = mul(n, z, bar(w))
    e = norm(n, w)
    assert a % e == b % e == 0
    return a//e, b//e


def h(n, z):
    a, b = z
    m = abs(norm(n, z))
    return a*pow(b, -1, m) % m


def aligned(n, z):
    m, r = abs(norm(n, z)), h(n, z)
    return bar(z) if 2*r > m else z


def raw(n, z, w):
    a, b = abs(norm(n, z)), abs(norm(n, w))
    assert gcd(a, b) == 1 and 3*(a*b)**2 > 4*n
    r = h(n, z)
    v = r+a*((h(n, w)-r)*pow(a, -1, b) % b)
    x, y, u, t = a*b, 0, v, 1
    while True:
        L, K = x*x+n*y*y, u*u+n*t*t
        if L > K:
            x, y, u, t = u, t, x, y
            L = K
        dot = x*u+n*y*t
        if 2*abs(dot) <= L:
            return x, y
        k = (2*dot+L)//(2*L)
        u, t = u-k*x, t-k*y


def cf_control(n):
    seen, square, repeat = {}, None, None
    for j, z, e in cf(n, n.bit_length()):
        if e > 0 and (c := isqrt(e))**2 == e:
            g = gcd(z[0]-c, n)
            if 1 < g < n and square is None:
                square = j, z, c, g
        for i, old in seen.get(e, ()):
            g = gcd(z[0]-old[0], n)
            if 1 < g < n and repeat is None:
                repeat = i, j, old, z, e, g
        seen.setdefault(e, []).append((j, z))
    return square, repeat


def fold(n, z, w):
    m = abs(norm(n, z))
    assert norm(n, z) == norm(n, w) and gcd(m, n) == 1
    out = []
    for w1 in (w, bar(w)):
        a, b = mul(n, z, w1)
        c = gcd(a, b)
        assert c == gcd(m, h(n, z)+h(n, w1)) and m % c == 0
        v = a//c, b//c
        s = m//c
        assert norm(n, v) == s*s
        assert v[0] % n == z[0]*w[0]*pow(c, -1, n) % n
        out.append((c, v, s, gcd(v[0]-s, n)))
    assert min(r[2]**2 for r in out) <= m
    return out


def mixed_gate(n):
    # A prefix search for two types recovered by the two opposite orientations.
    rows = {}
    for j, z, e in cf(n, n.bit_length()):
        m = abs(e)
        if m <= 2 or gcd(m, n) != 1 or isqrt(m)**2 == m:
            continue
        v = aligned(n, z)
        key = e, h(n, v)
        if key in rows:
            continue
        for oldkey, (i, u) in rows.items():
            b = abs(oldkey[0])
            if gcd(b, m) != 1 or 3*(b*m)**2 <= 4*n:
                continue
            outputs = {}
            for w in (v, bar(v)):
                beta = raw(n, u, w)
                g = quotient(n, beta, mul(n, u, w))
                if abs(norm(n, g)) <= 2:
                    break
                g = aligned(n, g)
                outputs[norm(n, g), h(n, g)] = beta, g
            if outputs.keys() != {oldkey, key}:
                continue
            for k, s in ((oldkey, u), (key, v)):
                beta, new = outputs[k]
                d = gcd(new[0]-s[0], n)
                if 1 < d < n:
                    assert n % d == 0
                    return i, j, u, v, beta, new[0] % n, quotient(n, new, s), d
        rows[key] = j, v
    return None


def triangle(k, steps):
    n = 1681*k*k-116*k+2
    p, q, r = (82*k-3, 2), (205*k-7, 5), (1681*k-58, -41)
    base = p, q, r
    assert tuple(norm(n, z) for z in base) == (1-28*k, 30*k-1, 2)
    beta = mul(n, mul(n, p, q), r)
    assert beta == (-k, 1)
    for u, v in combinations(base, 2):
        assert raw(n, u, v) in (beta, (-beta[0], -beta[1]))
    # Two ordinary seeds suffice: conjugate both to obtain bar(r) in one join.
    b0 = raw(n, bar(p), bar(q))
    if b0 != bar(beta):
        b0 = -b0[0], -b0[1]
    rr = quotient(n, b0, mul(n, bar(p), bar(q)))
    assert rr == bar(r)
    eps = quotient(n, rr, r)
    assert norm(n, eps) == 1 and eps[0] % n == 1
    current = p, q, rr
    powers = [0, 0, 1]
    for _ in range(steps):
        pairs = ((1, 2), (0, 2), (0, 1))
        current = tuple(quotient(n, beta, mul(n, current[i], current[j])) for i, j in pairs)
        powers = [-powers[i]-powers[j] for i, j in pairs]
    for z0, z, d in zip(base, current, powers):
        t = z0
        for _ in range(abs(d)):
            t = mul(n, t, eps if d >= 0 else bar(eps))
        assert t == z
    assert sum(powers) == (-2)**steps
    return n, powers


def main():
    print('Python', python_version())
    n = 12367
    square, repeat = cf_control(n)
    assert square == (3, (2669, 24), 13, 83)
    assert repeat == (2, 8, (556, 5), (228308, 2053), -39, 83)
    _, _, u, v, _, _ = repeat
    other = gcd(u[0]+v[0], n)
    print('CF', n, 'first square', square, 'first mixed repeat', repeat, 'other gcd', other)
    assert other == 149
    folds = fold(n, bar(v), (-u[0], -u[1]))
    print('folded products', folds)
    assert folds == [(3, (2669, -24), 13, 83), (13, (-19529731, 175616), 3, 83)]
    gate = mixed_gate(4667)
    print('two-state gate', gate)
    assert gate == (0, 3, (68, -1), (1298, 19), (-79, -2), 856, (7970158, -116667), 13)
    for k in (1, 47, 361):
        print('triangle', k, triangle(k, 6))


if __name__ == '__main__':
    main()
