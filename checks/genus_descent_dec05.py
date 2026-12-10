"""Exact finite checks for log/2026-12-05-genus-descent.md; CPython 3.14.8, stdlib.

Run: python3 checks/genus_descent_dec05.py
Inputs below are fixed. For each full P1(F_p) x P1(F_q), exactly p+q
parameters must flip at one prime. Every short halving lift must keep the given
root. The CRT height check must find a planted square in every row satisfying
its strict lattice inequality; it checks that inequality, not an asymptotic rate.
"""

from math import gcd, isqrt


def primitive(*v):
    g = gcd(*v)
    return tuple(t // g for t in v)


def crt(a, m, b, n):
    return a + m * ((b - a) * pow(m, -1, n) % n)


def p1(p):
    return [(v, 1) for v in range(p)] + [(1, 0)]


def parameters(p, q):
    for a, b in p1(p):
        for c, d in p1(q):
            yield primitive(crt(a, p, c, q), crt(b, p, d, q))


def gauss(v, w, d):
    def inner(a, b):
        return a[0] * b[0] + d * a[1] * b[1]

    while True:
        if inner(v, v) > inner(w, w):
            v, w = w, v
        length, dot = inner(v, v), inner(v, w)
        if 2 * abs(dot) <= length:
            return v
        k = (2 * dot + length) // (2 * length)
        w = w[0] - k * v[0], w[1] - k * v[1]


def flip_support(N, d, u, triple):
    X, S, Y = primitive(*triple)
    assert X * X - d * S * S == N * Y * Y and gcd(S, N) == 1
    root = X * pow(S, -1, N) % N
    return gcd(root + u, N)


def legendre():
    p, q, d, u, a, b = 7, 13, 30, 11, -36, 5
    N = p * q
    m = (a * a - d * b * b) // N
    assert m == 6 and (a - u * b) % N == 0
    # Child seed from the original (X,S,Y)=(u,1,1).
    x0, y0 = (a * u - d * b) // N, (a - b * u) // N
    assert x0 * x0 - d * y0 * y0 == m
    mixed = 0
    for U, V in parameters(p, q):
        T, H = U * U + d * V * V, 2 * U * V
        x, y, z = primitive(x0 * T + d * y0 * H, y0 * T + x0 * H, U * U - d * V * V)
        assert x * x - d * y * y == m * z * z
        flips = gcd(x + u * y, N)
        assert flips == flip_support(N, d, u, (a * x + d * b * y, b * x + a * y, m * z))
        mixed += 1 < flips < N
    assert mixed == p + q
    print(f'Legendre N={N}, d={d}, m={m}: mixed {mixed}/{(p+1)*(q+1)}')


def halving(p, q, u):
    # S has columns A=(h,u,k), B=(0,1,0), C=(c1,0,c3). Each is a
    # genuine integral BS completion/reduction certificate, not a simulation
    # of the full group algorithm. Different h select all odd CRT signs.
    N, d = p * q, u * u - p * q
    assert abs(d) == 30
    roots = set()
    for h in (1, 3, 5, 15):
        k = (d // 2) // h
        c1 = -pow(k, -1, h) % h if h != 1 else 0
        c3 = (1 + k * c1) // h
        assert h * c3 - k * c1 == 1
        delta = -d
        n = (h - delta * c1) // h
        m = -n * u
        assert n * k + delta * c3 == -k and (m * m - N) % d == 0
        roots.add(m % abs(d))

        def point(U, V):
            x = -2 * U * V
            y = -h * U * U + 2 * u * U * V - 2 * k * V * V
            z = h * U * U - 2 * k * V * V
            assert N * x * x + 2 * u * x * y + y * y == z * z
            assert z - (m * x - n * y) == delta * (c1 * U * U + 2 * c3 * V * V)
            return x, y, z

        mixed = 0
        for U, V in parameters(p, q):
            x, y, z = primitive(*point(U, V))
            flips = gcd(y, N)
            assert flips == flip_support(N, d, u, (N * x + u * y, y, z))
            mixed += 1 < flips < N
        assert mixed == p + q
        # Ramified primes in the completion, rather than the primes of N.
        ramified_mixed = 0
        for U, V in parameters(3, 5):
            raw = point(U, V)
            x, y, z = primitive(*raw)
            assert gcd(z, 15) == 1
            flips = gcd(z + m * x - n * y, 15)
            assert flips == gcd(raw[2], 15)
            ramified_mixed += 1 < flips < 15
        assert ramified_mixed == 3 + 5
        X, Y = gauss((h, 0), (0, 1), abs(d))
        raw = point(X // h, Y)
        assert 0 < 3 * raw[2] ** 2 <= 4 * abs(d)
        x, y, z = primitive(*raw)
        assert flip_support(N, d, u, (N * x + u * y, y, z)) == 1
    assert len(roots) == 4
    print(f'Halving N={N}, d={d}: roots {sorted(roots)}, each mixed {mixed}/{(p+1)*(q+1)}; all short lifts planted')


def complement(a, b):
    """Second column of an SL2 matrix with primitive first column (a,b)."""
    if a:
        v = -pow(b, -1, abs(a)) % abs(a) if abs(a) > 1 else 0
        return v, (1 + b*v) // a
    return -b, 0


def polar(form, a, b, c, d):
    A, B, C = form  # conventional middle coefficient is 2B
    return A*a*c + B*(a*d+b*c) + C*b*d


def reduced(form):
    a, b, c = form
    disc = b*b - a*c
    assert disc < 0 and a > 0
    while True:
        b += a * ((a - 2*b) // (2*a))
        c = (b*b - disc) // a
        if a <= c:
            return a, abs(b) if a == c else b, c
        a, b = c, -b


def known_halves():
    # A=(1,t,0), B=(0,s,1), C=(0,-1,0), W=(t,-1,s), m0=t,n0=s.
    # The last two forms are indefinite; no real class-cycle search is used.
    cases = ((3, 13), (8, 9), (-3, 15), (1, -32))
    tested = definite = 0
    signed_contents = set()
    for t, s in cases:
        D0 = 1 - 2*t*s
        N = abs(D0)
        assert N in (77, 143, 91, 65)
        Q = t*t, t*s-1, s*s
        P = (t, -1, 2*s) if t % 2 else (s, 1, 2*t)
        for U in range(-4, 5):
            for V in range(-4, 5):
                if gcd(U, V) != 1:
                    continue
                if t % 2:
                    I, J = U*U-2*s*U*V, 2*t*U*V-2*V*V
                else:
                    I, J = 2*s*U*V+2*V*V, -U*U-2*t*U*V
                z = polar(P, U, V, U, V)
                assert polar(Q, I, J, I, J) == z*z
                k = gcd(I, J, z) * (1 if z > 0 else -1)
                i, j, z0 = I//k, J//k, z//k
                if gcd(z0, 2*N) != 1 or (t*i - s*j - z0) % N:
                    continue
                assert abs(k) in (1, 2) and (abs(k) == 1 or D0 % 4 == 3)
                v, w = complement(i, j)
                b0 = polar(Q, i, j, v, w)
                v, w = complement(U, V)
                b1 = polar(P, U, V, v, w)
                assert (b1-b0) % z0 == 0
                if D0 < 0:
                    # Product of the explicit half by 1 or the ramified ideal at 2.
                    b = b0 + (z0 if k == 2 and b0 % 2 == 0 else 0)
                    lead = k*z0
                    assert (b*b-D0) % lead == 0
                    assert reduced(P) == reduced((lead, b, (b*b-D0)//lead))
                    definite += 1
                tested += 1
                signed_contents.add(k)
    assert signed_contents == {-2, -1, 1, 2}
    print(f'Known-half comparison: {tested} primitive same-certificate points, {definite} definite class comparisons; contents {sorted(signed_contents)}')


def auxiliary_translates():
    count = 0
    for N, d, u in ((7*67, 15, 22), (17*47, -15, 28)):
        # Multiply (u+sqrt(d)) by (2+sqrt(d))^2 for a nontrivial odd S.
        X, S, Y = u*(4+d)+4*d, (4+d)+4*u, 4-d
        assert X*X-d*S*S == N*Y*Y and gcd(X, S, Y) == 1
        assert gcd(S, 2*N) == gcd(Y, d) == 1
        b = X * pow(Y, -1, abs(d)) % abs(d)

        def known_middle(bp, e):
            i, j, s0 = e*(X-bp*Y)//d, e*Y, e*S
            assert d*i+bp*j == e*X and gcd(i, j) == 1
            form = d, bp, (bp*bp-N)//d
            assert polar(form, i, j, i, j) == s0*s0
            v, w = complement(i, j)
            return polar(form, i, j, v, w)

        b0 = known_middle(b, 1)
        for e in (1, 3, 5, 15):
            bp = next(v for v in range(15) if (v+b) % e == (v-b) % (15//e) == 0)
            b1 = known_middle(bp, e)
            gens = ((e*S, 0), (e*b0, e), (-b*S, S), (N-b*b0, b0-b))
            assert all((x-b1*y) % (e*S) == 0 for x, y in gens)
            assert gcd(*(x*v-y*u1 for x, y in gens for u1, v in gens)) == e*S
            count += 1
    print(f'Auxiliary sign changes: {count} exact integral ideal products for d=+15,-15')


def squarefree(t):
    k, d, f = abs(t), 1 if t > 0 else -1, 1
    l = 2
    while l * l <= k:
        e = 0
        while k % l == 0:
            k //= l
            e += 1
        f *= l ** (e // 2)
        if e % 2:
            d *= l
        l += 1 if l == 2 else 2
    return d * k, f


def lift(N, l, power):
    a = next(v for v in range(1, l) if (v*v - N) % l == 0)
    m = l
    while m < power:
        a += (-((a*a - N) // m) * pow(2*a, -1, l) % l) * m
        m *= l
    assert m == power and (a*a-N) % m == 0
    return a


def planted_height():
    N = 1000003 * 1000033
    split = [l for l in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
             if pow(N, (l-1)//2, l) == 1]
    hits = 0
    for l, t in zip(split, split[1:]):
        P, Q = l*l, t*t
        while (P * Q) ** 2 <= 4 * N:
            P *= l*l
        M, s = P * Q, isqrt(P * Q)
        for sign in (1, -1):
            r = crt(lift(N, l, P), P, sign * lift(N, t, Q), Q)
            X, Y = gauss((M, 0), (r, 1), N)
            R, rem = divmod(X*X - N*Y*Y, M)
            assert rem == 0 and R and Y and 3 * R*R <= 4 * N
            assert gcd(X*s, N) == 1
            d, f = squarefree(R)
            assert R == d * f*f
            if d == 1:
                continue
            B = s * f
            U = X * pow(B, -1, N) % N
            a, b = gauss((N, 0), (U, 1), abs(d))
            m, rem = divmod(a*a - d*b*b, N)
            assert rem == 0 and 3 * m*m <= 4 * abs(d)
            if (X*X + abs(d)*B*B)**2 >= N*N*abs(d):
                continue
            g = gcd(X, B)
            assert a * B == b * X and abs(b * g) == B
            assert Y % g == 0 and m == (Y // g)**2
            hits += 1
    assert hits
    print(f'CRT height: N={N}, {hits} strict-determinant rows; every second cofactor is the planted square')


if __name__ == '__main__':
    legendre()
    halving(7, 13, 11)
    halving(17, 23, 19)
    known_halves()
    auxiliary_translates()
    planted_height()
