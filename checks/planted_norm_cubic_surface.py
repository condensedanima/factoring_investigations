#!/usr/bin/env python3
"""Exact finite controls for the four-variable planted Shanks norm cubic surface

    F_4(z) = Nm_K(A z) - a Nm_K(B z),      a = N * ell,

and for its m=5..9 extensions in the claim planted-smooth-cubic-surface-factoring.
Everything is exact; the only external witness source is PARI's bnfisnorm, used
only to record/test norm-a witnesses (the witnesses themselves are re-verified
by exact multiplication determinants).

Run: python3 checks/planted_norm_cubic_surface.py
Source of the private-root reduction (no runtime network or repository input):
  https://raw.githubusercontent.com/kasper0406/factoring-connection/
    de2f74ea07f20e583976eee85b58943780865615/experiments/
    polylog_factoring_2026_11_27/promised-cubic-norms.md

Fixtures (t=6, K=Q(W)/(W^3-6W^2-9W-1), disc=63^2, D=63, 27D=1701):
  N=115=5*23,  ell=131, a=15065, h=W^2+12W-5,    Nm h=a   (PARI 2.19.0, flag=0)
  N=25=5^2,    ell=103, a=2575,  h=2W^2-19W-6,   Nm h=a   (PARI 2.19.0, flag=0)
Both a=N*ell are cubes modulo 1701.  C=(1,2,3,1,2,1,3,2), J=(I4;C),
U6=[J|e5,e6], U9=diag(U6,I3); first m columns give (X,Y,Z) in K^3.
F_* = Nm X - a Nm Y - N^2 Nm Z, and F_m=F_*+N^3 H with H|core=0 and
F_m = F_4 + sum_{i=5}^m z_i^3 (mod b=101).  The mod-101 degree-5 Macaulay
span of the gradients of F_4 has rank 56/56, which proves rank 56 over Q and
hence characteristic-zero smoothness; the diagonal reduction proves the
same for every F_m.

Expected outputs: planted-seed alignment 6/9 proper gcd splits at N=115 (the
three failures are exactly the S-orbit of the recovered root) and 0/3 at the
repeated prime N=25 (omega=1); denominator clearing/primitive normalization
with L=115 (the whole input) and L=6425=5^2*257; and a genuine primitive point
on F_9 outside the core whose e=2 valuation layer decodes the repeated prime 5
from all three K-blocks.  The unpadded t=6,N=115 target is not a norm (local
noncube at the totally ramified prime 7).
"""

import math
from fractions import Fraction
from platform import python_version

T = 6                                   # Shanks parameter t=6
F_COEFF = (-1, -9, -6, 1)               # f_6(W) = W^3 - 6 W^2 - 9 W - 1
D = 63                                  # t^2+3t+9
M27 = 27 * D                            # 1701
C = (1, 2, 3, 1, 2, 1, 3, 2)            # 2x4 integer matrix C
B = 101                                 # smoothing/rank certificate prime

A_COEFF = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0))
B_COEFF = (
    (0, C[0], C[4]),
    (0, C[1], C[5]),
    (0, C[2], C[6]),
    (1, C[3], C[7]),
)

# N, ell, a, h, cube root u of a mod 1701, prime factors of N
FIXTURES = (
    dict(name="semiprime", N=115, ell=131, a=15065, h=(-5, 12, 1),
         u=242, primes=(5, 23)),
    dict(name="repeated", N=25, ell=103, a=2575, h=(-6, -19, 2),
         u=31, primes=(5,)),
)
EXPECTED_POINTS = {
    115: [-23983, -15903, 18568, 3846],
    25: [-6405, -3264, 4093, 1759],
}
EXPECTED_G9 = [
    -38958255099, -59213086932, -100859990226, -17043319875,
    -15891344451575, 23336968781850, 0, 0, 0,
]
EXPECTED_V9 = [
    -1508576859176591371417362429623786401887,
    -85423360624519836807935734361460930624,
    625075473881203061629701598953034196531,
    46035444650285046858198209786093681669,
    0, 0,
    -13295155133070212924006992332,
    0,
    -13295155133070212924006992332,
]



# ------------------------------------------------------------- field arithmetic
def kmul(u, v):
    a0, a1, a2 = u
    b0, b1, b2 = v
    return (a0 * b0 + (a1 * b2 + a2 * b1) + 6 * a2 * b2,
            a0 * b1 + a1 * b0 + 9 * (a1 * b2 + a2 * b1) + 55 * a2 * b2,
            a0 * b2 + a1 * b1 + a2 * b0 + 6 * (a1 * b2 + a2 * b1)
            + 45 * a2 * b2)


def kadd(u, v):
    return tuple(x + y for x, y in zip(u, v))


def ksub(u, v):
    return tuple(x - y for x, y in zip(u, v))


def kscale(u, c):
    return tuple(x * c for x in u)


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def knorm(u):
    e0, e1, e2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    c0, c1, c2 = kmul(u, e0), kmul(u, e1), kmul(u, e2)
    return det3([[c0[i], c1[i], c2[i]] for i in range(3)])


def kinv(u):
    n = knorm(u)
    assert n
    e0, e1, e2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    c0, c1, c2 = kmul(u, e0), kmul(u, e1), kmul(u, e2)
    mat = [[c0[i], c1[i], c2[i]] for i in range(3)]
    out = []
    for col in range(3):
        mc = [row[:] for row in mat]
        for i in range(3):
            mc[i][col] = e0[i]
        out.append(Fraction(det3(mc)) / Fraction(n))
    return tuple(out)


def kdiv(u, v):
    return kmul(u, kinv(v))


ONE = (1, 0, 0)
THETA = (0, 1, 0)
SIGMA_THETA = tuple(-x for x in kinv((1, 1, 0)))       # -1/(1+THETA)


def ksigma(u):
    """The Shanks automorphism sigma(theta) = -1/(1+theta)."""
    st2 = kmul(SIGMA_THETA, SIGMA_THETA)
    return kadd(kadd(kscale(ONE, u[0]), kscale(SIGMA_THETA, u[1])),
                kscale(st2, u[2]))


def field_sanity():
    assert kmul(THETA, THETA) == (0, 0, 1)
    assert kmul(THETA, (0, 0, 1)) == (1, 9, 6)
    assert kmul((0, 0, 1), (0, 0, 1)) == (6, 55, 45)
    assert knorm(THETA) == 1
    assert knorm((-2, 1, 0)) == 35                       # Nm(theta-2)
    assert ksigma(ksigma(ksigma(THETA))) == THETA
    assert ksigma(THETA) != THETA
    assert knorm(ksigma(THETA)) == 1


# ------------------------------------------------------- polynomials modulo B
def monomials(m, d):
    if m == 1:
        yield (d,)
        return
    for e in range(d + 1):
        for rest in monomials(m - 1, d - e):
            yield (e,) + rest


def padd(a, b):
    out = dict(a)
    for key, val in b.items():
        out[key] = (out.get(key, 0) + val) % B
        if out[key] == 0:
            del out[key]
    return out


def pscale(a, c):
    return {key: (val * c) % B for key, val in a.items() if (val * c) % B}


def pmul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            key = tuple(x + y for x, y in zip(ka, kb))
            out[key] = (out.get(key, 0) + va * vb) % B
    return {key: val for key, val in out.items() if val}


def linpoly(coeffs):
    out = {}
    for i, c in enumerate(coeffs):
        c %= B
        if c:
            e = [0] * len(coeffs)
            e[i] = 1
            out[tuple(e)] = c
    return out


def norm_poly(u, m):
    def mul_theta(v):
        return (v[2], padd(v[0], pscale(v[2], 9)),
                padd(v[1], pscale(v[2], 6)))

    c0 = (u[0], u[1], u[2])
    c1 = mul_theta(c0)
    c2 = mul_theta(c1)
    mat = [[c0[i], c1[i], c2[i]] for i in range(3)]
    t1 = pmul(mat[0][0], padd(pmul(mat[1][1], mat[2][2]),
                               pscale(pmul(mat[1][2], mat[2][1]), -1)))
    t2 = pmul(mat[0][1], padd(pmul(mat[1][0], mat[2][2]),
                               pscale(pmul(mat[1][2], mat[2][0]), -1)))
    t3 = pmul(mat[0][2], padd(pmul(mat[1][0], mat[2][1]),
                               pscale(pmul(mat[1][1], mat[2][0]), -1)))
    return padd(padd(t1, pscale(t2, -1)), t3)


def A_linear(m):
    return [linpoly([1 if j == i else 0 for j in range(m)]) for i in range(3)]


def B_linear(m):
    c1 = [0] * m
    c2 = [0] * m
    for j in range(4):
        c1[j] = C[j]
        c2[j] = C[4 + j]
    if m > 4:
        c1[4] = 1
    if m > 5:
        c2[5] = 1
    return [linpoly([1 if j == 3 else 0 for j in range(m)]),
            linpoly(c1), linpoly(c2)]


def Z_linear(m):
    out = []
    for k in range(3):
        coeff = [0] * m
        if 6 + k < m:
            coeff[6 + k] = 1
        out.append(linpoly(coeff))
    return out


def build_F4(N, a):
    na = norm_poly(A_linear(4), 4)
    nb = norm_poly(B_linear(4), 4)
    return padd(na, pscale(nb, -a))


def build_H(m, N, a):
    """H integral, H|core=0, and F_*+N^3 H = F_4+sum z_i^3 (mod B)."""
    f4 = build_F4(N, a)
    fstar = padd(
        padd(norm_poly(A_linear(m), m), pscale(norm_poly(B_linear(m), m), -a)),
        pscale(norm_poly(Z_linear(m), m), -(N * N)))
    target = {tuple(k) + (0,) * (m - len(k)): v for k, v in f4.items()}
    for i in range(4, m):
        e = [0] * m
        e[i] = 3
        key = tuple(e)
        target[key] = (target.get(key, 0) + 1) % B
    resid = padd(target, pscale(fstar, -1))
    inv_n3 = pow(pow(N, 3, B), -1, B)
    h = {key: (val * inv_n3) % B for key, val in resid.items()
         if any(key[j] for j in range(4, m))}
    # H vanishes exactly on the four-variable core.
    assert all(any(key[j] for j in range(4, m)) for key in h)
    # Exact core restriction of F_* modulo B is F_4.
    core = {}
    for key, val in fstar.items():
        if any(key[j] for j in range(4, m)):
            continue
        core[key[:4]] = val
    assert core == f4
    # The diagonal smoothing identity.
    assert padd(fstar, pscale(h, pow(N, 3, B))) == target
    # Homogeneous cubic.
    assert all(sum(k) == 3 for k in h)
    assert all(sum(k) == 3 for k in fstar)
    return h, f4, fstar, target


def poly_gradient(f, m):
    grad = []
    for i in range(m):
        d = {}
        for mon, c in f.items():
            if mon[i]:
                mm = list(mon)
                mm[i] -= 1
                d[tuple(mm)] = (d.get(tuple(mm), 0) + c * mon[i]) % B
        grad.append(d)
    return grad


def macaulay_rank(f, m):
    """Rank over F_B of degree-5 multiples of the four partials of cubic f."""
    grad = poly_gradient(f, m)
    cols = list(monomials(m, 5))
    col_index = {c: j for j, c in enumerate(cols)}
    rows = []
    for i in range(m):
        for mult in monomials(m, 3):
            row = [0] * len(cols)
            for mon, c in grad[i].items():
                key = tuple(x + y for x, y in zip(mon, mult))
                row[col_index[key]] = (row[col_index[key]] + c) % B
            rows.append(row)
    nr, nc, rank = len(rows), len(cols), 0
    for col in range(nc):
        pivot = None
        for i in range(rank, nr):
            if rows[i][col] % B:
                pivot = i
                break
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][col], -1, B)
        rows[rank] = [(x * inv) % B for x in rows[rank]]
        for i in range(nr):
            if i != rank and rows[i][col]:
                fac = rows[i][col]
                rows[i] = [(x - fac * y) % B
                           for x, y in zip(rows[i], rows[rank])]
        rank += 1
        if rank == nc:
            break
    return rank, nc


# ------------------------------------------------------------- exact surface
def blocks(m, z):
    assert all(z[i] == 0 for i in range(m, 9))
    x = (z[0], z[1], z[2])
    y = (z[3],
         sum(C[j] * z[j] for j in range(4)) + (z[4] if m > 4 else 0),
         sum(C[4 + j] * z[j] for j in range(4)) + (z[5] if m > 5 else 0))
    zz = (z[6] if m > 6 else 0,
          z[7] if m > 7 else 0,
          z[8] if m > 8 else 0)
    return x, y, zz


def eval_F(m, z, h, N, a):
    x, y, zz = blocks(m, z)
    val = knorm(x) - a * knorm(y) - N * N * knorm(zz)
    hz = 0
    for mon, c in h.items():
        term = c
        for i, e in enumerate(mon):
            if e:
                term *= z[i] ** e
        hz += term
    return val + N ** 3 * hz


def rref(rows, n):
    rows = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    r = 0
    for c in range(n):
        pivot = None
        for i in range(r, len(rows)):
            if rows[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inv = Fraction(1) / rows[r][c]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        pivots.append(c)
        r += 1
    return rows, pivots


def nullspace(rows, n):
    reduced, pivots = rref(rows, n)
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f in free:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for i, p in enumerate(pivots):
            v[p] = -reduced[i][f]
        basis.append(v)
    return basis, pivots


def primitive(v):
    """Clear denominators and integer content; return (primitive vector, L, g)."""
    den = 1
    for x in v:
        den = math.lcm(den, Fraction(x).denominator)
    ints = [int(Fraction(x) * den) for x in v]
    g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    assert g
    return [x // g for x in ints], den, g


def point_from_witness(h, a):
    """A rational point z with A(z)=h B(z), from the nullspace of A-hB."""
    cols = []
    for i in range(4):
        hb = kmul(h, B_COEFF[i])
        cols.append(tuple(A_COEFF[i][k] - hb[k] for k in range(3)))
    matrix = [[cols[j][k] for j in range(4)] for k in range(3)]
    basis, pivots = nullspace(matrix, 4)
    assert pivots == [0, 1, 2]
    assert len(basis) == 1
    z4, _, _ = primitive(basis[0])
    z = z4 + [0] * 5
    x, y, _ = blocks(4, z)
    assert y != (0, 0, 0)
    assert ksub(x, kmul(h, y)) == (0, 0, 0)
    assert kdiv(x, y) == h
    assert knorm(x) - a * knorm(y) == 0
    assert math.gcd(*[abs(v) for v in z4]) == 1
    return z4, z, matrix


def gradient_at(m, z, h, N, a):
    g = []
    for i in range(m):
        def value(t):
            zz = list(z)
            zz[i] += Fraction(t)
            return Fraction(eval_F(m, zz, h, N, a))

        v0, v1, vm, v2 = value(0), value(1), value(-1), value(2)
        s = (v1 - vm) / 2
        b = (v1 + vm) / 2 - v0
        t = v2 - v0
        c3 = (t - 2 * s - 4 * b) / 6
        c1 = s - c3
        assert value(3) == v0 + 3 * c1 + 9 * b + 27 * c3
        g.append(c1)
    return g


# ------------------------------------------------------------------- decoding
def poly_divmod(a, b, n):
    a = [x % n for x in a]
    while a and a[-1] == 0:
        a.pop()
    b = [x % n for x in b]
    q = [0] * max(len(a) - len(b) + 1, 0)
    inv = pow(b[-1], -1, n)
    while len(a) >= len(b) and a:
        c = a[-1] * inv % n
        shift = len(a) - len(b)
        q[shift] = c
        for i, bb in enumerate(b):
            a[i + shift] = (a[i + shift] - c * bb) % n
        while a and a[-1] == 0:
            a.pop()
    return q, a


def poly_decode(n, beta):
    """Monic Euclid of beta with f_t over Z/n; a factor or a root."""
    f = [(-1) % n, (-9) % n, (-6) % n, 1]
    b = [x % n for x in beta]
    while b and b[-1] == 0:
        b.pop()
    assert b
    a = f[:]
    while b:
        if math.gcd(b[-1], n) != 1:
            d = math.gcd(b[-1], n)
            return ("factor", d) if 1 < d < n else ("bad", d)
        if len(b) == 1:
            return ("one", None)
        _, r = poly_divmod(a, b, n)
        a, b = b, r
    g = a
    deg = len(g) - 1
    if deg == 1:
        return ("root", (-g[0] * pow(g[1], -1, n)) % n)
    if deg == 2:
        q, r = poly_divmod(f, g, n)
        assert not r and len(q) == 2
        return ("root", (-q[0] * pow(q[1], -1, n)) % n)
    return ("degree", deg)


def vp(n, p):
    n = abs(int(n))
    if n == 0:
        return 10 ** 9
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def decode_block(n, block):
    """First norm gcd, then Euclid when gcd(n,Nm)=n (the doc's Z/n algorithm)."""
    nm = knorm(block)
    g = math.gcd(n, abs(nm))
    if 1 < g < n:
        return ("factor", g, "norm")
    if g == 1:
        return ("skip", 1, "norm")
    kind, val = poly_decode(n, list(block))
    return (kind, val, "euclid")


def roots_mod(f, n):
    return [x for x in range(n) if sum(c * x ** i for i, c in enumerate(f)) % n == 0]


def s_mod(y, n):
    den = (1 + y) % n
    assert math.gcd(den, n) == 1
    return (-pow(den, -1, n)) % n


def orbit(y, n):
    out = [y % n]
    for _ in range(2):
        out.append(s_mod(out[-1], n))
    return out


def alignment(n, y, fiber):
    orb = orbit(y, n)
    splits, fails = [], []
    for x in fiber:
        gs = [math.gcd(n, (x - orb[i]) % n) for i in range(3)]
        proper = [g for g in gs if 1 < g < n]
        if proper:
            assert sorted(proper) == sorted(set(proper))
            splits.append((x, gs))
        else:
            fails.append(x)
    return orb, splits, fails


def fractional_witness(h, a, r, n, primes):
    """h*sigma(theta-r)/(theta-r), a norm-a witness with controlled denominators."""
    u = (-r, 1, 0)
    hp = kmul(h, kdiv(ksigma(u), u))
    assert knorm(hp) == a
    den = 1
    for x in hp:
        den = math.lcm(den, Fraction(x).denominator)
    ints = [int(Fraction(x) * den) for x in hp]
    g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    beta = [x // g for x in ints]
    nm = knorm(beta)
    assert (den ** 3 * a) % (g ** 3) == 0
    assert nm == den ** 3 * a // g ** 3
    for p in primes:
        assert any(x % p != 0 for x in beta)
        assert vp(nm, p) % 3 == vp(a, p) % 3
    return hp, den, g, beta, nm


# --------------------------------------------------------------------- main
def main():
    print(f"Python {python_version()}")
    field_sanity()
    print("\nfield: K=Q(W)/(W^3-6W^2-9W-1), disc=63^2=3969, D=63, 27D=1701")
    print("       sigma(W)=-1/(1+W), order 3; Nm(W)=1, Nm(W-2)=35")

    # --- the unpadded local obstruction at t=6, N=115 ---
    r5 = roots_mod(F_COEFF, 5)
    r23 = roots_mod(F_COEFF, 23)
    assert r5 == [1, 2, 3] and r23 == [4, 9, 16]
    shifted = (-35, -21, 0, 1)          # f_6(T+2) = T^3 - 21T - 35
    assert shifted[0] % 7 == 0 and shifted[1] % 7 == 0
    assert shifted[0] % 49 != 0
    pi = (-2, 1, 0)
    assert kmul(kmul(pi, pi), pi) == kadd(kscale(pi, 21), (35, 0, 0))
    unit_norms = set()
    for aa in range(1, 7):
        for bb in range(7):
            for cc in range(7):
                u = (aa - 2 * bb + 4 * cc, bb - 4 * cc, cc)
                unit_norms.add(knorm(u) % 7)
                assert knorm(u) % 7 == pow(aa, 3, 7)
    assert unit_norms == {1, 6}
    assert 115 % 7 == 3
    assert 115 % 7 not in unit_norms
    assert vp(115, 7) == 0
    assert all(pow(x, 3, 7) != 3 for x in range(7))
    print("\nunpadded obstruction t=6, N=115:")
    print("  f_6 splits at 5 and 23 (3 roots each); 7 is the conductor prime")
    print("  f_6(T+2)=T^3-21T-35 Eisenstein at 7; pi=theta-2, Nm(pi)=35")
    print("  unit norms mod 7 are exactly the cubes {1,6}; 115 mod 7 = 3 is a noncube")
    print("  => 115 is not a norm from K_6 (the padding a=N*ell is necessary)")

    # --- fixtures and witnesses ---
    F4 = {115: build_F4(115, 15065), 25: build_F4(25, 2575)}
    rank, dim = macaulay_rank(F4[115], 4)
    assert (rank, dim) == (56, 56)
    rank25, dim25 = macaulay_rank(F4[25], 4)
    assert (rank25, dim25) == (56, 56)
    print("\nsurface certificate (b=101, 101 does not divide 6N):")
    print(f"  deg-5 Macaulay span of grad(F_4): rank {rank}/{dim} for both fixtures")
    print("  full rank mod 101 => full rank over Q => F_4 smooth over Q")
    print("  the nonzero 56x56 minor is a certificate that 101 does not divide")
    print("  the gradient resultant (disc(F_4)), so b=101 is admissible")
    print(f"  101 != 3 and 101 does not divide 6N; F_m = F_4 + sum z_i^3 (mod 101)")

    U6 = [[0] * 4 for _ in range(6)]
    for i in range(4):
        U6[i][i] = 1
    for j in range(4):
        U6[4][j] = C[j]
        U6[5][j] = C[4 + j]
    # Combined rank 4: [J|e5,e6] is block triangular with determinant 1.
    ext6 = [row + [0, 0] for row in U6]
    ext6[4][4] = 1
    ext6[5][5] = 1
    assert ext6[0] == [1, 0, 0, 0, 0, 0]
    assert ext6[1] == [0, 1, 0, 0, 0, 0]
    assert ext6[2] == [0, 0, 1, 0, 0, 0]
    assert ext6[3] == [0, 0, 0, 1, 0, 0]
    assert ext6[4][:4] == list(C[:4]) and ext6[4][4:] == [1, 0]
    assert ext6[5][:4] == list(C[4:]) and ext6[5][4:] == [0, 1]
    print(f"  C={C}; combined rank([J|e5,e6])=4 (det=1); U9=diag(U6,I3) unimodular")

    witnesses = {}
    for fx in FIXTURES:
        n, ell, a = fx["N"], fx["ell"], fx["a"]
        assert n * ell == a
        assert isprime(ell) and ell > n
        assert math.gcd(n, D) == 1
        assert pow(fx["u"], 3, M27) == a % M27
        h = fx["h"]
        assert knorm(h) == a
        z4, z, matrix = point_from_witness(h, a)
        assert z4 == EXPECTED_POINTS[n]
        assert len(matrix) == 3 and len(matrix[0]) == 4
        witnesses[n] = dict(fx=fx, h=h, z4=z4, z=z)
        print(f"\nfixture {fx['name']}: N={n}, ell={ell}, a={a}")
        print(f"  a mod 1701 = {a % M27} = {fx['u']}^3 mod 1701; a=N*ell")
        print(f"  PARI bnfisnorm(bnf,{a},0) witness h={h}, Nm(h)={knorm(h)}")
        print(f"  nullspace(A-hB): z={z4} (primitive), B(z)!=0, A(z)/B(z)=h")
        print(f"  F_4(z)=Nm(A)-a*Nm(B)=0")

    # --- planted-seed private alignment ---
    f6 = F_COEFF
    fiber115 = roots_mod(f6, 115)
    assert fiber115 == [16, 27, 32, 62, 73, 78, 96, 101, 108]
    fiber25 = roots_mod(f6, 25)
    assert fiber25 == [17, 18, 21]
    for n, fiber in ((115, fiber115), (25, fiber25)):
        for x in fiber:
            assert math.gcd(x * (x + 1), n) == 1
            assert ((x ** 3 - 3 * x - 1) * pow(x * (x + 1), -1, n)) % n == T % n
            assert (D * x * x * (x + 1) * (x + 1)
                    - (x * x + x + 1) ** 3) % n == 0
    orb115, splits115, fails115 = alignment(115, 78, fiber115)
    assert orb115 == [78, 16, 27]
    assert len(splits115) == 6 and set(fails115) == set(orb115)
    assert all(sorted(g for g in gs if 1 < g < 115) == [5, 23]
               for _, gs in splits115)
    orb25, splits25, fails25 = alignment(25, 18, fiber25)
    assert set(orb25) == {17, 18, 21}
    assert len(splits25) == 0 and set(fails25) == set(fiber25)
    print("\nplanted-seed private alignment:")
    print("  all 9 roots mod 115 and all 3 roots mod 25 recover t=6;")
    print("  gcd(N, x - S^i(y)) counts:")
    print(f"    N=115, y=78, S-orbit {orb115}: {len(splits115)} proper splits / 9,")
    print(f"      failures exactly the orbit {sorted(fails115)}")
    print(f"    N=25, y=18, S-orbit {orb25}: {len(splits25)} proper splits / 3")
    print("      (omega(25)=1, so 1-3^(1-omega)=0; every seed is globally aligned)")

    # --- denominator clearing / primitive normalization ---
    h115 = witnesses[115]["h"]
    h25 = witnesses[25]["h"]
    frac = []
    for n, h, r, expected in (
            (115, h115, 1, ("factor", 5)),
            (115, h115, 16, ("root", 16)),
            (25, h25, 21, ("root", 21))):
        a = witnesses[n]["fx"]["a"]
        hp, den, g, beta, nm = fractional_witness(h, a, r, n,
                                                   witnesses[n]["fx"]["primes"])
        kind, val = poly_decode(n, beta)
        assert (kind, val) == expected
        frac.append((n, r, den, g, beta, nm, kind, val))
    assert frac[0][2] == 5 and frac[1][2] == 115 and frac[2][2] == 6425
    assert frac[0][4] == [-94, -265, 36] and frac[0][5] == 1883125
    assert frac[1][4] == [-698, 790, 447] and frac[1][5] == 22911981875
    assert frac[2][4] == [-35527, -88605, 5658]
    assert frac[2][5] == 682962140234375
    assert vp(frac[0][5], 5) == 4 and vp(frac[1][5], 5) == 4
    assert vp(frac[1][5], 23) == 4 and vp(frac[2][5], 5) == 8
    assert vp(115, 5) == 1 and vp(115, 23) == 1
    assert vp(6425, 5) == 2 and vp(6425, 257) == 1
    assert vp(25, 5) == 2
    print("\ndenominator clearing / primitive normalization:")
    for n, r, den, g, beta, nm, kind, val in frac:
        print(f"  N={n}, r={r}: denominator L={den}, content={g}, beta={beta},")
        print(f"    Nm(beta)={nm}, v_p congr. checked; Euclid -> {kind} {val}")
    print("  L=115 is the whole semiprime; L=6425=5^2*257 contains the full 5^2")

    # --- m=5..9 extensions, same padded witness point ---
    print("\nm=5..9 extensions (N=25, a=2575, b=101):")
    n25, a25 = 25, 2575
    z25 = witnesses[25]["z"]
    for m in range(5, 10):
        h, f4, fstar, target = build_H(m, n25, a25)
        assert B % 3 != 0 and (6 * n25) % B != 0
        assert eval_F(m, z25, h, n25, a25) == 0
        assert len(h) > 0
        # Coefficientwise gradient reduction: F_m is F_4 plus a pure diagonal.
        grad_target = poly_gradient(target, m)
        grad4 = poly_gradient(f4, 4)
        for i in range(4):
            padded = {tuple(k) + (0,) * (m - 4): val
                      for k, val in grad4[i].items()}
            assert grad_target[i] == padded
        for i in range(4, m):
            e = [0] * m
            e[i] = 2
            assert grad_target[i] == {tuple(e): 3 % B}
        print(f"  m={m}: F_{m} = F_4 + sum_(i=5)^{m} z_i^3 (mod 101); "
              f"padded witness point on F_{m}; H|core=0")
    print("  gradient deduction: a common projective zero mod 101 has")
    print("  3 z_i^2 = 0 for i>=5, so z_5=...=z_m=0 (101 != 3), reducing to a")
    print("  common zero of grad(F_4), excluded by the rank 56/56 certificate")

    # --- one genuine higher-block point on F_9 with e=2 at p=5 ---
    h9, f49, fstar9, target9 = build_H(9, 25, 2575)
    g = gradient_at(9, z25, h9, 25, 2575)
    den_g = 1
    for x in g:
        den_g = math.lcm(den_g, Fraction(x).denominator)
    G = [int(Fraction(x) * den_g) for x in g]
    assert G == EXPECTED_G9
    w = [0] * 9
    w[0] = -G[2]
    w[2] = G[0]
    w[6] = 1
    w[8] = 1
    assert sum(G[i] * w[i] for i in range(9)) == 0
    a3 = eval_F(9, w, h9, 25, 2575)
    v1 = eval_F(9, [z25[i] + w[i] for i in range(9)], h9, 25, 2575)
    a2 = v1 - a3
    assert a3 != 0 and a2 != 0
    tpar = -Fraction(a2) / Fraction(a3)
    z1 = [z25[i] + tpar * w[i] for i in range(9)]
    assert eval_F(9, z1, h9, 25, 2575) == 0
    v9, _, _ = primitive(z1)
    assert v9 == EXPECTED_V9
    assert math.gcd(*[abs(x) for x in v9]) == 1
    assert eval_F(9, [Fraction(x) for x in v9], h9, 25, 2575) == 0
    X, Y, Z = blocks(9, v9)
    assert any(Z) and not all(v9[i] == 0 for i in range(4, 9))
    assert vp(25, 5) == 2                       # e=2 at the repeated prime
    contents = [min(vp(x, 5) for x in blk) for blk in (X, Y, Z)]
    assert contents == [0, 0, 0]
    bounds = [3 * contents[0], 2 + 3 * contents[1], 4 + 3 * contents[2]]
    assert bounds == [0, 2, 4]
    assert len({b % 3 for b in bounds}) == 3
    assert bounds.index(min(bounds)) == 0
    assert vp(knorm(X), 5) >= 1                  # minimizing block norm mod 5
    assert vp(knorm(X), 5) == 3
    assert vp(knorm(Y), 5) == 1 and vp(knorm(Z), 5) == 3
    decX = decode_block(25, X)
    decY = decode_block(25, Y)
    decZ = decode_block(25, Z)
    assert decX == ("factor", 5, "euclid")
    assert decY == ("factor", 5, "norm")
    assert decZ == ("factor", 5, "euclid")
    assert math.gcd(25, abs(knorm(X))) == 25
    assert math.gcd(25, abs(knorm(Y))) == 5
    assert math.gcd(25, abs(knorm(Z))) == 25
    print("\nhigher-block genuine point on F_9 (N=25=5^2, e=2):")
    print(f"  tangent direction w={w} (g.w=0, F_9(w)!=0)")
    print(f"  t={tpar}")
    print(f"  primitive v={v9}")
    print(f"  F_9(v)=0; Z-block={Z} is nonzero; contents (i,j,k)={tuple(contents)}")
    print(f"  lower bounds (3i,e+3j,2e+3k)={tuple(bounds)}, residues mod 3="
          f"{tuple(b % 3 for b in bounds)}, unique minimum at X")
    print(f"  v5(Nm X,Y,Z)=({vp(knorm(X),5)},{vp(knorm(Y),5)},{vp(knorm(Z),5)})")
    print(f"  block scan: gcd(25,Nm X)=25 -> {decX}; "
          f"gcd(25,Nm Y)=5 -> {decY}; gcd(25,Nm Z)=25 -> {decZ}")
    print("  all three blocks return the repeated prime factor 5")

    # --- optional independent PARI re-derivation of the witnesses ---
    print("\nPARI cross-check (test witnesses only):")
    try:
        from cypari2 import Pari
        pari = Pari()
        pol = pari("x^3 - 6*x^2 - 9*x - 1")
        bnf = pari.bnfinit(pol)
        ver = str(pari("version()"))
        print(f"  cypari2/PARI version {ver}")
        for a in (15065, 2575):
            res = pari.bnfisnorm(bnf, a, 0)
            assert int(res[1]) == 1
            assert int(pari.norm(res[0])) == a
            print(f"  bnfisnorm(bnf,{a},0) -> b=1, Nm={a}, element {res[0]}")
        res115 = pari.bnfisnorm(bnf, 115, 0)
        assert int(res115[1]) != 1
        print(f"  bnfisnorm(bnf,115,0) -> b={int(res115[1])} (not 1: unpadded non-norm)")
    except ImportError:
        print("  cypari2 not installed; recorded witnesses verified exactly above")

    print("\nSUMMARY: all exact controls passed.")


def isprime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


if __name__ == "__main__":
    main()
