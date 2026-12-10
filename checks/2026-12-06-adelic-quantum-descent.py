#!/usr/bin/env python3
"""Standalone finite controls for log/2026-12-06-adelic-quantum-descent.md.

Standard library only.  Run:  python3 checks/2026-12-06-adelic-quantum-descent.py
Every control is an exact finite computation at small moduli.  None of them is a
proof of a general statement; the general statements are in the log.
"""
import cmath
import itertools
import math
import platform
import random
from math import gcd, isqrt

random.seed(20261206)


def jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def inverse(a, m):
    return pow(a % m, -1, m)


def chi(x, p):
    x %= p
    if x == 0:
        return 0
    r = pow(x, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def roots_mod(d, n):
    return [r for r in range(n) if r * r % n == d % n]


# --------------------------------------------------------------------------
# A. Three rooted squares in arithmetic progression  (cubic  d - c = c d (c+d))
# --------------------------------------------------------------------------
def control_A():
    print("A. Three rooted squares in AP: cubic d - c = c*d*(c+d)")
    for p in [3, 7, 11, 19, 23, 31, 43, 47, 59, 71, 79, 83, 103, 127]:
        sols = [(c, d) for c in range(p) for d in range(p)
                if (d - c - c * c * d - c * d * d) % p == 0]
        affine = len(sols)
        total = affine + 3          # (1:0:0), (0:1:0), (1:-1:0) at infinity
        assert abs(p + 1 - total) <= 2 * isqrt(p) + 1, (p, total)
        direct = sum(1 for al in range(p) for be in range(p) for ga in range(p)
                     if (be * be - al * al) % p == 1 and (ga * ga - be * be) % p == 1)
        assert direct == affine - 1, (p, direct, affine)
        for c, d in sols:
            if (c, d) == (0, 0):
                continue
            assert c % p and d % p and c * c % p != 1 and (d * d + 1) % p != 0
            ci, di = inverse(c, p), inverse(d, p)
            gamma = (c + ci) * inverse(2, p) % p
            beta = (di + d) * inverse(2, p) % p
            alpha = (di - d) * inverse(2, p) % p
            assert (beta * beta - alpha * alpha) % p == 1
            assert (gamma * gamma - beta * beta) % p == 1
            assert (gamma - beta - c) % p == 0 and (beta - alpha - d) % p == 0
        assert sum(1 for c in range(p) if (-c - c * c * 0 - 0) % p == 0 and c) == 0
        print(f"   p={p:4d}  affine points={affine:4d}  projective={total:4d}  "
              f"trace={p + 1 - total:4d}  Hasse bound {2 * isqrt(p) + 1}")


# --------------------------------------------------------------------------
# B. Norm equation x^2 - 2 y^2 = N : four unit orbits, two root pairs
# --------------------------------------------------------------------------
def control_B():
    print("B. x^2 - 2y^2 = N for N = pq, p,q = +-1 mod 8: balanced solutions and roots of 2 mod N")
    eps = 3 + 2 * math.sqrt(2)
    pairs = [(7, 17), (7, 23), (17, 23), (23, 31), (41, 47), (71, 73), (79, 89),
             (97, 103), (113, 127), (151, 167), (191, 193), (199, 233), (239, 241),
             (257, 263), (271, 311), (313, 337)]
    for p, q in pairs:
        N = p * q
        assert jacobi(2, p) == 1 and jacobi(2, q) == 1
        bal = []
        for x in range(1, int(math.sqrt(N) * eps) + 2):
            num = x * x - N
            if num <= 0 or num % 2:
                continue
            y2 = num // 2
            y = isqrt(y2)
            if y * y != y2:
                continue
            if math.sqrt(N) <= x + y * math.sqrt(2) < math.sqrt(N) * eps:
                bal.append((x, y))
        assert len(bal) == 4, (N, bal)
        roots = {}
        for x, y in bal:
            assert gcd(y, N) == 1 and x * x - 2 * y * y == N
            r = x * inverse(y, N) % N
            assert r * r % N == 2 % N
            roots.setdefault(r, (x, y))
        assert len(roots) == 4, (N, sorted(roots))
        rs = sorted(roots)
        neg = {(-r) % N for r in rs}
        assert neg == set(rs)
        pairs_of_roots = [r for r in rs if r <= (-r) % N]
        assert len(pairs_of_roots) == 2
        g = gcd(pairs_of_roots[0] - pairs_of_roots[1], N)
        assert 1 < g < N
        # multiplication by the algebraic integer 3 + 2*sqrt(2) preserves x/y mod N
        x, y = bal[0]
        x2, y2 = 3 * x + 4 * y, 2 * x + 3 * y
        assert x2 * x2 - 2 * y2 * y2 == N
        assert (x2 * y - x * y2) % N == 0
        smallest = min(bal, key=lambda t: t[0])
        print(f"   N={N:6d}={p}*{q:<4d} balanced={bal}  roots={rs}  "
              f"gcd(r1-r2,N)={g}  smallest x={smallest[0]} ~ {smallest[0] / math.sqrt(N):.2f} sqrt(N)")


# --------------------------------------------------------------------------
# C. Order-three elements of A_D = (Z/N)[T]/(T^2 - D): a scalar square root,
#    or a proper gcd of the T-coordinate; existence is not seen by Jacobi
# --------------------------------------------------------------------------
def control_C():
    print("C. Order-3 elements z = x + y*T of A_D^x (N = 2 mod 3): Jacobi symbol of -3/(4D) "
          "is always +1; elements exist only when D selects the prime 1 mod 3, "
          "then 4 give scalar roots y^2 = -3/(4D) and 4 give a proper gcd(y,N)")
    kinds = set()
    for p, q in [(7, 5), (13, 5), (7, 11), (13, 11), (19, 5), (13, 17), (19, 11),
                 (7, 17), (31, 5), (13, 23), (19, 23)]:
        N = p * q
        assert p % 3 == 1 and q % 3 == 2
        tested = 0
        for D in range(2, 60):
            if jacobi(D, N) != -1:
                continue
            tested += 1
            target = (-3 * inverse(4 * D, N)) % N
            assert jacobi(target, N) == 1
            ys, factored, gs = [], 0, set()
            for x in range(N):
                for y in range(N):
                    if (2 * x * y + y) % N == 0 and (x * x + y * y * D + x + 1) % N == 0:
                        g = gcd(y, N)
                        assert g != N            # no scalar root of z^2 + z + 1, since N = 2 mod 3
                        if g != 1:
                            factored += 1
                            gs.add(g)
                        else:
                            assert (2 * x + 1) % N == 0 and y * y % N == target
                            ys.append(y)
            if jacobi(D, p) == -1:
                # D is a nonresidue at the prime 1 mod 3: no element at all
                assert (len(ys), factored) == (0, 0), (N, D)
                assert jacobi(target, p) == -1 and jacobi(target, q) == -1
            else:
                assert (len(ys), factored) == (4, 4), (N, D, len(ys), factored)
                kinds.add((len(ys), factored))
                assert gs == {p}
                assert sorted(set(ys)) == sorted(roots_mod(target, N))
                found = {gcd(a - b, N) for a in ys for b in ys
                         if a != b and (a - b) % N and (a + b) % N}
                assert (p in found) and (q in found)
        assert tested > 0
        print(f"   N={p}*{q}={N}: {tested} Jacobi-negative marks D; all have (-3/(4D)/N)=+1; "
              f"elements (4 roots, 4 factors) exactly for D a residue mod {p}")
    assert kinds == {(4, 4)}


# --------------------------------------------------------------------------
# D. Lines through a point of a smooth quadric surface x^2 - d y^2 = z w
# --------------------------------------------------------------------------
def control_D():
    print("D. Quadric surface x^2 - d y^2 = z w over F_p: lines through (0:0:1:0) <-> sqrt(d)")
    for p in [7, 11, 13, 17, 19, 23, 29, 31, 41]:
        sq = {x * x % p for x in range(1, p)}
        for d in range(1, p):
            for _ in range(300):
                v = [random.randrange(p) for _ in range(4)]
                if v[0] == 0 and v[1] == 0 and v[3] == 0:      # direction parallel to P0: no line
                    continue
                # containment: Q(P0 + tV) = t^2 (v1^2 - d v2^2 - v3 v4) - t v4  for all t
                contained = all(((t * t * (v[0] * v[0] - d * v[1] * v[1] - v[2] * v[3]) - t * v[3]) % p == 0)
                                for t in range(p))
                crit = bool(v[3] == 0 and (v[0] * v[0] - d * v[1] * v[1]) % p == 0 and (v[0] or v[1]))
                assert contained == crit, (p, d, v)
            lines = set()
            for v1 in range(p):
                for v2 in range(p):
                    if (v1 or v2) and (v1 * v1 - d * v2 * v2) % p == 0:
                        lines.add((v1 * inverse(v2, p) % p, 1) if v2 else (1, 0))
            assert len(lines) == (2 if d in sq else 0), (p, d, lines)
            if d in sq:
                assert all(r * r % p == d for r, _ in lines if _ == 1)
        print(f"   p={p}: containment criterion agrees on 300*(p-1) random directions; "
              f"2 lines iff d is a square, and their slopes are the two roots of d")


# --------------------------------------------------------------------------
# E. Maximal isotropic 3-spaces of  d|x|^2 = |y|^2  (quadric fourfold)
# --------------------------------------------------------------------------
def control_E():
    print("E. Quadric fourfold d|x|^2 = |y|^2: columns (v1,v2,v3), v_i.v_j = d delta_ij")
    for p in [5, 7, 11]:
        sq = {x * x % p for x in range(1, p)}
        for d in range(1, p):
            count = 0
            dets = set()
            for v1 in itertools.product(range(p), repeat=3):
                if sum(t * t for t in v1) % p != d:
                    continue
                for v2 in itertools.product(range(p), repeat=3):
                    if sum(t * t for t in v2) % p != d or sum(x * y for x, y in zip(v1, v2)) % p:
                        continue
                    w = (v1[1] * v2[2] - v1[2] * v2[1], v1[2] * v2[0] - v1[0] * v2[2],
                         v1[0] * v2[1] - v1[1] * v2[0])
                    wn = sum(t * t for t in w) % p
                    assert wn == d * d % p
                    for mu in range(p):
                        v3 = tuple(mu * t % p for t in w)
                        if sum(t * t for t in v3) % p == d:
                            det = (v3[0] * w[0] + v3[1] * w[1] + v3[2] * w[2]) % p
                            assert det * det % p == pow(d, 3, p)
                            if d in sq:
                                assert (det * inverse(d, p)) ** 2 % p == d
                            count += 1
                            dets.add(det)
            assert count == (2 * p * (p * p - 1) if d in sq else 0), (p, d, count)
            assert (len(dets) == 2) == (d in sq)
        print(f"   p={p}: exhaustive over all triples of columns: count = 2p(p^2-1) iff d is a square, "
              f"and then (det/d)^2 = d")


# --------------------------------------------------------------------------
# F. Class group: a half of every square from any odd multiple of the order
# --------------------------------------------------------------------------
def reduce_form(a, b, c, D):
    a = abs(a)
    while True:
        b = ((b - 1 + a) % (2 * a)) - a + 1        # -a < b <= a
        c = (b * b - D) // (4 * a)
        if a > c or (a == c and b < 0):
            a, b, c = c, -b, a
        else:
            return (a, b, c)


def xgcd(a, b):
    old_r, r, old_s, s, old_t, t = a, b, 1, 0, 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    return old_r, old_s, old_t            # a*old_s + b*old_t = old_r


def compose(f1, f2, D):
    """Class of f1*f2 for primitive positive definite forms of discriminant D (Dirichlet)."""
    a1, b1, c1 = f1
    a2, b2, c2 = f2
    for size in range(0, 80):             # equivalent form of f1 with leading coefficient coprime to a2
        for al in range(-size, size + 1):
            for ga in range(-size, size + 1):
                if (al, ga) == (0, 0) or gcd(al, ga) != 1:
                    continue
                A = a1 * al * al + b1 * al * ga + c1 * ga * ga
                if gcd(A, a2) != 1:
                    continue
                g, x, y = xgcd(al, ga)
                de, be = x // g, -(y // g)        # al*de - be*ga = 1
                B = 2 * a1 * al * be + b1 * (al * de + be * ga) + 2 * c1 * ga * de
                C = a1 * be * be + b1 * be * de + c1 * de * de
                assert B * B - 4 * A * C == D
                a1, b1, c1 = A, B, C
                break
            else:
                continue
            break
        else:
            continue
        break
    m = 2 * a2
    k = next(kk for kk in range(m) if (2 * a1 * kk - (b2 - b1)) % m == 0)   # b = b1 mod 2a1, b2 mod 2a2
    b = b1 + 2 * a1 * k
    a = a1 * a2
    assert (b * b - D) % (4 * a) == 0
    return reduce_form(a, b, (b * b - D) // (4 * a), D)


def reduced_forms(D):
    out = []
    for a in range(1, isqrt(-D // 3) + 1):
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a) == 0:
                c = (b * b - D) // (4 * a)
                if a < c or (a == c and b >= 0):
                    out.append((a, b, c))
    return out


def fpow(f, e, D, one):
    r, base = one, f
    while e:
        if e & 1:
            r = compose(r, base, D)
        base = compose(base, base, D)
        e >>= 1
    return r


def control_F():
    print("F. Pic(O_D), D = -kN: halves of a square form a coset of G[2]; C^((M+1)/2) for odd M is a half "
          "iff ord(C) is odd; labels")
    # known small groups first
    for D0, order in [(-23, 3), (-39, 4), (-47, 5), (-59, 3), (-71, 7)]:
        forms = reduced_forms(D0)
        assert len(forms) == order, (D0, len(forms))
        one = reduce_form(1, 1, (1 - D0) // 4, D0)
        S = set(forms)
        assert all(compose(f, g, D0) in S for f in forms for g in forms)
        assert all(compose(compose(f, g, D0), h0, D0) == compose(f, compose(g, h0, D0), D0)
                   for f in forms for g in forms for h0 in forms)
    print("   composition validated on D=-23,-39,-47,-59,-71 (orders 3,4,5,3,7; closure, associativity)")
    # multipliers from the input log: N mod 8 = 1,3,5,7 -> k in (3,11), (1,17), (7,23), (5,13)
    for p, q, k in [(7, 37, 1), (7, 37, 17), (13, 29, 3), (13, 29, 11), (29, 41, 7), (29, 41, 23),
                    (13, 19, 5), (5, 11, 13), (19, 29, 5), (19, 29, 13)]:   # n = kN squarefree in each
        N = p * q
        n = k * N
        assert n % 8 == 3
        D = -n
        forms = reduced_forms(D)
        h = len(forms)
        one = reduce_form(1, 1, (1 - D) // 4, D)
        S = set(forms)
        assert all(compose(f, g, D) in S for f in forms for g in forms)
        M = h
        while M % 2 == 0:
            M //= 2
        tor2 = [f for f in forms if compose(f, f, D) == one]
        squares = sorted({fpow(f, 2, D, one) for f in forms})
        odd_order = even_order = odd_part_h_fails = 0
        for C in squares:
            o, P = 1, C
            while P != one:
                P, o = compose(P, C, D), o + 1
            fiber = [g for g in forms if compose(g, g, D) == C]
            assert len(fiber) == len(tor2)
            H0 = fiber[0]
            assert sorted(compose(g, (H0[0], -H0[1], H0[2]), D) for g in fiber) == sorted(tor2)
            if o % 2:
                odd_order += 1
                for mult in (o, 3 * o):                       # odd multiples of ord(C)
                    assert fpow(C, (mult + 1) // 2, D, one) in fiber
            else:
                even_order += 1
                assert all(compose(fpow(C, e, D, one), fpow(C, e, D, one), D) != C
                           for e in range(1, 2 * o + 2))      # no exponent gives a half
            H = fpow(C, (M + 1) // 2, D, one)
            if compose(H, H, D) != C:
                odd_part_h_fails += 1
        split = 0
        for T in tor2:
            if T == one:
                continue
            a, b, c = T
            if b == a:
                d = a
                assert a * (4 * c - a) == n
            else:
                assert a == c
                d = 2 * a - b
                assert (2 * a - b) * (2 * a + b) == n
            if 1 < gcd(d, N) < N:                 # the ramified class of the public multiplier k does not split
                split += 1
        assert split == len(tor2) // 2
        # over all pairs (private S, half H of S^2): S * H^-1 is ambiguous, and exactly half of the pairs split
        wins = 0
        for Sc in forms:
            C = compose(Sc, Sc, D)
            for H in forms:
                if compose(H, H, D) != C:
                    continue
                T = compose(Sc, (H[0], -H[1], H[2]), D)
                assert compose(T, T, D) == one
                a, b, c = T
                d = a if b == a else 2 * a - b
                if T != one and 1 < gcd(d, N) < N:
                    wins += 1
        assert 2 * wins == h * len(tor2)
        print(f"   N={p}*{q}={N} (N mod 8 = {N % 8}), k={k:2d}, n=kN={n}: h={h:3d}, |G[2]|={len(tor2)}, "
              f"|G^2|={len(squares)}, squares of odd order={odd_order}, even order={even_order}, "
              f"odd part of h fails on {odd_part_h_fails}; factor-bearing ambiguous classes={split}; "
              f"pairs (S, half of S^2) that split N: {wins}/{h * len(tor2)}")


# --------------------------------------------------------------------------
# G. Bezout bound for polynomial readouts on a regular conic
# --------------------------------------------------------------------------
def control_G():
    print("G. Regular conic v^2 - s u^2 = t w^2 over F_p: polynomial readouts vanish on <= 2*deg points")
    worst1 = 0.0
    worst2 = 0.0
    for p in [7, 11, 13, 17, 19, 23, 29, 31, 41, 53]:
        sq = {x * x % p for x in range(1, p)}
        for s in range(1, p):
            if s in sq:
                continue
            for t in [1, 2, 3, 5]:
                pts = [(u, v, w) for u in range(p) for v in range(p) for w in range(p)
                       if (u or v or w) and (v * v - s * u * u - t * w * w) % p == 0]
                assert len(pts) == p * p - 1                     # p+1 projective points, p-1 vectors each
                for _ in range(40):
                    u0, v0, w0 = random.choice(pts)
                    c1 = sum(1 for P in pts if (P[0] * v0 - P[1] * u0) % p == 0)   # degree 1
                    co = [random.randrange(p) for _ in range(6)]
                    c2 = sum(1 for P in pts if (co[0] * P[0] * P[0] + co[1] * P[1] * P[1]
                                               + co[2] * P[2] * P[2] + co[3] * P[0] * P[1]
                                               + co[4] * P[0] * P[2] + co[5] * P[1] * P[2]) % p == 0)
                    if c2 < len(pts):                            # not identically zero on the conic
                        assert c1 <= 2 * (p - 1) and c2 <= 4 * (p - 1)
                        worst1 = max(worst1, c1 / (p - 1) / (p + 1))
                        worst2 = max(worst2, c2 / (p - 1) / (p + 1))
    print(f"   verified; largest observed fractions of projective points: degree 1 -> {worst1:.4f}, "
          f"degree 2 -> {worst2:.4f}  (Bezout bounds 2/(p+1) resp. 4/(p+1))")


# --------------------------------------------------------------------------
# H. Baseline: exact regular collision count (input eq. (4)) and QFT mass (eq. (1))
# --------------------------------------------------------------------------
def control_H():
    print("H. Input-log baselines: regular collision count (4) and proper-gcd QFT mass (1)")
    for p, q in [(7, 11), (11, 19), (7, 19), (13, 23), (11, 23)]:
        N = p * q
        D = next(d for d in range(2, N) if jacobi(d, N) == -1)
        sel_p = jacobi(D, p) == 1
        a, b = (p, q) if sel_p else (q, p)
        chia = (lambda x: chi(x, p)) if sel_p else (lambda x: chi(x, q))
        Hset = {x for x in range(N) if gcd(x, N) == 1 and chia(x) == 1}
        for s, t in [(1, 1), (3, 2), (5, 7), (2, 9), (4, 13)]:
            if gcd(s * t, N) != 1:
                continue
            Cc = sum(1 for x in Hset if (s * x + t) % N in Hset)
            rhs = (a - 2 - chia(-t * inverse(s, a) % a) - chia(t % a) - chia(s % a)) * (b - 2)
            assert 4 * Cc == rhs, (p, q, s, t, Cc, rhs)
        H = sorted(Hset)
        mass = 0.0
        for k in range(N):
            if 1 < gcd(k, N) < N:
                z = sum(cmath.exp(2j * math.pi * ((k * x) % N) / N) for x in H)
                mass += abs(z) ** 2 / (len(H) * N)
        expect = ((a - 1) + (a + 1) * (b - 1)) / (2 * N)
        assert abs(mass - expect) < 1e-7, (N, mass, expect)
        print(f"   N={N}: eq.(4) reproduced; proper-gcd QFT mass {mass:.6f} = {expect:.6f}")


if __name__ == "__main__":
    print("CPython", platform.python_version())
    for fn in (control_A, control_B, control_C, control_D, control_E, control_F, control_G, control_H):
        fn()
    print("ALL CONTROLS PASSED")
