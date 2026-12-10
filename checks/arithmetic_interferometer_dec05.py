#!/usr/bin/env python3
"""Arithmetic-interferometer checks (2026-12-05).

Python 3.14.8, standard library only, fixed seed 20261205.

  1. dichotomy  : for F(a)=a^k-c mod N the number of units a with proper
                  gcd(a^k-c,N) equals cp*(q-1-cq)+cq*(p-1-cp), cr=gcd(k,r-1) or 0.
  2. lucas      : R=binom(t,k) mod N (k<p) has CRT digits binom(t mod p,k) and
                  binom(t mod q,k); gcd(R-u,N) is proper exactly for u equal to
                  one digit and not the other; list rule rate ~ 2(m+1)/min(p,q).
  3. twosided   : digit sieve.  Sound, polynomial for 8U^3<=N, succeeds exactly
                  when both digits of R lie in [0,U] and differ; silent on
                  one-sided or equal digits; lattice enumeration = brute force.
  4. cyclotomic : gcd(Res(x^N-x,Phi_k) mod N, N) is 1 or N, never proper;
                  it is N exactly when k | N-1.
  5. euler      : w=a^((N-1)/2) equals a^((p+q-2)/2) in both fibers; local orders
                  of w are generically of size ~r, public menu never splits.
  6. trinomials : #roots of x^A+c x^B+d on F_r^* is at most gcd(K,r-1)*A/K,
                  K=gcd(A,B) (degree after y=x^K).  In the search, every count
                  above the best torsion-free (gcd(K,r-1)=1) count has K>1.

Run: python3 checks/arithmetic_interferometer_dec05.py
"""
import math
import random
from math import comb, gcd, isqrt

rng = random.Random(20261205)


def sieve(n):
    f = list(range(n + 1))
    for i in range(2, n + 1):
        if f[i] == i:
            for j in range(i * i, n + 1, i):
                if f[j] == j:
                    f[j] = i
    return [i for i in range(2, n + 1) if f[i] == i]


PRIMES = sieve(5000)


def crt(a, b, p, q):
    """x = a mod p, x = b mod q."""
    return (a + p * (((b - a) * pow(p, -1, q)) % q)) % (p * q)


def order(x, r):
    o, y = 1, x % r
    while y != 1:
        y = y * x % r
        o += 1
    return o


# ------------------------------------------------------------------ 1
def section_dichotomy():
    print("== 1. dichotomy: exact split count for F(a)=a^k-c mod N")
    ps = [x for x in PRIMES if 100 < x < 400]
    done = 0
    while done < 6:
        p, q = rng.sample(ps, 2)
        N, k, c = p * q, rng.choice([1, 2, 3, 4, 5, 6, 8, 12, 30]), 0
        c = rng.randrange(2, N)
        if gcd(c, N) != 1:
            continue
        done += 1

        def zc(r):
            g = gcd(k, r - 1)
            return g if pow(c, (r - 1) // g, r) == 1 else 0

        cp, cq = zc(p), zc(q)
        predicted = cp * ((q - 1) - cq) + cq * ((p - 1) - cp)
        observed = sum(1 < gcd(pow(a, k, N) - c, N) < N
                       for a in range(1, N) if gcd(a, N) == 1)
        assert observed == predicted, (N, k, c, observed, predicted)
        print(f"  N={p}*{q}={N} k={k}: proper gcds observed={observed} predicted={predicted}")


# ------------------------------------------------------------------ 2
def binom_mod(t, k, N):
    R = 1
    for i in range(1, k + 1):
        R = R * ((t - k + i) % N) % N * pow(i, -1, N) % N
    return R


def section_lucas():
    print("== 2. lucas: binomial probe R=binom(t,k) mod N (k<p)")
    ps = [x for x in PRIMES if 200 < x < 700]
    for _ in range(8):
        p, q = rng.sample(ps, 2)
        N, k = p * q, rng.choice([1, 2, 3, 5, 8])
        t = rng.randrange(0, N)
        R = binom_mod(t, k, N)
        up, uq = comb(t % p, k) % p, comb(t % q, k) % q      # reduced CRT digits
        assert (R % p, R % q) == (up, uq)
        cand = {0, 1, 2, up, uq, (up + 1) % N, (uq + 1) % N} | {rng.randrange(0, N) for _ in range(12)}
        for u in cand:
            assert (1 < gcd(R - u, N) < N) == ((u % p == up) != (u % q == uq)), (N, k, t, u)
        print(f"  N={N} k={k} t={t}: digits of t ({t % p},{t % q}); proper gcd exactly when u agrees with R in one fiber")
    ps = [x for x in PRIMES if 150 < x < 260]
    for k, m in ((1, 5), (1, 20), (2, 10), (3, 20)):
        p, q = rng.sample(ps, 2)
        N = p * q
        L = {comb(s, k) for s in range(m + 1)}
        Sp = [frozenset(s for s in L if s % p == comb(a, k) % p) for a in range(p)]
        Sq = [frozenset(s for s in L if s % q == comb(b, k) % q) for b in range(q)]
        cntq = {}
        for X in Sq:
            cntq[X] = cntq.get(X, 0) + 1
        predicted = sum(q - cntq.get(X, 0) for X in Sp)    # a hit needs different matched list elements
        T = 40000
        hits = 0
        for _ in range(T):
            R = binom_mod(rng.randrange(0, N), k, N)
            hits += any(1 < gcd(R - s, N) < N for s in L)
        print(f"  k={k} list {{binom(s,k):s<={m}}} at N={p}*{q}: predicted rate {predicted / N:.5f}"
              f" (~2|L|/min(p,q)={2 * len(L) / min(p, q):.5f}), observed {hits / T:.5f}")


# ------------------------------------------------------------------ 3
def lagrange_reduce(b1, b2):
    def n2(v):
        return v[0] * v[0] + v[1] * v[1]
    if n2(b2) < n2(b1):
        b1, b2 = b2, b1
    while True:
        mu = round((b1[0] * b2[0] + b1[1] * b2[1]) / n2(b1))
        if mu == 0:
            return b1, b2
        b2 = (b2[0] - mu * b1[0], b2[1] - mu * b1[1])
        if n2(b2) < n2(b1):
            b1, b2 = b2, b1


def digits_from(s, m, U, N, R):
    """(u,v) with u+v=s, uv=m, Rs-m=R^2 mod N, 0<=u<v<=U, else None."""
    if (R * s - m - R * R) % N or not (0 <= s <= 2 * U and 0 <= m <= U * U):
        return None
    d = s * s - 4 * m
    if d < 0:
        return None
    r = isqrt(d)
    if r * r != d or (s - r) % 2:
        return None
    u, v = (s - r) // 2, (s + r) // 2
    return (u, v) if 0 <= u < v <= U else None


def two_sided_lattice(N, R, U):
    """Enumerate all (s,m) with Rs-m=R^2 mod N, 0<=s<=2U, 0<=m<=U^2."""
    S, M = 2 * U, U * U
    b1, b2 = lagrange_reduce((1.0 / S, (R % N) / M), (0.0, N / M))
    w, C = (0.0, ((-R * R) % N) / M), (0.5, 0.5)       # particular solution (0,-R^2)
    det = b1[0] * b2[1] - b1[1] * b2[0]
    d0, d1 = w[0] - C[0], w[1] - C[1]
    x, y = (d0 * b2[1] - d1 * b2[0]) / det, (b1[0] * d1 - b1[1] * d0) / det
    w = (w[0] - round(x) * b1[0] - round(y) * b2[0], w[1] - round(x) * b1[1] - round(y) * b2[1])
    n1 = math.hypot(*b1)
    e1, e2 = (b1[0] / n1, b1[1] / n1), (-b1[1] / n1, b1[0] / n1)
    h2 = b2[0] * e2[0] + b2[1] * e2[1]
    c21 = b2[0] * e1[0] + b2[1] * e1[1]
    alpha = (w[0] - C[0]) * e1[0] + (w[1] - C[1]) * e1[1]
    beta = (w[0] - C[0]) * e2[0] + (w[1] - C[1]) * e2[1]
    rad, out, raw = math.sqrt(0.5), [], 0
    for j in range(math.floor((-rad - beta) / abs(h2)) - 1, math.ceil((rad - beta) / abs(h2)) + 2):
        aj = alpha + j * c21
        for i in range(math.floor((-rad - aj) / n1) - 1, math.ceil((rad - aj) / n1) + 2):
            s, m = w[0] + i * b1[0] + j * b2[0], w[1] + i * b1[1] + j * b2[1]
            if -1e-9 <= s <= 1 + 1e-9 and -1e-9 <= m <= 1 + 1e-9:
                raw += 1
                got = digits_from(round(s * S), round(m * M), U, N, R)
                if got:
                    out.append(got)
    return sorted(set(out)), raw


def two_sided_bruteforce(N, R, U):
    found = {digits_from(s, (R * s - R * R) % N, U, N, R) for s in range(2 * U + 1)}
    return sorted(found - {None})


def two_sided_rule(N, R, U):
    """Sound rule: sieve candidates whose gcd(R-u,N) is a proper divisor."""
    return [(u, v) for (u, v) in two_sided_lattice(N, R, U)[0] if 1 < gcd(R - u, N) < N]


def section_twosided():
    print("== 3. twosided: digit sieve (both CRT digits of R in [0,U], distinct)")
    ps = [x for x in PRIMES if 2000 < x < 4000]
    raws, planted = [], 0
    for _ in range(40):
        p, q = rng.sample(ps, 2)
        N, U = p * q, round((p * q / 8) ** (1 / 3))
        up = rng.randrange(0, U)
        uq = rng.choice([x for x in range(0, U) if x != up])
        R = crt(up, uq, p, q)
        lat, raw = two_sided_lattice(N, R, U)
        want = [(min(up, uq), max(up, uq))]
        assert lat == two_sided_bruteforce(N, R, U) == want, (N, U, lat, want)
        raws.append(raw)
        assert gcd(R - lat[0][0], N) in (p, q)
        planted += 1
        assert two_sided_rule(N, crt(up, q - 2, p, q), U) == []        # one-sided digit: silent
        assert two_sided_rule(N, up, U) == [] and len(two_sided_lattice(N, up, U)[0]) > 1   # equal digits: candidates, no split
        R2 = rng.randrange(1, N)
        if gcd(R2, N) != 1:
            continue
        small = R2 % p <= U and R2 % q <= U and R2 % p != R2 % q
        assert bool(two_sided_rule(N, R2, U)) == small, (N, R2)
    print(f"  {planted} planted instances recovered (lattice = brute force) and split; "
          f"silent on one-sided and on equal digits; raw lattice candidates max {max(raws)}")


# ------------------------------------------------------------------ 4
def pmul(A, B, N=None):
    C = [0] * (len(A) + len(B) - 1)
    for i, x in enumerate(A):
        if x:
            for j, y in enumerate(B):
                C[i + j] += x * y
    return [z % N for z in C] if N else C


def pmod(A, Phi, N=None):
    """Remainder modulo the monic integer polynomial Phi."""
    A, d = A[:], len(Phi) - 1
    while len(A) > d:
        c = A.pop()
        if N:
            c %= N
        if c:
            sh = len(A) - d
            for i in range(d):
                A[sh + i] -= c * Phi[i]
            if N:
                A = [z % N for z in A]
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A


def pdivexact(A, B):
    A, db = A[:], len(B) - 1
    out = [0] * (len(A) - len(B) + 1)
    while len(A) > db:
        c, sh = A[-1], len(A) - 1 - db
        for i in range(len(B)):
            A[sh + i] -= c * B[i]
        out[sh] = c
        while A and A[-1] == 0:
            A.pop()
    assert not A, A
    return out


def cyclotomic(k):
    P, Q = [1], [1]            # numerator and denominator of prod_{d|k} (x^d-1)^mu(k/d)
    for d in range(1, k + 1):
        if k % d:
            continue
        n = k // d
        pr = [r for r in PRIMES if n % r == 0]
        if any(n % (r * r) == 0 for r in pr):
            continue
        f = [-1] + [0] * (d - 1) + [1]
        if len(pr) % 2 == 0:
            P = pmul(P, f)
        else:
            Q = pmul(Q, f)
    return pdivexact(P, Q)


def det_int(M):
    M, n, sign, prev = [row[:] for row in M], len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            rows = [i for i in range(k + 1, n) if M[i][k]]
            if not rows:
                return 0
            M[k], M[rows[0]] = M[rows[0]], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def section_cyclotomic():
    print("== 4. cyclotomic: Res(x^N-x,Phi_k) mod N is 1 or N, never a proper gcd")
    ps = [x for x in PRIMES if 300 < x < 700]
    checked = both = 0
    for _ in range(12):
        p, q = rng.sample(ps, 2)
        N = p * q
        for k in range(2, 13):
            Phi = cyclotomic(k)
            d = len(Phi) - 1
            res, base, e = [1], [0, 1], N
            while e:
                if e & 1:
                    res = pmod(pmul(res, base, N), Phi, N)
                base = pmod(pmul(base, base, N), Phi, N)
                e >>= 1
            Bm = res + [0] * max(0, 2 - len(res))
            Bm[1] -= 1                                   # x^N - x modulo Phi, coefficients lifted to Z
            mat = [[0] * d for _ in range(d)]
            for i in range(d):
                col = pmod(pmul([0] * i + [1], Bm), Phi) + [0] * d
                for j in range(d):
                    mat[j][i] = col[j]                   # det = Res(Phi, x^N-x) up to sign
            g = gcd(abs(det_int(mat)), N)
            assert g in (1, N), (N, k, g)
            assert (g == N) == ((N - 1) % k == 0), (N, k, g)
            checked += 1
            both += g == N
    print(f"  {checked} (N,k) pairs: gcd in {{1,N}} always; equals N in {both} cases, "
          f"exactly those with k | N-1")


# ------------------------------------------------------------------ 5
def section_euler():
    print("== 5. euler torsion probe w=a^((N-1)/2) mod N")
    N, a = 77, 2
    w = pow(a, (N - 1) // 2, N)
    r = order(w, N)
    print(f"  N=77,a=2: w={w}, ord_N(w)={r}, gcd(w^5-1,N)={gcd(pow(w, 5, N) - 1, N)}, "
          f"gcd(w^3-1,N)={gcd(pow(w, 3, N) - 1, N)}")
    assert (w, r) == (25, 15) and gcd(pow(w, 5, N) - 1, N) == 11 and gcd(pow(w, 3, N) - 1, N) == 7
    ps = [x for x in PRIMES if 500 < x < 1000]
    sizes, asym, menuhits = [], 0, 0
    menu = [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16]
    for _ in range(200):
        p, q = rng.sample(ps, 2)
        N, a = p * q, 0
        while gcd(a, N) != 1:
            a = rng.randrange(2, N)
        w, e = pow(a, (N - 1) // 2, N), (p + q - 2) // 2
        assert w % p == pow(a, e, p) and w % q == pow(a, e, q)
        rp, rq = order(w, p), order(w, q)
        sizes.append(max(rp, rq))
        asym += rp != rq
        menuhits += any(1 < gcd(pow(w, (N - 1) // d, N) - 1, N) < N for d in menu + [1])
    sizes.sort()
    print(f"  200 random N=pq, 500<p,q<1000: equal local exponent (p+q-2)/2 verified; "
          f"local orders differ in {asym}/200; max(r_p,r_q): median {sizes[100]}, min {sizes[0]}; "
          f"menu (N-1)/d splits {menuhits}/200")


def section_trinomials():
    print("== 6. trinomials: #roots <= gcd(K,r-1)*A/K; large counts only with a torsion factor")
    for r in (101, 251, 499):
        A_MAX = 60
        cnt = {}
        for x in range(1, r):
            p, v = [1] * (A_MAX + 1), 1
            for e in range(1, A_MAX + 1):
                v = v * x % r
                p[e] = v
            for A in range(2, A_MAX + 1):
                for B in range(1, A):
                    for c in (-3, -1, 1, 3):
                        for d in (-3, -1, 1, 3):
                            if (p[A] + c * p[B] + d) % r == 0:
                                cnt[(A, B, c, d)] = cnt.get((A, B, c, d), 0) + 1
        best, reduced = (0,), (0,)
        for (A, B, c, d), n in cnt.items():
            K = gcd(A, B)
            Kp = gcd(K, r - 1)
            assert n <= Kp * (A // K), (r, A, B, c, d, n)    # at most Kp lifts of each root of the reduced trinomial
            if n > best[0]:
                best = (n, A, B, c, d, Kp)
            if Kp == 1 and n > reduced[0]:
                reduced = (n, A, B, c, d)
        above = [k for k, n in cnt.items() if n > reduced[0]]
        assert all(gcd(gcd(k[0], k[1]), r - 1) > 1 for k in above)
        print(f"  r={r}: {len(cnt)} soluble trinomials, A<=60: max roots {best[0]} at (A,B,c,d)={best[1:5]}"
              f" with gcd(K,r-1)={best[5]}; max roots when gcd(K,r-1)=1: {reduced[0]} at (A,B,c,d)={reduced[1:5]}")


if __name__ == "__main__":
    section_dichotomy()
    section_lucas()
    section_twosided()
    section_cyclotomic()
    section_euler()
    section_trinomials()
    print("all assertions passed")
