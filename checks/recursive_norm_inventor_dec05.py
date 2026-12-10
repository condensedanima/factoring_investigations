#!/usr/bin/env python3
"""Recursive descent audit for the oriented-norm construction (2026-12-05).

Run from the repository root:   python3 checks/recursive_norm_inventor_dec05.py
Written for CPython 3.14.8, standard library only.  Expected output is recorded in
log/2026-12-05-recursive-norm-inventor.md.

Sections
 1. every child (c,h) is reachable from a public parent N = X^2 - c*M, M = s^2
 2. a descent step at a child keeps its orientation; the only return is a shared prime
 3. a factorization oracle for the children still leaves full column rank
 4. children far below sqrt(N) occur on a thin family only
 5. twisted rows X^2+kNY^2 = L*A with a mask v: orientation carries no genus label
"""
import math
import random
import sys
from math import comb, gcd, isqrt

GAMMA = 2.0 / math.sqrt(3.0)
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[:2] = b"\0\0"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i:: i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if sieve[i]]


def is_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def legendre(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return 1 if r == 1 else (-1 if r == p - 1 else 0)


def jacobi_secret(t, p, q):
    """(t/p), (t/q) through the hidden primes: analysis only, never used by a construction."""
    return legendre(t, p), legendre(t, q)


def sqrt_mod_pe(a, p, e):
    """A root of a modulo p^e for odd p, or None when a is a nonresidue mod p."""
    r = next((x for x in range(p) if x * x % p == a % p), None)
    if r is None:
        return None
    m, target = p, p**e
    while m < target:
        m2 = min(m * m, target)
        r = (r - (r * r - a) * pow(2 * r, -1, m2)) % m2
        m = m2
    return r % target


def crt(pairs):
    x, m = 0, 1
    for r, n in pairs:
        x += m * ((r - x) * pow(m, -1, n) % n)
        m *= n
    return x % m, m


def reduce_lattice(r, c, M):
    """Lagrange–Gauss reduction of {(X,Y) in Z^2 : X = rY (mod M)} for X^2 + c*Y^2.

    Returns the reduced basis (v, w): Q(v) <= Q(w), |<v,w>| <= Q(v)/2, |det| = M.
    Every lattice vector (X,Y) has M | X^2 - c*Y^2.
    """
    def q(v):
        return v[0] * v[0] + c * v[1] * v[1]

    def dot(a, b):
        return a[0] * b[0] + c * a[1] * b[1]

    a, b = (M, 0), (r % M, 1)
    while True:
        if q(b) < q(a):
            a, b = b, a
        qa = q(a)
        k = (2 * dot(a, b) + qa) // (2 * qa)
        if k == 0:
            return a, b
        b = (b[0] - k * a[0], b[1] - k * a[1])


def factor_trial(n, primes):
    n = abs(n)
    f = {}
    for p in primes:
        if p * p > n:
            break
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def rho_factor(n, rng):
    """One proper factor of an odd composite by Brent's variant of Pollard rho."""
    if n % 2 == 0:
        return 2
    while True:
        y, c, m = rng.randrange(1, n), rng.randrange(1, n), 128
        g, r, q = 1, 1, 1
        x = ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g < n:
            return g


def factor_int(n, primes, rng):
    """Complete factorization: trial division, Miller-Rabin, Pollard rho."""
    f = factor_trial(n, primes)
    stack = [q for q in f if q > primes[-1]]
    for q in list(stack):
        del f[q]
    while stack:
        m = stack.pop()
        if is_prime(m):
            f[m] = f.get(m, 0) + 1
            continue
        d = rho_factor(m, rng)
        stack += [d, m // d]
    return f


def class_key(R, f):
    return (1 if R < 0 else 0, tuple(sorted(p for p, e in f.items() if e % 2)))


def parent_for_child(c, h, s):
    """Public parent N = X^2 - c*s^2 whose reduced row is (X,1) with child R = c."""
    M = s * s
    X = h % c
    while X * X < 2 * c * M or X % 2 == 0 or gcd(X, s) != 1:
        X += c
    return X * X - c * M, X, M


def section1():
    print("== 1. every child (c,h) is reachable from a public parent ==")
    s_small = 2 * 3 * 5 * 7 * 11 * 13
    total = agree = 0
    for c in [15, 21, 35, 77, 91, 143, 221, 255, 323, 365]:
        for h in range(1, c):
            if gcd(h, c) != 1:
                continue
            N, X, M = parent_for_child(c, h, s_small)
            v, w = reduce_lattice(X % M, N, M)
            hp = (v[0] * w[0] - N * v[1] * w[1]) // M
            total += 1
            agree += (abs(v[0]) == X and abs(v[1]) == 1
                      and v[0] * v[0] + N <= GAMMA * M * math.sqrt(N)
                      and (v[0] * v[0] - N * v[1] * v[1]) == c * M
                      and gcd(hp, c) == 1 and hp * hp % c == N % c)
    print(f"exhaustive: children (c,h) tested={total}, parent row returned child c with a root of N mod c: {agree}")
    rng = random.Random(0x5EED1205)
    for c, s in [(10007 * 10009, 2 * 3 * 5 * 7 * 11 * 13 * 17), (1000003 * 1000033, 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19)]:
        agree = 0
        trials = 200
        for _ in range(trials):
            h = rng.randrange(1, c)
            if gcd(h, c) != 1:
                continue
            N, X, M = parent_for_child(c, h, s)
            v, w = reduce_lattice(X % M, N, M)
            hp = (v[0] * w[0] - N * v[1] * w[1]) // M
            agree += (abs(v[0]) == X and abs(v[1]) == 1
                      and v[0] * v[0] + N <= GAMMA * M * math.sqrt(N)
                      and (v[0] * v[0] - N * v[1] * v[1]) == c * M
                      and hp * hp % c == N % c)
        print(f"sampled: c={c} bits(c)={c.bit_length()} bits(N)={N.bit_length()} "
              f"agree={agree}/{trials}; child and root are functions of (N,X,M): c=(X^2-N)/M, h=X mod c")


def section2():
    print("== 2. descent at a child (c,h): X = hY (mod c) is forced; a return needs a shared prime ==")
    rng = random.Random(0x12055EED)
    small_primes = [q for q in primes_upto(200) if q >= 5]
    s_big = 2 * 3 * 5 * 7 * 11 * 13 * 17
    kk = 7
    for c in [101 * 103, 229 * 233, 10007 * 10009]:
        qs = [q for q in primes_upto(400) if c % q == 0]
        rows = shared = same = root_ok = skipped = 0
        pred = 0.0
        sizes = []
        for _ in range(30):
            h = rng.randrange(1, c)
            if gcd(h, c) != 1:
                continue
            N, X, M = parent_for_child(c, h, s_big)
            t = N % c
            if isqrt(t) ** 2 == t:  # nonsquare target, as at the parent
                skipped += 1
                continue
            split = [q for q in small_primes if c % q != 0 and t % q != 0 and legendre(t, q) == 1][:kk]
            sp2 = math.prod(q * q for q in split)
            Mp = c * sp2
            roots = [sqrt_mod_pe(t, q, 2) for q in split]
            # q | Y forces (X,Y) = q(X',Y') in the lattice of modulus Mp/q, hence Q >= q*Mp: impossible for q > gamma sqrt t
            pred += 2 ** (len(split) - 1) * sum(1 / q for q in qs if q <= GAMMA * math.sqrt(t))
            for mask in range(1 << (len(split) - 1)):
                pairs = [(h % c, c), (roots[0], split[0] ** 2)]
                pairs += [(((-1 if mask >> i & 1 else 1) * roots[i + 1]) % split[i + 1] ** 2, split[i + 1] ** 2)
                          for i in range(len(split) - 1)]
                r, _ = crt(pairs)
                v, w = reduce_lattice(r, t, Mp)
                A = (v[0] * v[0] - t * v[1] * v[1]) // Mp
                assert v[1] != 0 and 0 < abs(A) and abs(A) <= GAMMA * math.sqrt(t) * (1 + 1e-9)
                rows += 1
                g = gcd(v[1], c)
                if g > 1:
                    assert 1 < g < c and isqrt(t) < g <= GAMMA * math.sqrt(t)
                    shared += 1
                    continue
                same += (v[0] * pow(v[1], -1, c) % c == h % c)
                hp = (v[0] * w[0] - t * v[1] * w[1]) // Mp
                root_ok += (hp * hp % abs(A) == t % abs(A))
                sizes.append(abs(A) / math.sqrt(t))
        sizes.sort()
        print(f"c={c} bits={c.bit_length()} rows={rows} (30 children h, 2^6 orientations each; {skipped} square targets skipped): "
              f"root recovered mod c equals h in {same}/{rows - shared}; root of t mod |A| certified in "
              f"{root_ok}/{rows - shared}; shared prime gcd(Y,c)>1: {shared} (model rows*sum 1/q over q|c, q<=gamma sqrt t: "
              f"{pred:.1f}); |A|/sqrt(t) min/median/max={sizes[0]:.3f}/{sizes[len(sizes) // 2]:.3f}/{sizes[-1]:.3f}")

def semiprime(rng, bits):
    def gen():
        while True:
            x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
            if x % 4 != 3:
                x += 2
            while not is_prime(x):
                x += 4
            return x
    p = gen()
    q = gen()
    while q == p:
        q = gen()
    return p * q, min(p, q), max(p, q)


def squarefree_reciprocal_sum(x):
    """sum of 1/d over squarefree d <= x (sieve)."""
    mu = [1] * (x + 1)
    ps = primes_upto(isqrt(x) + 1)
    for q in ps:
        q2 = q * q
        for m in range(q2, x + 1, q2):
            mu[m] = 0
    return sum(1.0 / d for d in range(1, x + 1) if mu[d])


def section3():
    print("== 3. every child factored (oracle): are there dependencies? ==")
    rng = random.Random(0xB10C1205)
    primes = primes_upto(6000)
    N, p, q = semiprime(rng, 64)
    base = [l for l in primes if 3 <= l <= 31]
    split = [l for l in base if legendre(N, l) == 1]
    k = len(split)
    pw = {l: 2 for l in split}
    M = math.prod(l * l for l in split)
    while M <= 2 * math.sqrt(N):
        pw[split[0]] += 2
        M *= split[0] ** 2
    assert M <= 2 * split[0] ** 2 * math.sqrt(N)
    roots = [sqrt_mod_pe(N, l, pw[l]) for l in split]
    mods = [l ** pw[l] for l in split]
    T = 1 << (k - 1)
    keys, share, maxbits = [], {}, 0
    for mask in range(T):
        r, _ = crt([(roots[0], mods[0])] + [((roots[i], mods[i]) if not (mask >> (i - 1) & 1) else ((-roots[i]) % mods[i], mods[i]))
                                            for i in range(1, k)])
        v, _ = reduce_lattice(r, N, M)
        A = (v[0] * v[0] - N * v[1] * v[1]) // M
        assert v[1] != 0 and 0 < abs(A) <= GAMMA * math.sqrt(N) * (1 + 1e-9)
        f = factor_int(abs(A), primes, rng)
        assert math.prod(pp ** e for pp, e in f.items()) == abs(A) and all(is_prime(pp) for pp in f)
        keys.append(class_key(A, f))
        maxbits = max(maxbits, A.bit_length())
        for pp in f:
            share[pp] = share.get(pp, 0) + 1
    dist = len(set(keys))
    out = []
    for B in (10**2, 10**3, 10**4):
        obs = sum(comb(n, 2) for pp, n in share.items() if pp > B)
        out.append(f"B={B}: {obs}/{comb(T, 2) * 2 / (B * math.log(B)):.1f}")
    print(f"3a claim regime (modulus just above 2 sqrt N): N={N.bit_length()} bits, split primes<=31: k={k}, all orientations T={T}, "
          f"M/(2 sqrt N)={M / (2 * math.sqrt(N)):.2f} (<= l_1^2={split[0] ** 2}); children fully factored: "
          f"distinct signed classes={dist}, class collisions={T - dist}, signed-class rank={dist} of {T}; "
          f"largest child={maxbits} bits")
    print("   row pairs sharing one prime > B, observed / model C(T,2)*2/(B log B): " + "; ".join(out))
    # 3b. contrast: n=40 with an oversized modulus (every split prime <= 97 squared): many orientations, small world
    N, p, q = semiprime(rng, 20)
    base = [l for l in primes if 3 <= l <= 97]
    split = [l for l in base if legendre(N, l) == 1]
    k = len(split)
    pw = {l: 2 for l in split}
    M = math.prod(l * l for l in split)
    while M <= 2 * math.sqrt(N):
        pw[split[0]] += 2
        M *= split[0] ** 2
    roots = [sqrt_mod_pe(N, l, pw[l]) for l in split]
    mods = [l ** pw[l] for l in split]
    T = 1 << (k - 1)
    seen, dec, kinds, imprimitive = {}, [0] * 10, {"parallel/global": 0, "parallel/split": 0, "other/global": 0, "other/split": 0}, 0
    for mask in range(T):
        r, _ = crt([(roots[0], mods[0])] + [((roots[i], mods[i]) if not (mask >> (i - 1) & 1) else ((-roots[i]) % mods[i], mods[i]))
                                            for i in range(1, k)])
        v, _ = reduce_lattice(r, N, M)
        A = (v[0] * v[0] - N * v[1] * v[1]) // M
        assert v[1] != 0 and 0 < abs(A) <= GAMMA * math.sqrt(N) * (1 + 1e-9)
        dec[min(9, int(abs(A) / (GAMMA * math.sqrt(N)) * 10))] += 1
        f = factor_trial(A, primes)
        for pp in f:
            share[pp] = share.get(pp, 0) + 1
        key = class_key(A, f)
        imprimitive += (gcd(abs(v[0]), abs(v[1])) > 1)
        if key in seen:
            Aj, Xj, Yj = seen[key]
            w = isqrt(A * Aj)
            g = max(gcd(v[0] * Xj - M * w, N), gcd(v[0] * Xj + M * w, N))
            kinds[("parallel" if v[0] * Yj == Xj * v[1] else "other") + ("/split" if 1 < g < N else "/global")] += 1
        else:
            seen[key] = (A, v[0], v[1])
    X = GAMMA * math.sqrt(N)
    est = comb(T, 2) * squarefree_reciprocal_sum(int(X)) / (4 * X)
    print(f"3b contrast, oversized modulus: N={N.bit_length()} bits, k={k}, T={T}, log2(M/sqrt N)={math.log2(M / math.sqrt(N)):.1f}; "
          f"deciles of |A|/(gamma sqrt N)={[round(d / T, 3) for d in dec]}; class collisions={T - len(seen)} "
          f"(uniform-child model {est:.0f}), by kind {kinds}; imprimitive rows (X,Y)=g(X',Y'), g>1: {imprimitive}; "
          f"distinct classes={len(seen)} of {T}")


def section4():
    print("== 4. children far below sqrt N come only from near-square rows with a huge square divisor ==")
    rng = random.Random(0xC0120504)
    J, samples = 60, 30000
    scales = [10**6, 10**7, 10**8]
    deltas = (0.0, 0.2)
    print(f"Y=1 probes X=ceil(sqrt N)+j, j<=J={J}; modulus must be an even power of 3 with 2 sqrt N/gamma < M <= 3N/16 "
          f"and child A=(X^2-N)/M <= gamma sqrt N - 2N/M; {samples} odd nonsquare N per window")
    for Z in scales:
        sq = math.sqrt(Z)
        model = {}
        for delta in deltas:
            E = 0.0
            for a in range(1, 40):
                s2 = 3.0 ** (2 * a)
                win = max(0.0, min(J, GAMMA * s2 / 2 - sq, s2 * math.exp(-delta * math.log(Z)) / 2))
                if s2 > 2 * J * sq:
                    break
                E += win / s2  # two root classes mod 3^(2a), halved for (N/3)=1
            model[delta] = 1 - math.exp(-E)
        hits = {d: 0 for d in deltas}
        child_max = 0
        for _ in range(samples):
            N = rng.randrange(Z // 2 + 1, Z) | 1
            x0 = isqrt(N)
            if x0 * x0 == N:
                continue
            got = {d: False for d in deltas}
            for j in range(1, J + 1):
                W = (x0 + j) ** 2 - N
                g, v3 = W, 0
                while g % 3 == 0:
                    g //= 3
                    v3 += 1
                Mq = 3 ** (2 * (v3 // 2))
                if Mq <= 2 * sq / GAMMA or Mq > 3 * N / 16:
                    continue
                A = W // Mq
                if A > GAMMA * sq - 2 * N / Mq:
                    continue
                child_max = max(child_max, A)
                for d in deltas:
                    got[d] |= A <= math.pow(N, 0.5 - d)
            for d in deltas:
                hits[d] += got[d]
        print(f"Z={Z}: fraction of N with such a row, observed / model 1-exp(-E): "
              + "; ".join(f"delta={d}: {hits[d] / samples:.5f}/{model[d]:.5f}" for d in deltas)
              + f"; largest child seen={child_max} (2J*sqrt(Z)/(2 sqrt(Z)/gamma)={2 * J * GAMMA:.0f})")


def section5():
    print("== 5. twisted rows X^2+kNY^2 = L*A, (X/v)^2 = t*A (mod N), t = L/v^2 ==")
    rng = random.Random(0xD0C1205)
    primes = primes_upto(6000)
    for rep in range(3):
        N, p, q = semiprime(rng, 17 if rep < 2 else 18)
        k = 1
        cand = [P for P in primes if 500 < P <= 6000 and legendre(-k * N, P) == 1]
        P1, P2 = cand[-1], cand[-2]
        L = P1 * P2
        assert 2 * math.sqrt(k * N) < L <= 3 * N / 16
        r1, r2 = sqrt_mod_pe(-k * N, P1, 1), sqrt_mod_pe(-k * N, P2, 1)
        v_mask = rng.randrange(2, N)
        while gcd(v_mask, N) != 1:
            v_mask = rng.randrange(2, N)
        t = L * pow(v_mask, -2, N) % N
        vinv = pow(v_mask, -1, N)
        out = []
        genus_ok = genus_all = nprime = 0
        labels = []
        for s1 in (1, -1):
            for s2 in (1, -1):
                r, _ = crt([(s1 * r1 % P1, P1), (s2 * r2 % P2, P2)])
                (X, Y), (Z, W) = reduce_lattice(r, k * N, L)
                A = (X * X + k * N * Y * Y) // L
                assert 0 < A <= GAMMA * math.sqrt(k * N) * (1 + 1e-9) and Y != 0
                assert pow(X * vinv % N, 2, N) == t * A % N
                hp = (X * Z + k * N * Y * W) // L
                assert (hp * hp + k * N) % A == 0
                nprime += is_prime(A)
                labels.append(A)
                if gcd(A, N) == 1:
                    genus_all += 1
                    Ap, Aq = jacobi_secret(A, p, q)
                    Lp, Lq = jacobi_secret(L, p, q)
                    genus_ok += (Ap * Lp == 1 and Aq * Lq == 1)
        tp, tq = jacobi_secret(t, p, q)
        print(f"N={N} L={P1}*{P2}={L} Jacobi(t,N)={(tp * tq)}: children A for the four orientation pairs={labels}; "
              f"distinct={len(set(labels))}, prime={nprime}/4; "
              f"(A/p)(L/p)=(A/q)(L/q)=+1 in {genus_ok}/{genus_all} coprime children; hidden (t/p),(t/q)=({tp},{tq})")


def main():
    print("CPython", sys.version.split()[0])
    section1()
    section2()
    section3()
    section4()
    section5()
    print("ALL ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
