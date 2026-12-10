#!/usr/bin/env python3
"""Root-normalized Fourier rounding of the four-root state: finite checks.

Companion of log/positive-circuit-sampler.md.  Python >= 3.8, standard library only.

    python3 checks/positive_circuit_sampler.py          # full run (about half a minute)
    python3 checks/positive_circuit_sampler.py quick    # reduced sizes

Conventions.  N = pq with distinct odd primes, e_N(x) = exp(2 pi i x / N), and u is the
mixed square root of 1 (u = 1 mod p, u = -1 mod q).  A center a has the four roots
R = {w, -w, uw, -uw} of a (a twist only relabels the center).  With unit phases z_x the
Born law of the additive Fourier register is  P(k) = |sum_x z_x e_N(x k)|^2 / (4N).
The root-normalized coordinate is  kappa = 2 w k mod N.  In it the law of every center is

    N Q(kappa) = 1 + 1/2 Re[z0 e_1] + 1/2 Re[z1 e_u] + 1/2 Re[h2 e_v2] + 1/2 Re[h3 e_v3],
    e_nu = e_N(nu kappa),  z0 = z_w conj(z_-w),  z1 = z_uw conj(z_-uw),
    h2 = z_w conj(z_-uw) + z_uw conj(z_-w),   h3 = z_w conj(z_uw) + z_-uw conj(z_-w),
    v2 = (1+u)/2 = q * (q^-1 mod p),   v3 = (1-u)/2 = p * (p^-1 mod q).

The factor-free simulator is the public part  N S = 1 + 1/2 Re[z0 e_1].  For any
partition into cyclic intervals J:

    TV(Q, S) <= (1/(2N)) sum_J [ 1/2 min(|J|, csc_u) + |h2|/2 min(|J|, csc_2)
                                  + |h3|/2 min(|J|, csc_3) ],
    csc_x = 1/|sin(pi nu_x / N)|,
which for M intervals is at most M/(2N) * (csc_u/2 + csc_2 + csc_3).
With r=(sqrt(1+4N)-1)/2 this is <= M*(1/(8*sqrt(N+1))+1/(2*r)).

Sections:  A exact CRT identities, DFT support and the roots-of-unity circuit,
B interval partitions, C fragmented cells, D general phases, E every center against the
native coordinate, F sharpness through additive noise, G the rejection sampler,
H the signed-amplitude experiment and the squared readout of constructive-salie-probe.md.
Each line reports measured value, bound and PASS/FAIL; exit status is nonzero on FAIL.
These finite checks exercise the formulas; they are not the asymptotic statements.
"""
import cmath
import math
import random
import sys
import time

TOL = 1e-9
FAILS = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))
    if not ok:
        FAILS.append(name)


def inv(a, m):
    return pow(a % m, -1, m)


def crt(a, p, b, q):
    return ((a % p) * q * inv(q, p) + (b % q) * p * inv(p, q)) % (p * q)


def csc(N, nu):
    assert nu % N != 0
    return 1.0 / abs(math.sin(math.pi * (nu % N) / N))


def tones_of(N, p, q):
    u = crt(1, p, -1, q)
    h = inv(2, N)
    return u, h * (1 + u) % N, h * (1 - u) % N


def tables(N):
    E = [cmath.exp(2j * math.pi * i / N) for i in range(N)]
    C = [math.cos(2 * math.pi * i / N) for i in range(N)]
    return E, C


def unit_squares(N):
    """y -> roots, over all unit squares y (four roots each)."""
    d = {}
    for x in range(1, N):
        if math.gcd(x, N) == 1:
            d.setdefault(x * x % N, []).append(x)
    return d


def born(N, E, roots, phases):
    P = [0.0] * N
    for k in range(N):
        s = 0j
        for r, z in zip(roots, phases):
            s += z * E[(r * k) % N]
        P[k] = (s.real * s.real + s.imag * s.imag) / (4.0 * N)
    return P


def born_free(N, C, w, u):
    """Phase-free Born law at a center with root w, from the cosine table."""
    uw = (u * w) % N
    return [((C[(w * k) % N] + C[(uw * k) % N]) ** 2) / N for k in range(N)]


def normalized(N, P, w):
    i2w = inv(2 * w, N)
    return [P[(i2w * kap) % N] for kap in range(N)]


def sim_law(N, E, z0):
    """Public part of the normalized law: (1 + Re[z0 e_N(kappa)]/2)/N."""
    return [(1.0 + 0.5 * (z0 * E[kap]).real) / N for kap in range(N)]


def sim_free(N, C):
    return [(1.0 + 0.5 * C[kap]) / N for kap in range(N)]


def prefix(vals):
    p = [0.0] * (len(vals) + 1)
    s = 0.0
    for i, v in enumerate(vals):
        s += v
        p[i + 1] = s
    return p


def cells_floor(N, M):
    b = [(j * N) // M for j in range(M + 1)]
    return [(b[j], b[j + 1]) for j in range(M)]


def tv_cells(diff, pre, cells_):
    return 0.5 * sum(abs(pre[b] - pre[a]) for a, b in cells_)


def frag_bound(N, lens, tones):
    return sum(a * min(L, csc(N, nu)) for L in lens for nu, a in tones) / (2.0 * N)


def fourier_coef(N, E, f, nu):
    s = 0j
    for k in range(N):
        s += f[k] * E[(-nu * k) % N]
    return s


def smooth(P, B):
    N = len(P)
    return [sum(P[(kap - j) % N] for j in range(B)) / B for kap in range(N)]


def noise_upper_B(N, tones, B):
    return 0.5 * sum(a * min(1.0, csc(N, nu) / B) for nu, a in tones)


def random_unit(N, rng):
    w = rng.randrange(2, N)
    while math.gcd(w, N) != 1:
        w = rng.randrange(2, N)
    return w


def is_probable_prime(n):
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0:
            return n == sp
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def random_prime(a, b, rng):
    for _ in range(4000):
        c = rng.randrange(a | 1, b + 1, 2)
        if is_probable_prime(c):
            return c
    return None


def random_semiprime(lo, hi, rng):
    """(p, q), lo <= p q <= hi, both primes between (sqrt N)/2 and 2 sqrt N."""
    for _ in range(200):
        t = rng.randrange(lo, hi + 1)
        s = math.isqrt(t)
        p = random_prime(max(3, (s + 1) // 2), 2 * s, rng)
        if p is None:
            return None
        qlo = max(3, (lo + p - 1) // p, (p + 1) // 2)
        qhi = min(hi // p, 2 * p)
        if qlo > qhi:
            continue
        q = random_prime(qlo, qhi, rng)
        if q is not None and q != p:
            return p, q
    return None


QUICK = len(sys.argv) > 1 and sys.argv[1] == "quick"
FIXTURES = [(3, 5), (3, 11), (5, 11), (5, 7), (7, 11), (7, 13), (17, 23), (17, 103),
            (31, 37), (37, 41), (41, 43), (61, 67)]
if QUICK:
    FIXTURES = FIXTURES[:8]
MS = [4, 16, 64, 256] if not QUICK else [4, 16, 64]
rng = random.Random(20261206)


def main():
    t0 = time.time()
    print("python", sys.version.split()[0])
    print("fixtures (p,q):", FIXTURES)

    # ---------------------------------------------------------------- A. exact structure
    print("\n[A] exact CRT identities of the hidden tones, DFT support, roots-of-unity circuit")
    for p, q in FIXTURES:
        N = p * q
        u, v2, v3 = tones_of(N, p, q)
        ok = (v2 == q * inv(q, p) % N and v3 == p * inv(p, q) % N
              and (v2 + v3) % N == 1 and (2 * v2 - 1) % N == u and (1 - 2 * v3) % N == u
              and (v2 * v3) % N == 0 and math.gcd(v2, N) == q and math.gcd(v3, N) == p
              and p + 1 <= u <= N - q - 1)
        w = random_unit(N, rng)
        ok = ok and (2 * w) * v2 % N == (w + u * w) % N and (2 * w) * v3 % N == (w - u * w) % N
        E, C = tables(N)
        roots = [w, (-w) % N, (u * w) % N, (-u * w) % N]
        zw, zm, zuw, zumw = [cmath.exp(1j * rng.uniform(0, 2 * math.pi)) for _ in range(4)]
        phases = [zw, zm, zuw, zumw]
        Q = normalized(N, born(N, E, roots, phases), w)
        NQ = [N * v for v in Q]
        z0, z1 = zw * zm.conjugate(), zuw * zumw.conjugate()
        h2 = zw * zumw.conjugate() + zuw * zm.conjugate()
        h3 = zw * zuw.conjugate() + zumw * zm.conjugate()
        want = {0: N + 0j, 1: N * z0 / 4, N - 1: N * z0.conjugate() / 4,
                u: N * z1 / 4, N - u: N * z1.conjugate() / 4,
                v2: N * h2 / 4, N - v2: N * h2.conjugate() / 4,
                v3: N * h3 / 4, N - v3: N * h3.conjugate() / 4}
        err = 0.0
        for nu, val in want.items():
            err = max(err, abs(fourier_coef(N, E, NQ, nu) - val))
        for nu in [rng.randrange(N) for _ in range(60 if QUICK else 200)]:
            if nu not in want:
                err = max(err, abs(fourier_coef(N, E, NQ, nu)))
        # the roots-of-unity state with the pushed-forward phases has, in its own native
        # coordinate k' = w k (so kappa = 2 k'), exactly the law Q
        P1 = born(N, E, [1, N - 1, u, N - u], phases)
        err = max(err, max(abs(P1[kp] - Q[(2 * kp) % N]) for kp in range(N)))
        check("A N=%d" % N, ok and err < 1e-7 * N, "identities=%s max error %.2e" % (ok, err))

    # ---------------------------------------------------------------- B. interval partitions
    print("\n[B] phase-free cyclic intervals: TV(true, simulator) versus the bound")
    for p, q in FIXTURES:
        N = p * q
        E, C = tables(N)
        u, v2, v3 = tones_of(N, p, q)
        tones = [(u, 0.5), (v2, 1.0), (v3, 1.0)]
        Q = normalized(N, born_free(N, C, 1, u), 1)
        d = [a - b for a, b in zip(Q, sim_free(N, C))]
        pre = prefix(d)
        for M in MS:
            cs = cells_floor(N, M)
            tv = tv_cells(d, pre, cs)
            lens = [b - a for a, b in cs]
            bd = frag_bound(N, lens, tones)
            simple = (M / (2.0 * N)) * (csc(N, u) / 2 + csc(N, v2) + csc(N, v3))
            r = (math.sqrt(1 + 4*N) - 1) / 2
            univ = M * (1/(8*math.sqrt(N+1)) + 1/(2*r))
            long_enough = min(lens) >= max(csc(N, t[0]) for t in tones)
            check("B N=%d M=%d" % (N, M), tv <= bd + TOL and bd <= simple + TOL
                  and simple <= univ + TOL,
                  "TV=%.3e bound=%.3e univ=%.3e csc=(%.2f,%.2f,%.2f) TV*N/M=%.3f%s"
                  % (tv, bd, univ, csc(N, u), csc(N, v2), csc(N, v3), tv * N / M,
                     "" if long_enough else " (cells shorter than a csc)"))

    # ---------------------------------------------------------------- C. fragmented cells
    print("\n[C] cells made of many short fragments: TV versus the fragment bound")
    for p, q in ([(7, 11), (17, 103)] if QUICK else [(7, 11), (17, 103), (31, 37), (61, 67)]):
        N = p * q
        E, C = tables(N)
        u, v2, v3 = tones_of(N, p, q)
        tones = [(u, 0.5), (v2, 1.0), (v3, 1.0)]
        Q = normalized(N, born_free(N, C, 1, u), 1)
        d = [a - b for a, b in zip(Q, sim_free(N, C))]
        for L, M in [(1, 3), (2, 5), (5, 7), (17, 3), (64, 4), (1, 8)]:
            blocks = [(i * L, min((i + 1) * L, N)) for i in range((N + L - 1) // L)]
            groups = {}
            for i, (a, b) in enumerate(blocks):
                groups.setdefault(i % M, []).extend(range(a, b))
            tv = 0.5 * sum(abs(sum(d[k] for k in g)) for g in groups.values())
            bd = frag_bound(N, [b - a for a, b in blocks], tones)
            check("C N=%d L=%d M=%d" % (N, L, M), tv <= bd + TOL,
                  "cells=%d fragments=%d TV=%.3e bound=%.3e" % (M, len(blocks), tv, bd))

    # ---------------------------------------------------------------- D. general phases
    print("\n[D] random unit phases at random centers: TV versus the |h2|,|h3| bound")
    for p, q in ([(5, 11), (17, 103)] if QUICK else [(5, 11), (7, 11), (17, 103), (37, 41), (61, 67)]):
        N = p * q
        E, C = tables(N)
        u, v2, v3 = tones_of(N, p, q)
        worst = 0.0
        okall = True
        for _ in range(4 if QUICK else 12):
            w = random_unit(N, rng)
            roots = [w, (-w) % N, (u * w) % N, (-u * w) % N]
            zw, zm, zuw, zumw = [cmath.exp(1j * rng.uniform(0, 2 * math.pi)) for _ in range(4)]
            Q = normalized(N, born(N, E, roots, [zw, zm, zuw, zumw]), w)
            tones = [(u, 0.5), (v2, abs(zw * zumw.conjugate() + zuw * zm.conjugate()) / 2),
                     (v3, abs(zw * zuw.conjugate() + zumw * zm.conjugate()) / 2)]
            S = sim_law(N, E, zw * zm.conjugate())
            d = [a - b for a, b in zip(Q, S)]
            pre = prefix(d)
            for M in (16, 64):
                cs = cells_floor(N, M)
                tv = tv_cells(d, pre, cs)
                bd = frag_bound(N, [b - a for a, b in cs], tones)
                worst = max(worst, tv)
                okall = okall and tv <= bd + TOL
        check("D N=%d" % N, okall, "largest TV seen %.3e" % worst)

    # ---------------------------------------------------------------- E. every center
    print("\n[E] per-center error: native coordinate (sign-pair mixture) versus normalized (public part)")
    for p, q in FIXTURES:
        N = p * q
        E, C = tables(N)
        u, v2, v3 = tones_of(N, p, q)
        tones = [(u, 0.5), (v2, 1.0), (v3, 1.0)]
        sq = unit_squares(N)
        roots = [sq[y][0] for y in sorted(sq)]
        cap = 60 if QUICK else 400
        if len(roots) > cap:
            roots = rng.sample(roots, cap)
        Ms = [8, 32] if not QUICK else [32]
        cellsets = {M: cells_floor(N, M) for M in Ms}
        res = {M: [] for M in Ms}
        for w in roots:
            uw = (u * w) % N
            # true minus sign-pair mixture G in the native coordinate: 2 cos cos / N
            vals = [2.0 * C[(w * k) % N] * C[(uw * k) % N] / N for k in range(N)]
            pre = prefix(vals)
            for M in Ms:
                res[M].append(tv_cells(vals, pre, cellsets[M]))
        d = [a - b for a, b in zip(normalized(N, born_free(N, C, 1, u), 1), sim_free(N, C))]
        pre = prefix(d)
        for M in Ms:
            tvn = tv_cells(d, pre, cellsets[M])
            bd = frag_bound(N, [b - a for a, b in cellsets[M]], tones)
            r = res[M]
            check("E N=%d M=%d" % (N, M), tvn <= bd + TOL and max(r) <= 1.0,
                  "centers=%d native min/mean/max=(%.3e,%.3e,%.3e) normalized=%.3e bound=%.3e"
                  % (len(r), min(r), sum(r) / len(r), max(r), tvn, bd))
            if M == 32:
                print("        scaled by N/32: native mean %.3f, normalized %.3f"
                      % (sum(r) / len(r) * N / 32, tvn * N / 32))

    # ---------------------------------------------------------------- E2. spread over moduli
    print("\n[E2] random balanced semiprimes, cell length 64: native (mean and worst center)")
    print("    versus the single normalized number; quantities are scaled by N/M (= cell length)")
    LCELL = 64
    lo, hi, count = (2000, 20000, 6) if QUICK else (2000, 20000, 16)
    ncent = 40 if QUICK else 80
    rows = []
    ok2 = True
    for _ in range(count):
        pq = random_semiprime(lo, hi, rng)
        if pq is None:
            continue
        p, q = pq
        N = p * q
        E, C = tables(N)
        u, v2, v3 = tones_of(N, p, q)
        tones = [(u, 0.5), (v2, 1.0), (v3, 1.0)]
        M = N // LCELL
        cs = cells_floor(N, M)
        nat = []
        for _ in range(ncent):
            w = random_unit(N, rng)
            uw = (u * w) % N
            vals = [2.0 * C[(w * k) % N] * C[(uw * k) % N] / N for k in range(N)]
            nat.append(tv_cells(vals, prefix(vals), cs) * N / M)
        d = [a - b for a, b in zip(normalized(N, born_free(N, C, 1, u), 1), sim_free(N, C))]
        tv = tv_cells(d, prefix(d), cs) * N / M
        bd = frag_bound(N, [b - a for a, b in cs], tones) * N / M
        ok2 = ok2 and tv <= bd + TOL
        rows.append((p, q, N, sum(nat) / len(nat), max(nat), tv, bd))
    print("        p       q      N   native mean  native max   normalized   bound")
    for p, q, N, nm, nx, tv, bd in rows:
        print("   %6d %6d %7d   %11.3f   %10.3f   %11.3f   %6.3f" % (p, q, N, nm, nx, tv, bd))
    cols = list(zip(*[r[3:] for r in rows]))
    med = sorted(cols[0])[len(cols[0]) // 2]
    print("    over %d moduli: native mean/median/worst-center = %.3f / %.3f / %.3f ; normalized mean/median/max = %.3f / %.3f / %.3f ; bound mean/median/max = %.3f / %.3f / %.3f"
          % (len(rows), sum(cols[0]) / len(cols[0]), med, max(cols[1]),
             sum(cols[2]) / len(cols[2]), sorted(cols[2])[len(cols[2]) // 2], max(cols[2]),
             sum(cols[3]) / len(cols[3]), sorted(cols[3])[len(cols[3]) // 2], max(cols[3])))
    check("E2 bound holds on every random modulus", ok2 and len(rows) == count)

    # ---------------------------------------------------------------- F. sharpness
    print("\n[F] additive uniform noise U_B: exact recovery, lower and upper bounds")
    num = den = 0.0
    G = 400 if QUICK else 1000
    for i in range(G):
        S_ = 2 * math.pi * i / G
        cS, sS = math.cos(S_), math.sin(S_)
        for j in range(G):
            D_ = 2 * math.pi * j / G
            num += abs(cS * math.cos(D_) + sS * math.sin(D_) + 2 * cS + 2 * math.cos(D_))
            den += 1.0
    tau0 = num / den / 4.0
    print("    torus limit of the full-resolution gap: tau0 = %.5f (sign-pair mixture: 4/pi^2 = %.5f)"
          % (tau0, 4 / math.pi ** 2))
    for p, q in ([(5, 11), (17, 103)] if QUICK else [(5, 11), (7, 11), (17, 103), (31, 37), (61, 67)]):
        N = p * q
        E, C = tables(N)
        u, v2, v3 = tones_of(N, p, q)
        tones = [(u, 0.5), (v2, 1.0), (v3, 1.0)]
        Q = normalized(N, born_free(N, C, 1, u), 1)
        S = sim_free(N, C)
        d = [a - b for a, b in zip(Q, S)]
        full = 0.5 * sum(abs(v) for v in d)
        Bmax = 6 if QUICK else 24
        smQ = {B: smooth(Q, B) for B in range(1, Bmax + 2)}
        smS = {B: smooth(S, B) for B in range(1, Bmax + 2)}
        rec = 0.0
        for B in range(1, Bmax + 1):
            for kap in range(N):
                rec = max(rec, abs((B + 1) * smQ[B + 1][kap] - B * smQ[B][kap] - Q[(kap - B) % N]))
        low_ok = True
        ratio = 0.0
        for B in range(1, Bmax + 1):
            eB = 0.5 * sum(abs(a - b) for a, b in zip(smQ[B], smS[B]))
            eB1 = 0.5 * sum(abs(a - b) for a, b in zip(smQ[B + 1], smS[B + 1]))
            low_ok = low_ok and max(eB, eB1) >= full / (2 * B + 1) - 1e-12
            ratio = max(ratio, eB / noise_upper_B(N, tones, B))
            if B in (1, Bmax):
                print("    N=%d B=%d  error=%.3e  upper=%.3e  lower(one of B,B+1)=%.3e"
                      % (N, B, eB, noise_upper_B(N, tones, B), full / (2 * B + 1)))
        check("F N=%d" % N, rec < 1e-9 and low_ok and ratio <= 1 + TOL,
              "recovery=%.1e full TV=%.4f (tau0=%.4f) max(upper/error)=%.2f"
              % (rec, full, tau0, ratio))

    # ---------------------------------------------------------------- G. the sampler
    print("\n[G] rejection sampler: accept kappa with probability (2+cos(2 pi kappa/N))/3, report the bin")
    p, q = (31, 37) if QUICK else (61, 67)
    N = p * q
    E, C = tables(N)
    u, v2, v3 = tones_of(N, p, q)
    Q = normalized(N, born_free(N, C, 1, u), 1)
    S = sim_free(N, C)
    M = 32
    cs = cells_floor(N, M)
    preT, preS = prefix(Q), prefix(S)
    true = [preT[b] - preT[a] for a, b in cs]
    sim = [preS[b] - preS[a] for a, b in cs]
    for n in (20000, 200000):
        cnt = [0] * M
        proposals = 0
        for _ in range(n):
            while True:
                proposals += 1
                kap = rng.randrange(N)
                if rng.random() <= (2.0 + C[kap]) / 3.0:
                    break
            cnt[min(M - 1, M * kap // N)] += 1
        emp = [c / n for c in cnt]
        dev = max(abs(a - b) for a, b in zip(emp, sim))
        stat = 0.5 * sum(abs(a - b) for a, b in zip(emp, true))
        exact = 0.5 * sum(abs(a - b) for a, b in zip(true, sim))
        check("G N=%d n=%d" % (N, n), dev < 0.012 * (20000 / n) ** 0.5 + 0.002,
              "max|empirical-simulator|=%.4f  TV(empirical,true)=%.4f  TV(simulator,true)=%.4f  proposals per accept=%.3f"
              % (dev, stat, exact, proposals / n))

    # ---------------------------------------------------------------- H. signed amplitude
    print("\n[H] signed-amplitude experiment: y has law L(y)^2/phi; the constructive-salie-probe sampler")
    for p, q in ([(5, 11), (31, 37)] if QUICK else [(5, 11), (17, 103), (31, 37), (61, 67)]):
        N = p * q
        E, C = tables(N)
        u, v2, v3 = tones_of(N, p, q)
        L = [0j] * N
        for x in range(N):
            L[x * x % N] += E[x]
        L2 = [abs(v) ** 2 for v in L]
        tot = sum(L2)

        def psi(r, c):
            er = [cmath.exp(2j * math.pi * i / r) for i in range(r)]
            out = [0j] * r
            for x in range(r):
                out[x * x % r] += er[(c * x) % r]
            return [abs(v) ** 2 for v in out]

        ps = [psi(p, inv(q, p)), psi(q, inv(p, q))]
        err = max(abs(L2[y] - ps[0][y % p] * ps[1][y % q]) for y in range(N))
        nus = range(N) if N <= 1300 else sorted(set([rng.randrange(N) for _ in range(1500)]
                                                    + [p * i for i in range(1, q)] + [q * i for i in range(1, p)]))
        Lhat_u = Lhat_n = F2_u = F2_p = F2_q = 0.0
        for s in nus:
            c1 = fourier_coef(N, E, L, s) / N
            c2 = fourier_coef(N, E, L2, s) / N
            g = math.gcd(s, N)
            if g == 1:
                Lhat_u = max(Lhat_u, abs(abs(c1) - 1 / math.sqrt(N)))
                F2_u = max(F2_u, abs(c2) * math.sqrt(N))
            elif g == p:
                F2_p = max(F2_p, abs(c2) * math.sqrt(q))
            elif g == q:
                F2_q = max(F2_q, abs(c2) * math.sqrt(p))
            else:
                Lhat_n = max(Lhat_n, abs(c1))
        bp = (4 + 3 / q) * (1 - 1 / p)
        bq = (4 + 3 / p) * (1 - 1 / q)
        check("H1 N=%d" % N, err < 1e-8 and Lhat_u < 1e-8 and Lhat_n < 1e-8
              and F2_u <= 25 + TOL and F2_p <= bp + TOL and F2_q <= bq + TOL,
              "L^2=psi_p psi_q err=%.1e; |L^(s)|: units off flat %.1e, nonunits %.1e; "
              "max|L2^(s)|*sqrt(N)=%.3f<=25, *sqrt(q) on pZ=%.3f<=%.3f, *sqrt(p) on qZ=%.3f<=%.3f"
              % (err, Lhat_u, Lhat_n, F2_u, F2_p, bp, F2_q, bq))
        # The probe sampler Q1 of constructive-salie-probe.md: z with density
        # (1+cos(4 pi z/N))/N, report z^2.  That density is the coherent sign-pair law
        # 1+cos(2 pi kappa/N) in the coordinate kappa = 2z, followed by the public squaring.
        Sco = [(1.0 + C[kap]) / N for kap in range(N)]
        Q1 = [0.0] * N
        for z in range(N):
            Q1[z * z % N] += Sco[(2 * z) % N]
        ident = 0.0
        for z in range(0, N, max(1, N // 400)):
            y = z * z % N
            ident = max(ident, abs(Q1[y] - sum((1.0 + math.cos(4 * math.pi * t / N)) / N
                                               for t in range(N) if t * t % N == y)))
        preY, preY1 = prefix([v / tot for v in L2]), prefix(Q1)
        d = [a - b for a, b in zip(normalized(N, born_free(N, C, 1, u), 1), sim_free(N, C))]
        pre = prefix(d)
        msg = []
        for M in (16, 64, 256, 4096):
            if 2 * M > N:
                continue
            cs = cells_floor(N, M)
            tvk = tv_cells(d, pre, cs)
            tvy = 0.5 * sum(abs((preY[b] - preY[a]) - (preY1[b] - preY1[a])) for a, b in cs)
            msg.append("M=%d: kappa-cells %.4f, y-cells %.4f" % (M, tvk, tvy))
        print("    H2 N=%d squared versus unsquared readout: %s" % (N, "; ".join(msg)))
        check("H3 N=%d" % N, ident < 1e-12, "probe sampler = coherent sign-pair law pushed forward by squaring (err %.1e)" % ident)
    print("\n%d failures; %.1f s" % (len(FAILS), time.time() - t0))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
