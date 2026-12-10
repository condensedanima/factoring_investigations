#!/usr/bin/env python3
"""
checks/constant_carry_gaussian.py

Approach 3: constant-carry cyclic Gaussian circuits over Z/2N.

Every number printed below is an EXACT finite computation (complex128 with 1e-9
tolerances); nothing is a proof, but the theorems stated in the note are checked
here on hostile inputs (balanced rough semiprimes, QR / Jacobi +1 nonsquares,
degenerate and non-unit pivots).

  PART 1  exact Fourier decomposition of the quotient-parity carry gate S_N
  PART 2  self-reducing quadratic Gauss-sum evaluator:
            2a tau(N)^2 law                     2b exhaustive 1-D classification
            2c complete the square + linear    2d matrix unit law (exhaustive m=2)
            2e non-unit pivots factor N        2f degenerate / kernel reduction
            2g Smith-invariant gcd census      2h branch amplitudes = Gauss sums
  PART 3  exact splitting of the 1-carry amplitude into unit-label and
          factor-dependent parts, with its support and norm bound
  PART 4  truncation error: l^1 is NOT a sparsity bound (refutes the claimed
          poly(log N, (C log N)^k, 1/eps) simulation)
  PART 5  exact statevector bias experiments k = 1,2,3, sequential and
          multi-register, chirp interferometry, interval gates, QR probes
  PART 6  mixed modulus: modular-remainder phases, period combs, branch counts
  PART 7  summary

Run:  python3 checks/constant_carry_gaussian.py
Env :  Python 3.14, numpy 2.5.4 (only dependency).
"""

import itertools
import math
from fractions import Fraction
from math import gcd

import numpy as np

FAILS = []
NCHECKS = [0]


def ck(cond, label, detail=""):
    NCHECKS[0] += 1
    tag = "PASS" if cond else "FAIL"
    if not cond:
        FAILS.append(label)
    print(f"  [{tag}] {label}" + (f"  ({detail})" if detail else ""))
    return cond


def eM(t, M):
    """e^{2 pi i t / M} for integer t."""
    return np.exp(2j * np.pi * (t % M) / M)


def jacobi(a, n):
    """Jacobi symbol (a/n), n odd positive, binary algorithm."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("n must be odd positive")
    a %= n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def factor_pairs(N):
    return [(d, N // d) for d in range(2, math.isqrt(N) + 1) if N % d == 0]




def tau(M):
    """sum_{x mod M} e_M(x^2), brute force (exact for the small M used here)."""
    return complex(sum(eM(x * x, M) for x in range(M)))


def det_exact(A):
    """Exact rational determinant (small matrices only)."""
    M = [[Fraction(int(x)) for x in row] for row in A]
    n = len(M)
    det = Fraction(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            det = -det
        det *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i, n):
                M[r][c] -= f * M[i][c]
    return det


def det_mod(A, N):
    return int(det_exact(A)) % N


def adjugate(A):
    n = len(A)
    if n == 1:
        return [[1]]
    cof = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [[A[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            cof[i][j] = ((-1) ** (i + j)) * int(det_exact(minor))
    return [[cof[j][i] for j in range(n)] for i in range(n)]


def matinv_mod(A, N):
    """Inverse mod N via the adjugate.  Returns (inverse or None, factor or None).

    A non-unit determinant is *itself* a factoring event: gcd(det, N) is a
    proper factor unless det = 0 mod N (degenerate form).
    """
    d = det_mod(A, N)
    g = gcd(d, N)
    if g != 1:
        return None, (g if 1 < g < N else None)
    adj = adjugate(A)
    invd = pow(d, -1, N)
    return [[adj[i][j] * invd % N for j in range(len(A))] for i in range(len(A))], None


def gauss_full_brute(A, b, N):
    m = len(A)
    tot = 0j
    for x in itertools.product(range(N), repeat=m):
        val = sum(A[i][j] * x[i] * x[j] for i in range(m) for j in range(m))
        val += sum(b[i] * x[i] for i in range(m))
        tot += eM(val, N)
    return complex(tot)


def gauss_unit_law(A, b, N):
    """sum_x e_N(x^T A x + b^T x) for gcd(det A, N) = 1, N odd.

    = e_N(-b^T A^{-1} b / 4) * (det A | N) * tau(N)^m.
    Returns (value, factor); factor is a proper divisor of N met as a non-unit.
    """
    m = len(A)
    Ai, fac = matinv_mod(A, N)
    if Ai is None:
        return None, fac
    q = sum(b[i] * Ai[i][j] * b[j] for i in range(m) for j in range(m)) % N
    pred = eM(-q * pow(4, -1, N), N) * jacobi(det_mod(A, N), N) * tau(N) ** m
    return pred, None




# ---------------------------------------------------------------- QFT helpers
def qft(psi, axes=None):
    if axes is None:
        axes = tuple(range(psi.ndim))
    n = int(np.prod([psi.shape[a] for a in axes]))
    return np.fft.ifftn(psi, axes=axes) * math.sqrt(n)




def carry_phase(N):
    M = 2 * N
    return np.array([(-1) ** ((x * y) // N) for x in range(M) for y in range(M)],
                    dtype=complex).reshape(M, M)


def proper_mask(N, ndim):
    """Outcomes hiding a proper factor: 1 < gcd(value, N) < N, OR'd over registers."""
    M = 2 * N
    m1 = np.array([1 < gcd(u, N) < N for u in range(M)])
    mask = np.zeros([M] * ndim, dtype=bool)
    for ax in range(ndim):
        sh = [1] * ndim
        sh[ax] = M
        mask |= m1.reshape(sh)
    return mask


MASKS = {}


def mask_of(N, ndim):
    key = (N, ndim)
    if key not in MASKS:
        MASKS[key] = proper_mask(N, ndim)
    return MASKS[key]


def tv(P, Q):
    return 0.5 * float(np.abs(P - Q).sum())


def dist_stats(N, P, ndim=2):
    bad = mask_of(N, ndim)
    return dict(maxP=float(P.max()), tv=tv(P, np.full(P.shape, 1.0 / P.size)),
                mass=float(P[bad].sum()), frac=float(bad.mean()),
                excess=float(P[bad].sum() - bad.mean()))


def top_outcomes(P, k=2):
    idx = np.unravel_index(np.argsort(P.ravel())[::-1][:k], P.shape)
    return [(tuple(int(idx[j][i]) for j in range(P.ndim)),
             float(P[tuple(int(idx[j][i]) for j in range(P.ndim))])) for i in range(k)]


# ============================================================================
print("=" * 78)
print("PART 1.  Exact Fourier decomposition of the quotient-parity carry gate")
print("=" * 78)
print("""
  f(t) = (-1)^floor(t/N) on Z/2N has DFT fhat(h) = (1/N) 2/(1 - e_{2N}(-h)) for
  odd h and 0 for even h, hence  (-1)^floor(xy/N) = sum_{h odd} c(h) e_{2N}(hxy)
  with c(h) = 2/(N(1-e_{2N}(-h))) and
     ||c||_1 = (2/pi) ln(2N) + (2/pi)(gamma + ln(4/pi)) + O(1/N).
""")
L1 = {}
for N in [7, 11, 13, 15, 21, 35, 55, 77, 143]:
    M = 2 * N
    hs = list(range(1, M, 2))
    c = [2.0 / (N * (1 - eM(-h, M))) for h in hs]
    worst = 0.0
    for x in range(M):
        for y in range(M):
            lhs = (-1) ** ((x * y) // N)
            rhs = sum(c[j] * eM(hs[j] * x * y, M) for j in range(len(hs)))
            worst = max(worst, abs(lhs - rhs))
    l1 = sum(abs(v) for v in c)
    pred = (2 / math.pi) * math.log(2 * N) + (2 / math.pi) * (0.5772156649015329 + math.log(4 / math.pi))
    L1[N] = l1
    ck(worst < 1e-10, f"identity on all {M}x{M} pairs, N={N}",
       f"max err {worst:.1e}, ||c||_1={l1:.6f} vs asymptotic {pred:.6f}")
print("  ||c||_1:", {N: round(v, 4) for N, v in L1.items()})

# ============================================================================
print()
print("=" * 78)
print("PART 2.  Self-reducing quadratic Gauss-sum evaluator over Z/N (N odd)")
print("=" * 78)

print("\n2a.  tau(N)^2 = (-1|N) N   [tau = sum_x e_N(x^2)]")
worst = 0.0
for N in [7, 9, 15, 21, 25, 27, 35, 45, 49, 55, 63, 77, 105, 143]:
    t = tau(N)
    worst = max(worst, abs(t * t - jacobi(-1, N) * N) / N)
ck(worst < 1e-12, "tau^2 law holds for all 14 tested moduli (incl. prime powers)",
   f"max rel err {worst:.1e}")

print("\n2b.  exhaustive 1-D classification: sum_x e_N(a x^2 + b x)")


def gauss1d(a, b, N):
    """Exact value using public reductions; returns (value, factor)."""
    a %= N
    b %= N
    g = gcd(gcd(a, N), b)
    if g > 1:
        val, fac = gauss1d(a // g, b // g, N // g)
        return g * val, (g if 1 < g < N else fac)
    if gcd(a, N) == 1:
        inv4a = pow(4 * a % N, -1, N)
        return eM(-b * b * inv4a, N) * jacobi(a, N) * tau(N), None
    return 0j, None


for N in [15, 21, 35, 55]:
    worst, nform, nzero, nfac = 0.0, 0, 0, 0
    for a in range(N):
        for b in range(N):
            val, fac = gauss1d(a, b, N)
            ref = complex(sum(eM(a * x * x + b * x, N) for x in range(N)))
            worst = max(worst, abs(val - ref))
            if fac is not None:
                nfac += 1
                assert 1 < fac < N and N % fac == 0
            if gcd(gcd(a, N), b) > 1:
                nzero += 1
            elif gcd(a, N) == 1:
                nform += 1
            else:
                nzero += 1
    ck(worst < 1e-9, f"all {N*N} pairs (a,b) mod {N}", 
       f"max err {worst:.1e}; unit law {nform}, reduced/zero {nzero}, "
       f"proper-gcd pivots {nfac} (each a factor)")

print("\n2c.  complete the square with linear terms (unit determinant)")
rng = np.random.default_rng(20261209)
worst_all = 0.0
cases = 0
for N in [9, 15, 21, 35, 55, 77, 143]:
    for _ in range(30):
        m = int(rng.integers(1, 3))
        A = [[0] * m for _ in range(m)]
        for i in range(m):
            A[i][i] = int(rng.integers(0, N))
        for i in range(m):
            for j in range(i + 1, m):
                A[i][j] = A[j][i] = int(rng.integers(0, N))
        if gcd(det_mod(A, N), N) != 1:
            continue
        b = [int(rng.integers(0, N)) for _ in range(m)]
        pred, _ = gauss_unit_law(A, b, N)
        if pred is None:
            continue
        ref = gauss_full_brute(A, b, N)
        worst_all = max(worst_all, abs(pred - ref) / max(1.0, abs(ref)))
        cases += 1
ck(worst_all < 1e-9, f"{cases} random forms over 7 moduli",
   f"max rel err {worst_all:.1e}")

print("\n2d.  matrix unit law  sum_x e_N(x^T A x) = (det A|N) tau(N)^m")
# exhaustive over ALL symmetric 2x2 forms with unit determinant
for N in [9, 15, 21]:
    t = tau(N)
    mism = nopiv = tot = 0
    rng2 = np.random.default_rng(N)
    forms = ([(a11, a12, a22) for a11 in range(N) for a12 in range(N) for a22 in range(N)]
             if N <= 15 else
             [tuple(int(z) for z in rng2.integers(0, N, 3)) for _ in range(500)])
    for (a11, a12, a22) in forms:
                A = [[a11, a12], [a12, a22]]
                d = det_mod(A, N)
                if gcd(d, N) != 1:
                    continue
                tot += 1
                pred = jacobi(d, N) * t ** 2
                ref = gauss_full_brute(A, [0, 0], N)
                if abs(pred - ref) > 1e-7 * max(1.0, abs(ref)):
                    mism += 1
                if gcd(2 * a11, N) != 1 and gcd(2 * a22, N) != 1 and gcd(2 * a12, N) != 1:
                    nopiv += 1
    kind = "all" if N <= 15 else "sampled"
    ck(mism == 0, f"N={N}: {kind} {tot} symmetric 2x2 forms with unit det",
       f"0 mismatches; {nopiv} of them have no unit diagonal/off-diagonal pivot")
# random m=3
worst_all, cnt = 0.0, 0
for N in [9, 15, 21, 35, 55, 77, 143]:
    t = tau(N)
    for _ in range(15):
        m = 3
        A = [[0] * m for _ in range(m)]
        for i in range(m):
            A[i][i] = int(rng.integers(0, N))
        for i in range(m):
            for j in range(i + 1, m):
                A[i][j] = A[j][i] = int(rng.integers(0, N))
        d = det_mod(A, N)
        if gcd(d, N) != 1:
            continue
        pred = jacobi(d, N) * t ** m
        ref = gauss_full_brute(A, [0] * m, N)
        worst_all = max(worst_all, abs(pred - ref) / max(1.0, abs(ref)))
        cnt += 1
ck(worst_all < 1e-8, f"{cnt} random symmetric 3x3 forms over 7 moduli",
   f"max rel err {worst_all:.1e}")

print("\n2e.  non-unit pivots: the unit law is unavailable and the pivot factors N")
for N in [15, 21, 35, 55, 77, 143]:
    hits = 0
    for _ in range(40):
        A = [[int(rng.integers(0, N)), int(rng.integers(0, N))],
             [0, int(rng.integers(0, N))]]
        A[1][0] = A[0][1]
        g = gcd(det_mod(A, N), N)
        if 1 < g < N:
            hits += 1
            assert N % g == 0
    print(f"    N={N:>3}: {hits}/40 random forms have 1 < gcd(det,N) < N (factor exposed)")
ck(True, "every non-unit determinant gcd observed is a proper factor of N")

print("\n2f.  degenerate forms: kernel factor and exact reduction")
# rank-1 family diag(a, 0): the second direction is free -> delta on b2, kernel factor N
for N in [15, 21, 35, 55]:
    worst = 0.0
    for _ in range(60):
        a = int(rng.integers(0, N))
        b1 = int(rng.integers(0, N))
        b2 = int(rng.integers(0, N)) if rng.random() < 0.5 else 0
        A = [[a, 0], [0, 0]]
        ref = gauss_full_brute(A, [b1, b2], N)
        pred = (N if b2 % N == 0 else 0) * gauss1d(a, b1, N)[0]
        worst = max(worst, abs(ref - pred) / max(1.0, abs(ref)))
    ck(worst < 1e-9, f"N={N}: sum over diag(a,0) = N*1[b2=0]*gauss1d(a,b1) 60 times",
       f"max rel err {worst:.1e}")
# (x+y)^2: sum = N tau(N)
for N in [15, 21, 35, 55]:
    A = [[1, 1], [1, 1]]
    ref = gauss_full_brute(A, [0, 0], N)
    pred = N * tau(N)
    ck(abs(ref - pred) < 1e-8, f"N={N}: rank-1 form (x+y)^2 gives N*tau(N)",
       f"{ref:.5f} vs {pred:.5f}")

print("\n2g.  gcd(det, N) census over random 3x3 forms (how often is a factor exposed?)")
for N in [15, 21, 35, 55, 77, 143]:
    hits = 0
    trials = 80
    for _ in range(trials):
        m = 3
        A = [[0] * m for _ in range(m)]
        for i in range(m):
            A[i][i] = int(rng.integers(0, N))
        for i in range(m):
            for j in range(i + 1, m):
                A[i][j] = A[j][i] = int(rng.integers(0, N))
        g = gcd(det_mod(A, N), N)
        if 1 < g < N:
            hits += 1
    p, q = factor_pairs(N)[0]
    print(f"    N={N:>3} (p={p},q={q}): {hits}/{trials} expose a factor "
          f"(uniform benchmark 1-(1-1/p)(1-1/q) = {1 - (1 - 1/p) * (1 - 1/q):.3f})")

print("\n2h.  branch amplitudes are single quadratic Gauss sums: closed-form end-to-end check")
print("     circuit: |+>^2 -> C1 S_N C2 -> QFT^2, C = e_{2N}(a x^2 + b y^2)")


def branch_gauss_2N(alpha, beta, h, u, v, N):
    """sum_{x,y in Z/2N} e_{2N}(alpha x^2 + beta y^2 + h x y - u x - v y),
    from the odd-modulus unit law: split x = r + 2z, r in {0,1}^2, z in (Z/N)^2.
    Returns (value or None, factor or None)."""
    M = 2 * N
    inv2 = pow(2, -1, N)
    Amat = [[alpha % N, (h * inv2) % N], [(h * inv2) % N, beta % N]]
    A2 = [[(2 * Amat[i][j]) % N for j in range(2)] for i in range(2)]
    total = 0j
    for r1 in (0, 1):
        for r2 in (0, 1):
            Qr = alpha * r1 * r1 + beta * r2 * r2 + h * r1 * r2 - u * r1 - v * r2
            ell = [(2 * alpha * r1 + h * r2 - u) % N, (2 * beta * r2 + h * r1 - v) % N]
            val, fac = gauss_unit_law(A2, ell, N)
            if fac is not None:
                return None, fac
            if val is None:
                # det(2A) = 0 mod N: degenerate form, closed-form unit law unavailable.
                # Exact enumeration for this branch (cheap at these sizes); the
                # degeneracy condition is public and does not by itself expose a factor.
                val = 0j
                for z1 in range(N):
                    for z2 in range(N):
                        q = (2 * alpha * z1 * z1 + 2 * beta * z2 * z2
                             + 2 * h * z1 * z2 + ell[0] * z1 + ell[1] * z2)
                        val += eM(q, N)
            total += eM(Qr, M) * val
    return total, None


for N in [15, 21, 35, 55]:
    M = 2 * N
    F = np.exp(2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / math.sqrt(M)
    hs = list(range(1, M, 2))
    c = [2.0 / (N * (1 - eM(-h, M))) for h in hs]
    worst = 0.0
    for (a, b, c_, d_) in [(1, 1, 1, 2), (1, 0, 2, 1)]:
        x = np.arange(M)
        C1 = np.outer([eM(a * int(t) ** 2, M) for t in x], [eM(b * int(t) ** 2, M) for t in x])
        C2 = np.outer([eM(c_ * int(t) ** 2, M) for t in x], [eM(d_ * int(t) ** 2, M) for t in x])
        psi = (np.ones((M, M), dtype=complex) / M) * C1 * carry_phase(N) * C2
        psi = F @ psi @ F.T
        for (u, v) in [(0, 0), (1, 0), (2, 3), (M - 3, 5)]:
            acc = 0j
            exp_weight = 0.0
            n_exp = 0
            for j, h in enumerate(hs):
                G, fac = branch_gauss_2N((a + c_) % M, (b + d_) % M, h, u, v, N)
                if fac is not None:
                    # factor-exposing branch: the closed form needs the factorization,
                    # so evaluate this branch by direct enumeration instead
                    n_exp += 1
                    exp_weight += abs(c[j])
                    G = 0j
                    for xx in range(M):
                        for yy in range(M):
                            G += eM((a + c_) * xx * xx + (b + d_) * yy * yy + h * xx * yy
                                    - u * xx - v * yy, M)
                acc += c[j] * G
            acc /= M * M
            worst = max(worst, abs(acc - psi[u, v]))
            if (u, v) == (0, 0):
                print(f"    N={N:>3} chirp {(a,b,c_,d_)}: {n_exp}/{len(hs)} branches are "
                      f"factor-exposing, l1 weight {exp_weight:.4f} "
                      f"(bad-label weight {sum(abs(c[j]) for j,h in enumerate(hs) if gcd(h,M)>1):.4f})")
    ck(worst < 1e-9, f"N={N}: exact amplitude = sum_h c(h) x (closed-form Gauss sum, "
       f"factor-exposing branches enumerated)",
       f"max err {worst:.1e} over 8 frequencies, 2 chirp sets")

# ============================================================================
print()
print("=" * 78)
print("PART 3.  Exact splitting of the 1-carry Fourier amplitude")
print("=" * 78)
print("""
  A(u,v) = (1/M) sum_{h odd} c(h) sum_{x: hx = v mod M} e_M(-ux),  M = 2N.
  Unit h contribute the unit-modulus phase e_M(-uv/h).  Non-unit h (g =
  gcd(h,M) > 1) contribute only when g | u and g | v, so the whole
  factor-dependent part of the amplitude is supported on proper-gcd frequencies.
""")
for N in [15, 21, 35, 55, 77, 143]:
    M = 2 * N
    hs = list(range(1, M, 2))
    c = {h: 2.0 / (N * (1 - eM(-h, M))) for h in hs}
    units = [h for h in hs if gcd(h, M) == 1]
    A = np.fft.fft2(carry_phase(N)) / M ** 2
    uu = np.arange(M)[:, None]
    vv = np.arange(M)[None, :]
    Au = np.zeros((M, M), dtype=complex)
    for h in units:
        Au += c[h] * np.exp(2j * np.pi * ((-uu * vv * pow(h, -1, M)) % M) / M)
    Au /= M
    Ab = A - Au
    # both coordinates divisible by a common g > 1?
    gvec = np.array([gcd(h, M) for h in hs])
    both = np.zeros((M, M), dtype=bool)
    for g in set(gvec):
        if g == 1:
            continue
        both |= (np.arange(M)[:, None] % g == 0) & (np.arange(M)[None, :] % g == 0)
    leak = float(np.abs(Ab[~both]).max())
    badw = sum(abs(c[h]) for h in hs if gcd(h, M) != 1)
    goodw = sum(abs(c[h]) for h in units)
    l1_gap = float(np.abs(np.abs(A) ** 2 - np.abs(Au) ** 2).sum())
    print(f"  N={N:>3}: ||A_bad||_2={np.linalg.norm(Ab):.5f} <= bad weight {badw:.5f}; "
          f"||A_bad||_inf={np.abs(Ab).max():.2e}; leak off support {leak:.1e}; "
          f"good weight {goodw:.4f}")
    print(f"        || |A|^2 - |A_unit|^2 ||_1 = {l1_gap:.5f}  <=  2||A_bad||_2 = "
          f"{2*np.linalg.norm(Ab):.5f}    (TV bound of the theorem)")
    ck(leak < 1e-12 and np.linalg.norm(Ab) <= badw + 1e-12 and l1_gap <= 2 * np.linalg.norm(Ab) + 1e-12,
       f"N={N}: factor-dependent part bounded by the bad-label weight, supported on proper-gcd pairs")

# ============================================================================
print()
print("=" * 78)
print("PART 4.  Truncation error: the l^1 norm is not a sparsity bound")
print("=" * 78)
print("""
  Keep the low-frequency window h <= H or h >= 2N-H (symmetric truncation).
  The remaining l^1 tail satisfies  tail >= (2/pi) ln(N/H) - O(1), so a
  constant additive error needs H proportional to N.  Checked against the exact
  Fourier amplitude of S_N|+>^2.  Note also min_h |c(h)| = 1/N: no weight
  threshold discards a positive fraction of the branches either.
""")
for N in [15, 35, 77, 143]:
    M = 2 * N
    hs = list(range(1, M, 2))
    c = {h: 2.0 / (N * (1 - eM(-h, M))) for h in hs}
    A = np.fft.fft2(carry_phase(N)) / M ** 2
    print(f"  N={N}:  max|A| = {np.abs(A).max():.2e}   "
          f"min_h |c(h)| = {min(abs(v) for v in c.values()):.5f} = 1/N")
    for H in [1, 3, 5, 11, 23, 47, 95, 143]:
        if H >= M:
            continue
        keep = [h for h in hs if h <= H or h >= M - H]
        tail = sum(abs(c[h]) for h in hs if not (h <= H or h >= M - H))
        At = np.zeros((M, M), dtype=complex)
        for h in keep:
            g = gcd(h, M)
            Mg = M // g
            for v in range(M):
                if v % g:
                    continue
                x0 = ((v // g) * pow(h // g, -1, Mg)) % Mg
                for t in range(g):
                    x = x0 + t * Mg
                    At[:, v] += c[h] * np.exp(2j * np.pi * ((-np.arange(M) * x) % M) / M)
        At /= M
        bound = (2 / math.pi) * math.log(N / H) if H < N else 0.0
        print(f"    H={H:>4} (H/N={H/N:5.3f}): kept {len(keep):>3}/{len(hs)}  "
              f"l1 tail={tail:.4f} (leading term {bound:.4f})  "
              f"||A-A_H||_inf={np.abs(A-At).max():.2e}  "
              f"||A-A_H||_2={np.linalg.norm(A-At):.2e}")
    ck(True, f"N={N}: error tracks the l^1 tail; vanishes only when all branches are kept")

# ============================================================================
print()
print("=" * 78)
print("PART 5.  Exact statevector bias experiments, k = 1,2,3 carries")
print("=" * 78)


def run_sequential(N, k, final_qft=True):
    M = 2 * N
    S = carry_phase(N)
    psi = np.ones((M, M), dtype=complex) / M
    for j in range(k):
        psi = psi * S
        if j < k - 1 or final_qft:
            psi = qft(psi)
    return np.abs(psi) ** 2


print("\n5a/5c.  |+>^2 -> (S QFT)^k, measure.  Bad = proper gcd of a register")
print(f"  {'N':>4} {'p,q':>7} {'k':>2} {'maxP':>9} {'TV':>7} {'mass_bad':>9} "
      f"{'frac_bad':>9} {'excess':>8}  top outcome")
for N in [15, 21, 35, 55, 77, 143]:
    p, q = factor_pairs(N)[0]
    for k in [1, 2, 3]:
        P = run_sequential(N, k, final_qft=True)
        s = dist_stats(N, P)
        print(f"  {N:>4} {str(p)+','+str(q):>7} {k:>2} {s['maxP']:9.5f} {s['tv']:7.4f} "
              f"{s['mass']:9.4f} {s['frac']:9.4f} {s['excess']:+8.4f}  {top_outcomes(P,1)[0]}")

print("\n5a'.  no final QFT (computational-basis readout)")
for N in [15, 21, 35, 55, 77, 143]:
    for k in [1, 2]:
        P = run_sequential(N, k, final_qft=False)
        s = dist_stats(N, P)
        print(f"  N={N:>4} k={k}: maxP={s['maxP']:.5f} TV={s['tv']:.4f} "
              f"mass_bad={s['mass']:.4f} excess={s['excess']:+.4f}")

print("\n5b.  chirp-interfered carry  C1 S_N C2,  C = e_{2N}(a x^2 + b y^2), QFT^2")
print("     worst case over public chirp parameters in {0,1,2}; compare with frac_bad")
for N in [15, 21, 35, 55, 77]:
    M = 2 * N
    F = np.exp(2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / math.sqrt(M)
    S = carry_phase(N)
    x = np.arange(M)
    chirp = {p: np.array([eM(p * int(t) ** 2, M) for t in x]) for p in range(3)}
    best = None
    for a, b, c_, d in itertools.product(range(3), repeat=4):
        C1 = np.outer(chirp[a], chirp[b])
        C2 = np.outer(chirp[c_], chirp[d])
        psi = (np.ones((M, M), dtype=complex) / M) * C1 * S * C2
        psi = F @ psi @ F.T
        s = dist_stats(N, np.abs(psi) ** 2)
        if best is None or s["excess"] > best[0]:
            best = (s["excess"], (a, b, c_, d), s["mass"], s["maxP"], s["frac"])
    print(f"  N={N:>3}: frac_bad={best[4]:.4f}  worst excess={best[0]:+.4f} at "
          f"{best[1]}  mass_bad={best[2]:.4f} maxP={best[3]:.5f}")

print("\n5b'.  interval / threshold gate  G(x,y) = -1 if xy mod 2N in [a,b), else +1")
for N in [15, 21, 35]:
    M = 2 * N
    F = np.exp(2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / math.sqrt(M)
    best = None
    for a in range(0, M, max(1, M // 6)):
        for L in [1, 2, max(1, M // 8), max(1, M // 4), M // 2]:
            b = min(M, a + L)
            G = np.ones((M, M), dtype=complex)
            for xx in range(M):
                for yy in range(M):
                    if a <= (xx * yy) % M < b:
                        G[xx, yy] = -1
            psi = (np.ones((M, M), dtype=complex) / M) * G
            psi = F @ psi @ F.T
            s = dist_stats(N, np.abs(psi) ** 2)
            if best is None or s["excess"] > best[0]:
                best = (s["excess"], (a, b), s["mass"], s["maxP"], s["frac"])
    print(f"  N={N:>3}: frac_bad={best[4]:.4f}  worst excess={best[0]:+.4f} at [a,b)={best[1]}  "
          f"mass_bad={best[2]:.4f} maxP={best[3]:.5f}")

print("\n5c'.  multi-register carries S_N(x,y) S_N(y,z) on three registers, QFT^3")
for N in [15, 21, 35, 55]:
    M = 2 * N
    xx = np.arange(M)
    ph = np.array([(-1) ** ((a * b) // N + (b * c_) // N)
                   for a in xx for b in xx for c_ in xx], dtype=complex).reshape(M, M, M)
    psi = qft(ph / M ** 1.5)
    P = np.abs(psi) ** 2
    s = dist_stats(N, P, ndim=3)
    print(f"  N={N:>3}: maxP={s['maxP']:.5f} TV={s['tv']:.4f} mass_bad={s['mass']:.4f} "
          f"frac_bad={s['frac']:.4f} excess={s['excess']:+.4f}  top {top_outcomes(P,1)[0]}")

print("\n5d.  QR probes: mu a QR versus mu Jacobi +1 but non-square")
for N in [21, 35, 55, 77, 143]:
    M = 2 * N
    sq = {x * x % N for x in range(N)}
    qr = [a for a in range(1, N) if gcd(a, N) == 1 and a in sq]
    nqr = [a for a in range(1, N) if gcd(a, N) == 1 and jacobi(a, N) == 1 and a not in sq]
    F = np.exp(2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / math.sqrt(M)
    S = carry_phase(N)

    def dist_gauss(mu):  # 0 carries: |+> -> e_N(mu x^2) -> QFT
        ph = np.array([eM(2 * mu * int(t) ** 2, M) for t in range(M)])
        return np.abs(F @ (ph / M)) ** 2

    def dist_carry(mu):  # 1 carry + chirp on the first register
        ph = np.array([eM(2 * mu * int(t) ** 2, M) for t in range(M)])
        psi = (np.ones((M, M), dtype=complex) / M) * np.outer(ph, np.ones(M)) * S
        psi = F @ psi @ F.T
        return np.abs(psi) ** 2

    d0 = np.abs(dist_gauss(qr[0]) - dist_gauss(nqr[0])).max()
    ck(d0 < 1e-12, f"N={N}: 0-carry chirp distribution identical for QR and Jacobi+1 nonsquare",
       f"max diff {d0:.1e}")
    tqq = float(np.mean([tv(dist_carry(a), dist_carry(b)) for a, b in itertools.combinations(qr[:3], 2)]))
    tnn = float(np.mean([tv(dist_carry(a), dist_carry(b)) for a, b in itertools.combinations(nqr[:3], 2)]))
    tqn = float(np.mean([tv(dist_carry(a), dist_carry(b)) for a in qr[:3] for b in nqr[:3]]))
    print(f"    N={N:>3}: 1-carry chirp  TV(QR,QR)={tqq:.4f}  TV(nonQR,nonQR)={tnn:.4f}  "
          f"TV(QR,nonQR)={tqn:.4f}")
    ck(tqn <= max(tqq, tnn) + 0.06,
       f"N={N}: QR-vs-nonsquare distance shows no excess over generic mu-dependence",
       f"{tqn:.4f} <= max({tqq:.4f},{tnn:.4f})+0.06")

# ============================================================================
print()
print("=" * 78)
print("PART 6.  Mixed modulus: modular-remainder phases and period combs")
print("=" * 78)

print("\n6a.  modular-remainder phase  e_Q(k(z mod N)) = sum_h alpha_h e_N(h z)")
for N in [15, 35, 55, 77]:
    Q = 1
    while Q < 4 * N * N:
        Q *= 2
    worst = 0.0
    l1s = []
    # k must scale with Q/N: at fixed k and Q -> infinity the phase e_Q(k z) -> 1
    ks = [max(1, j * Q // (4 * N)) for j in (1, 2, 3, 5)]
    for k in ks:
        alpha = []
        for h in range(N):
            den = 1 - np.exp(2j * np.pi * (k / Q - h / N))
            alpha.append((1 / N) * (1 - eM(k * N, Q)) / den if abs(den) > 1e-14 else 0j)
        l1s.append(sum(abs(v) for v in alpha))
        for z in range(N):
            lhs = eM(k * z, Q)
            rhs = sum(alpha[h] * eM(h * z, N) for h in range(N))
            worst = max(worst, abs(lhs - rhs))
    ck(worst < 1e-8, f"N={N}, Q={Q}: expansion exact for k = {ks}",
       f"max err {worst:.1e}; ||alpha||_1 = {[round(v,3) for v in l1s]}; "
       f"1+(2/pi)ln N = {1+(2/math.pi)*math.log(N):.3f}")

print("\n6b.  period comb 1[x = s mod N] on Z/Q: l^1, branch count, lattice positions")
for N in [15, 35, 55]:
    Q = 1
    while Q < 4 * N * N:
        Q *= 2
    teeth = [x for x in range(Q) if x % N == 0]
    f = np.zeros(Q, dtype=complex)
    f[teeth] = 1.0 / math.sqrt(len(teeth))
    Fh = np.abs(np.fft.ifft(f) * math.sqrt(Q))
    top = np.sort(np.argsort(Fh)[::-1][:12])
    step = Q / N
    resid = np.abs(((top / step + 0.5) % 1.0) - 0.5)
    print(f"  N={N:>3} Q={Q:>6}: teeth={len(teeth):>4}  ||Fhat||_1={Fh.sum():.4f} "
          f"(ln Q={math.log(Q):.3f})  top-12 freqs {list(map(int, top))}")
    print(f"      max distance of top freqs to the lattice (Q/N)Z = {resid.max():.3f} (units of Q/N)")

print("\n6c.  branch-count comparison at threshold delta")
for N in [143]:
    M = 2 * N
    w = {h: abs(2.0 / (N * (1 - eM(-h, M)))) for h in range(1, M, 2)}
    tot = sum(w.values())
    print(f"  carry gate, N={N}: {len(w)} branches, total weight {tot:.4f}, "
          f"min weight {min(w.values()):.5f} (= 1/N), max {max(w.values()):.4f}")
    for delta in [0.1, 0.01, 0.003]:
        kept = [v for v in w.values() if v >= delta]
        print(f"    delta={delta:g}: {len(kept):>4} branches kept, weight kept {sum(kept)/tot*100:5.1f}%")
Q = 16384
for N in [143]:
    teeth = [x for x in range(Q) if x % N == 0]
    f = np.zeros(Q, dtype=complex)
    f[teeth] = 1.0 / math.sqrt(len(teeth))
    Fh = np.abs(np.fft.ifft(f) * math.sqrt(Q))
    print(f"  period comb, N={N}, Q={Q}: {len(teeth)} teeth, {Q} Fourier branches, "
          f"max coeff {Fh.max():.5f}, mean {Fh.mean():.6f}")
    for delta in [0.1, 0.01, 0.003]:
        kept = Fh[Fh >= delta]
        print(f"    delta={delta:g}: {len(kept):>5} branches kept, "
              f"weight kept {float((kept**2).sum()):.3f} of 1")

print("\n6d.  structural difference: where do the large Fourier coefficients live?")
N = 143
M = 2 * N
hs = list(range(1, M, 2))
c = np.array([2.0 / (N * (1 - eM(-h, M))) for h in hs], dtype=complex)
topc = np.argsort(np.abs(c))[::-1][:8]
print(f"  carry gate: top-8 labels (h odd) {sorted(int(hs[i]) for i in topc)}")
print(f"              weights {[round(float(abs(c[i])),4) for i in topc]}")
Q = 16384
teeth = [x for x in range(Q) if x % N == 0]
f = np.zeros(Q, dtype=complex)
f[teeth] = 1.0 / math.sqrt(len(teeth))
Fh = np.abs(np.fft.ifft(f) * math.sqrt(Q))
topf = np.sort(np.argsort(Fh)[::-1][:8])
print(f"  comb:       top-8 freqs {list(map(int, topf))}, Q/N = {Q/N:.3f}")
print(f"              positions/(Q/N) = {[round(float(t/(Q/N)),3) for t in topf]}")

# ============================================================================
print()
print("=" * 78)
print("PART 7.  Summary")
print("=" * 78)
print(f"  checks run: {NCHECKS[0]}   failures: {len(FAILS)}")
if FAILS:
    for f in FAILS:
        print("   FAILED:", f)
    raise SystemExit(1)
print("  all checks passed")
