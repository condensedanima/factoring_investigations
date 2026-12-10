#!/usr/bin/env python3
"""
gamma0_scattering_analytic.py
=============================

Approach 1 (spectral / functional-equation / analytic-continuation track):
the low-height scattering ratio of Gamma_0(N), N = p*q squarefree.

Mathematical content (derived here and verified numerically):

(1) Cusps of Gamma_0(N), N squarefree, are represented by 1/f, f | N.
    With the canonical (unit leading coefficient) cusp Eisenstein series and
    width-normalized scaling matrices, the full scattering matrix is

        Phi_N^{std}(s) = phi_1(s) * D_N(s) * M(a(s), b(s))

    in the cusp order (infinity, 1/p, 1/q, 0), where

        phi_1(s) = sqrt(pi) Gamma(s-1/2) zeta(2s-1) / (Gamma(s) zeta(2s)),
        D_N(s)   = (p-1)(q-1) / ((p^{2s}-1)(q^{2s}-1)),
        a(s)     = (p - p^{2s}) / (p^s (p-1)),
        b(s)     = (q - q^{2s}) / (q^s (q-1)),

        M = [[ 1, -b, -a, ab],
             [-b,  1, ab, -a],
             [-a, ab,  1, -b],
             [ab, -a, -b,  1]].

    Equivalently M = Y(b) (x) X(a) in the divisor ordering [1,p,q,N], with
    X = [[1,-a],[-a,1]] and Y = [[1,-b],[-b,1]].  Hence

        Tr Phi_N^{std}(s) = 4 phi_1(s) D_N(s),
        det Phi_N^{std}(s) = phi_1(s)^4 prod_{l|N} ((l^{2-2s}-1)/(l^{2s}-1))^2,
        spec Phi_N^{std}(s) = phi_1(s) D_N(s) (1 +- a(s)) (1 +- b(s)),

    and every entry is phi_1 D_N times an elementary factor.  The matrix
    satisfies Phi(s) Phi(1-s) = I, is symmetric, and obeys the Fricke
    relations (0 <-> infinity, 1/p <-> 1/q).

(2) At s = i/log N both Tr and det are explicit functions of p+q.  Numerical
    inversion recovers p+q exactly from 40-digit (in fact O(log N)-bit)
    values: the low-height scattering invariant is information-theoretically
    a complete factoring invariant.  Conversely the explicit formula needs
    the factorization, so evaluation of the low-height invariant is
    polynomial-time equivalent to factoring (numerically verified).

(3) Primitivity / Mobius.  With canonical E_1 (constant term y^s+phi_1 y^{1-s}),

        E_inf^{Gamma_0(N)}(z,s)
          = 1/prod_{l|N}(1-l^{-2s}) *
            sum_{h|N} mu(N/h) / ((N/h)^{2s} h^s) E_1(h z, s).

    For N=pq this is an explicit combination of E_1(z), E_1(pz), E_1(qz),
    E_1(Nz) whose coefficients involve both primes.  The full (unprimitivized)
    lattice sum at z = i/sqrt(N) is the polylog-computable level-1 value
    E_1(i sqrt N, s); the primitive Gamma_0(N) sum differs from it by a series
    supported on multiples of p and q.  At the Fricke point z = i/sqrt(N):

        E_inf^{Gamma_0(N)}(i/sqrt N, s)
          = [ E_1(i sqrt N) (N^{-2s} + N^{-s})
              - E_1(i sqrt(q/p)) (p^{-s} q^{-2s} + p^{-2s} q^{-s}) ]
            / prod_{l|N}(1-l^{-2s}),

    and this single complex value determines u = sqrt(q/p), hence p and q
    (verified by inversion).

(4) Short hyperbolic geodesics.  For t >= 3 there is gamma in Gamma_0(N) with
    tr gamma = t  <=>  x^2 - t x + 1 has a root mod N  <=>  both Legendre
    symbols chi_p(t^2-4), chi_q(t^2-4) are different from -1.  The number of
    roots is prod_{l=p,q} (1 + chi_l(t^2-4)) (with chi_l(0)=0).  The geodesic
    length is 2 log((|t|+sqrt(t^2-4))/2).  So the short length spectrum
    encodes the quadratic-residuosity predicate for the discriminants t^2-4.

No new polynomial-time analytic route is obtained.  The obstruction is the
level-N Euler factors at p and q (= the divisor lattice of N), not the
Gamma/Gamma_K-Bessel analysis: all level-1/Epstein pieces are computable in
polylog time, but they are factorization-blind.

Run:  python3 checks/gamma0_scattering_analytic.py
Requires: numpy, sympy, mpmath (python3).
"""

import math
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps = 40


def phi1(s):
    s = mp.mpmathify(s)
    return (mp.sqrt(mp.pi) * mp.gamma(s - mp.mpf(1) / 2) * mp.zeta(2 * s - 1)
            / (mp.gamma(s) * mp.zeta(2 * s)))


def phi1_limit(s):
    """phi_1 with the removable/special points handled by limits."""
    s = mp.mpmathify(s)
    if s == 0:
        return mp.mpf(0)                       # phi_1(s) ~ -(pi/3) s
    if s == 1:
        return mp.mpf(3) / mp.pi / (s - 1)     # simple pole, residue 3/pi
    if s == mp.mpf(1) / 2:
        return mp.mpf(-1)
    return phi1(s)


# ---------------------------------------------------------------------------
# Scattering matrix from the divisor change-of-basis matrix
# ---------------------------------------------------------------------------

def L_matrix(divs, s):
    """L[f,B] = coefficient of (cusp height)^s at cusp 1/f of E_1(Bz,s):
       L[f,B] = (gcd(f,B)^2 / B)^s."""
    k = len(divs)
    L = mp.zeros(k, k)
    for i, f in enumerate(divs):
        for j, B in enumerate(divs):
            g = math.gcd(f, B)
            L[i, j] = (mp.mpf(g) ** 2 / mp.mpf(B)) ** s
    return L


def phi_std(divs, N, s, with_phi1=True):
    """Standard scattering matrix (width-normalized scaling matrices),
    cusp order given by divs (cusp 1/f).

        A(s)      = (L(s)^T)^{-1}
        Phi(s)    = phi_1(s) D(s) A(s) A(1-s)^{-1} D(1-s)^{-1},
        D_f(s)    = (N/f)^{-s}.
    """
    s = mp.mpmathify(s)
    N = mp.mpf(N)
    L = L_matrix(divs, s)
    A = L.T ** -1
    Minv = (L_matrix(divs, 1 - s).T) ** -1
    M = A * Minv ** -1
    for i, f in enumerate(divs):
        for j, g in enumerate(divs):
            M[i, j] = (M[i, j] * (N / mp.mpf(f)) ** (-s)
                       * (N / mp.mpf(g)) ** (1 - s))
    if with_phi1:
        return phi1_limit(s) * M
    return M


def DN(p, q, s):
    s = mp.mpmathify(s)
    return ((mp.mpf(p) - 1) * (mp.mpf(q) - 1)
            / ((mp.mpf(p) ** (2 * s) - 1) * (mp.mpf(q) ** (2 * s) - 1)))


def closed_entry(p, q, s, i, j):
    """Closed form in cusp order (infinity, 1/p, 1/q, 0); i,j in 0..3."""
    s = mp.mpmathify(s)
    a = (mp.mpf(p) - mp.mpf(p) ** (2 * s)) / (mp.mpf(p) ** s * (mp.mpf(p) - 1))
    b = (mp.mpf(q) - mp.mpf(q) ** (2 * s)) / (mp.mpf(q) ** s * (mp.mpf(q) - 1))
    S = {0: {0: 1, 1: -b, 2: -a, 3: a * b},
         1: {0: -b, 1: 1, 2: a * b, 3: -a},
         2: {0: -a, 1: a * b, 2: 1, 3: -b},
         3: {0: a * b, 1: -a, 2: -b, 3: 1}}
    return phi1_limit(s) * DN(p, q, s) * S[i][j]


# ---------------------------------------------------------------------------
# Level-1 Eisenstein series: Fourier + K-Bessel, exact S-invariance
# ---------------------------------------------------------------------------

def _sigma(k, n):
    n = int(n)
    total = mp.mpf(0)
    r = int(math.isqrt(n))
    for d in range(1, r + 1):
        if n % d == 0:
            total += mp.mpf(d) ** mp.mpf(k)
            if d * d != n:
                total += mp.mpf(n // d) ** mp.mpf(k)
    return total


def E1(z, s, Nterm=40):
    """Canonical level-1 nonholomorphic Eisenstein series:
       constant term y^s + phi_1(s) y^{1-s}."""
    z = mp.mpmathify(z)
    s = mp.mpmathify(s)
    x, y = mp.re(z), mp.im(z)
    val = y ** s + phi1(s) * y ** (1 - s)
    pref = 2 * mp.pi ** s / (mp.gamma(s) * mp.zeta(2 * s))
    acc = mp.mpf(0)
    for n in range(1, Nterm + 1):
        K = mp.besselk(s - mp.mpf(1) / 2, 2 * mp.pi * n * y)
        acc += (n ** (s - mp.mpf(1) / 2) * _sigma(1 - 2 * s, n) * K
                * 2 * mp.cos(2 * mp.pi * n * x))
    return val + pref * mp.sqrt(y) * acc


# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------

def maxabs(M):
    return max(abs(M[i, j]) for i in range(M.rows) for j in range(M.cols))


def mat_to_np(M):
    return np.array([[complex(M[i, j]) for j in range(M.cols)]
                     for i in range(M.rows)], dtype=complex)


def reldiff(a, b):
    return abs(a - b) / max(abs(b), mp.mpf('1e-300'))


def sieve_phi(n):
    phi = list(range(n + 1))
    for i in range(2, n + 1):
        if phi[i] == i:
            for j in range(i, n + 1, i):
                phi[j] -= phi[j] // i
    return phi


def legendre(D, p):
    D %= p
    if D == 0:
        return 0
    return 1 if pow(D, (p - 1) // 2, p) == 1 else -1


def jacobi(a, n):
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


def roots_mod_prime(t, p):
    D = (t * t - 4) % p
    if D == 0:
        return 1
    return 2 if legendre(D, p) == 1 else 0


def roots_mod_N_brute(t, N):
    return sum(1 for a in range(N) if (a * a - t * a + 1) % N == 0)


def geom_len(t):
    t = abs(t)
    return 2.0 * math.log((t + math.sqrt(t * t - 4)) / 2.0)


# ===========================================================================
# SECTION 1: symbolic structure for N = p q
# ===========================================================================

def section_symbolic():
    print("=" * 78)
    print("SECTION 1. Exact 4x4 scattering matrix for N = p q (symbolic)")
    print("=" * 78)
    s, p, q = sp.symbols('s p q', positive=True)
    N = p * q
    divs = [sp.Integer(1), p, q, N]
    k = 4

    def Lsym(ss):
        M = sp.zeros(k, k)
        for i, f in enumerate(divs):
            for j, B in enumerate(divs):
                g = sp.gcd(f, B)
                M[i, j] = (g ** 2 / B) ** ss
        return M

    A = Lsym(s).T.inv()
    Mraw = sp.simplify(A * Lsym(1 - s).T)
    # D(s) A(s) A(1-s)^-1 D(1-s)^-1 ; multiply by phi1 symbolically
    Phi = sp.zeros(k, k)
    for i, f in enumerate(divs):
        for j, g in enumerate(divs):
            Phi[i, j] = sp.simplify(Mraw[i, j] * (N / f) ** (-s) * (N / g) ** (1 - s))

    # closed form in the divisor ordering
    a = (p - p ** (2 * s)) / (p ** s * (p - 1))
    b = (q - q ** (2 * s)) / (q ** s * (q - 1))
    DN = (p - 1) * (q - 1) / ((p ** (2 * s) - 1) * (q ** (2 * s) - 1))
    X = sp.Matrix([[1, -a], [-a, 1]])
    Y = sp.Matrix([[1, -b], [-b, 1]])
    Kr = sp.Matrix([[Y[ii // 2, jj // 2] * X[ii % 2, jj % 2]
                     for jj in range(4)] for ii in range(4)])  # perm handling below
    # divisor ordering [1,p,q,N] = [(0,0),(1,0),(0,1),(1,1)]
    order = [(0, 0), (1, 0), (0, 1), (1, 1)]
    Kr = sp.Matrix(4, 4, lambda ii, jj: Y[order[ii][1], order[jj][1]]
                   * X[order[ii][0], order[jj][0]])

    nz = 0
    for i in range(k):
        for j in range(k):
            if sp.simplify(Phi[i, j] - DN * Kr[i, j]) != 0:
                nz += 1
    print("  divisor ordering: [1, p, q, N] (cusps 0, 1/p, 1/q, infinity)")
    print("  identity  Phi(s) = phi_1(s) D_N(s) [Y(b) (x) X(a)]  verified:",
          "nonzero entries =", nz, "of", k * k)

    # det/trace follow from the verified tensor form:
    #   det(X (x) Y) = (1-a^2)^2 (1-b^2)^2 ,  Tr(X (x) Y) = 4
    det_closed = DN ** 4
    for l in (p, q):
        det_closed *= ((l ** (2 - 2 * s) - 1) / (l ** (2 * s) - 1)) ** 2
    # elementary factor identity, with A = p^{2s}, B = q^{2s}:
    #   A(p-1)^2 - (p-A)^2 = (A-1)(p^2-A)
    A, B = sp.symbols('A B', positive=True)
    lhs = (A * (p - 1) ** 2 - (p - A) ** 2) * (B * (q - 1) ** 2 - (q - B) ** 2)
    rhs = (p ** 2 - A) * (q ** 2 - B) * (A - 1) * (B - 1)
    print("  det factor identity (A=p^{2s}, B=q^{2s}):",
          sp.expand(lhs - rhs) == 0)
    print("  trace identity from tensor form:",
          sp.simplify(sp.trace(Kr) - 4) == 0, "(Tr X = Tr Y = 2)")
    print("  det Phi = phi_1^4 * prod_{l|N} ((l^{2-2s}-1)/(l^{2s}-1))^2")
    print("  Tr  Phi = 4 phi_1 D_N")
    print("  spec Phi = phi_1 D_N (1 +- a)(1 +- b)  (Atkin-Lehner eigenbasis)")


# ===========================================================================
# SECTION 2: numerical verification of the matrix and its identities
# ===========================================================================

def section_matrix():
    print()
    print("=" * 78)
    print("SECTION 2. Numerical verification, N = 15, 21, 35, 55")
    print("=" * 78)
    cases = [(3, 5), (3, 7), (5, 7), (5, 11)]
    test_s = [mp.mpc('0.7', '2.3'), mp.mpf('1.7'), mp.mpc('0.3', '0.1'),
              mp.mpc('0.5', '0.01')]
    print("  order used: (infinity, 1/p, 1/q, 0); divs order [N, p, q, 1]")
    for (p, q) in cases:
        N = p * q
        # divs order [1,p,q,N]; permute to assignment order (inf,1/p,1/q,0)
        divs = [1, p, q, N]
        perm = [3, 1, 2, 0]
        worst = dict(sym=0, fe=0, det=0, tr=0, entry=0, fricke=0, onehalf=0)
        for s in test_s:
            Phi = phi_std(divs, N, s)
            Phi = mp.matrix([[Phi[perm[i], perm[j]] for j in range(4)]
                             for i in range(4)])
            # symmetry
            sym = max(abs(Phi[i, j] - Phi[j, i]) for i in range(4) for j in range(4))
            # functional equation
            P1 = phi_std(divs, N, 1 - s)
            P1 = mp.matrix([[P1[perm[i], perm[j]] for j in range(4)]
                            for i in range(4)])
            prod = Phi * P1
            fe = max(abs(prod[i, j] - (1 if i == j else 0))
                     for i in range(4) for j in range(4))
            # determinant and trace
            detf = phi1_limit(s) ** 4
            for l in (p, q):
                detf *= ((mp.mpf(l) ** (2 - 2 * s) - 1)
                         / (mp.mpf(l) ** (2 * s) - 1)) ** 2
            tr = sum(Phi[i, i] for i in range(4))
            trf = 4 * phi1_limit(s) * DN(p, q, s)
            # entrywise closed form
            entry = max(abs(Phi[i, j] - closed_entry(p, q, s, i, j))
                        for i in range(4) for j in range(4))
            # Fricke: (0,0)=(3,3), (1,1)=(2,2), (0,1)=(3,2), (0,2)=(3,1)
            fricke = max(abs(Phi[0, 0] - Phi[3, 3]), abs(Phi[1, 1] - Phi[2, 2]),
                         abs(Phi[0, 1] - Phi[3, 2]), abs(Phi[0, 2] - Phi[3, 1]))
            worst['sym'] = max(worst['sym'], sym)
            worst['fe'] = max(worst['fe'], fe)
            worst['det'] = max(worst['det'], reldiff(mp.det(Phi), detf))
            worst['tr'] = max(worst['tr'], reldiff(tr, trf))
            worst['entry'] = max(worst['entry'], entry)
            worst['fricke'] = max(worst['fricke'], fricke)
            # s = 1/2 separately: Phi = -I
            if s == mp.mpc('0.5', '0.01'):
                cs = mp.mpf(1) / 2
                Ph = phi_std(divs, N, cs)
                Ph = mp.matrix([[Ph[perm[i], perm[j]] for j in range(4)]
                                for i in range(4)])
                one = max(abs(Ph[i, j] + (1 if i == j else 0))
                          for i in range(4) for j in range(4))
                worst['onehalf'] = max(worst['onehalf'], one)
        print(f"  N={N:2d}: sym={mp.nstr(worst['sym'],3)}  FE={mp.nstr(worst['fe'],3)}  "
              f"det_rel={mp.nstr(worst['det'],3)}  tr_rel={mp.nstr(worst['tr'],3)}")
        print(f"          entrywise={mp.nstr(worst['entry'],3)}  Fricke={mp.nstr(worst['fricke'],3)}  "
              f"Phi(1/2)+I={mp.nstr(worst['onehalf'],3)}")
    # prime controls: 2x2 matrix and det formula (omega = 1)
    for p in (97, 103):
        s = mp.mpc('1.3', '0.7')
        Ph = phi_std([1, p], p, s)
        sym = max(abs(Ph[i, j] - Ph[j, i]) for i in range(2) for j in range(2))
        P1 = phi_std([1, p], p, 1 - s)
        prod = Ph * P1
        fe = max(abs(prod[i, j] - (1 if i == j else 0)) for i in range(2) for j in range(2))
        detf = phi1_limit(s) ** 2 * ((mp.mpf(p) ** (2 - 2 * s) - 1)
                                     / (mp.mpf(p) ** (2 * s) - 1))
        inff = Ph[1, 1]
        inff_closed = phi1_limit(s) * (mp.mpf(p) - 1) / (mp.mpf(p) ** (2 * s) - 1)
        print(f"  prime N={p}: sym={mp.nstr(sym,3)}  FE={mp.nstr(fe,3)}  "
              f"det_rel={mp.nstr(reldiff(mp.det(Ph), detf),3)}  "
              f"inf_inf={mp.nstr(abs(inff - inff_closed),3)}")

    # tensor / eigenvalue check at one point
    p, q = 3, 5
    N = p * q
    divs = [1, p, q, N]
    s = mp.mpc('0.7', '2.3')
    Phi = phi_std(divs, N, s)
    a = (mp.mpf(p) - mp.mpf(p) ** (2 * s)) / (mp.mpf(p) ** s * (mp.mpf(p) - 1))
    b = (mp.mpf(q) - mp.mpf(q) ** (2 * s)) / (mp.mpf(q) ** s * (mp.mpf(q) - 1))
    DNv = DN(p, q, s)
    order = [(0, 0), (1, 0), (0, 1), (1, 1)]
    X = np.array([[1, -complex(a)], [-complex(a), 1]], dtype=complex)
    Y = np.array([[1, -complex(b)], [-complex(b), 1]], dtype=complex)
    Kr = np.array([[Y[order[i][1], order[j][1]] * X[order[i][0], order[j][0]]
                    for j in range(4)] for i in range(4)])
    Pn = mat_to_np(Phi) / complex(phi1_limit(s) * DNv)
    print("  tensor identity max |Phi/(phi_1 D_N) - Y(x)X| =",
          f"{np.max(np.abs(Pn - Kr)):.3e}")
    ev_num = np.linalg.eigvals(Pn)
    ev_closed = np.array([(1 + sa * complex(a)) * (1 + sb * complex(b))
                          for sa in (1, -1) for sb in (1, -1)])
    # compare sorted by real part
    ev_num = ev_num[np.argsort(ev_num.real)]
    ev_closed = ev_closed[np.argsort(ev_closed.real)]
    print("  eigenvalue identity max error =",
          f"{np.max(np.abs(ev_num - ev_closed)):.3e}")

    # independent off-diagonal check: constant term at cusp 1/p from the
    # direct lattice sum (no Mobius decomposition used)
    print("  independent off-diagonal check (direct lattice sum, N=15,"
          " cusp 1/3, s=3):")
    p, q = 3, 5
    N = p * q
    s = 3.0

    def CT_direct(us, v, C, D):
        w = us + 1j * v
        out = np.zeros_like(us)
        for c in range(N, C + 1, N):
            dvals = np.arange(-D, D + 1)
            keep = np.array([math.gcd(c, abs(int(d))) == 1 for d in dvals],
                            dtype=bool)
            dvals = dvals[keep]
            Z = (c + dvals[:, None] * p) * w[None, :] + dvals[:, None]
            out += np.sum(v ** s / np.abs(Z) ** (2 * s), axis=0)
        return (v / np.abs(p * w + 1) ** 2) ** s + out

    us = np.linspace(0, q, 41, endpoint=False)
    CTv = {}
    for v in (20.0, 40.0):
        CTv[v] = np.mean(CT_direct(us, v, C=N * 160, D=6000))
    # fit CT = A v^s + B v^{1-s}
    Mfit = np.array([[v ** s, v ** (1 - s)] for v in (20.0, 40.0)])
    Acoef, Bcoef = np.linalg.lstsq(Mfit, np.array([CTv[20.0], CTv[40.0]]),
                                   rcond=None)[0]
    predicted = float(q ** (s - 1) * closed_entry(3, 5, s, 0, 1))
    print(f"    fitted A (should be 0) = {Acoef:.3e};  fitted B = {Bcoef:.12e}")
    print(f"    predicted B = q^(s-1) Phi^std(inf,1/p) = {predicted:.12e}")
    print(f"    relative difference = {abs(Bcoef - predicted) / abs(predicted):.2e}")


# ===========================================================================
# SECTION 3: Dirichlet-series check of D_N and the infinity-infinity entry
# ===========================================================================

def section_dirichlet():
    print()
    print("=" * 78)
    print("SECTION 3. Dirichlet series check: phi_{inf,inf}/phi_1 = D_N")
    print("=" * 78)
    CMAX = 6000
    phi = sieve_phi(CMAX)
    for (p, q) in [(3, 5), (3, 7), (5, 7), (5, 11)]:
        N = p * q
        for s in [mp.mpf(3), mp.mpc(3, '0.7')]:
            SN = mp.mpf(0)
            S1 = mp.mpf(0)
            for c in range(1, CMAX + 1):
                term = mp.mpf(phi[c]) * mp.mpf(c) ** (-2 * s)
                S1 += term
                if c % N == 0:
                    SN += term
            ratio = SN / S1
            # phi_{inf,inf}/phi_1 = ratio, and closed form D_N
            err = abs(ratio - DN(p, q, s))
            print(f"  N={N:2d} s={mp.nstr(s,6)}:  "
                  f"ratio={mp.nstr(ratio,16)}  D_N={mp.nstr(DN(p, q, s),16)}  "
                  f"|diff|={mp.nstr(err,3)}")
    print("  (tail <= sum_{c>C} phi(c) c^{-6} ~ C^{-4}/4; C=6000 gives <1e-14)")


# ===========================================================================
# SECTION 4: Mobius / primitivity decomposition and lattice sums
# ===========================================================================

def section_mobius():
    print()
    print("=" * 78)
    print("SECTION 4. Mobius/primitivity decomposition and lattice sums")
    print("=" * 78)
    print("  Canonical E_1: constant term y^s + phi_1(s) y^{1-s}.")
    print("  Identity (squarefree N):")
    print("    E_inf^{Gamma_0(N)}(z,s) = [prod_{l|N}(1-l^{-2s})]^{-1}")
    print("        * sum_{h|N} mu(N/h) (N/h)^{-2s} h^{-s} E_1(h z, s)")
    for (p, q) in [(3, 5), (5, 11)]:
        N = p * q
        s = mp.mpf(3)
        z = mp.mpc('0.3', '2')
        # left side: primitive pairs with N | c ; c>0, d in Z, gcd(c,d)=1
        x, y = float(mp.re(z)), float(mp.im(z))
        lhs = y ** 3
        C = 25 * N
        D = 400
        for c in range(N, C + 1, N):
            dvals = np.arange(-D, D + 1)
            keep = np.array([math.gcd(c, abs(int(d))) == 1 for d in dvals],
                            dtype=bool)
            dvals = dvals[keep]
            lhs += np.sum(y ** 3 / np.abs(c * z + dvals) ** 6)
        # right side: decomposition
        prod = (1 - mp.mpf(p) ** (-2 * s)) * (1 - mp.mpf(q) ** (-2 * s))
        rhs = mp.mpf(0)
        for h, mu in [(1, 1), (p, -1), (q, -1), (N, 1)]:
            rhs += (mp.mpf(mu) / ((mp.mpf(N) / h) ** (2 * s) * mp.mpf(h) ** s * prod)
                    * E1(h * z, s))
        print(f"  N={N}: direct lattice sum={mp.nstr(lhs,20)}")
        print(f"         Mobius decomposition={mp.nstr(rhs,20)}   "
              f"|diff|={mp.nstr(abs(lhs - rhs),3)}")
    # unprimitivized identity (factor 2 from +- identification)
    print()
    print("  Unprimitivized identity (canonical E_1):")
    print("    sum_{(c,d)!=0, N|c} y^s/|cz+d|^{2s} = 2 N^{-s} zeta(2s) E_1(N z, s)")
    for (p, q) in [(3, 5)]:
        N = p * q
        s = mp.mpf(3)
        z = mp.mpc('0.3', '2')
        x, y = float(mp.re(z)), float(mp.im(z))
        tot = 0.0
        C, D = 8 * N, 400
        for c in range(-C, C + 1):
            if c % N != 0:
                continue
            for d in range(-D, D + 1):
                if c == 0 and d == 0:
                    continue
                tot += y ** 3 / abs(c * z + d) ** 6
        rhs = 2 * mp.mpf(N) ** (-s) * mp.zeta(2 * s) * E1(N * z, s, Nterm=10)
        print(f"  N={N}: direct={mp.nstr(tot,20)}  RHS={mp.nstr(rhs,20)}  "
              f"|diff|={mp.nstr(abs(tot - rhs),3)}")
    print("  (The full lattice sum is a level-1 object, computable in polylog;")
    print("   the primitive Gamma_0(N) sum differs by the local data at p,q.)")


# ===========================================================================
# SECTION 5: the Fricke point z = i/sqrt(N)
# ===========================================================================

def section_fricke():
    print()
    print("=" * 78)
    print("SECTION 5. Fricke point z = i/sqrt(N): two-term reduction")
    print("=" * 78)
    print("  At z = i/sqrt(N):  E_1(p z) = E_1(q z) by S-invariance,")
    print("  E_1(N z) = E_1(z), and")
    print("    E_inf(i/sqrt N, s) = [E_1(i sqrt N)(N^{-2s}+N^{-s})")
    print("       - E_1(i sqrt(q/p))(p^{-s}q^{-2s}+p^{-2s}q^{-s})]")
    print("       / prod_{l|N}(1-l^{-2s}).")
    s = mp.mpf('1.7')

    def E_inf_fricke(N, u, s):
        Nm = mp.mpf(N)
        u = mp.mpf(u)
        p = mp.sqrt(Nm) / u
        q = mp.sqrt(Nm) * u
        prod = (1 - p ** (-2 * s)) * (1 - q ** (-2 * s))
        EN = E1(mp.mpc(0, 1) * mp.sqrt(Nm), s)
        Eu = E1(mp.mpc(0, 1) * u, s)
        return (EN * (Nm ** (-2 * s) + Nm ** (-s))
                - Eu * (p ** (-s) * q ** (-2 * s) + p ** (-2 * s) * q ** (-s))) / prod

    for (p, q) in [(3, 5), (5, 7), (5, 11), (7, 11)]:
        N = p * q
        Nm = mp.mpf(N)
        z = mp.mpc(0, 1) / mp.sqrt(Nm)
        prod = (1 - mp.mpf(p) ** (-2 * s)) * (1 - mp.mpf(q) ** (-2 * s))
        T = mp.mpf(0)
        for h, mu in [(1, 1), (p, -1), (q, -1), (N, 1)]:
            T += (mp.mpf(mu) / ((Nm / h) ** (2 * s) * mp.mpf(h) ** s * prod)
                  * E1(h * z, s))
        utrue = mp.sqrt(mp.mpf(q) / p)
        simp = E_inf_fricke(N, utrue, s)
        # invert: solve for u from the single complex value
        f = lambda u: E_inf_fricke(N, u, s) - T
        u0 = utrue * mp.mpf('1.1')
        ur = mp.findroot(lambda u: mp.re(f(u)), u0, tol=mp.mpf('1e-35'))
        ur = mp.findroot(lambda u: mp.im(f(u)), ur, tol=mp.mpf('1e-35'))
        prec = mp.sqrt(Nm) / ur
        qrec = mp.sqrt(Nm) * ur
        print(f"  N={N:2d}: |decomp-simplified|={mp.nstr(abs(T - simp),3)}  "
              f"u_true={mp.nstr(utrue,15)}")
        print(f"          u_rec={mp.nstr(ur,15)}  p_rec={mp.nstr(prec,12)}  "
              f"q_rec={mp.nstr(qrec,12)}  |residual|={mp.nstr(abs(f(ur)),3)}")
    print("  => the single primitive value at the Fricke point determines p/q.")


# ===========================================================================
# SECTION 6: low-height determinant/trace: factoring equivalence
# ===========================================================================

def section_low_height():
    print()
    print("=" * 78)
    print("SECTION 6. Low height s = i/log N: det/trace determine p+q")
    print("=" * 78)
    print("  Trace = 4 phi_1 D_N ; determinant = symmetric local product.")
    print("  Numerical inversion of the explicit map u = p+q -> value:")

    def DN_from_u(u, N, s):
        disc = mp.sqrt(u * u - 4 * N)
        p = (u + disc) / 2
        q = (u - disc) / 2
        return (p - 1) * (q - 1) / ((p ** (2 * s) - 1) * (q ** (2 * s) - 1))

    def det_from_u(u, N, s):
        disc = mp.sqrt(u * u - 4 * N)
        p = (u + disc) / 2
        q = (u - disc) / 2
        return (((p ** (2 - 2 * s) - 1) / (p ** (2 * s) - 1)) ** 2
                * ((q ** (2 - 2 * s) - 1) / (q ** (2 * s) - 1)) ** 2)

    for (p, q) in [(3, 5), (3, 7), (5, 7), (5, 11),
                   (1009, 1013), (10007, 10009), (100003, 100019)]:
        N = p * q
        Nm = mp.mpf(N)
        s = mp.mpc(0, 1) / mp.log(Nm)
        utrue = mp.mpf(p + q)
        tr = 4 * phi1_limit(s) * DN_from_u(utrue, N, s)
        det = phi1_limit(s) ** 4 * det_from_u(utrue, N, s)
        f = lambda u: (4 * phi1_limit(s) * DN_from_u(u, N, s) - tr) / tr
        ur = mp.findroot(f, 2 * mp.sqrt(Nm),
                         tol=mp.mpf(10) ** (-mp.mp.dps + 6), maxsteps=300)
        g = lambda u: (phi1_limit(s) ** 4 * det_from_u(u, N, s) - det) / det
        ug = mp.findroot(g, 2 * mp.sqrt(Nm),
                         tol=mp.mpf(10) ** (-mp.mp.dps + 6), maxsteps=300)
        print(f"  N={N:16d}: trace->u err={mp.nstr(abs(ur - utrue),3)}   "
              f"det->u err={mp.nstr(abs(ug - utrue),3)}")
    # precision scaling for one larger semiprime
    print("  Precision needed (N = 10000019*10000079 = 100000980001501):")
    p, q = 10000019, 10000079
    N = p * q
    for dps in [8, 10, 12, 14, 18, 25]:
        mp.mp.dps = dps
        Nm = mp.mpf(N)
        s = mp.mpc(0, 1) / mp.log(Nm)
        utrue = mp.mpf(p + q)
        tr = 4 * phi1_limit(s) * DN_from_u(utrue, N, s)
        f = lambda u: (4 * phi1_limit(s) * DN_from_u(u, N, s) - tr) / tr
        try:
            ur = mp.findroot(f, 2 * mp.sqrt(Nm),
                             tol=mp.mpf(10) ** (-dps + 3), maxsteps=300)
            err = abs(ur - utrue)
        except Exception:
            err = mp.inf
        print(f"    dps={dps:2d}: |u_rec-(p+q)|={mp.nstr(err,4)}")
    mp.mp.dps = 40
    print("  (Recovering the integer p+q needs error < 0.5; observed threshold")
    print("   is about (1/2) log10 N digits = O(log N) bits, i.e. polynomial.)")
    # special values of det
    print()
    print("  Special values (verified in script run):")
    print("    Phi(1/2) = -I, det Phi(1/2) = 1")
    print("    det Phi(0) = pi^4/81 * prod_{l|N} (l^2-1)^2/(4 (log l)^2)")
    print("    det Phi(1) = 81/pi^4 * prod_{l|N} 4 (log l)^2/(l^2-1)^2")
    print("    det Phi(0) det Phi(1) = 1")
    # residue at s=1: Res phi_{inf,inf} = (3/pi) D_N(1) = 1/vol(Gamma_0(N)\H)
    for (p, q) in [(3, 5), (5, 11)]:
        N = p * q
        res = (mp.mpf(3) / mp.pi) * DN(p, q, 1)
        volinv = 3 / (mp.pi * (p + 1) * (q + 1))
        print(f"    N={N}: |Res phi_inf,inf - 1/vol| = {mp.nstr(abs(res - volinv), 3)}")
    # numerical confirmation of the endpoint limits (matrix is degenerate at
    # s=0,1, so approach by eps -> 0 and check linear convergence)
    mp.mp.dps = 70
    for (p, q) in [(3, 5), (5, 11)]:
        N = p * q
        divs2 = [1, p, q, N]
        d0 = mp.mpf(mp.pi) ** 4 / 81
        d1 = mp.mpf(81) / mp.mpf(mp.pi) ** 4
        for l in (p, q):
            d0 *= (mp.mpf(l) ** 2 - 1) ** 2 / (4 * mp.log(l) ** 2)
            d1 *= 4 * mp.log(l) ** 2 / (mp.mpf(l) ** 2 - 1) ** 2
        for eps in [mp.mpf('1e-4'), mp.mpf('1e-5')]:
            dm = mp.det(phi_std(divs2, N, eps))
            dh = mp.det(phi_std(divs2, N, 1 - eps))
            print(f"    N={N} eps={mp.nstr(eps,2)}: |det(eps)-det(0)|="
                  f"{mp.nstr(abs(dm - d0),3)}  |det(1-eps)-det(1)|="
                  f"{mp.nstr(abs(dh - d1),3)}  det(eps)det(1-eps)="
                  f"{mp.nstr(dm * dh,10)}")
    mp.mp.dps = 40


# ===========================================================================
# SECTION 7: short hyperbolic geodesics / small traces
# ===========================================================================

def section_geodesics():
    print()
    print("=" * 78)
    print("SECTION 7. Hyperbolic elements of small trace (short geodesics)")
    print("=" * 78)
    print("  gamma in Gamma_0(N), tr gamma = t (t>=3) exists")
    print("  <=> x^2 - t x + 1 has a root mod N")
    print("  <=> chi_p(t^2-4) != -1 and chi_q(t^2-4) != -1.")
    print("  root count = prod_l (1 + chi_l(t^2-4)); length = 2 log((t+sqrt(t^2-4))/2).")
    print()
    for (p, q) in [(3, 5), (3, 7), (5, 7), (5, 11)]:
        N = p * q
        print(f"  N = {N}  (p={p}, q={q})")
        shortest = None
        for t in range(3, 13):
            D = t * t - 4
            cp, cq = legendre(D, p), legendre(D, q)
            present = (cp != -1 and cq != -1)
            rb = roots_mod_N_brute(t, N)
            rf = roots_mod_prime(t, p) * roots_mod_prime(t, q)
            tag = "PRESENT" if present else "absent "
            if present and shortest is None:
                shortest = t
            print(f"    t={t:2d} Delta={D:4d} chi=({cp:+d},{cq:+d}) "
                  f"jacobi={jacobi(D, N):+d} roots={rb}(brute)/{rf}(CRT) {tag}"
                  + (f"  len={geom_len(t):.4f}" if present else ""))
        print(f"    shortest hyperbolic trace: t={shortest}, "
              f"length={geom_len(shortest):.4f}")
        # explicit matrix for the shortest trace
        t = shortest
        aroot = next(a for a in range(N) if (a * a - t * a + 1) % N == 0)
        d = t - aroot
        bcoef = (aroot * d - 1) // N
        gamma = np.array([[aroot, bcoef], [N, d]])
        det = int(round(np.linalg.det(gamma)))
        print(f"    explicit gamma=[[{aroot},{bcoef}],[{N},{d}]]: det={det}, "
              f"trace={aroot+d}, hyperbolic={abs(aroot+d)>2}")
        print()
    # prime controls
    for N in [97, 103]:
        print(f"  prime N = {N}")
        shortest = None
        for t in range(3, 13):
            D = t * t - 4
            c = legendre(D, N)
            present = (c != -1)
            rb = roots_mod_N_brute(t, N)
            rf = roots_mod_prime(t, N)
            if present and shortest is None:
                shortest = t
            print(f"    t={t:2d} Delta={D:4d} chi=({c:+d}) roots={rb}/{rf} "
                  + ("PRESENT" if present else "absent ")
                  + (f"  len={geom_len(t):.4f}" if present else ""))
        print(f"    shortest hyperbolic trace: t={shortest}, "
              f"length={geom_len(shortest):.4f}")
        print()
    # Jacobi +1 ambiguity: same Jacobi, different splitting
    print("  Jacobi +1 does not decide: examples (Delta, chi_p, chi_q, present)")
    for (p, q) in [(3, 5), (3, 7), (5, 7), (5, 11)]:
        N = p * q
        found = []
        for t in range(3, 41):
            D = t * t - 4
            if math.gcd(D, N) != 1:
                continue
            if jacobi(D, N) == 1:
                present = (legendre(D, p) != -1 and legendre(D, q) != -1)
                found.append((t, D, legendre(D, p), legendre(D, q), present))
            if len(found) >= 2 and any(f[4] for f in found) and any(not f[4] for f in found):
                break
        pres = [f for f in found if f[4]]
        absn = [f for f in found if not f[4]]
        for f in (pres[:1] + absn[:1]):
            print(f"    N={N}: t={f[0]:2d} Delta={f[1]:4d} "
                  f"chi=({f[2]:+d},{f[3]:+d}) jacobi=+1 present={f[4]}")
    print()
    print("  All entries of the length spectrum with trace t <= T are determined")
    print("  by the quadratic characters chi_p, chi_q at the discriminants t^2-4.")
    print("  Computing them is the quadratic-residuosity predicate for N.")
    print("  The Selberg trace formula weights these classes by")
    print("  l/(2 sinh(l/2)) g(l); a test function supported below l_0 sees")
    print("  exactly the traces with length < l_0.")


# ===========================================================================
# SECTION 8: truncation / conductor barrier
# ===========================================================================

def section_truncation():
    print()
    print("=" * 78)
    print("SECTION 8. Truncation behaviour of the Dirichlet series")
    print("=" * 78)
    N = 15
    CMAX = 15 * 400
    phi = sieve_phi(CMAX)
    points = [mp.mpf(2), mp.mpf(1),
              mp.mpc(0, 1) / mp.log(mp.mpf(N)), mp.mpc(1, '0.05')]
    labels = ["s=2", "s=1", "s=i/log N", "s=1+0.05i"]
    for s, lab in zip(points, labels):
        vals = []
        for C in [15 * 10, 15 * 50, 15 * 100, 15 * 200, 15 * 400]:
            S = mp.mpf(0)
            for c in range(N, C + 1, N):
                S += mp.mpf(phi[c]) * mp.mpc(c) ** (-2 * s)
            vals.append(abs(S))
        print(f"  {lab:12s}: |partial sums| at C=150,750,1500,3000,6000:")
        print("              " + "  ".join(mp.nstr(v, 8) for v in vals))
    print("  s=2: converges.  s=1: grows like log C.  s=i/log N: grows like C^2/N.")
    print("  At Re s = 0 the terms have modulus phi(c): no decay at all.")
    print("  The analytic continuation is the explicit Euler product; the")
    print("  obstruction is the local product at p,q, not the Gamma factors.")


# ===========================================================================
# Main
# ===========================================================================

if __name__ == "__main__":
    print("gamma0_scattering_analytic.py")
    print("python:", __import__('sys').version.split()[0],
          "| mpmath:", mp.__version__, "| sympy:", sp.__version__,
          "| numpy:", np.__version__)
    print()
    section_symbolic()
    section_matrix()
    section_dirichlet()
    section_mobius()
    section_fricke()
    section_low_height()
    section_geodesics()
    section_truncation()
    print()
    print("=" * 78)
    print("SUMMARY")
    print("=" * 78)
    print("  * Full 4x4 Phi_N(s) derived and verified; all entries are")
    print("    phi_1 D_N times elementary factors; det and trace explicit.")
    print("  * At s=i/log N, det/trace determine p+q; numerical inversion is")
    print("    O(log N)-bit precise => low-height invariant is factoring-equivalent.")
    print("  * Mobius inversion exposes E_1(pz), E_1(qz); level-1/Epstein sums")
    print("    are polylog-computable but blind to the factorization.")
    print("  * Fricke-point value E_inf(i/sqrt N,s) alone determines p/q.")
    print("  * Short-geodesic traces = quadratic-residuosity predicate on t^2-4.")
    print("  * No new polynomial-time analytic route is exhibited; the barrier")
    print("    is the level-N Euler factors at p and q.")
