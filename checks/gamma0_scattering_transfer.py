#!/usr/bin/env python3
"""
gamma0_scattering_transfer.py

Approach 1 (dynamical / transfer-operator track) checks for
    Gamma_0(N),  N = p q  odd distinct primes.

The object of interest is the diagonal scattering ratio

    D_N(s) = phi_{inf,inf}^{Gamma_0(N)}(s) / phi_1(s)
           = ( sum_{N|c} varphi(c) c^{-2s} ) / ( sum_{c>=1} varphi(c) c^{-2s} )
           = (p-1)(q-1) / ( (p^{2s}-1)(q^{2s}-1) ) .

Sections
  1. Exact closed form and constant-term verification.
  2. Readout: phase/amplitude, precision scaling, off-line heights.
  3. Mayer transfer operator: scalar level 1 verification, vector
     operator on P^1(Z/N), orbit/Krylov compression measurements.
  4. Continued-fraction / Dirichlet-series public sampling: convergence,
     signal size, variance.

Everything printed below is produced by this script.  Finite checks are
controls, not proofs; see the companion log note.

Run:  python3 checks/gamma0_scattering_transfer.py
"""

import itertools
import math
import time

import numpy as np
import sympy
import mpmath as mp

mp.mp.dps = 30

T0 = time.time()
LOG = []


def say(*args):
    line = " ".join(str(a) for a in args)
    print(line, flush=True)
    LOG.append(line)


def header(title):
    say("")
    say("=" * 78)
    say(title)
    say("=" * 78)


# ---------------------------------------------------------------------------
# exact / closed-form helpers
# ---------------------------------------------------------------------------

_TOT_CACHE = {}


def totient_sieve(n):
    if n in _TOT_CACHE:
        return _TOT_CACHE[n]
    phi = np.arange(n + 1, dtype=np.int64)
    for i in range(2, n + 1):
        if phi[i] == i:
            phi[i::i] -= phi[i::i] // i
    _TOT_CACHE[n] = phi
    return phi


def prime_factors(N):
    return sorted(sympy.factorint(N).keys())


def is_semiprime(N):
    f = sympy.factorint(N)
    return len(f) == 2 and all(e == 1 for e in f.values())


def phi_summatory(s, N, c):
    """sum_{1<=k<=c, N|k} varphi(k) k^{-2s}, complex s (mpmath)."""
    tot = mp.mpf(0)
    for k in range(N, c + 1, N):
        tot += mp.mpf(int(sympy.totient(k))) * mp.mpf(k) ** (-2 * s)
    return tot


def zeta_ratio(s):
    return mp.zeta(2 * s - 1) / mp.zeta(2 * s)


def D_closed(s, p, q):
    return (p - 1) * (q - 1) / ((p ** (2 * s) - 1) * (q ** (2 * s) - 1))


def phi_inf_formula(s, N):
    """sqrt(pi) Gamma(s-1/2)/Gamma(s) sum_{N|c} varphi(c)c^{-2s}."""
    p, q = prime_factors(N)
    Sfun = zeta_ratio(s) * (p - 1) * (q - 1) / ((p ** (2 * s) - 1) * (q ** (2 * s) - 1))
    arch = mp.sqrt(mp.pi) * mp.gamma(s - mp.mpf(1) / 2) / mp.gamma(s)
    return arch * Sfun


# ---------------------------------------------------------------------------
# Section 1.  exact closed form and constant term
# ---------------------------------------------------------------------------

def section1():
    header("1. EXACT CLOSED FORM AND CONSTANT-TERM VERIFICATION")

    # --- 1.1 symbolic Euler-factor identity ---------------------------------
    s, p, q = sympy.symbols("s p q", positive=True)
    local = (1 - p ** (-2 * s)) / (1 - p ** (1 - 2 * s))
    local_q = (1 - q ** (-2 * s)) / (1 - q ** (1 - 2 * s))
    # numerator local sums: sum_a p^a (p-1) p^{-2s(a+1)}
    num_local = ((p - 1) * p ** (-2 * s) / (1 - p ** (1 - 2 * s))) \
        * ((q - 1) * q ** (-2 * s) / (1 - q ** (1 - 2 * s)))
    ratio = num_local / (local * local_q)
    target = (p - 1) * (q - 1) / ((p ** (2 * s) - 1) * (q ** (2 * s) - 1))
    diff = sympy.simplify(ratio - target)
    say("1.1 symbolic Euler-factor identity  [ratio - target] =", diff)
    say("    exact local identity PASS =", diff == 0)

    # --- 1.2 truncated Dirichlet sums vs closed form -------------------------
    say("")
    say("1.2 truncated sums  S_C(s) = sum_{c<=C, N|c} varphi(c)c^{-2s}"
        "  vs  (zeta(2s-1)/zeta(2s)) D_N(s)")
    say("    (the truncation error is a finite-control tail, not a proof)")
    cases = [(15, 1.5), (15, 2.0), (21, 1.5), (35, 2.0),
             (55, 2.2), (77, 1.5)]
    for N, sreal in cases:
        pr = prime_factors(N)
        assert len(pr) == 2
        p_, q_ = pr
        sval = mp.mpf(str(sreal))
        target_sum = zeta_ratio(sval) * D_closed(sval, p_, q_)
        C = 60000
        got = phi_summatory(sval, N, C)
        rel = abs(got - target_sum) / abs(target_sum)
        say(f"    N={N:3d} (p={p_},q={q_})  s={sreal:<4}  C={C:6d}"
            f"  S_C={mp.nstr(got,12):>18}  rel.err={mp.nstr(rel,4):>10}")
        # one complex-s point
        if N == 15:
            sc = mp.mpc("2.2", "0.7")
            gotc = phi_summatory(sc, N, C)
            targc = zeta_ratio(sc) * D_closed(sc, p_, q_)
            relc = abs(gotc - targc) / abs(targc)
            say(f"    N=15 complex s=2.2+0.7i  |S_C-target|/|target| = {mp.nstr(relc,4)}")

    # --- 1.3 constant term of the Eisenstein series --------------------------
    # E_inf(z,s) = (1/2) sum_{(c,d)=1, N|c} y^s/|cz+d|^{2s}
    #            = y^s + phi_{inf,inf}(s) y^{1-s} + (Fourier terms)
    # We check the coefficient of y^{1-s} by a direct x-average.
    say("")
    say("1.3 direct lattice-sum constant term of E_inf^{Gamma_0(N)}")
    say("    E = (1/2) sum_{(c,d)=1, N|c} y^s/|cz+d|^{2s};"
        "  avg_x E = y^s + phi y^{1-s}")
    nodes = 40
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    xs = 0.5 * (xg + 1.0)
    ws = 0.5 * wg
    for N in (15, 21, 35):
        sval = 2.2
        y = 1.3
        K = 24          # c = N*k, k<=K
        Dmax = 400      # d range
        total = 0.0
        for x, w in zip(xs, ws):
            acc = 0.0
            ys = y ** sval
            for k in range(1, K + 1):
                c = N * k
                ds = np.arange(-Dmax, Dmax + 1)
                keep = np.array([math.gcd(c, abs(int(d))) == 1 for d in ds])
                ds = ds[keep]
                den = (c * x + ds) ** 2 + (c * y) ** 2
                acc += np.sum(ys / den ** sval)
            total += float(w) * acc
        c_neq0 = total                      # c != 0 part of avg_x E
        # expected c != 0 part: arch * sum_{N|c} varphi(c) c^{-2s} * y^{1-s}
        arch = float(mp.sqrt(mp.pi) * mp.gamma(sval - 0.5) / mp.gamma(sval))
        Ssum = 0.0
        for k in range(1, 4000):
            c = N * k
            Ssum += float(sympy.totient(c)) * c ** (-2 * sval)
        expected = arch * Ssum * y ** (1 - sval)
        rel = abs(c_neq0 - expected) / abs(expected)
        say(f"    N={N:3d}: c!=0 mean = {c_neq0:.12e},"
            f" formula = {expected:.12e}, rel.err = {rel:.3e}")
        # also check the y-scaling with a second y
        y2 = 1.7
        total2 = 0.0
        for x, w in zip(xs, ws):
            acc = 0.0
            ys = y2 ** sval
            for k in range(1, K + 1):
                c = N * k
                ds = np.arange(-Dmax, Dmax + 1)
                keep = np.array([math.gcd(c, abs(int(d))) == 1 for d in ds])
                ds = ds[keep]
                den = (c * x + ds) ** 2 + (c * y2) ** 2
                acc += np.sum(ys / den ** sval)
            total2 += float(w) * acc
        ratio = (total2 / total) / ((y2 / y) ** (1 - sval))
        say(f"         y-scaling check  ratio/(y2/y)^(1-s) = {ratio:.9f}"
            f"  (should be 1)")

    # --- 1.4 the amplitude/phase form at s = it -----------------------------
    say("")
    say("1.4 exact readout forms (mpmath, 30 digits)")
    say("    s=it:  D_N(it) = A/(2(cos(tL)-cos(t delta))) * exp(-i t L),"
        "   A=(p-1)(q-1)")
    for (p_, q_) in [(3, 5), (1000003, 1299709)]:
        N = p_ * q_
        L = mp.log(N)
        delta = mp.log(mp.mpf(q_) / p_)
        A = (p_ - 1) * (q_ - 1)
        for c in (mp.mpf(1), mp.mpf(2), mp.mpf("7.3")):
            t = c / L
            exact = D_closed(mp.mpc(0, 1) * t, p_, q_)
            form = A / (2 * (mp.cos(t * L) - mp.cos(t * delta))) * mp.exp(-1j * t * L)
            say(f"    p={p_:<8} q={q_:<8} t=c/L c={mp.nstr(c,4):<5}"
                f" |D-form|/|D| = {mp.nstr(abs(exact - form) / abs(exact), 4)}")
        # phase is public: exp(i t L) D is real
        t = mp.mpf(1) / L
        val = mp.exp(1j * t * L) * D_closed(mp.mpc(0, 1) * t, p_, q_)
        say(f"    p={p_:<8} q={q_:<8}: max |Im(exp(i t L) D_N(it))| ="
            f" {mp.nstr(abs(mp.im(val)), 4)}")

    # --- 1.5 scattering entry vs closed form --------------------------------
    say("")
    say("1.5 phi_{inf,inf}/phi_1 = D_N  (exact numeric, several s)")
    allok = True
    for N in (15, 21, 35, 55, 77):
        pr = prime_factors(N)
        p_, q_ = pr
        for sval in (mp.mpf("1.5"), mp.mpc("2.2", "0.7"), mp.mpc(0, 1) / mp.log(N)):
            ph = phi_inf_formula(sval, N)
            phi1 = mp.sqrt(mp.pi) * mp.gamma(sval - mp.mpf(1) / 2) / mp.gamma(sval) * zeta_ratio(sval)
            lhs = ph / phi1
            rhs = D_closed(sval, p_, q_)
            err = abs(lhs - rhs) / max(abs(rhs), mp.mpf(10) ** -50)
            allok = allok and err < mp.mpf(10) ** -25
            say(f"    N={N:3d} s={mp.nstr(sval,8):<18} rel.err={mp.nstr(err,4)}")
    say("    all < 1e-25 PASS =", allok)


# ---------------------------------------------------------------------------
# Section 2.  precision / height scaling of the readout
# ---------------------------------------------------------------------------

def _A(x, N):
    return N - 2 * mp.sqrt(N) * mp.cosh(x * mp.log(N) / 2) + 1


def _R(x, c, N):
    """Re(exp(i t L) D_N(it)) with t = c/L."""
    return _A(x, N) / (2 * (mp.cos(c) - mp.cos(c * x)))


def _dlogR(x, c, N):
    L = mp.log(N)
    A = _A(x, N)
    Ap = -mp.sqrt(N) * L * mp.sinh(x * L / 2)
    D = mp.cos(c) - mp.cos(c * x)
    Dp = c * mp.sin(c * x)
    return Ap / A - Dp / D


def section2():
    header("2. READOUT: PRECISION SCALING AND OFF-LINE HEIGHTS")

    p_ = 1000003
    q_ = 1299709
    assert sympy.isprime(p_) and sympy.isprime(q_)
    N = p_ * q_
    L = mp.log(N)
    delta = mp.log(mp.mpf(q_) / p_)
    x0 = delta / L
    A0 = (p_ - 1) * (q_ - 1)
    say(f"p={p_} q={q_}  N={N}  L=log N={mp.nstr(L,12)}")
    say(f"delta=log(q/p)={mp.nstr(delta,12)}  x=delta/L={mp.nstr(x0,12)}")
    say(f"pinning p,q requires Delta x ~ 1/(p L) = {mp.nstr(1/(p_*L),6)}")

    # --- 2.1 local conditioning vs height -----------------------------------
    say("")
    say("2.1 local sensitivity: relative precision eps in R needed for")
    say("    relative accuracy 2^-b in x;  Delta x = eps/|dlogR/dx|")
    say("      c        |dlogR/dx|      eps(b=8)      eps(b=16)     eps(pin p)")
    Kdiag = 13
    for k in range(Kdiag):
        c = mp.mpf(2) ** k
        dl = abs(_dlogR(x0, c, N))
        eps8 = (2 ** -8) * x0 * dl
        eps16 = (2 ** -16) * x0 * dl
        epspin = dl / (p_ * L)
        say(f"    {mp.nstr(c,6):<8} {mp.nstr(dl,8):>14} {mp.nstr(eps8,6):>14}"
            f" {mp.nstr(eps16,6):>14} {mp.nstr(epspin,6):>14}")

    # --- 2.2 single low-height measurement ----------------------------------
    say("")
    say("2.2 single measurement at t=1/L: perturb R by relative eps, invert")
    say("    (bisection on the unique monotone branch x in (0,1)); recover p")
    say("      eps          x_hat error      p_hat error     round(p_hat)=p")
    for e in ["1e-2", "1e-4", "1e-6", "1e-8", "1e-10", "1e-12",
              "1e-14", "1e-16", "1e-20", "1e-24", "1e-28", "1e-32"]:
        eps = mp.mpf(e)
        Rtrue = _R(x0, mp.mpf(1), N)
        for sign in (+1,):
            Rmeas = Rtrue * (1 + sign * eps)
            lo, hi = mp.mpf("1e-12"), mp.mpf("1") - mp.mpf("1e-12")
            # find root; R may be monotone on (0,1); bisect with sign check
            def F(x):
                return _R(x, mp.mpf(1), N) - Rmeas
            flo, fhi = F(lo), F(hi)
            if flo * fhi > 0:
                say(f"      eps={e}: no bracket"); continue
            for _ in range(200):
                mid = (lo + hi) / 2
                if F(lo) * F(mid) <= 0:
                    hi = mid
                else:
                    lo = mid
            xhat = (lo + hi) / 2
            phat = mp.sqrt(N) * mp.exp(-xhat * L / 2)
            ok = int(mp.nint(phat)) == p_
            say(f"      {e:<10} {mp.nstr(abs(xhat-x0),4):>14}"
                f" {mp.nstr(abs(phat-p_),4):>15}   {ok}")

    # --- 2.3 dyadic phase unwrapping ---------------------------------------
    say("")
    say("2.3 dyadic heights t=2^k/L, per-height relative precision eps:")
    say("    the measurement gives cos(2^k x) with absolute error eps*|D_k|,")
    say("    i.e. the angle theta_k=2^k x to error eta_k=eps|D_k|/|sin theta_k|;")
    say("    unwrap by choosing the branch within pi of 2*theta_hat_{k-1}.")
    say("    (theta_hat is the previous *angle* estimate, so its error is eta,")
    say("     not 2^k eta: the branch is resolvable iff 3 eta < pi.)")
    for eps_s in ["1e-6", "1e-9"]:
        eps = mp.mpf(eps_s)
        for Kmax in (2, 4, 6, 8, 10, 12, 14):
            theta_true = x0                     # k=0, c=1
            D0 = abs(mp.cos(1) - mp.cos(theta_true))
            eta = eps * D0 / abs(mp.sin(theta_true))
            hat = theta_true + eta              # worst-case one-sided error
            branch_ok = True
            for k in range(1, Kmax + 1):
                c = mp.mpf(2) ** k
                th = c * x0
                Dk = mp.cos(c) - mp.cos(th)
                sn = abs(mp.sin(th))
                if sn < mp.mpf("1e-4"):
                    branch_ok = False
                    break
                eta_k = eps * abs(Dk) / sn
                m_true = int(mp.nint(th / (2 * mp.pi)))
                meas = th - 2 * mp.pi * m_true + eta_k   # principal value
                m = int(mp.nint((2 * hat - meas) / (2 * mp.pi)))
                hat = meas + 2 * mp.pi * m
                if m != m_true:
                    branch_ok = False
                    break
            xhat = hat / (mp.mpf(2) ** Kmax)
            phat = mp.sqrt(N) * mp.exp(-xhat * L / 2)
            say(f"    eps={eps_s:<6} K={Kmax:<3} height=2^K={2**Kmax:<6}"
                f" |x_hat-x|={mp.nstr(abs(xhat-x0),4):>10}"
                f" |p_hat-p|={mp.nstr(abs(phat-p_),4):>10}"
                f"  exact={int(mp.nint(phat))==p_ and branch_ok}")

    # --- 2.4 off-line sigma ------------------------------------------------
    say("")
    say("2.4 off-line s=sigma+i c/L: |dlog D/dx| and required eps to pin p")
    say("      sigma       c     |dlogD/dx|      eps(pin p)")
    for sig in ["0", "0.01", "0.05", "0.1", "0.5"]:
        s = mp.mpf(sig)
        for c in (mp.mpf(1), mp.mpf(16), mp.mpf(256)):
            t = c / L
            def DD(x):
                ss = s + 1j * (c / L)
                # x -> delta = x L ; p,q from N,delta
                pp = mp.sqrt(N) * mp.exp(-x * L / 2)
                qq = mp.sqrt(N) * mp.exp(x * L / 2)
                return (pp - 1) * (qq - 1) / ((pp ** (2 * ss) - 1) * (qq ** (2 * ss) - 1))
            d = abs(mp.diff(DD, x0)) / abs(DD(x0))
            epspin = d / (p_ * L)
            say(f"    {sig:<8} {mp.nstr(c,6):>8} {mp.nstr(d,8):>14} {mp.nstr(epspin,6):>14}")


# ---------------------------------------------------------------------------
# Section 3.  Mayer transfer operator
# ---------------------------------------------------------------------------

# --- P^1(Z/N) and the induced permutation representation -------------------

def canon_point(u, v, r):
    u %= r
    v %= r
    if v != 0:
        return ("f", (u * pow(v, -1, r)) % r)
    return ("i",)


def p1_lines(N):
    """Canonical CRT description of P^1(Z/N), for N squarefree."""
    primes = prime_factors(N)
    ptlists = [[("f", x) for x in range(r)] + [("i",)] for r in primes]
    reps = [tuple(c) for c in itertools.product(*ptlists)]
    return primes, reps


def act_point(pt, mat, r):
    if pt[0] == "i":
        uu, vv = 1, 0
    else:
        uu, vv = pt[1], 1
    a, b, c, d = mat
    nu = (uu * a + vv * c) % r
    nv = (uu * b + vv * d) % r
    return canon_point(nu, nv, r)


def action_perm(primes, reps, mat):
    idx = {p: i for i, p in enumerate(reps)}
    perm = np.zeros(len(reps), dtype=int)
    for i, combo in enumerate(reps):
        img = tuple(act_point(pt, mat, r) for pt, r in zip(combo, primes))
        perm[i] = idx[img]
    return perm


def perm_mat(perm):
    mu = len(perm)
    M = np.zeros((mu, mu))
    for i, j in enumerate(perm):
        M[j, i] = 1.0
    return M


def scalar_transfer_matrix(s, M=12, rho=0.5, ncut=250):
    """Mayer's scalar transfer operator on the monomial basis (z-1)^k
    restricted to the disk D = {|z-1| < 3/2}.  s may be real or complex."""
    nodes = [1 + rho * np.exp(2j * np.pi * j / M) for j in range(M)]
    V = np.array([[(z - 1) ** k for k in range(M)] for z in nodes])
    Vinv = np.linalg.inv(V)
    B = np.zeros((M, M), dtype=complex)
    for j, z in enumerate(nodes):
        for n in range(1, ncut + 1):
            w = (z + n) ** (-2 * s)
            tail = 1.0 / (z + n) - 1.0
            val = w
            for k in range(M):
                B[j, k] += val
                val *= tail
    T = Vinv @ B
    return T


def vector_transfer_matrix(N, s, M=10, rho=0.5, ncut=120, reflection=False):
    """Fraczek-Mayer vector transfer operator
         (L+ f)(z) = sum_{n>=1} (z+n)^{-2s} rho(ST^n) f(1/(z+n))
    truncated in the monomial basis (z-1)^k on D, with rho the permutation
    representation of SL_2(Z) on P^1(Z/N).  Optionally left-multiply by the
    reflection P: [c:d] -> [c:-d]."""
    primes, reps = p1_lines(N)
    mu = len(reps)
    perms = np.array([action_perm(primes, reps, (0, -1, 1, n))
                      for n in range(1, ncut + 1)])
    P = action_perm(primes, reps, (1, 0, 0, -1))
    nodes = [1 + rho * np.exp(2j * np.pi * j / M) for j in range(M)]
    V = np.array([[(z - 1) ** k for k in range(M)] for z in nodes])
    Vinv = np.linalg.inv(V)
    B = np.zeros((M * mu, M * mu), dtype=complex)
    ns = np.arange(1, ncut + 1)
    for j, z in enumerate(nodes):
        wn = (z + ns) ** (-2 * s)
        tn = 1.0 / (z + ns) - 1.0
        for i in range(mu):
            a = perms[:, i]
            pw = np.ones(ncut)
            for k in range(M):
                np.add.at(B, (j * mu + a, i * M + k), wn * pw)
                pw = pw * tn
    T = np.einsum("rk,kaib->raib", Vinv,
                  B.reshape(M, mu, M, mu)).reshape(M * mu, M * mu)
    if reflection:
        Pmat = np.zeros((mu, mu))
        for i, j in enumerate(P):
            Pmat[j, i] = 1.0
        T = np.kron(np.eye(M), Pmat) @ T
    return T, mu, reps


# --- explicit level-1 period function -------------------------------------

_PSI_M = np.arange(0, 61)[:, None]
_PSI_N = np.arange(0, 61)[None, :]
_PSI_W = np.ones((61, 61))
_PSI_W[0, 0] = 0.0
_PSI_W[0, :] *= 0.5
_PSI_W[:, 0] *= 0.5
_PSI_W[0, 0] = 0.0


def psi_plus_series(z, s, MM=60, NN=60):
    """psi_s^+(z) = sum^*_{m,n>=0} (m z + n)^{-2s}; corner omitted,
    edges counted 1/2.  Converges for Re s > 1.
    Vectorized float/complex evaluation of the defining series."""
    zz = complex(z) if not isinstance(z, (int, float)) else z
    s = float(s)
    m = _PSI_M.astype(complex) if np.iscomplexobj(zz) else _PSI_M.astype(float)
    n = _PSI_N
    base = m * zz + n
    with np.errstate(divide="ignore", invalid="ignore"):
        vals = np.where(_PSI_W != 0, _PSI_W / base ** (2 * s), 0.0)
    val = np.sum(vals)
    if np.iscomplexobj(val):
        return mp.mpc(float(val.real), float(val.imag))
    return mp.mpf(float(val.real))


def level1_period_check(sreal=2.2):
    s = mp.mpf(str(sreal))
    say("")
    say("3.1 scalar Mayer operator at level 1 (PSL_2(Z))")
    say("    f(zeta) = psi_s^+(zeta+1) should satisfy (1-L+)f = zeta(2s)/2")
    source = mp.zeta(2 * s) / 2
    for zeta in [mp.mpf(1), mp.mpf("1.3"), mp.mpc(1, mp.mpf("0.2"))]:
        f = lambda zz: psi_plus_series(zz + 1, s)
        Lf = mp.mpf(0)
        for n in range(1, 70):
            Lf += (zeta + n) ** (-2 * s) * f(1 / (zeta + n))
        say(f"    zeta={mp.nstr(zeta,5):<12} (1-L+)f={mp.nstr(f(zeta)-Lf,12)}"
            f"   target={mp.nstr(source,12)}"
            f"   rel={mp.nstr(abs(f(zeta)-Lf-source)/source,3)}")

    say("    recursion extraction of the x^{-1} coefficient:")
    say("    S(x)=sum_k prod_{j<k}(1+x_j)^{-2s} f(x_j), x_j=x/(1+jx);"
        "  x S(x) -> c1")
    c1 = mp.zeta(2 * s - 1) / (2 * s - 1)
    for xs in ["0.2", "0.1", "0.05", "0.02", "0.01"]:
        x = mp.mpf(xs)
        K = int(4 / x) + 10
        prod = mp.mpf(1)
        S = mp.mpf(0)
        for k in range(K):
            xk = x / (1 + k * x)
            S += prod * psi_plus_series(xk + 1, s)
            prod *= (1 + xk) ** (-2 * s)
        say(f"    x={xs:<5} x S(x)={mp.nstr(x * S, 10):>16}"
            f"  c1={mp.nstr(c1, 10):>14}  ratio={mp.nstr(x * S / c1, 8)}")

    # operator Taylor coefficients vs the explicit period function
    say("    truncated operator solution (1-T)a = zeta(2s)/2 e_0:")
    say("      M     max|a_k - a_k(explicit)| (k<min(M,8))   min sv(I-T)")
    def a_explicit(k):
        tot = 0.0
        for m in range(0, 50):
            for n in range(0, 50):
                if m == 0 and n == 0:
                    continue
                w = 1.0 if (m > 0 and n > 0) else 0.5
                base = 2 * m + n
                tot += w * base ** (-2 * float(s)) * float(mp.binomial(-2 * s, k)) \
                    * (m / base) ** k
        return tot
    for M in (8, 10, 12, 16):
        T = scalar_transfer_matrix(float(s), M=M, ncut=400)
        srcv = np.zeros(M)
        srcv[0] = float(source)
        aa = np.linalg.solve(np.eye(M) - T, srcv)
        err = max(abs(aa[k] - a_explicit(k)) for k in range(min(M, 8)))
        sv = np.linalg.svd(np.eye(M) - T, compute_uv=False)
        say(f"    {M:4d} {err:>38.3e} {sv[-1]:>18.3e}")
    # extraction of c1 from the operator coefficients at M=16
    M = 16
    T = scalar_transfer_matrix(float(s), M=M, ncut=400)
    srcv = np.zeros(M)
    srcv[0] = float(source)
    aa = np.linalg.solve(np.eye(M) - T, srcv)
    def f_op(x):
        return complex(sum(aa[k] * (x - 1) ** k for k in range(M)))
    say("    extraction of c1 from the operator solution, M=16:")
    for xs in ["0.1", "0.05", "0.02", "0.01"]:
        x = float(xs)
        K = int(6 / x) + 50
        prod = 1.0
        Ssum = 0.0
        for k in range(K):
            xk = x / (1 + k * x)
            Ssum += prod * f_op(xk)
            prod *= (1 + xk) ** (-2 * float(s))
        say(f"      x={xs:<5} x S(x)={x * Ssum.real:>14.8f}"
            f"  c1={float(c1):>12.8f}  ratio={x * Ssum.real / float(c1):.6f}")


def section3():
    header("3. MAYER TRANSFER OPERATOR: STRUCTURE AND COMPRESSION")

    level1_period_check()

    # --- 3.2 vector representation -----------------------------------------
    say("")
    say("3.2 induced permutation representation on P^1(Z/N)")
    say("    N     primes     mu_N   prod(r+1)   = (p+1)(q+1)")
    for N in (6, 15, 21, 35, 55, 77, 91, 143):
        primes, reps = p1_lines(N)
        mu = len(reps)
        prod = 1
        for r in primes:
            prod *= r + 1
        say(f"    {N:<5} {str(primes):<12} {mu:<6} {prod:<10}"
            f"  {prod if len(primes)==2 else '-'}")

    say("")
    say("3.2b group relations in the representation (right action on lines)")
    for N in (6, 15, 21):
        primes, reps = p1_lines(N)
        mu = len(reps)
        S = perm_mat(action_perm(primes, reps, (0, -1, 1, 0)))
        T = perm_mat(action_perm(primes, reps, (1, 1, 0, 1)))
        ST = perm_mat(action_perm(primes, reps, (0, -1, 1, 1)))
        Pref = perm_mat(action_perm(primes, reps, (1, 0, 0, -1)))
        say(f"    N={N:3d}: ||S^2-I||={np.abs(S@S-np.eye(mu)).max():.0f}"
            f"  ||SM^N-I||={np.abs(np.linalg.matrix_power(T,N)-np.eye(mu)).max():.0f}"
            f"  ||(ST)^3-I||={np.abs(np.linalg.matrix_power(ST,3)-np.eye(mu)).max():.0f}"
            f"  ||P^2-I||={np.abs(Pref@Pref-np.eye(mu)).max():.0f}")

    # --- 3.3 orbit / Krylov compression measurements -----------------------
    say("")
    say("3.3 smallest invariant subspace containing the cusp vector e_inf")
    say("    generators of the transfer operator: rho(ST^1), rho(ST^2)")
    say("    N     mu_N    orbit span    single-op Krylov(S+T+T^-1)")
    for N in (6, 15, 21, 35, 55, 77, 91, 143):
        primes, reps = p1_lines(N)
        mu = len(reps)
        inf = tuple(("i",) for _ in primes)
        idx = reps.index(inf)
        gens = [perm_mat(action_perm(primes, reps, (0, -1, 1, n)))
                for n in (1, 2)]
        e = np.zeros(mu)
        e[idx] = 1.0
        basis = [e / np.linalg.norm(e)]
        frontier = [e]
        steps = 0
        while frontier and len(basis) < mu and steps < 3 * mu:
            new = []
            for v in frontier:
                for G in gens:
                    new.append(G @ v)
            frontier = []
            for v in new:
                if np.linalg.norm(v) < 1e-12:
                    continue
                B = np.array(basis).T
                coef, *_ = np.linalg.lstsq(B, v, rcond=None)
                r = v - B @ coef
                nr = np.linalg.norm(r)
                if nr > 1e-9:
                    basis.append(r / nr)
                    frontier.append(v)
            steps += 1
        orbit_span = len(basis)
        # single-operator Krylov of A = S+T+T^{-1}
        S = perm_mat(action_perm(primes, reps, (0, -1, 1, 0)))
        T = perm_mat(action_perm(primes, reps, (1, 1, 0, 1)))
        Ti = perm_mat(action_perm(primes, reps, (1, -1, 0, 1)))
        A = S + T + Ti
        vecs = [np.linalg.matrix_power(A, k) @ e for k in range(0, 2 * mu)]
        kry = np.linalg.matrix_rank(np.array(vecs).T, tol=1e-8)
        say(f"    {N:<5} {mu:<6} {orbit_span:<12} {kry}")

    # --- 3.4 truncated vector operator: near-kernel ------------------------
    say("")
    say("3.4 truncated vector transfer operator: smallest singular value of")
    say("    I - L+ vs truncation degree M (s=2.2, N=6,15,21)")
    say("      N     M     dim      min sv(I-L+)    2nd sv")
    for N in (6, 15, 21):
        for M in (8, 10, 12):
            T, mu, _ = vector_transfer_matrix(N, 2.2, M=M, ncut=120)
            dim = T.shape[0]
            sv = np.linalg.svd(np.eye(dim) - T, compute_uv=False)
            say(f"    {N:3d} {M:5d} {dim:6d} {sv[-1]:>16.4e} {sv[-2]:>10.4f}")

    # --- 3.5 naive vector extraction: source e_inf -------------------------
    # Solve (1-L+) f = (zeta(2s)/2) e_inf, convert
    # F(x) = P rho(T^{-1}S) P f(x), and use the Fraczek-Mayer recursion
    #   Psi(x) = rho(T^{-1}) F(x) + (1+x)^{-2s} rho(T'^{-1}) Psi(x/(1+x)).
    # The identity component should carry phi_{inf,inf}; compare the
    # extracted x^{-1} coefficient with the closed form.
    say("")
    say("3.5 naive vector extraction (source = e_inf) at s=2.2, M=12:")
    say("    reports B_id = lim x Psi_id(x) and the expected c1-ratio")
    say("    R_exp = sum_{N|c} varphi(c)c^{-2s} / zeta(2s-1)")
    zeta = float(mp.zeta(2 * 2.2))
    for N in (6, 15):
        primes, reps = p1_lines(N)
        mu = len(reps)
        inf = tuple(("i",) for _ in primes)
        idx = reps.index(inf)
        T, mu2, _ = vector_transfer_matrix(N, 2.2, M=12, ncut=200)
        M = 12
        src = np.zeros(M * mu)
        src[idx * M] = zeta / 2
        a = np.linalg.solve(np.eye(M * mu) - T, src).reshape(mu, M)

        def pm(mat):
            return perm_mat(action_perm(primes, reps, mat))
        P = pm((1, 0, 0, -1))
        Tm1S = pm((-1, -1, 1, 0))
        Tp = pm((-1, 0, 1, -1))
        Tm1 = pm((1, -1, 0, 1))
        C = P @ Tm1S @ P

        def F(x):
            return C @ (a @ np.array([(x - 1) ** k for k in range(M)]))

        for xs in ("0.05", "0.01"):
            x = float(xs)
            K = int(6 / x) + 50
            Ssum = np.zeros(mu, dtype=complex)
            prod = 1.0
            Mk = np.eye(mu)
            for k in range(K):
                xk = x / (1 + k * x)
                Ssum += prod * (Mk @ (Tm1 @ F(xk)))
                prod *= (1 + xk) ** (-2 * 2.2)
                Mk = Mk @ Tp
            B = (x * Ssum)[idx]
            p_, q_ = prime_factors(N)
            Ssum_dir = sum(mp.mpf(int(sympy.totient(c))) * mp.mpf(c) ** (-2 * mp.mpf("2.2"))
                           for c in range(N, 8000, N))
            Rexp = float(Ssum_dir / mp.zeta(2 * mp.mpf("2.2") - 1))
            say(f"    N={N:3d} x={xs:<5} B_id={B.real:>12.6f}"
                f"  R_exp={Rexp:.6f}  D_N={float(D_closed(mp.mpf('2.2'), p_, q_)):.6f}")


# ---------------------------------------------------------------------------
# Section 4.  public sampling / Dirichlet-series obstruction
# ---------------------------------------------------------------------------

def section4():
    header("4. PUBLIC SAMPLING AND THE DIRICHLET-SERIES OBSTRUCTION")

    # --- 4.1 first term and the varphi(N) barrier ---------------------------
    say("4.1 the leading term c=N already needs varphi(N) = (p-1)(q-1):")
    for N in (15, 21, 35, 55, 77, 1000003 * 1299709):
        pr = prime_factors(N)
        if len(pr) == 2:
            p_, q_ = pr
            say(f"    N={N:<16} p={p_:<9} q={q_:<9} phi(N)={(p_-1)*(q_-1)}")

    # --- 4.2 where the p,q dependence sits in the Dirichlet series ---------
    say("")
    say("4.2 Dirichlet series: sum_{N|c} varphi(c)c^{-2s}.")
    say("    term c=N has coefficient varphi(N); the first term whose *local*")
    say("    p-factor appears is c=N*p (and c=N*q).")
    say("    N=pq: relative size of the c=N*p correction to c=N is p^{1-2s}.")
    say("      N      min(p,q)   C needed (~N*min(p,q))   p^{1-2s} at s=1.01")
    for N in (15, 21, 35, 55, 77):
        p_, q_ = prime_factors(N)
        r = min(p_, q_)
        s = 1.01
        say(f"    {N:<5} {r:<9} {N*r:<22} {r**(1-2*s):.4f}")
    p_, q_ = 1000003, 1299709
    N = p_ * q_
    say(f"    N={N} (balanced): first local p/q term at c ~ N*min(p,q) ="
        f" {N*min(p_,q_)}  (exponential in input length)")

    # --- 4.3 truncated sums and the delta-dependent signal -----------------
    say("")
    say("4.3 truncated sums vs closed form for small N (sieve, C=20000):")
    phi = totient_sieve(20000)
    cases = [(15, 1.01), (15, 1.1), (15, 1.5), (21, 1.1), (35, 1.1), (77, 1.1)]
    for N, sreal in cases:
        p_, q_ = prime_factors(N)
        sval = mp.mpf(str(sreal))
        target = zeta_ratio(sval) * D_closed(sval, p_, q_)
        csum = mp.mpf(0)
        for c in range(N, 20001, N):
            csum += mp.mpf(int(phi[c])) * mp.mpf(c) ** (-2 * sval)
        rel = abs(csum - target) / abs(target)
        # first-term-only value
        first = mp.mpf((p_ - 1) * (q_ - 1)) * mp.mpf(N) ** (-2 * sval)
        rel_first = abs(first - target) / abs(target)
        say(f"    N={N:3d} s={sreal:<5}: rel.err(C=20000)={mp.nstr(rel,5):>10}"
            f"   rel.err(first term only)={mp.nstr(rel_first,5):>10}")

    # --- 4.4 at s=it the series does not converge --------------------------
    say("")
    say("4.4 at s=it the Dirichlet series has terms of modulus varphi(c):")
    say("    truncated modulus grows; no partial sum stabilizes.")
    N = 15
    L = mp.log(N)
    for C in (10**2, 10**3, 10**4, 10**5):
        phi2 = totient_sieve(C)
        s = mp.mpc(0, 1) / L
        val = mp.mpc(0)
        for c in range(N, C + 1, N):
            val += mp.mpf(int(phi2[c])) * mp.mpf(c) ** (-2 * s)
        say(f"    C={C:<7} |sum_{{c<=C}}| = {mp.nstr(abs(val),8):>12}"
            f"   expected analytic-continuation modulus ~ {mp.nstr(abs(zeta_ratio(s) * D_closed(s, 3, 5)),8)}")

    # --- 4.5 transfer operator truncation at s=it -------------------------
    say("")
    say("4.5 scalar transfer operator truncation sum_{n<=ncut}(z+n)^{-2s}:")
    say("    at s=it terms do not decay; at Re s>1 they do.")
    z = 1.0 + 0.0j
    for sdesc, s in [("it, t=1/log15", 1j / math.log(15)),
                     ("2.0", 2.0)]:
        for ncut in (10, 100, 1000):
            tot = sum(abs((z + n) ** (-2 * s)) for n in range(1, ncut + 1))
            say(f"    s={sdesc:<14} ncut={ncut:<6} sum |(z+n)^(-2s)| = {tot:.6f}")

    # --- 4.6 importance-sampling variance growth ---------------------------
    say("")
    say("4.6 importance sampling of S=sum_{N|c} varphi(c)c^{-2s} with")
    say("    proposal c ~ uniform on {N,2N,...,CN}: estimator S_hat =")
    say("    (1/n) sum varphi(c_i)/w_i c_i^{-2s}, variance measured on the")
    say("    sieve; report relative std for n=1 sample.")
    N = 15
    C = 20000
    phi = totient_sieve(C)
    for sreal in (1.01, 1.1, 1.5, 2.0):
        sval = mp.mpf(str(sreal))
        cs = np.arange(N, C + 1, N)
        vals = np.array([float(phi[c]) * float(c) ** (-2 * sreal) for c in cs])
        mean = vals.mean()
        std = vals.std(ddof=1)
        say(f"    s={sreal:<5}: number of terms={len(cs):<6}"
            f" mean={mean:.3e} rel.std={std/mean:.3f}")
        # truncate to a small window: the safe region is c <= sqrt(N)*N
        lim = int(min(C, N * math.sqrt(N) * 10))
        cs2 = np.arange(N, lim + 1, N)
        vals2 = np.array([float(phi[c]) * float(c) ** (-2 * sreal) for c in cs2])
        if len(vals2) > 1:
            say(f"            c <= {lim}: rel.std={vals2.std(ddof=1)/vals2.mean():.3f}")


# ---------------------------------------------------------------------------

def main():
    say("gamma0_scattering_transfer.py")
    say("sympy", sympy.__version__, "numpy", np.__version__,
        "mpmath", mp.__version__, "mp.dps", mp.mp.dps)
    section1()
    section2()
    section3()
    section4()
    say("")
    say("=" * 78)
    say("SUMMARY (finite controls; not proofs)")
    say("=" * 78)
    say("* D_N(s) = (p-1)(q-1)/((p^{2s}-1)(q^{2s}-1)) verified exactly at")
    say("  symbolic Euler-factor level and numerically against truncated sums")
    say("  and against the constant term of the Eisenstein series.")
    say("* At s=it the phase exp(-it log N) is public; the modulus is")
    say("  A/(2(cos(tL)-cos(t delta))).  At t=c/L the local sensitivity is")
    say("  |dlogR/dx| ~ c*|sin(cx)|/|cos c-cos(cx)|; pinning p needs")
    say("  eps <~ (1/(pL))*|dlogR/dx|.  At low height this is ~N^{-1/2}")
    say("  relative precision (poly(log N) bits); at constant precision")
    say("  the height must satisfy c >~ eps*p*L, i.e. height Omega(p).")
    say("* The Mayer vector operator lives on the induced permutation")
    say("  representation of dimension mu_N = (p+1)(q+1); the smallest")
    say("  invariant subspace containing e_inf under the transfer-operator")
    say("  generators is the whole space (exact orbit ranks below).")
    say("* The Dirichlet series has abscissa of convergence 1; at s=it it")
    say("  does not converge, and at Re s>1 the p,q-dependent part is")
    say("  N^{-1/2}-small and first appears at c ~ N*min(p,q).")
    say("Elapsed: %.2f s" % (time.time() - T0))


if __name__ == "__main__":
    main()
