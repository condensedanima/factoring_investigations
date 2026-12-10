#!/usr/bin/env python3
"""Tiny dense mixed-witness Sum-of-Squares diagnostic for the PZK square-coset core.

Run:  python3 checks/dense_sos_pzk.py            # fast/default set
      python3 checks/dense_sos_pzk.py --deep     # adds the large degree-4 cases
      python3 checks/dense_sos_pzk.py --workers N

What is computed
----------------
A Boolean Lasserre/SoS feasibility solver is built directly on
`cvxopt.solvers.sdp`:

  variables:  y_S = E[ prod_{i in S} x_i ] for squarefree S with |S| <= 2d
              (y_empty = 1 is eliminated); x_i are Boolean, x_i^2 = x_i;
  moment matrix:  M_d(y) >= 0, indexed by monomials of degree <= d,
              M_d[u,v] = y_{u union v};
  equality g = 0 (deg g <= 2):  localizer M_{d-1}(g y) = 0, i.e.
              E[g m_w] = 0 for every monomial w with |w| <= 2d-2;
  inequality h >= 0 (deg h = 1):  localizer M_{d-1}(h y) >= 0.

Equalities are passed to cvxopt explicitly (A y = b) after each row is
normalised to entries O(1); dependent rows are removed by a rank-revealing
QR.  Every feasible instance is also checked against an explicit Boolean
delta-moment when one exists (exact feasibility certificate).  Every
`primal infeasible` answer is checked against the returned dual certificate:
Zs >= 0, A'y - sum <A_t,Z> = 0, and -h'Z - b'y > 0.

The script reports, for every SDP instance, the status, primal/dual
objective, duality gap, cvxopt primal/dual infeasibility, the minimum
eigenvalues of the moment and localizer blocks, the pseudo-expectations,
and the ground-truth integer feasibility obtained by exhaustive search for
the small instances used here.

This is a finite diagnostic.  It is not a proof of any asymptotic statement.
"""

from __future__ import print_function

import os
import sys

# Keep BLAS single-threaded: the script itself parallelises independent SDPs.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import numpy as np
import scipy.sparse as sp
from scipy.linalg import qr
from cvxopt import matrix, solvers, spmatrix

solvers.options["show_progress"] = False
solvers.options["maxiters"] = 100
solvers.options["abstol"] = 1e-8
solvers.options["reltol"] = 1e-8
solvers.options["feastol"] = 1e-8

TOL = 1e-7


# --------------------------------------------------------------------------
# Polynomials over Boolean variables (x_i^2 = x_i, so monomials are subsets)
# --------------------------------------------------------------------------

def mons_up_to(n, deg):
    out = []
    for k in range(deg + 1):
        for s in combinations(range(n), k):
            out.append(frozenset(s))
    return out


def mons_in_subset(subset, deg):
    subset = sorted(subset)
    out = []
    for k in range(deg + 1):
        for s in combinations(subset, k):
            out.append(frozenset(s))
    return out


class Poly(object):
    __slots__ = ("terms",)

    def __init__(self, terms=None):
        self.terms = dict(terms or {})

    def addterm(self, c, m):
        if c == 0:
            return
        m = frozenset(m)
        self.terms[m] = self.terms.get(m, 0) + c

    def __mul__(self, other):
        r = Poly()
        for m1, c1 in self.terms.items():
            for m2, c2 in other.terms.items():
                r.addterm(c1 * c2, m1 | m2)
        return r

    def __add__(self, other):
        r = Poly(self.terms)
        for m, c in other.terms.items():
            r.addterm(c, m)
        return r

    def __sub__(self, other):
        r = Poly(self.terms)
        for m, c in other.terms.items():
            r.addterm(-c, m)
        return r

    def __rmul__(self, c):
        return Poly({m: c * v for m, v in self.terms.items()})

    def maxabs(self):
        return max((abs(c) for c in self.terms.values()), default=0.0)

    def scaled(self, s):
        return Poly({m: c * s for m, c in self.terms.items()})


def const(c):
    return Poly({frozenset(): c})


def var(i):
    return Poly({frozenset([i]): 1})


def linear(terms):
    p = Poly()
    for c, i in terms:
        p.addterm(c, frozenset([i]))
    return p


def square_poly(bits, weights):
    """(sum_i w_i x_i)^2, reduced with x_i^2 = x_i."""
    p = Poly()
    for i, b in enumerate(bits):
        p.addterm(weights[i] * weights[i], frozenset([b]))
    for i in range(len(bits)):
        for j in range(i + 1, len(bits)):
            p.addterm(2 * weights[i] * weights[j], frozenset([bits[i], bits[j]]))
    return p


# --------------------------------------------------------------------------
# Lasserre feasibility SDP for Boolean variables, with clique sparsity.
#
# eqs   : list of (Poly g, clique).  cliques are frozensets of variable ids.
# ineqs : list of (Poly h, clique).
# A monomial belongs to the ambient monomial set if it is contained in some
# clique.  Shared moments (e.g. z-moments in Experiment B) are therefore
# identified automatically.
# --------------------------------------------------------------------------

class CliqueSoS(object):
    def __init__(self, n, d, eqs=(), ineqs=(), name="", verbose=True):
        self.n = n
        self.d = d
        self.name = name
        self.eqs = [(g.scaled(1.0 / g.maxabs()) if g.maxabs() else g, frozenset(C))
                    for g, C in eqs]
        self.ineqs = []
        for h, C in ineqs:
            mh = h.maxabs()
            self.ineqs.append((h.scaled(1.0 / mh) if mh else h, frozenset(C)))
        self.cliques = sorted({C for _, C in self.eqs} | {C for _, C in self.ineqs},
                              key=lambda C: tuple(sorted(C)))
        self._build_monomials()
        self._build_eq(verbose)
        self._build_blocks(verbose)

    def _build_monomials(self):
        S = set()
        for C in self.cliques:
            for m in mons_in_subset(C, 2 * self.d):
                if m:
                    S.add(m)
        self.yvars = sorted(S, key=lambda m: (len(m), tuple(sorted(m))))
        self.yidx = {m: i for i, m in enumerate(self.yvars)}
        self.ny = len(self.yvars)

    def _build_eq(self, verbose):
        rows, cols, vals, rhs = [], [], [], []
        ri = 0

        def add_eq(poly):
            nonlocal ri
            r = 0.0
            for m, c in poly.terms.items():
                if len(m) == 0:
                    r -= c
                else:
                    if m not in self.yidx:
                        raise KeyError("monomial outside ambient set: %r" % (m,))
                    rows.append(ri)
                    cols.append(self.yidx[m])
                    vals.append(c)
            rhs.append(r)
            ri += 1

        for g, C in self.eqs:
            degg = max((len(m) for m in g.terms), default=0)
            r = self.d - (degg + 1) // 2
            if r < 0:
                raise ValueError("constraint degree too high for order d")
            for w in mons_in_subset(C, 2 * r):
                add_eq(g * Poly({w: 1}))

        A = sp.coo_matrix((vals, (rows, cols)), shape=(ri, self.ny)).tocsr()
        b = np.array(rhs, dtype=float)
        Ad = A.toarray()
        if ri:
            rowmax = np.maximum(np.max(np.abs(Ad), axis=1), np.abs(b))
            rowmax[rowmax == 0] = 1.0
            Ad = Ad / rowmax[:, None]
            b = b / rowmax
        A = sp.csr_matrix(Ad)
        self.eq_consistent = True
        self.eq_inconsistent = False
        self.rank = 0
        self.eq_resid_full = 0.0
        if ri:
            # Consistency of the FULL equality system (before dropping
            # dependent rows): a dropped row may still be inconsistent.
            sol_full, *_ = np.linalg.lstsq(Ad, b, rcond=None)
            resid_full = float(np.linalg.norm(Ad @ sol_full - b))
            self.eq_resid_full = resid_full
            self.eq_inconsistent = resid_full > 1e-7 * max(1.0, float(np.linalg.norm(b)))
            self.eq_consistent = not self.eq_inconsistent
            Q, R, piv = qr(Ad.T, mode="economic", pivoting=True)
            diag = np.abs(np.diag(R))
            tol = 1e-10 * max(1.0, float(np.abs(Ad).max())) * max(Ad.shape)
            rank = int(np.sum(diag > tol))
            keep = np.sort(piv[:rank])
            A = A[keep]
            b = b[keep]
            self.rank = rank
            sol, *_ = np.linalg.lstsq(A.toarray(), b, rcond=None)
            resid = float(np.linalg.norm(A @ sol - b))
            self.eq_resid_check = resid
        else:
            self.eq_resid_check = 0.0
        self.A = A.tocsr()
        self.b = b
        if verbose:
            print("  [%s] n=%d d=%d ny=%d eq=%d rank=%d eqres=%.2e"
                  % (self.name, self.n, self.d, self.ny, ri, self.rank,
                     self.eq_resid_check), flush=True)

    def _build_blocks(self, verbose):
        blocks = []

        def mkblock(basis, polyfun):
            m = len(basis)
            rows, cols, vals = [], [], []
            hs = np.zeros((m, m))
            for i, u in enumerate(basis):
                for j, v in enumerate(basis):
                    p = polyfun(u, v)
                    for mon, c in p.terms.items():
                        if len(mon) == 0:
                            hs[i, j] += c
                        else:
                            rows.append(i + j * m)
                            cols.append(self.yidx[mon])
                            vals.append(c)
            B = sp.coo_matrix((vals, (rows, cols)), shape=(m * m, self.ny)).tocsr()
            blocks.append((hs, B, m))

        for C in self.cliques:
            basis = mons_in_subset(C, self.d)
            mkblock(basis, lambda u, v: Poly({u | v: 1}))
        for h, C in self.ineqs:
            basis = mons_in_subset(C, self.d - 1)
            mkblock(basis, lambda u, v, h=h: h * Poly({u | v: 1}))
        self.blocks = blocks

    # ---- solve -----------------------------------------------------------
    def solve(self, kktsolver="ldl2", maxiters=100):
        if self.eq_inconsistent:
            # The linearized moment equations have no solution at all.
            self.sol = {"status": "infeasible (equalities)", "iterations": 0,
                        "primal objective": None, "dual objective": None,
                        "gap": None, "primal infeasibility": None,
                        "dual infeasibility": None}
            return self.sol
        solvers.options["maxiters"] = maxiters
        Gs, hs = [], []
        for hsM, B, m in self.blocks:
            hs.append(matrix(hsM))
            coo = B.tocoo()
            Gs.append(spmatrix(-coo.data.astype(float),
                               coo.row.astype(int), coo.col.astype(int),
                               size=B.shape))
        Am = self.A.tocoo()
        A = spmatrix(Am.data.astype(float), Am.row.astype(int),
                     Am.col.astype(int), size=Am.shape)
        c = matrix(0.0, (self.ny, 1))
        b = matrix(self.b.reshape(-1, 1))
        self.solver_note = kktsolver
        try:
            self.sol = solvers.sdp(c, Gs=Gs, hs=hs, A=A, b=b,
                                   kktsolver=kktsolver)
            if (self.sol["status"] == "unknown" and kktsolver != "qr"):
                self.sol = solvers.sdp(c, Gs=Gs, hs=hs, A=A, b=b,
                                       kktsolver="qr")
                self.solver_note = "ldl2->qr"
        except (ZeroDivisionError, ArithmeticError, ValueError, MemoryError):
            # cvxopt's ldl2 can divide by a zero scaling on boundary faces.
            self.sol = solvers.sdp(c, Gs=Gs, hs=hs, A=A, b=b,
                                   kktsolver="qr")
            self.solver_note = "ldl2->qr"
        self.sol["solver_note"] = self.solver_note
        return self.sol

    # ---- diagnostics -----------------------------------------------------
    def diag(self):
        sol = self.sol
        out = {"name": self.name, "status": sol["status"],
               "solver_note": sol.get("solver_note", ""),
               "iterations": sol.get("iterations"),
               "primal objective": sol.get("primal objective"),
               "dual objective": sol.get("dual objective"),
               "gap": sol.get("gap"),
               "primal infeasibility": sol.get("primal infeasibility"),
               "dual infeasibility": sol.get("dual infeasibility"),
               "ny": self.ny, "rank": self.rank}
        if sol["status"] == "optimal":
            y = np.array(sol["x"]).reshape(-1)
            out["y"] = y
            out["eqres"] = float(np.linalg.norm(self.A @ y - self.b))
            evs = []
            for ss in sol["ss"]:
                M = np.array(ss)
                M = (M + M.T) / 2
                ev = np.linalg.eigvalsh(M)
                evs.append((float(ev[0]), float(ev[-1]), int(M.shape[0])))
            out["eigs"] = evs
            out["rank_moment"] = int(np.sum(
                np.linalg.eigvalsh(self.block_matrix(0, y)) > 1e-7))
        if sol["status"] == "infeasible (equalities)":
            out["eq_resid_full"] = self.eq_resid_full
        if sol["status"] == "primal infeasible":
            zs = sol["zs"]
            ydual = np.array(sol["y"]).reshape(-1)
            Bsum = np.zeros(self.ny)
            for k, (hsM, B, m) in enumerate(self.blocks):
                Zk = np.array(zs[k])
                Bsum += np.asarray(B.T @ Zk.reshape(-1, order="F")).reshape(-1)
            Ay = np.asarray(self.A.T @ ydual).reshape(-1)
            resid = Ay - Bsum
            out["cert_stationarity"] = float(np.max(np.abs(resid)))
            scale = max(1.0, float(np.max(np.abs(Ay))))
            out["cert_stationarity_rel"] = float(np.max(np.abs(resid)) / scale)
            cert = 0.0
            for k, (hsM, B, m) in enumerate(self.blocks):
                Zk = np.array(zs[k])
                cert -= float(np.sum(hsM * Zk))
            cert -= float(self.b @ ydual)
            out["cert_value"] = float(cert)
            out["cert_mineig"] = [
                float(np.linalg.eigvalsh((np.array(z) + np.array(z).T) / 2)[0])
                for z in zs]
        return out

    def block_matrix(self, k, z=None):
        hsM, B, m = self.blocks[k]
        if z is None:
            z = np.array(self.sol["x"]).reshape(-1)
        M = (B @ z).reshape(m, m, order="F")
        return (M + M.T) / 2 + hsM

    def mean_bits(self, idxs, weights=None):
        y = np.array(self.sol["x"]).reshape(-1)
        if weights is None:
            weights = [2 ** i for i in range(len(idxs))]
        return float(sum(w * y[self.yidx[frozenset([i])]]
                         for i, w in zip(idxs, weights)))

    def eval_bits(self, bits):
        """Explicit delta-moment at a Boolean point: verify feasibility."""
        y = np.array([float(np.prod([bits[i] for i in m])) for m in self.yvars])
        eqres = float(np.linalg.norm(self.A @ y - self.b))
        evs = []
        for hsM, B, m in self.blocks:
            M = (B @ y).reshape(m, m, order="F")
            M = (M + M.T) / 2 + hsM
            ev = np.linalg.eigvalsh(M)
            evs.append((float(ev[0]), float(ev[-1])))
        return eqres, evs, y


# --------------------------------------------------------------------------
# Number theory for the small instances
# --------------------------------------------------------------------------

def factor_small(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d = 3 if d == 2 else d + 2
    if n > 1:
        out.append((n, 1))
    return out


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def local_signs(mu, N):
    return tuple(legendre(mu, p) for p, _ in factor_small(N))


def jacobi(mu, N):
    s = 1
    for p, _ in factor_small(N):
        s *= legendre(mu, p)
    return s


def class_mus(N):
    """One smallest unit mu for each of the four local-sign classes."""
    fs = factor_small(N)
    ps = [p for p, _ in fs]
    out = {}
    for mu in range(1, N):
        if all(mu % p for p in ps):
            sig = tuple(legendre(mu, p) for p in ps)
            out.setdefault(sig, mu)
    return out


def is_square_mod(mu, N):
    return any((x * x) % N == mu % N for x in range(N))


def sqrt_table(N, mu):
    """All (x,k) with x^2 - kN = mu, 0 <= x <= N-1, 0 <= k <= N-2."""
    out = []
    for x in range(N):
        num = x * x - mu
        if num % N == 0:
            k = num // N
            if 0 <= k <= N - 2:
                out.append((x, k))
    return out


def factor_pairs(N):
    out = []
    for a in range(2, int(N ** 0.5) + 1):
        if N % a == 0:
            out.append((a, N // a))
    return out


def sqrt1_nontrivial(N):
    return [x for x in range(2, N - 1) if (x * x - 1) % N == 0]


def two_witness_unsigned(N, mu):
    """Integer (w,u,k) with w^2 - mu u^2 = kN, 1<=u,w<=N-1, k>=0."""
    out = []
    for u in range(1, N):
        for w in range(1, N):
            num = w * w - mu * u * u
            if num % N == 0:
                k = num // N
                if k >= 0:
                    out.append((w, u, k))
    return out


def two_witness_signed(N, mu):
    """Integer (w,u,k) with w^2 - mu u^2 = kN, 1<=u,w<=N-1, k any."""
    out = []
    for u in range(1, N):
        for w in range(1, N):
            num = w * w - mu * u * u
            if num % N == 0:
                out.append((w, u, num // N))
    return out


# --------------------------------------------------------------------------
# Instance builders
# --------------------------------------------------------------------------

def bits_to_int(y, idxs):
    return float(sum((2 ** i) * y[idxs[i]] for i in range(len(idxs))))


def experiment_A(N, mu, d):
    """Direct single-witness equation x^2 - kN = mu, dense moments."""
    n = N.bit_length()
    xb = list(range(n))
    kb = list(range(n, 2 * n))
    g = (square_poly(xb, [2 ** i for i in range(n)])
         - N * linear([(2 ** j, kb[j]) for j in range(n)])
         - const(mu))
    ineqs = [
        (const(N - 1) - linear([(2 ** i, xb[i]) for i in range(n)]), frozenset(xb + kb)),
        (const(N - 2) - linear([(2 ** j, kb[j]) for j in range(n)]), frozenset(xb + kb)),
    ]
    return CliqueSoS(2 * n, d, [(g, frozenset(xb + kb))], ineqs,
                     name="A_N%d_mu%d_d%d" % (N, mu, d), verbose=False)


def experiment_A_nobox(N, mu, d):
    """Experiment A without the x<=N-1, k<=N-2 range inequalities."""
    n = N.bit_length()
    xb = list(range(n))
    kb = list(range(n, 2 * n))
    g = (square_poly(xb, [2 ** i for i in range(n)])
         - N * linear([(2 ** j, kb[j]) for j in range(n)])
         - const(mu))
    return CliqueSoS(2 * n, d, [(g, frozenset(xb + kb))], [],
                     name="A_nobox_N%d_mu%d_d%d" % (N, mu, d), verbose=False)


def experiment_B_dense(N, mu, d, signed=False):
    """Dense mixed two-witness equation w^2 - mu u^2 - kN = 0.

    unsigned: k >= 0, n bits.  signed: k = K - N, K in [0,2N], n+1 bits.
    """
    n = N.bit_length()
    wb = list(range(n))
    ub = list(range(n, 2 * n))
    if signed:
        kb = list(range(2 * n, 3 * n + 1))
    else:
        kb = list(range(2 * n, 3 * n))
    Nk = 2 * n + len(kb)
    if signed:
        kpoly = linear([(2 ** j, kb[j]) for j in range(len(kb))]) - const(N)
        eq = (square_poly(wb, [2 ** i for i in range(n)])
              - mu * square_poly(ub, [2 ** i for i in range(n)])
              - N * kpoly)
    else:
        eq = (square_poly(wb, [2 ** i for i in range(n)])
              - mu * square_poly(ub, [2 ** i for i in range(n)])
              - N * linear([(2 ** j, kb[j]) for j in range(n)]))
    allv = frozenset(range(Nk))
    ineqs = [
        (const(N - 1) - linear([(2 ** i, wb[i]) for i in range(n)]), allv),
        (const(N - 1) - linear([(2 ** i, ub[i]) for i in range(n)]), allv),
        (linear([(2 ** i, ub[i]) for i in range(n)]) - const(1), allv),
    ]
    if signed:
        ineqs.append((const(2 * N) - linear([(2 ** j, kb[j]) for j in range(len(kb))]), allv))
    else:
        ineqs.append((const(N - 1) - linear([(2 ** j, kb[j]) for j in range(n)]), allv))
    return CliqueSoS(Nk, d, [(eq, allv)], ineqs,
                     name="Bd_N%d_mu%d_d%d%s" % (N, mu, d, "_signed" if signed else ""),
                     verbose=False)


def experiment_B_sparse(N, mu, d):
    """Sparse two-block SoS: z = w^2 mod N and z = mu u^2 mod N, sharing z.

    k1 = (w^2-z)/N needs n bits; k2 = (mu u^2-z)/N can be as large as
    mu*(N-1)^2/N < N^2, so it needs 2n bits.  Using n bits for k2 would
    silently truncate genuine integer witnesses; the 2n-bit encoding below
    is the complete one.
    """
    n = N.bit_length()
    wb = list(range(n))
    k1b = list(range(n, 2 * n))
    ub = list(range(2 * n, 3 * n))
    k2b = list(range(3 * n, 5 * n))
    zb = list(range(5 * n, 6 * n))
    A = frozenset(wb + k1b + zb)
    B = frozenset(ub + k2b + zb)
    gA = (square_poly(wb, [2 ** i for i in range(n)])
          - linear([(2 ** i, zb[i]) for i in range(n)])
          - N * linear([(2 ** j, k1b[j]) for j in range(n)]))
    gB = (mu * square_poly(ub, [2 ** i for i in range(n)])
          - linear([(2 ** i, zb[i]) for i in range(n)])
          - N * linear([(2 ** j, k2b[j]) for j in range(2 * n)]))
    ineqs = [
        (const(N - 1) - linear([(2 ** i, wb[i]) for i in range(n)]), A),
        (const(N - 1) - linear([(2 ** j, k1b[j]) for j in range(n)]), A),
        (const(N - 1) - linear([(2 ** i, zb[i]) for i in range(n)]), A),
        (const(N - 1) - linear([(2 ** i, ub[i]) for i in range(n)]), B),
        (linear([(2 ** i, ub[i]) for i in range(n)]) - const(1), B),
        (const(N * N - 1) - linear([(2 ** j, k2b[j]) for j in range(2 * n)]), B),
        (const(N - 1) - linear([(2 ** i, zb[i]) for i in range(n)]), B),
    ]
    return CliqueSoS(6 * n, d, [(gA, A), (gB, B)], ineqs,
                     name="Bs_N%d_mu%d_d%d" % (N, mu, d), verbose=False)


def experiment_C1(N, d):
    """Carry-free ab = N with a,b odd, 2 <= a <= b <= N-1."""
    na = int(int(N ** 0.5)).bit_length()
    nb = (N // 2).bit_length()
    # a_0 = b_0 = 1 are constants; only the free bits are variables, numbered
    # contiguously from 0.
    abits = list(range(0, na - 1))            # a_1 .. a_{na-1}
    bbits = list(range(na - 1, na + nb - 2))  # b_1 .. b_{nb-1}
    a_poly = const(1) + linear([(2 ** i, abits[i - 1]) for i in range(1, na)])
    b_poly = const(1) + linear([(2 ** i, bbits[i - 1]) for i in range(1, nb)])
    eq = a_poly * b_poly - const(N)
    allv = frozenset(abits + bbits)
    ineqs = [
        (linear([(1, i) for i in abits]) - const(1), allv),       # a >= 2
        (const(int(int(N ** 0.5))) - a_poly, allv),               # a <= floor sqrt N
        (b_poly - a_poly, allv),                                   # a <= b
        (const(N - 1) - b_poly, allv),                             # b <= N-1
    ]
    return CliqueSoS(len(allv), d, [(eq, allv)], ineqs,
                     name="C1_N%d_d%d" % (N, d), verbose=False)


def experiment_C2(N, d):
    """Bit-by-bit carry chain for a*b = N (a,b odd, 2<=a<=b)."""
    na = int(int(N ** 0.5)).bit_length()
    nb = (N // 2).bit_length()
    # a_0 = b_0 = 1 fixed; free bits numbered contiguously from 0.
    a_free = list(range(0, na - 1))
    b_free = list(range(na - 1, na + nb - 2))
    nextvar = (na - 1) + (nb - 1)
    ncols = na + nb - 1                    # columns 0 .. na+nb-2
    ncarry = ncols - 1                     # c_1 .. c_{ncols-1}; c_0=c_ncols=0
    m = max(1, (na + 1).bit_length())
    carry_bits = []
    for _ in range(ncarry):
        carry_bits.append(list(range(nextvar, nextvar + m)))
        nextvar += m
    n = nextvar
    allv = frozenset(range(n))

    def a_bit(i):
        return const(1) if i == 0 else var(a_free[i - 1])

    def b_bit(j):
        return const(1) if j == 0 else var(b_free[j - 1])

    def carry(i):
        if i == 0 or i == ncols:
            return const(0)
        idxs = carry_bits[i - 1]
        return linear([(2 ** j, idxs[j]) for j in range(m)])

    s_bits = [(N >> i) & 1 for i in range(ncols)]
    eqs = []
    for i in range(ncols):
        p = Poly()
        for j in range(max(0, i - (nb - 1)), min(na - 1, i) + 1):
            p = p + a_bit(j) * b_bit(i - j)
        p = p + carry(i) - const(s_bits[i]) - const(2) * carry(i + 1)
        eqs.append((p, allv))
    a_poly = const(1) + linear([(2 ** i, a_free[i - 1]) for i in range(1, na)])
    b_poly = const(1) + linear([(2 ** i, b_free[i - 1]) for i in range(1, nb)])
    ineqs = [
        (linear([(1, i) for i in a_free]) - const(1), allv),
        (const(int(int(N ** 0.5))) - a_poly, allv),
        (b_poly - a_poly, allv),
        (const(N - 1) - b_poly, allv),
    ]
    return CliqueSoS(n, d, eqs, ineqs, name="C2_N%d_d%d" % (N, d), verbose=False)


def experiment_C3(N, d):
    """Nontrivial square root of 1: x^2 - 1 - kN = 0, 2<=x<=N-2."""
    n = N.bit_length()
    xb = list(range(n))
    kb = list(range(n, 2 * n))
    g = (square_poly(xb, [2 ** i for i in range(n)])
         - const(1) - N * linear([(2 ** j, kb[j]) for j in range(n)]))
    allv = frozenset(xb + kb)
    ineqs = [
        (const(N - 2) - linear([(2 ** i, xb[i]) for i in range(n)]), allv),
        (linear([(2 ** i, xb[i]) for i in range(n)]) - const(2), allv),
        (const(N - 4) - linear([(2 ** j, kb[j]) for j in range(n)]), allv),
    ]
    return CliqueSoS(2 * n, d, [(g, allv)], ineqs,
                     name="C3_N%d_d%d" % (N, d), verbose=False)


# --------------------------------------------------------------------------
# Worker / task machinery
# --------------------------------------------------------------------------

def _run_spec(spec):
    t0 = time.time()
    kind = spec["kind"]
    try:
        if kind == "A":
            p = experiment_A(spec["N"], spec["mu"], spec["d"])
        elif kind == "A_nobox":
            p = experiment_A_nobox(spec["N"], spec["mu"], spec["d"])
        elif kind == "Bd":
            p = experiment_B_dense(spec["N"], spec["mu"], spec["d"],
                                   signed=spec.get("signed", False))
        elif kind == "Bs":
            p = experiment_B_sparse(spec["N"], spec["mu"], spec["d"])
        elif kind == "C1":
            p = experiment_C1(spec["N"], spec["d"])
        elif kind == "C2":
            p = experiment_C2(spec["N"], spec["d"])
        elif kind == "C3":
            p = experiment_C3(spec["N"], spec["d"])
        else:
            raise ValueError(kind)
        p.solve(kktsolver=spec.get("kktsolver", "ldl2"),
                maxiters=spec.get("maxiters", 100))
        out = p.diag()
        out["build_s"] = time.time() - t0
        # Ground truth and explicit certificates are added by the caller
        # where they are cheap; the worker reports the SDP diagnostics.
        out["kind"] = kind
        out["N"] = spec["N"]
        out["mu"] = spec.get("mu")
        out["d"] = spec["d"]
        out["signed"] = spec.get("signed", False)
        out["runtime"] = time.time() - t0
        # Pseudo-expectations and spectra for accepted points.
        if out["status"] == "optimal":
            p.diag_saved = out
            # Extract means for the variable layout of each experiment.
            if kind in ("A", "A_nobox", "C3"):
                n = spec["N"].bit_length()
                out["E_x"] = p.mean_bits(list(range(n)))
                if kind != "C3":
                    out["E_k"] = p.mean_bits(list(range(n, 2 * n)))
                else:
                    out["E_x"] = p.mean_bits(list(range(n)))
                    out["E_k"] = p.mean_bits(list(range(n, 2 * n)))
            elif kind == "Bd":
                n = spec["N"].bit_length()
                out["E_w"] = p.mean_bits(list(range(n)))
                out["E_u"] = p.mean_bits(list(range(n, 2 * n)))
                out["E_k"] = p.mean_bits(list(range(2 * n, 3 * n)))
            elif kind == "Bs":
                n = spec["N"].bit_length()
                out["E_w"] = p.mean_bits(list(range(n)))
                out["E_u"] = p.mean_bits(list(range(2 * n, 3 * n)))
                out["E_z"] = p.mean_bits(list(range(5 * n, 6 * n)))
            elif kind in ("C1", "C2"):
                # Reconstruct a and b from the bit means.
                na = int(int(spec["N"] ** 0.5)).bit_length()
                nb = (spec["N"] // 2).bit_length()
                if kind == "C1":
                    abits = list(range(0, na - 1))
                    bbits = list(range(na - 1, na + nb - 2))
                    out["E_a"] = 1.0 + p.mean_bits(abits, [2 ** i for i in range(1, na)])
                    out["E_b"] = 1.0 + p.mean_bits(bbits, [2 ** i for i in range(1, nb)])
                else:
                    a_free = list(range(0, na - 1))
                    b_free = list(range(na - 1, na + nb - 2))
                    out["E_a"] = 1.0 + p.mean_bits(a_free, [2 ** i for i in range(1, na)])
                    out["E_b"] = 1.0 + p.mean_bits(b_free, [2 ** i for i in range(1, nb)])
        return out
    except Exception as exc:  # keep the batch alive
        return {"kind": kind, "N": spec.get("N"), "mu": spec.get("mu"),
                "d": spec.get("d"), "error": "%s: %s" % (type(exc).__name__, exc),
                "runtime": time.time() - t0}


def run_specs(specs, workers, label=""):
    if not specs:
        return []
    t0 = time.time()
    if workers <= 1 or len(specs) == 1:
        results = [_run_spec(s) for s in specs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(_run_spec, s) for s in specs]
            results = [f.result() for f in futs]
    dt = time.time() - t0
    print("  [%s] %d SDP tasks in %.1f s (wall)" % (label, len(specs), dt), flush=True)
    return results


# --------------------------------------------------------------------------
# Formatting
# --------------------------------------------------------------------------

def fmt(x, nd=3):
    if x is None:
        return "None"
    if isinstance(x, float):
        if x != x:
            return "nan"
        if x == 0.0:
            return "0"
        if abs(x) < 1e-3 or abs(x) >= 1e4:
            return "%.2e" % x
        return ("%." + str(nd) + "f") % x
    return str(x)


def print_result_row(r, extra=""):
    if "error" in r:
        print("  %-28s ERROR %s" % (r.get("name", r.get("kind")), r["error"]))
        return
    eig = ""
    if "eigs" in r:
        eig = " mineig=" + ",".join(fmt(e[0], 2) for e in r["eigs"])
    cert = ""
    if "cert_value" in r:
        cert = (" cert=%s certres=%s" %
                (fmt(r["cert_value"], 2), fmt(r.get("cert_stationarity_rel"), 2)))
    print("  %-26s %-16s it=%-3s gap=%-10s pinf=%-10s dinf=%-10s%s%s%s"
          % (r.get("name", r["kind"]), r["status"],
             fmt(r.get("iterations"), 0), fmt(r.get("gap"), 2),
             fmt(r.get("primal infeasibility"), 2),
             fmt(r.get("dual infeasibility"), 2), eig, cert, extra))


# --------------------------------------------------------------------------
# Validation
# --------------------------------------------------------------------------

def validation():
    print("\n=== Validation: trivial Boolean systems ===")
    n = 2
    x = [var(i) for i in range(n)]
    # feasible: x1 + x2 = 1
    for d in (1, 2):
        p = CliqueSoS(n, d, [(x[0] + x[1] - const(1), frozenset(range(n)))], [],
                      name="val_x1+x2=1_d%d" % d, verbose=False)
        p.solve()
        r = p.diag()
        print("  %-22s %-16s it=%s eqres=%s"
              % (r["name"], r["status"], r["iterations"],
                 fmt(r.get("eqres"), 2)))
        assert r["status"] == "optimal", r
    # infeasible: x1 + x2 = 3
    for d in (1, 2):
        p = CliqueSoS(n, d, [(x[0] + x[1] - const(3), frozenset(range(n)))], [],
                      name="val_x1+x2=3_d%d" % d, verbose=False)
        p.solve()
        r = p.diag()
        print("  %-22s %-16s certres=%s"
              % (r["name"], r["status"], fmt(r.get("cert_stationarity_rel"), 2)))
        assert r["status"] in ("primal infeasible", "infeasible (equalities)"), r
        if r["status"] == "primal infeasible":
            assert r["cert_stationarity_rel"] < TOL and r["cert_value"] > 0, r
    # feasible unique: x1 x2 = 1
    p = CliqueSoS(n, 1, [(x[0] * x[1] - const(1), frozenset(range(n)))], [],
                  name="val_x1x2=1_d1", verbose=False)
    p.solve()
    r = p.diag()
    print("  %-22s %-16s mineig=%s"
          % (r["name"], r["status"],
             ",".join(fmt(e[0], 2) for e in r.get("eigs", []))))
    # infeasible pair: x1 x2 = 1 and x1 + x2 = 1
    p = CliqueSoS(n, 1, [(x[0] * x[1] - const(1), frozenset(range(n))),
                         (x[0] + x[1] - const(1), frozenset(range(n)))], [],
                  name="val_x1x2=1,x1+x2=1_d1", verbose=False)
    p.solve()
    r = p.diag()
    print("  %-22s %-16s certres=%s"
          % (r["name"], r["status"], fmt(r.get("cert_stationarity_rel"), 2)))
    assert r["status"] == "primal infeasible", r
    # 3-XOR: w = x xor y encoded as x + y - 2xy - w = 0.
    # Feasible chain w = x xor y, v = y xor z; infeasible cycle adds x xor z = 1-w.
    def xor_poly(a, b, c):
        return a + b - (2 * (a * b)) - c
    x3 = [var(i) for i in range(3)]
    wv = var(3)
    feas = CliqueSoS(4, 1, [(xor_poly(x3[0], x3[1], wv), frozenset(range(4)))], [],
                     name="val_xor_feasible_d1", verbose=False)
    feas.solve()
    r = feas.diag()
    print("  %-22s %-16s" % (r["name"], r["status"]))
    assert r["status"] == "optimal", r
    # Infeasible XOR cycle: x=y, y=z, but x != z.
    xyz = [var(i) for i in range(3)]
    cyc = CliqueSoS(3, 1, [
        (xyz[0] + xyz[1] - 2 * (xyz[0] * xyz[1]), frozenset(range(3))),
        (xyz[1] + xyz[2] - 2 * (xyz[1] * xyz[2]), frozenset(range(3))),
        (xyz[0] + xyz[2] - 2 * (xyz[0] * xyz[2]) - const(1), frozenset(range(3))),
    ], [], name="val_xor_cycle_infeasible_d1", verbose=False)
    cyc.solve()
    r = cyc.diag()
    print("  %-22s %-16s certres=%s"
          % (r["name"], r["status"], fmt(r.get("cert_stationarity_rel"), 2)))
    assert r["status"] in ("primal infeasible", "infeasible (equalities)"), r
    if r["status"] == "primal infeasible":
        assert r["cert_stationarity_rel"] < TOL and r["cert_value"] > 0, r
    print("  validation: OK")


# --------------------------------------------------------------------------
# Experiment A
# --------------------------------------------------------------------------

def experiment_A_report(_unused, workers, deep=False):
    print("\n=== Experiment A: x^2 - kN = mu, dense single-witness ===")
    Ns = [15, 21, 35, 55, 77]
    tasks, metas = [], []
    for N in Ns:
        mus = class_mus(N)
        fs = [p for p, _ in factor_small(N)]
        print("  N=%d = %s; classes: %s" % (
            N, "*".join(str(p) for p in fs),
            ", ".join("%s->mu=%d" % (str(si), m) for si, m in sorted(mus.items()))))
        for sig in sorted(mus):
            mu = mus[sig]
            truth = is_square_mod(mu, N)
            sols = sqrt_table(N, mu)
            d_list = [1]
            if N != 77 or deep:
                d_list.append(2)
            for d in d_list:
                tasks.append({"kind": "A", "N": N, "mu": mu, "d": d})
                metas.append(("A", N, sig, mu, truth, len(sols), d))
        if N == 15:
            for sig in sorted(mus):
                mu = mus[sig]
                truth = is_square_mod(mu, N)
                sols = sqrt_table(N, mu)
                if sols:
                    # Explicit delta moment at d=3 (feasibility certificate).
                    p = experiment_A(N, mu, 3)
                    x, k = sols[0]
                    n = N.bit_length()
                    bits = ([(x >> i) & 1 for i in range(n)]
                            + [(k >> i) & 1 for i in range(n)])
                    eqres, evs, _ = p.eval_bits(bits)
                    print("  %-26s explicit_delta eqres=%s mineigs=%s (SDP skipped: forced kernel)"
                          % ("A_N15_mu%d_d3" % mu, fmt(eqres),
                             ",".join(fmt(e[0], 2) for e in evs)))
                else:
                    tasks.append({"kind": "A", "N": N, "mu": mu, "d": 3})
                    metas.append(("A", N, sig, mu, truth, 0, 3))
    # Boundary control: no box inequalities, d=3, hard N=15 nonsquares only.
    for mu in (7, 8):
        tasks.append({"kind": "A_nobox", "N": 15, "mu": mu, "d": 3, "maxiters": 60})
        metas.append(("A_nobox", 15, local_signs(mu, 15), mu, False, 0, 3))
    # Prime control at d=3: nonsquare mu mod 13 (2^n-1 = 15 > N).
    tasks.append({"kind": "A", "N": 13, "mu": 2, "d": 3})
    metas.append(("A_prime", 13, local_signs(2, 13), 2, False, 0, 3))

    results = run_specs(tasks, workers, "A")
    for r, meta in zip(results, metas):
        kind, N, sig, mu, truth, nsol, d = meta
        extra = " sig=%s %s" % (sig, "SQUARE" if truth else "nonsq")
        if kind == "A_nobox":
            extra += " nobox"
        if kind == "A_prime":
            extra += " prime"
        print_result_row(r, extra)
        if "E_x" in r and kind == "A":
            varx = N * r.get("E_k", 0.0) + mu - r.get("E_x", 0.0) ** 2
            print("      E[x]=%s E[k]=%s E[x2]-E[x]^2=%s rank(M_d)=%s"
                  % (fmt(r["E_x"]), fmt(r["E_k"]), fmt(varx),
                     r.get("rank_moment")))
        if "cert_value" in r:
            print("      certificate: value=%s rel_stationarity=%s min_eig(Z)=%s"
                  % (fmt(r["cert_value"], 4), fmt(r["cert_stationarity_rel"], 2),
                     ",".join(fmt(e, 2) for e in r["cert_mineig"])))
    # The N=15 square d=3 explicit certificate is printed above, before the
    # SDP batch; also print its pseudo-moment here if the batch skipped it.


# --------------------------------------------------------------------------
# Experiment B
# --------------------------------------------------------------------------

def experiment_B_report(workers, deep=False):
    print("\n=== Experiment B: two-witness collision (sparse vs dense) ===")
    tasks, metas = [], []

    def add_task(task, meta):
        tasks.append(task)
        metas.append(meta)

    for N in (15, 21, 35):
        mus = class_mus(N)
        print("  N=%d classes: %s" % (
            N, ", ".join("%s->mu=%d" % (str(si), m) for si, m in sorted(mus.items()))))
        wanted = [(1, 1), (-1, -1), (1, -1), (-1, 1)]
        for sig in wanted:
            if sig not in mus:
                continue
            mu = mus[sig]
            uns = two_witness_unsigned(N, mu)
            sgn = two_witness_signed(N, mu)
            print("    mu=%d sig=%s unsigned_sol=%d signed_sol=%d"
                  % (mu, sig, len(uns), len(sgn)))
            # Dense unsigned: d=1 always; d=2 for N=15 by default and for
            # N=21 only in --deep (15 variables / M_2 of order 121, ~80 s per
            # class).  N=35 d=2 (18 variables / M_2 of order 172) is not run.
            dmax_dense = 1
            if N == 15:
                dmax_dense = 2
            elif N == 21 and deep:
                dmax_dense = 2
            for d in range(1, dmax_dense + 1):
                add_task({"kind": "Bd", "N": N, "mu": mu, "d": d},
                         ("Bd", N, sig, mu, bool(uns), d))
            # A representative d=2 acceptance control for a solvable class.
            if uns and N in (15, 21) and dmax_dense == 2:
                # already added above; no extra task
                pass
            if uns:
                w, u, k = uns[0]
                p = experiment_B_dense(N, mu, 2)
                n = N.bit_length()
                bits = ([(w >> i) & 1 for i in range(n)]
                        + [(u >> i) & 1 for i in range(n)]
                        + [(k >> i) & 1 for i in range(n)])
                eqres, evs, _ = p.eval_bits(bits)
                print("    %-26s explicit_delta eqres=%s mineigs=%s"
                      % ("Bd_N%d_mu%d_d2" % (N, mu), fmt(eqres),
                         ",".join(fmt(e[0], 2) for e in evs)))
            # Sparse: d=1 for every N.  d=2 is not run: the complete
            # k2=2n-bit encoding makes the B-clique have 4n variables and the
            # d=2 block 137 (N=15) or larger; >170 s per class on this host.
            dmax_sparse = 1
            for d in range(1, dmax_sparse + 1):
                add_task({"kind": "Bs", "N": N, "mu": mu, "d": d},
                         ("Bs", N, sig, mu, bool(sgn), d))
            # Explicit sparse delta certificate whenever the sparse system is
            # integer-solvable (w^2 == mu u^2 mod N with z the common residue).
            if sgn and (N == 15 or deep):
                w, u, _ = sgn[0]
                z = (w * w) % N
                k1 = (w * w - z) // N
                k2 = (mu * u * u - z) // N
                assert k1 >= 0 and k2 >= 0 and k2 < 2 ** (2 * N.bit_length())
                p = experiment_B_sparse(N, mu, 2)
                n = N.bit_length()
                bits = ([(w >> i) & 1 for i in range(n)]
                        + [(k1 >> i) & 1 for i in range(n)]
                        + [(u >> i) & 1 for i in range(n)]
                        + [(k2 >> i) & 1 for i in range(2 * n)]
                        + [(z >> i) & 1 for i in range(n)])
                eqres, evs, _ = p.eval_bits(bits)
                print("    %-26s explicit_sparse eqres=%s mineigs=%s"
                      % ("Bs_N%d_mu%d_d2" % (N, mu), fmt(eqres),
                         ",".join(fmt(e[0], 2) for e in evs)))

    results = run_specs(tasks, workers, "B")
    for r, meta in zip(results, metas):
        kind, N, sig, mu, truth, d = meta
        tag = "dense" if kind == "Bd" else "sparse"
        print_result_row(r, " %s sig=%s %s" % (tag, sig,
                                              "solvable" if truth else "UNSOLVABLE"))
        if "E_w" in r:
            if kind == "Bd":
                print("      E[w]=%s E[u]=%s E[k]=%s"
                      % (fmt(r["E_w"]), fmt(r["E_u"]), fmt(r["E_k"])))
            else:
                print("      E[w]=%s E[u]=%s E[z]=%s"
                      % (fmt(r["E_w"]), fmt(r["E_u"]), fmt(r["E_z"])))
        if "cert_value" in r:
            print("      certificate: value=%s rel_stationarity=%s"
                  % (fmt(r["cert_value"], 4), fmt(r["cert_stationarity_rel"], 2)))

    # Signed dense instances: the Jacobi -1 classes become integer-solvable.
    print("  -- signed-k dense equations: explicit integer witnesses --")
    for N in (15, 21, 35):
        mus = class_mus(N)
        for sig in ((1, -1), (-1, 1), (1, 1), (-1, -1)):
            if sig not in mus:
                continue
            mu = mus[sig]
            sgn = two_witness_signed(N, mu)
            if not sgn:
                print("    N=%d mu=%d sig=%s signed-k UNSOLVABLE" % (N, mu, sig))
                continue
            w, u, k = sgn[0]
            if not (-N <= k <= N):
                print("    N=%d mu=%d sig=%s signed witness k=%d outside the "
                      "[-N,N] offset window; n+1-bit signed encoding incomplete"
                      % (N, mu, sig, k))
                continue
            p = experiment_B_dense(N, mu, 2, signed=True)
            n = N.bit_length()
            K = k + N
            nb = n + 1
            bits = ([(w >> i) & 1 for i in range(n)]
                    + [(u >> i) & 1 for i in range(n)]
                    + [(K >> i) & 1 for i in range(nb)])
            eqres, evs, _ = p.eval_bits(bits)
            print("    N=%d mu=%d sig=%s signed_k=%d explicit_delta eqres=%s mineigs=%s"
                  % (N, mu, sig, k, fmt(eqres),
                     ",".join(fmt(e[0], 2) for e in evs)))


# --------------------------------------------------------------------------
# Experiment C
# --------------------------------------------------------------------------

def experiment_C1_report(workers, deep=False):
    print("\n=== Experiment C1: carry-free ab = N ===")
    primes = [11, 13, 17, 19, 23, 29, 31]
    composites = [15, 21, 25, 35]
    specs, truths = [], []
    for N in primes + composites:
        pairs = factor_pairs(N)
        truth = bool(pairs)
        for d in (1, 2):
            specs.append({"kind": "C1", "N": N, "d": d})
            truths.append((N, truth, pairs))
    results = run_specs(specs, workers, "C1 d=1,2")
    for r, (N, truth, pairs) in zip(results, truths):
        print_result_row(r, " %s pairs=%s" % ("COMPOSITE" if truth else "PRIME", pairs[:2]))
        if "E_a" in r:
            print("      E[a]=%s E[b]=%s" % (fmt(r["E_a"]), fmt(r["E_b"])))
    # Explicit factor delta certificates (independent of the SDP status).
    print("  -- explicit factor delta moments (d=2) --")
    for N in composites:
        a, b = factor_pairs(N)[0]
        p = experiment_C1(N, 2)
        na = int(int(N ** 0.5)).bit_length()
        nb = (N // 2).bit_length()
        bits = ([(a >> i) & 1 for i in range(1, na)]
                + [(b >> i) & 1 for i in range(1, nb)])
        eqres, evs, _ = p.eval_bits(bits)
        print("    C1_N%d_d2 explicit_delta a=%d b=%d eqres=%s mineigs=%s"
              % (N, a, b, fmt(eqres),
                 ",".join(fmt(e[0], 2) for e in evs)))
    # degree 6 (d=3) on the tiny instances.
    print("  -- d=3 (degree 6) on N=11,13,15 --")
    for N in (11, 13, 15):
        r = _run_spec({"kind": "C1", "N": N, "d": 3})
        print_result_row(r, " %s" % ("COMPOSITE" if factor_pairs(N) else "PRIME"))
    if deep:
        experiment_C1_extended(workers)


def experiment_C1_extended(workers):
    print("  -- extended d=2 scan: where does the degree-4 test break? --")
    primes = [37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
              101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157,
              163, 167, 173, 179, 181, 191, 193, 197, 199]
    comps = [55, 65, 77, 85, 91, 95, 119, 121, 143, 187, 221, 247, 299, 323]
    specs = ([{"kind": "C1", "N": N, "d": 2} for N in primes]
             + [{"kind": "C1", "N": N, "d": 2} for N in comps])
    res = run_specs(specs, workers, "C1 extended")
    for N, r in zip(primes, res):
        print("    C1_N%-4d PRIME   d=2 status=%-16s cert=%s Ea=%s Eb=%s"
              % (N, r.get("status"), fmt(r.get("cert_value"), 2),
                 fmt(r.get("E_a")), fmt(r.get("E_b"))))
    for N, r in zip(comps, res[len(primes):]):
        print("    C1_N%-4d COMP    d=2 status=%-16s factor=%s Ea=%s Eb=%s"
              % (N, r.get("status"), factor_pairs(N)[:1],
                 fmt(r.get("E_a")), fmt(r.get("E_b"))))


def carry_chain_bits(N, a, b):
    """Explicit carry-chain assignment for a*b=N (a,b odd)."""
    na = int(int(N ** 0.5)).bit_length()
    nb = (N // 2).bit_length()
    ncols = na + nb - 1
    m = max(1, (na + 1).bit_length())
    abits = [(a >> i) & 1 for i in range(na)]
    bbits = [(b >> i) & 1 for i in range(nb)]
    assert abits[0] == 1 and bbits[0] == 1
    c = [0] * (ncols + 1)
    for i in range(ncols):
        P = sum(abits[j] * bbits[i - j]
                for j in range(max(0, i - (nb - 1)), min(na - 1, i) + 1))
        s = (N >> i) & 1
        num = P + c[i] - s
        assert num % 2 == 0
        c[i + 1] = num // 2
        assert 0 <= c[i + 1] < 2 ** m
    assert c[ncols] == 0
    bits = (abits[1:na] + bbits[1:nb])
    for i in range(1, ncols):
        bits += [(c[i] >> j) & 1 for j in range(m)]
    return bits


def experiment_C2_report(workers, deep=False):
    print("\n=== Experiment C2: bit-by-bit carry chain for ab = N ===")
    Ns = [13, 15, 17, 21]
    specs = [{"kind": "C2", "N": N, "d": 1} for N in Ns]
    specs += [{"kind": "C2", "N": N, "d": 2} for N in (13, 15)]
    if deep:
        specs += [{"kind": "C2", "N": N, "d": 2} for N in (17, 21)]
    else:
        print("  (C2 d=2 for N=17,21 skipped by default: 15-variable moment "
              "matrix, ny=1940; use --deep)")
    results = run_specs(specs, workers, "C2 d=1,2")
    for r in results:
        truth = bool(factor_pairs(r["N"]))
        print_result_row(r, " %s" % ("COMPOSITE" if truth else "PRIME"))
        if "E_a" in r:
            print("      E[a]=%s E[b]=%s" % (fmt(r["E_a"]), fmt(r["E_b"])))
    # Explicit carry-chain delta certificates for the composites.
    print("  -- explicit carry-chain delta moments (d=2) --")
    for N in Ns:
        pairs = factor_pairs(N)
        if not pairs:
            continue
        if N in (17, 21) and not deep:
            continue
        a, b = pairs[0]
        bits = carry_chain_bits(N, a, b)
        p = experiment_C2(N, 2)
        eqres, evs, _ = p.eval_bits(bits)
        print("    C2_N%d_d2 explicit_delta a=%d b=%d eqres=%s mineigs=%s"
              % (N, a, b, fmt(eqres),
                 ",".join(fmt(e[0], 2) for e in evs)))


def experiment_C3_report(workers, deep=False):
    print("\n=== Experiment C3: nontrivial square root of 1 ===")
    primes = [11, 13, 17, 19, 23, 29, 31]
    composites = [15, 21, 25, 35]
    specs, truths = [], []
    for N in primes + composites:
        roots = sqrt1_nontrivial(N)
        truth = bool(roots)
        for d in (1, 2):
            specs.append({"kind": "C3", "N": N, "d": d})
            truths.append((N, truth, roots))
    results = run_specs(specs, workers, "C3 d=1,2")
    for r, (N, truth, roots) in zip(results, truths):
        print_result_row(r, " %s roots=%s" % ("HAS_ROOT" if truth else "NO_ROOT", roots[:3]))
        if "E_x" in r:
            print("      E[x]=%s E[k]=%s" % (fmt(r["E_x"]), fmt(r["E_k"])))
    # Explicit root delta certificates (independent of the SDP status).
    print("  -- explicit nontrivial-root delta moments (d=2) --")
    for N in composites:
        roots = sqrt1_nontrivial(N)
        if not roots:
            continue
        x = roots[0]
        k = (x * x - 1) // N
        p = experiment_C3(N, 2)
        n = N.bit_length()
        bits = ([(x >> i) & 1 for i in range(n)]
                + [(k >> i) & 1 for i in range(n)])
        eqres, evs, _ = p.eval_bits(bits)
        print("    C3_N%d_d2 explicit_delta x=%d k=%d eqres=%s mineigs=%s"
              % (N, x, k, fmt(eqres),
                 ",".join(fmt(e[0], 2) for e in evs)))
    print("  -- d=3 (degree 6) on N=11,13,15 --")
    for N in (11, 13, 15):
        roots = sqrt1_nontrivial(N)
        if N == 15 and roots:
            # The feasible d=3 SDP is on the forced-kernel boundary
            # (E[(x^2-1-kN)^2]=0); verify the explicit delta instead.
            x = roots[0]
            k = (x * x - 1) // N
            p3 = experiment_C3(N, 3)
            n = N.bit_length()
            bits = ([(x >> i) & 1 for i in range(n)]
                    + [(k >> i) & 1 for i in range(n)])
            eqres, evs, _ = p3.eval_bits(bits)
            print("    C3_N%d_d3 explicit_delta x=%d k=%d eqres=%s mineigs=%s "
                  "(SDP skipped: forced kernel)" % (N, x, k, fmt(eqres),
                     ",".join(fmt(e[0], 2) for e in evs)))
            continue
        r = _run_spec({"kind": "C3", "N": N, "d": 3})
        print_result_row(r, " %s roots=%s" % ("HAS_ROOT" if roots else "NO_ROOT", roots[:2]))


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--deep", action="store_true",
                    help="also run the C1 large-N d=2 scan and the N=21 dense two-witness d=2 cases (and A with N=77 d=2)")
    ap.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    ap.add_argument("--skip", default="",
                    help="comma-separated sections to skip: val,A,B,C1,C2,C3")
    args = ap.parse_args()
    skip = set(s.strip() for s in args.skip.split(",") if s.strip())
    t0 = time.time()
    print("dense_sos_pzk.py  numpy=%s scipy=%s cvxopt available"
          % (np.__version__, __import__("scipy").__version__))
    import cvxopt
    print("cvxopt=%s  workers=%d  deep=%s" % (cvxopt.__version__, args.workers, args.deep))

    if "val" not in skip:
        validation()
    if "A" not in skip:
        experiment_A_report(None, args.workers, deep=args.deep)
    if "B" not in skip:
        experiment_B_report(args.workers, deep=args.deep)
    if "C1" not in skip:
        experiment_C1_report(args.workers, deep=args.deep)
    if "C2" not in skip:
        experiment_C2_report(args.workers, deep=args.deep)
    if "C3" not in skip:
        experiment_C3_report(args.workers, deep=args.deep)

    print("\nTotal wall time: %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
