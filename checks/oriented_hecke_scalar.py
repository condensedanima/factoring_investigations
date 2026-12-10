#!/usr/bin/env python3
"""Residue evaluator for the oriented-edge formula in
claims/oriented-midpoint-scalar-modular-polynomial.md.

For k>=1 the claim gives, with a=floor((k+1)/2), l=ceil((k+1)/2),
D_j=4*3^(j-1), c=729,

    Phi_{3^k}(u,v) = c^(1-D_a) Res_T(A_a^u(T), Q_l^v(T)),

where A_j^w is the monic last-edge polynomial of nonbacktracking j-paths
from w, and Q_j^w(T)=T^{D_j} A_j^w(c/T)/A_j^w(0) is its reversed monic
polynomial.  The construction uses only the public rational maps

    s(T) = (T+27)(T+243)^3/T^3,   h(T) = (T+27)(T+3)^3/T,

the rank-4 monic norm push

    P_j^w(X) = Res_T(A_j^w(T), T(h(T)-X)) / A_j^w(0),

and the monic exact-division pull

    A_{j+1}^w(T) = T^(3 D_j) P_j^w(s(T)) / Q_j^w(T).

This file implements that formula over Z/N for squarefree N coprime to 3.
No hidden factor of N and no precomputed Phi_{3^k} is used by the
evaluator; the only splitting is the public gcd/CRT fallback below.

The finite check also contains an independent classical endpoint
reference: P_0^a(Y)=Y-a, P_1^a(Y)=Phi_3(a,Y), and

    P_{j+1}^a = Res_X(P_j^a(X), Phi_3(X,Y)) / (P_{j-1}^a)^(h_j),

with h_1=4 and h_j=3 for j>=2 (the formula of
claims/half-path-scalar-hecke-evaluation.md).  The embedded classical
Phi_3 table is cross-checked against PARI polmodular(3).  The reference
is exact over Z for k<=3 and modular for k=4.  For the CM pair
(u,v)=(-3375,16581375), PARI polclass(-7*9^k) supplies an independent
CM vanishing check at the inert primes 5,13,17,19,31,41.

The same self-test also checks the vertex resultant identity of
claims/half-path-scalar-hecke-evaluation.md,

    B_t = Res_Z(P_a^u(Z), P_b^v(Z))
        = C_t prod_{j=1}^a C_{t-2j}^{e_j},

for t=2,3,4 (and t=5 in --deep), covering both equal and unequal
halves.  It records the scalar divisor prod_j C_{t-2j}^{e_j} and
reports the 0/0 fixtures where that divisor vanishes: u=v makes
C_0=v-u zero, and an earlier level vanishing at an inert prime makes
C_1 or C_2 zero modulo that prime.  The oriented evaluator still
returns the correct scalar in those fibers.

Fast theoretical arithmetic vs this check
------------------------------------------
The theorem's fast algorithm balances the two halves (a,l ~ k/2), uses
binary splitting / half-gcd and quasi-linear polynomial arithmetic, and
has bit cost O~(3^ceil((k+1)/2) poly(k,log N)).  The code below is a
deliberately classical check: naive quadratic polynomial multiplication,
a 4x4 quotient-ring norm for each push, monic long division for each
pull, and a Sylvester determinant (Gaussian elimination) for the final
resultant.  Non-unit pivots split N into coprime factors and the two
residues are combined by CRT; this is the gcd/CRT fallback, not a
factorization oracle.  The check validates the identity on small k and
arbitrary squarefree moduli; it does not benchmark the fast algorithm.

CLI
---
    python3 checks/oriented_hecke_scalar.py K U V N
        print Phi_{3^K}(U,V) mod N via the oriented formula
    python3 checks/oriented_hecke_scalar.py --reference K U V N
        print the same residue via the classical half-path endpoint chain
    python3 checks/oriented_hecke_scalar.py --test
        run the fast self-test (default with no arguments)
    python3 checks/oriented_hecke_scalar.py --deep
        also test exact k=4 and the k=5 modular endpoint
    python3 checks/oriented_hecke_scalar.py --help
"""

from __future__ import annotations

import itertools
import json
import platform
import sys
import time
from math import gcd


C = 729
U_CM, V_CM = -3375, 16581375

# Classical Phi_3(X,Y): PHI3[i][j] is the coefficient of X^i Y^j.
# Source: classical modular polynomial, cross-checked against
# PARI/GP polmodular(3) in --test when cypari2 is available.
PHI3 = (
    (0, 1855425871872000000000, 452984832000000, 36864000, 1),
    (1855425871872000000000, -770845966336000000, 8900222976000, -1069956, 0),
    (452984832000000, 8900222976000, 2587918086, 2232, 0),
    (36864000, -1069956, 2232, -1, 0),
    (1, 0, 0, 0, 0),
)

# (T+27)(T+243)^3, low coefficient first.
NS = (387420489, 19131876, 196830, 756, 1)

# Coefficients in T of T(h(T)-X) = T^4+36T^3+270T^2+(756-X)T+729,
# with h(T)=(T+27)(T+3)^3/T, as polynomials in X.
PUSH_B = ((729,), (756, -1), (270,), (36,))

# Coefficients in X of Phi_3(X,Y), as polynomials in Y.
REF_B = tuple(tuple(PHI3[i][j] for j in range(5)) for i in range(4))


# --------------------------------------------------------------------------
# Polynomials over Z (N=None) or Z/N.  N must be a positive integer or None.
# --------------------------------------------------------------------------

def trim(a, N=None):
    """Drop trailing zeros; reduce modulo N when N is not None."""
    if N is None:
        a = list(a)
        while a and a[-1] == 0:
            a.pop()
        return a
    a = [x % N for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_add(a, b, N=None):
    n = max(len(a), len(b))
    r = [0] * n
    for i in range(n):
        r[i] = (a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
    return trim(r, N)


def poly_sub(a, b, N=None):
    n = max(len(a), len(b))
    r = [0] * n
    for i in range(n):
        r[i] = (a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
    return trim(r, N)


def poly_mul(a, b, N=None):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return trim(r, N)


def poly_scale(a, s, N=None):
    return trim([x * s for x in a], N)


def poly_eval(P, x, N=None):
    r = 0
    for coeff in reversed(P):
        r = r * x + coeff
        if N is not None:
            r %= N
    return r


def poly_divmod_monic(a, b, N=None):
    """Division by a monic divisor.  Works over Z/N without inversions."""
    a = trim(a, N)
    b = trim(b, N)
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    if N is None:
        if b[-1] != 1:
            raise ValueError("divisor must be monic over Z")
    else:
        if b[-1] % N != 1:
            raise ValueError("divisor must be monic modulo N")
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        d = len(a) - len(b)
        f = a[-1]
        q[d] = f
        for i in range(len(b)):
            a[d + i] -= f * b[i]
        if N is not None:
            a = [x % N for x in a]
        a = trim(a, N)
    return trim(q, N), a


# --------------------------------------------------------------------------
# Rank-4 monic norm / companion push
# --------------------------------------------------------------------------

def mul_by_x(q, b, N=None):
    """Multiply q in R[T]/(T^4+b3 T^3+b2 T^2+b1 T+b0) by T.

    q is a four-vector of coefficient-ring elements (polynomials in the
    push variable X, or in Y for the endpoint reference).  b is the
    four-vector (b0,b1,b2,b3).  No division is used.
    """
    c0, c1, c2, c3 = q
    return [
        poly_sub([], poly_mul(c3, b[0], N), N),
        poly_sub(c0, poly_mul(c3, b[1], N), N),
        poly_sub(c1, poly_mul(c3, b[2], N), N),
        poly_sub(c2, poly_mul(c3, b[3], N), N),
    ]


def norm_companion(A, b, N=None):
    """Norm of A(T) in R[T]/(T^4+b3 T^3+b2 T^2+b1 T+b0).

    Equivalently det(A(M)) for the companion matrix M of the monic
    T^4+b3T^3+b2T^2+b1T+b0.  Since the degree of A here is even, this
    is Res_T(A(T), T^4+b3T^3+b2T^2+b1T+b0) without a sign.  The
    computation uses Horner in R and the regular-representation
    determinant; there are no polynomial inversions.
    """
    q = [[], [], [], []]
    for coeff in reversed(A):
        q = mul_by_x(q, b, N)
        cc = coeff if N is None else coeff % N
        if cc:
            q[0] = poly_add(q[0], [cc], N)
    cols = []
    cur = q
    for _ in range(4):
        cols.append(cur)
        cur = mul_by_x(cur, b, N)
    det = []
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4)
                  if perm[i] > perm[j])
        term = [1]
        for i in range(4):
            term = poly_mul(term, cols[perm[i]][i], N)
        if inv % 2:
            term = ([-x for x in term] if N is None
                    else [(-x) % N for x in term])
        det = poly_add(det, term, N)
    return det


# --------------------------------------------------------------------------
# Classical final resultant with gcd/CRT fallback
# --------------------------------------------------------------------------

def crt(x, m, y, n):
    """Combine x mod m and y mod n; gcd(m,n)=1."""
    inv = pow(m % n, -1, n)
    t = ((y - x) % n) * inv % n
    return (x + m * t) % (m * n)


def det_mod(matrix, N, stats=None):
    """Determinant over Z/N, splitting N on a non-unit pivot.

    N is assumed squarefree.  On a split the current trailing block is
    evaluated modulo each coprime factor and the two values are joined
    by CRT.  This is the permitted gcd/CRT fallback; it can expose a
    factor of N but uses no precomputed factorization.
    """
    if N == 1:
        return 0
    n = len(matrix)
    if n == 0:
        return 1 % N
    A = [[x % N for x in row] for row in matrix]
    det = 1 % N
    for col in range(n):
        pivot_row = None
        for r in range(col, n):
            if A[r][col] % N:
                pivot_row = r
                break
        if pivot_row is None:
            return 0
        if pivot_row != col:
            A[col], A[pivot_row] = A[pivot_row], A[col]
            det = (-det) % N
        pivot = A[col][col] % N
        g = gcd(pivot, N)
        if g == 1:
            det = det * pivot % N
            inv = pow(pivot, -1, N)
            for r in range(col + 1, n):
                f = A[r][col] * inv % N
                if f:
                    A[r][col] = 0
                    row_r = A[r]
                    row_c = A[col]
                    for c in range(col + 1, n):
                        row_r[c] = (row_r[c] - f * row_c[c]) % N
        else:
            h = N // g
            if gcd(g, h) != 1:
                raise ValueError(
                    "det_mod needs a squarefree modulus; split factors "
                    "%d and %d are not coprime" % (g, h))
            if stats is not None:
                stats["splits"] = stats.get("splits", 0) + 1
            bottom = [row[col:] for row in A[col:]]
            vg = det_mod(bottom, g, stats)
            vh = det_mod(bottom, h, stats)
            return det * crt(vg, g, vh, h) % N
    return det % N


def sylvester_resultant(a, b, N, stats=None):
    """Res(a,b) over Z/N as a Sylvester determinant.

    a and b are coefficient lists, low degree first.  The evaluator only
    calls this with monic a and b, so the formal degrees are stable under
    reduction; no zero-leading-coefficient degree correction is needed.
    """
    a = trim(a, N)
    b = trim(b, N)
    m = len(a) - 1
    n = len(b) - 1
    if m < 0 or n < 0:
        return 0
    ad = list(reversed(a))
    bd = list(reversed(b))
    M = []
    for i in range(n):
        M.append([0] * i + ad + [0] * (n - 1 - i))
    for i in range(m):
        M.append([0] * i + bd + [0] * (m - 1 - i))
    return det_mod(M, N, stats)


# --------------------------------------------------------------------------
# Oriented-edge half chains
# --------------------------------------------------------------------------

def initial_edge(w, N):
    """A_1^w(T) = T^3(s(T)-w) = (T+27)(T+243)^3 - w T^3."""
    return trim([NS[0], NS[1], NS[2], NS[3] - w, NS[4]], N)


def reversed_normalized(A, N):
    """Q(T)=T^D A(c/T)/A(0), the monic reversed polynomial.

    A is monic of even degree D and A(0)=c^(D-1) modulo N (the theorem's
    constant-term invariant), so the normalization is by a unit when
    gcd(N,3)=1.
    """
    if N is None:
        raise ValueError("reversed_normalized is the modular oriented path")
    D = len(A) - 1
    expected = pow(C, D - 1, N)
    if A[0] % N != expected:
        raise ArithmeticError(
            "A(0)=%d is not the predicted c^(D-1)=%d mod %d"
            % (A[0] % N, expected, N))
    inv0 = pow(A[0], -1, N)
    return [A[D - t] * pow(C, D - t, N) % N * inv0 % N
            for t in range(D + 1)]


def push_edge(A, N):
    """P = Res_T(A(T), T(h(T)-X))/A(0), monic of the same degree as A."""
    D = len(A) - 1
    if gcd(A[0], N) != 1:
        raise ArithmeticError("A(0) is not invertible modulo N")
    norm = norm_companion(A, PUSH_B, N)
    P = poly_scale(norm, pow(A[0], -1, N), N)
    if len(P) != D + 1 or P[-1] != 1:
        raise ArithmeticError(
            "push produced a non-monic polynomial of degree %d (wanted %d)"
            % (len(P) - 1, D))
    return P


def pull_edge(P, A, N):
    """A_next = T^(3D) P(s(T))/Q(T), the monic exact quotient."""
    D = len(A) - 1
    Q = reversed_normalized(A, N)
    R = [P[-1]]
    for i in range(D - 1, -1, -1):
        R = poly_mul(R, NS, N)
        term = [0] * (3 * (D - i) + 1)
        term[3 * (D - i)] = P[i]
        R = poly_add(R, term, N)
    quo, rem = poly_divmod_monic(R, Q, N)
    if rem:
        raise ArithmeticError(
            "pullback quotient is not exact: remainder degree %d"
            % (len(rem) - 1))
    if len(quo) != 3 * D + 1 or quo[-1] != 1:
        raise ArithmeticError(
            "pullback produced degree %d, wanted %d"
            % (len(quo) - 1, 3 * D))
    if quo[0] != pow(C, 3 * D - 1, N):
        raise ArithmeticError("pullback constant term is not c^(D_next-1)")
    return quo


def half_chain(w, levels, N, verify=True):
    """Return [A_1^w,...,A_levels^w] modulo N."""
    if levels < 1:
        raise ValueError("levels must be positive")
    A = initial_edge(w, N)
    if len(A) != 5 or A[-1] != 1:
        raise ArithmeticError("A_1 is not monic of degree 4")
    if verify and A[0] != pow(C, 3, N):
        raise ArithmeticError("A_1(0) is not c^3")
    out = [A]
    for j in range(1, levels):
        D = len(A) - 1
        if D != 4 * 3 ** (j - 1):
            raise ArithmeticError("unexpected degree at level %d" % j)
        P = push_edge(A, N)
        A = pull_edge(P, A, N)
        if verify:
            if len(A) - 1 != 4 * 3 ** j:
                raise ArithmeticError("unexpected next degree at level %d" % j)
            if A[0] != pow(C, len(A) - 2, N):
                raise ArithmeticError("constant-term invariant failed")
        out.append(A)
    return out


def oriented_scalar(k, u, v, N, stats=None, verify=True):
    """Phi_{3^k}(u,v) mod N via the oriented-edge resultant.

    N must be a squarefree positive integer coprime to 3.  stats, if a
    dict, receives the number of gcd/CRT splits in the final determinant.
    """
    if k < 1:
        raise ValueError("k must be at least 1")
    if N < 1:
        raise ValueError("N must be positive")
    if N == 1:
        return 0
    if gcd(N, 3) != 1:
        raise ValueError("N must be coprime to 3 (got N=%d)" % N)
    a = (k + 1) // 2
    l = k + 1 - a
    Au = half_chain(u, a, N, verify=verify)
    Av = half_chain(v, l, N, verify=verify)
    A = Au[-1]
    B = Av[-1]
    Da = len(A) - 1
    Q = reversed_normalized(B, N)
    res = sylvester_resultant(A, Q, N, stats=stats)
    return res * pow(pow(C, Da - 1, N), -1, N) % N


# --------------------------------------------------------------------------
# Classical endpoint reference (independent of the oriented formula)
# --------------------------------------------------------------------------

def reference_poly(a, k, N=None, verify=True):
    """P_k^a(Y)=Phi_{3^k}(a,Y) by the classical half-path recurrence.

    P_0=Y-a, P_1=Phi_3(a,Y),
    P_{j+1}=Res_X(P_j(X),Phi_3(X,Y))/(P_{j-1})^h_j,
    h_1=4, h_j=3 for j>=2.  N=None gives the exact integer polynomial;
    otherwise all arithmetic is modulo N.  The divisors are monic, so
    the divisions are exact in either ring.
    """
    if k < 1:
        raise ValueError("k must be at least 1")
    if N is not None and N == 1:
        raise ValueError("use reference_value for N=1")
    aa = a if N is None else a % N
    P0 = trim([-aa, 1], N)
    P1 = trim([sum(PHI3[i][j] * pow(aa, i)
                    for i in range(5)) for j in range(5)], N)
    if P1[-1] != 1:
        raise ArithmeticError("Phi_3(a,Y) is not monic")
    Ps = [P0, P1]
    for j in range(1, k):
        R = norm_companion(Ps[j], REF_B, N)
        h = 4 if j == 1 else 3
        den = [1]
        for _ in range(h):
            den = poly_mul(den, Ps[j - 1], N)
        q, rem = poly_divmod_monic(R, den, N)
        if rem:
            raise ArithmeticError(
                "endpoint recurrence division is not exact at j=%d" % j)
        if verify:
            if len(q) - 1 != 4 * 3 ** j or q[-1] != 1:
                raise ArithmeticError(
                    "endpoint recurrence produced the wrong monic degree "
                    "at j=%d" % j)
        Ps.append(q)
    return Ps


def reference_value(a, k, b, N=None):
    """Evaluate Phi_{3^k}(a,b) exactly (N=None) or modulo N."""
    if N == 1:
        return 0
    Ps = reference_poly(a, k, N)
    bb = b if N is None else b % N
    return poly_eval(Ps[k], bb, N)


def midpoint_exponents(t):
    """Return (a,b,exponents) for the vertex resultant of length t.

    claims/half-path-scalar-hecke-evaluation.md writes, for t>=2,
    a=floor(t/2), b=ceil(t/2) and
        B_t = Res_Z(P_a^u(Z),P_b^v(Z))
            = C_t * prod_j C_{t-2j}^{e_j},
    with e_j=2*3^(j-1) for j<a, e_a=3^a if a<b, and e_a=D_a if a=b.
    """
    a = t // 2
    b = t - a
    exponents = []
    for j in range(1, a + 1):
        if j < a:
            e = 2 * 3 ** (j - 1)
        elif a < b:
            e = 3 ** a
        else:
            e = 4 * 3 ** (a - 1)
        exponents.append((t - 2 * j, e))
    return a, b, exponents


# --------------------------------------------------------------------------
# Small arithmetic controls
# --------------------------------------------------------------------------

def kronecker_minus7(p):
    """Kronecker symbol (-7/p) for an odd prime p."""
    if p == 7:
        return 0
    if p == 2:
        return 1  # -7 = 1 mod 8
    return 1 if pow((-7) % p, (p - 1) // 2, p) == 1 else -1


def _det_by_permutations(M):
    n = len(M)
    total = 0
    for perm in itertools.permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n)
                  if perm[i] > perm[j])
        term = 1
        for i in range(n):
            term *= M[i][perm[i]]
        total += (-1) ** inv * term
    return total


# --------------------------------------------------------------------------
# Self-test
# --------------------------------------------------------------------------

# Residues fixed by the two independent implementations above.  They are
# recorded here so the check output contains a few absolute expectations,
# not only reference-vs-evaluator comparisons.
KNOWN = {
    (1, 0, 1728, 1000003): 884660,
    (1, 11, 17, 1000003): 714215,
    (2, 11, 17, 1000003): 789764,
    (3, 11, 17, 1000003): 733249,
    (4, 11, 17, 1000003): 60651,
    (1, U_CM, V_CM, 1000003): 692635,
    (2, U_CM, V_CM, 1000003): 523084,
    (3, U_CM, V_CM, 1000003): 510464,
    (4, U_CM, V_CM, 1000003): 877933,
    (3, U_CM, V_CM, 221): 0,
    (4, U_CM, V_CM, 221): 0,
    (3, U_CM, V_CM, 143): 52,
    (4, U_CM, V_CM, 143): 91,
}


def _pari():
    try:
        from cypari2 import Pari
        pari = Pari()
    except Exception:
        return None, None, None
    try:
        v = list(pari("version()"))
        version = ".".join(str(x) for x in v[:3])
    except Exception:
        version = str(pari("version()"))
    try:
        from importlib.metadata import version as pkg_version
        cy_version = pkg_version("cypari2")
    except Exception:
        cy_version = None
    return pari, version, cy_version


def _json_default(obj):
    return str(obj)


def run_tests(deep=False):
    t_start = time.time()
    report = {
        "check": "oriented_hecke_scalar",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": {
            "implementation": platform.python_implementation(),
            "version": platform.python_version(),
            "full": sys.version.split()[0],
        },
        "requirements": "N squarefree, gcd(N,3)=1, for the oriented evaluator",
        "algorithm": {
            "evaluator": (
                "A_a^u and Q_l^v from the public maps s,h; rank-4 monic "
                "norm/companion push; monic exact-quotient pull; final "
                "Sylvester determinant with gcd/CRT fallback"),
            "reference": (
                "classical endpoint recurrence P_{j+1}=Res_X(P_j,Phi_3)/"
                "(P_{j-1})^h_j; exact over Z for k<=3, modular for k=4"),
            "fast_theory_note": (
                "The theorem uses balanced halves, binary splitting and "
                "half-gcd with quasi-linear polynomial arithmetic.  This "
                "check uses naive multiplication, a 4x4 quotient-ring norm "
                "and a classical Sylvester determinant; it checks the "
                "identity, not the fast bit complexity."),
            "vertex_check": (
                "B_t=Res_Z(P_a^u(Z),P_b^v(Z))=C_t prod_j C_{t-2j}^{e_j} "
                "of claims/half-path-scalar-hecke-evaluation.md, for "
                "t=2,3,4 (t=5 in --deep), including 0/0 divisor fixtures"),
        },
        "cases": [],
        "controls": [],
        "vertex_resultants": [],
        "midpoint_zero_divisors": [],
        "all_passed": True,
    }
    ok_all = True

    def add_case(k, u, v, N, expected, actual, reference, kind="evaluation",
                 extra=None):
        nonlocal ok_all
        expected %= N
        actual %= N
        ok = expected == actual
        if not ok:
            ok_all = False
        item = {
            "kind": kind,
            "k": k,
            "u": u,
            "v": v,
            "N": N,
            "expected": expected,
            "actual": actual,
            "reference": reference,
            "pass": ok,
        }
        if extra:
            item.update(extra)
        report["cases"].append(item)
        print("  k=%d u=%d v=%d N=%d expected=%d actual=%d [%s] %s"
              % (k, u, v, N, expected, actual, reference,
                 "PASS" if ok else "FAIL"))
        return ok

    def add_control(name, expected, actual, detail=None):
        nonlocal ok_all
        ok = expected == actual
        if not ok:
            ok_all = False
        item = {
            "name": name,
            "expected": expected,
            "actual": actual,
            "pass": ok,
        }
        if detail:
            item.update(detail)
        report["controls"].append(item)
        print("  control %-42s expected=%-20s actual=%-20s %s"
              % (name, str(expected), str(actual),
                 "PASS" if ok else "FAIL"))
        return ok

    # ---- versions and independent PARI/CM controls --------------------
    print("oriented_hecke_scalar self-test")
    print("Python %s (%s)" % (platform.python_version(),
                              platform.python_implementation()))
    pari, pari_version, cy_version = _pari()
    report["pari"] = {
        "available": pari is not None,
        "version": pari_version,
        "cypari2": cy_version,
    }
    if pari is not None:
        print("PARI/GP %s (cypari2 %s)" % (pari_version, cy_version))
        try:
            PHI = pari.polmodular(3)
            table = tuple(
                tuple(int(PHI.polcoef(i, "x").polcoef(j, "y"))
                      for j in range(5))
                for i in range(5))
            add_control("embedded Phi_3 matches PARI polmodular(3)",
                        True, PHI3 == table,
                        {"coefficient_count": 25,
                         "table_symmetric": PHI3 == tuple(
                             tuple(PHI3[j][i] for j in range(5))
                             for i in range(5))})
        except Exception as exc:
            report["pari"]["polmodular_error"] = str(exc)
            print("  PARI polmodular(3) check skipped: %s" % exc)
        try:
            inert = (5, 13, 17, 19, 31, 41)
            split = (11,)
            assert all(kronecker_minus7(p) == -1 for p in inert)
            assert all(kronecker_minus7(p) == 1 for p in split)
            for k in range(1, 5):
                H = pari.polclass(-7 * 9 ** k)
                hV = int(H.subst("x", V_CM))
                zeros = tuple(p for p in inert if hV % p == 0)
                nonzeros = tuple(p for p in split if hV % p != 0)
                add_control(
                    "PARI CM class polynomial H(-7*9^%d)(V) zero pattern" % k,
                    (inert, split), (zeros, nonzeros),
                    {"polclass_degree": int(H.poldegree("x")),
                     "k": k})
        except Exception as exc:
            report["pari"]["polclass_error"] = str(exc)
            print("  PARI polclass check skipped: %s" % exc)
    else:
        print("PARI/cypari2 not available; embedded Phi_3 and exact "
              "integer references are still used")

    # ---- arithmetic controls -----------------------------------------
    print("arithmetic controls")
    add_control("det_mod non-unit pivot [[11,0],[0,1]] mod 143",
                11, det_mod([[11, 0], [0, 1]], 143))
    add_control("det_mod [[11,2],[3,5]] mod 143",
                49, det_mod([[11, 2], [3, 5]], 143))
    add_control("det_mod [[6,1,2],[3,4,5],[7,8,9]] mod 143",
                119, det_mod([[6, 1, 2], [3, 4, 5], [7, 8, 9]], 143))
    add_control("Sylvester Res(x-2,x-5) mod 1000003",
                (-3) % 1000003,
                sylvester_resultant([-2, 1], [-5, 1], 1000003))
    add_control("Sylvester Res(x^2+1,x-2) mod 1000003",
                5, sylvester_resultant([1, 0, 1], [-2, 1], 1000003))
    add_control("Sylvester Res(x^2-2,x^2-3) mod 1000003",
                1, sylvester_resultant([-2, 0, 1], [-3, 0, 1], 1000003))
    add_control("Sylvester Res(2x+3,5x+7) mod 1000003",
                (-1) % 1000003,
                sylvester_resultant([3, 2], [7, 5], 1000003))
    add_control("Sylvester split Res(11x+3,13x+7) mod 143",
                38, sylvester_resultant([3, 11], [7, 13], 143))
    # A small brute-force determinant cross-check of the split path.
    for M, N in (
            ([[11, 2, 0], [3, 5, 7], [0, 1, 13]], 143),
            ([[13, 1, 2], [3, 11, 5], [7, 8, 1]], 221),):
        add_control("brute-force det mod %d" % N,
                    _det_by_permutations(M) % N, det_mod(M, N))

    # ---- exact-reference caches --------------------------------------
    exact_cache = {}
    poly_cache = {}

    def get_ref_poly(a, k, N):
        key = (a, k, N)
        if key not in poly_cache:
            poly_cache[key] = reference_poly(a, k, N)
        return poly_cache[key]

    def ref_value(a, k, b, N):
        if N == 1:
            return 0
        if k <= 3:
            key = (a, k)
            if key not in exact_cache:
                exact_cache[key] = reference_poly(a, k, None)
            return poly_eval(exact_cache[key][k], b) % N
        return poly_eval(get_ref_poly(a, k, N)[k], b % N, N)

    def eval_case(k, u, v, N, kind="evaluation", extra=None):
        expected = ref_value(u, k, v, N)
        stats = {}
        actual = oriented_scalar(k, u, v, N, stats=stats)
        merged = dict(extra or {})
        merged.update(stats)
        ok = add_case(k, u, v, N, expected, actual,
                      "exact-int" if k <= 3 else "modular-endpoint",
                      kind=kind,
                      extra=merged)
        key = (k, u, v, N)
        if key in KNOWN:
            add_control("known residue k=%d u=%d v=%d N=%d"
                        % (k, u, v, N), KNOWN[key], actual)
        return ok, actual, expected, stats

    def vertex_check(t, u, v, N, zero_fixture=False):
        """Check B_t=Res_Z(P_a^u,P_b^v) against the C_t product.

        For zero_fixture, also report the scalar divisor
        prod_j C_{t-2j}^{e_j} and the primes where it vanishes, i.e. the
        vertex-midpoint 0/0 specialization.
        """
        nonlocal ok_all
        a, b, exponents = midpoint_exponents(t)
        Pu = get_ref_poly(u, a, N)
        Pv = get_ref_poly(v, b, N)
        B = sylvester_resultant(Pu[a], Pv[b], N)
        Cs = {0: (v - u) % N}
        for s in range(1, t + 1):
            Cs[s] = ref_value(u, s, v, N)
        product = Cs[t] % N
        divisor = 1 % N
        for s, e in exponents:
            factor = pow(Cs[s], e, N)
            product = product * factor % N
            divisor = divisor * factor % N
        ok = B == product
        if not ok:
            ok_all = False
        item = {
            "t": t,
            "a": a,
            "b": b,
            "u": u,
            "v": v,
            "N": N,
            "equal_halves": a == b,
            "exponents": [[s, e] for s, e in exponents],
            "B_t": B,
            "product": product,
            "scalar_divisor": divisor,
            "pass": ok,
        }
        report["vertex_resultants"].append(item)
        print("  vertex t=%d a=%d b=%d u=%d v=%d N=%d "
              "B=%d product=%d divisor=%d [%s] %s"
              % (t, a, b, u, v, N, B, product, divisor,
                 "equal" if a == b else "unequal",
                 "PASS" if ok else "FAIL"))
        if zero_fixture:
            gB = gcd(B, N)
            gD = gcd(divisor, N)
            oriented = oriented_scalar(t, u, v, N)
            vanishing = []
            for s, e in exponents:
                g = gcd(Cs[s], N)
                if g != 1:
                    vanishing.append([s, e, g])
            fixture = {
                "t": t,
                "a": a,
                "b": b,
                "u": u,
                "v": v,
                "N": N,
                "B_t": B,
                "scalar_divisor": divisor,
                "gcd_B_N": gB,
                "gcd_divisor_N": gD,
                "zero_divisor": gD != 1,
                "vanishing_scalars": vanishing,
                "oriented_C_t": oriented,
            }
            report["midpoint_zero_divisors"].append(fixture)
            print("  midpoint 0/0 t=%d u=%d v=%d N=%d divisor=%d "
                  "gcd(divisor,N)=%d B=%d oriented_C_t=%d"
                  % (t, u, v, N, divisor, gD, B, oriented))
            if gD == 1 or gB == 1:
                ok_all = False
                print("  ERROR: expected a zero numerator and divisor")
        return B, product, divisor, exponents

    # ---- arbitrary j, k=1,2,3, both parities and u=v ----------------
    print("small k grid (exact integer reference)")
    pairs = [(0, 1728), (1728, 0), (0, 0), (1728, 1728),
             (11, 17), (11, 11), (5, 37)]
    for N in (1000003, 143):
        for k in (1, 2, 3):
            for u, v in pairs:
                eval_case(k, u, v, N)

    # ---- k=4, modular endpoint reference ----------------------------
    print("k=4 grid (modular classical endpoint reference)")
    for u, v in [(0, 1728), (1728, 0), (11, 17), (11, 11), (0, 0)]:
        eval_case(4, u, v, 1000003)
    for u, v in [(0, 1728), (11, 17)]:
        eval_case(4, u, v, 143)
    eval_case(4, 11, 17, 1000003 * 1000033)

    # ---- vertex resultants vs the C_t product ----------------------
    print("vertex resultants B_t vs C_t product (equal/unequal halves)")
    for t in (2, 3, 4):
        for u, v in [(11, 17), (0, 1728), (1728, 0), (5, 37)]:
            vertex_check(t, u, v, 1000003)
    # A composite modulus exercises the gcd/CRT path in the vertex
    # resultant as well.
    vertex_check(3, 11, 17, 143)
    vertex_check(4, 11, 17, 143)
    # u=v makes C_0=v-u=0; for t=2 and t=4 this is a vertex-midpoint 0/0.
    for t in (2, 4):
        vertex_check(t, 11, 11, 1000003, zero_fixture=True)

    # ---- the CM pair used by the factoring claims -------------------
    print("CM pair u=-3375 v=16581375")
    for k in (1, 2, 3, 4):
        eval_case(k, U_CM, V_CM, 1000003)
    # Nonzero CM vertex checks at the ordinary prime 1000003, linking
    # the oriented evaluator to the half-path product as well.
    vertex_check(3, U_CM, V_CM, 1000003)
    vertex_check(4, U_CM, V_CM, 1000003)

    # ---- symmetry ----------------------------------------------------
    print("symmetry Phi_{3^k}(u,v)=Phi_{3^k}(v,u)")
    for N in (1000003, 143):
        for k in (1, 2, 3, 4):
            for u, v in [(0, 1728), (11, 17)]:
                left = oriented_scalar(k, u, v, N)
                right = oriented_scalar(k, v, u, N)
                add_case(k, u, v, N, left, right, "symmetry",
                         kind="symmetry")

    # ---- earlier-level vanishing at both primes ---------------------
    print("earlier-level vanishing / split-inert / two-inert moduli")
    early = [
        (221, "two inert primes", 221),
        (187, "split 11 and inert 17", 17),
        (143, "split 11 and inert 13", 13),
    ]
    for N, label, want in early:
        c1 = ref_value(U_CM, 1, V_CM, N)
        c2 = ref_value(U_CM, 2, V_CM, N)
        g1 = gcd(c1, N)
        g2 = gcd(c2, N)
        add_control("earlier C1=Phi_3(U,V) mod %d gcd" % N,
                    want, g1, {"label": label, "C1": c1})
        add_control("earlier C2=Phi_9(U,V) mod %d gcd" % N,
                    want, g2, {"label": label, "C2": c2})
        assert g1 == g2 == want, (N, label, g1, g2, want)
        # Vertex resultants and their scalar divisors at this modulus.
        # t=3 has unequal halves (a,b)=(1,2); t=4 has equal halves (2,2).
        _, _, D3, _ = vertex_check(3, U_CM, V_CM, N, zero_fixture=True)
        _, _, D4, _ = vertex_check(4, U_CM, V_CM, N, zero_fixture=True)
        add_control("vertex scalar divisor gcd t=3 N=%d" % N,
                    want, gcd(D3, N), {"label": label})
        add_control("vertex scalar divisor gcd t=4 N=%d" % N,
                    want, gcd(D4, N), {"label": label})
        for k in (3, 4):
            eval_case(k, U_CM, V_CM, N, kind="earlier-level",
                      extra={"label": label, "gcd_C1_N": g1,
                             "gcd_C2_N": g2, "scalar_divisor_gcd": want})

    # ---- optional deep checks ---------------------------------------
    if deep:
        print("deep checks (exact k=4 and modular k=5)")
        # Exact integer endpoint polynomial for k=4.  This is slow but
        # fully independent of the modular reference path.
        P4 = reference_poly(U_CM, 4, None)
        exact4 = poly_eval(P4[4], V_CM)
        for N in (1000003, 221):
            expected = exact4 % N
            stats = {}
            actual = oriented_scalar(4, U_CM, V_CM, N, stats=stats)
            add_case(4, U_CM, V_CM, N, expected, actual,
                     "exact-int-degree-108", kind="deep",
                     extra=dict(stats))
        # One k=5 modular endpoint reference.
        N = 221
        expected = ref_value(U_CM, 5, V_CM, N)
        stats = {}
        actual = oriented_scalar(5, U_CM, V_CM, N, stats=stats)
        add_case(5, U_CM, V_CM, N, expected, actual,
                 "modular-endpoint-degree-324", kind="deep",
                 extra=dict(stats))
        # t=5 has unequal halves (a,b)=(2,3); at N=221 the scalar
        # divisor C_3^2*C_1^9 vanishes, so this is another 0/0 fixture.
        vertex_check(5, U_CM, V_CM, N, zero_fixture=True)

    # ---- report ------------------------------------------------------
    report["all_passed"] = ok_all
    report["elapsed_seconds"] = round(time.time() - t_start, 3)
    print()
    if ok_all:
        print("all %d cases, %d controls, %d vertex resultants and "
              "%d midpoint 0/0 fixtures passed in %.2fs"
              % (len(report["cases"]), len(report["controls"]),
                 len(report["vertex_resultants"]),
                 len(report["midpoint_zero_divisors"]),
                 report["elapsed_seconds"]))
    else:
        print("FAILURES PRESENT")
    print(json.dumps(report, indent=2, sort_keys=True,
                     default=_json_default))
    if not ok_all:
        raise AssertionError("oriented_hecke_scalar self-test failed")
    return 0


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

USAGE = """usage:
  oriented_hecke_scalar.py K U V N
  oriented_hecke_scalar.py --reference K U V N
  oriented_hecke_scalar.py --test
  oriented_hecke_scalar.py --deep
  oriented_hecke_scalar.py --help

K >= 1; N squarefree and coprime to 3 for the oriented evaluator.
"""


def _parse_int(s):
    return int(s, 0)


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]
    if not argv or argv[0] in ("--test", "test"):
        return run_tests(deep=False)
    if argv[0] == "--deep":
        return run_tests(deep=True)
    if argv[0] in ("--help", "-h"):
        print(USAGE)
        return 0
    if argv[0] == "--reference":
        if len(argv) != 5:
            raise SystemExit(USAGE)
        k, u, v, N = (_parse_int(x) for x in argv[1:])
        if k < 1 or N < 1:
            raise SystemExit("K>=1 and N>=1 required")
        print(reference_value(u, k, v, N))
        return 0
    if len(argv) == 4:
        k, u, v, N = (_parse_int(x) for x in argv)
        print(oriented_scalar(k, u, v, N))
        return 0
    raise SystemExit(USAGE)


if __name__ == "__main__":
    sys.exit(main())
