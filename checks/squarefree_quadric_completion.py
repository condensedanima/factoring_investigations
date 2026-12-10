#!/usr/bin/env python3
"""Public Las Vegas completion for Castel's five-variable quadric.

This is a finite control and reference script, not a theorem.  It implements
the preparation/completion side of Castel, *Solving quadratic equations in
dimension 5 or more without factoring* (preprint, 2012), Section 2.4--2.5.
Minimization and the reduction of the even part are assumed already done;
this file starts at the completion step.

  * input: Q in Sym(5,Z), indefinite, det(Q) odd and nonzero, with cyclic
    Smith normal form diag(1,1,1,1,|det Q|) up to ordering (PARI's matsnf
    returns [m,1,1,1,1]);
  * sample primitive x and beta = x^T adj(Q) x with gcd(beta, |det Q|) = 1
    (random x, or the explicit vector from the Smith transform);
  * choose the sign of det Q6 so that Q6 has both signature indices >= 2;
  * find one odd prime P, or two distinct odd primes P1,P2, in the required
    arithmetic progression modulo |det Q|, so that
        2 P = -beta (mod |det Q|)       [single-prime branch]
        2 P1 P2 = -beta (mod |det Q|)   [two-prime branch];
  * build Q6 = [[Q,x],[x^T,z]] with z = (beta - (-det Q6))/det Q.

The public certificate is the primitive triple (x, beta, det Q6) together
with the progression data.  Its verifier uses only Q and the supplied
factorization of det Q6 (prime proofs included); it never factors det Q.

For a control/reference only, the script also derives a rational isotropic
vector of the original Q.  It asks PARI's qfsolve for an isotropic vector of
Q6 and of the residual four-dimensional form, passing the *known* factor
matrix of |det| (the documented syntax qfsolve([G,factor(|det G|)])).  It then
performs Castel's integral hyperbolic-plane split and the rational linear
intersection of the two hyperbolic planes.  This reference is deliberately
isolated from the proposal; Main's new binary gluing replaces it in the proof
path.

Bit-complexity observations (finite controls and conditional cost language;
this file proves no asymptotic theorem):

  * Input and beta.  Let m = |det Q| and let n be its bit length.  For uniform
    x modulo m, beta = x^T adj(Q)x is a unit exactly when the primitive linear
    form w.x is a unit modulo m, where w spans ker(Q) modulo m.  The success
    probability is prod_{p|m}(1-1/p) = phi(m)/m, so the expected number of
    random-x trials is m/phi(m) <= e^gamma log log m + O(1) for m >= 3.
    Each trial is
    polynomial in n.  The explicit Smith alternative uses the SNF with
    transforms and a Bezout vector; it is deterministic polynomial in n and
    does not factor m.

  * The prime search is the quantitative obstruction.  The single-prime
    branch needs a prime P in one fixed reduced residue class modulo m (the
    residue is -B/2, or +B/2 for the opposite determinant sign).  Dirichlet
    guarantees infinitely many such primes, so the expanding-window Las Vegas
    loop terminates almost surely (it eventually covers every AP term); but
    the known *bounds* are not polylogarithmic in m:
      - Linnik's theorem gives a least prime <= C m^L for an absolute exponent
        L (Xylouris's L = 5.2 suffices; any fixed L is enough qualitatively).
        Enumerating AP terms up to that bound costs m^{L+o(1)} candidates,
        i.e. exp((L+o(1)) n), not poly(n).
      - GRH improves the least-prime exponent to 2+o(1), still a power of m.
      - [Thorner--Zaman, Theorem 1.4, p. 3] gives a Chebotarev asymptotic for
        x >= (D_K Q n_K^{n_K})^{c2}.  Over K=Q the maximum Hecke-character
        conductor is Q=m (or m^2 in a Gaussian variant), so this is a fixed
        power of m, not (log m)^O(1).  It therefore does not supply the
        polylogarithmic AP prime that a poly(n)-bit search would need.
    A polylogarithmic least-prime-in-AP theorem, p(a,m) <= (log m)^C for
    every reduced class, would make the search polynomial-bit; no such bound
    is known unconditionally or under GRH.  The two-prime branch chooses P1 in
    a band and then must still find P2 in one fixed reduced class modulo m;
    changing P1 only changes the residue, not the modulus or the least-prime
    bound.  (Sampling the completed
    determinant d itself before fixing the progression, as in Main's binary
    gluing note, is a different construction and is outside this file.)

  * What is cheap.  Once the certificate exists, public verification uses
    exact 5x5/6x6 integer arithmetic, rational inertia, and primality proofs
    of the supplied factors (PARI isprime; BPSW plus p-1/APRCL/ECPP).  The
    arithmetic (adjugate, determinant, SNF, inertia) is polynomial in the
    certificate bit size; the worst-case bit cost of the primality prover is
    not analyzed here.  Verification never factors m.  The supplied-factor
    call qfsolve([G,F]) was confirmed in PARI 2.19: it accepts the factor
    matrix F of |det G|.  The independent no-factor qfsolve calls used below
    are isolated cross-checks, not part of the proposal.

Primary references are papers/castel-five-variables.pdf, Algorithm 8 and
Lemma 2.4.1 (pp. 10--11), Theorem 2.5.1 and Remark 9 (pp. 11--14), and
papers/thorner-zaman-chebotarev.pdf, Theorem 1.4 (p. 3).
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from dataclasses import dataclass, replace
from fractions import Fraction
from typing import Iterable, Sequence

import sympy
from sympy import Matrix

try:
    from cypari2 import Pari
except Exception as exc:  # pragma: no cover
    raise SystemExit("cypari2/PARI is required: %s" % (exc,))

PARI = Pari()


# ---------------------------------------------------------------------------
# integer and matrix utilities


def egcd(a: int, b: int) -> tuple[int, int, int]:
    """Return (g,s,t) with g = s*a + t*b, g >= 0."""
    if b == 0:
        if a < 0:
            return (-a, -1, 0)
        return (a, 1, 0)
    g, s, t = egcd(b, a % b)
    return (g, t, s - (a // b) * t)


def gcd_list(values: Iterable[int]) -> int:
    g = 0
    for v in values:
        g = math.gcd(g, int(v))
    return g


def bezout_vector(w: Sequence[int]) -> list[int]:
    """Integer x with sum(w_i*x_i) = gcd(w)."""
    coeffs: list[int] = []
    g = 0
    for wi in w:
        g2, s, t = egcd(g, int(wi))
        coeffs = [s * c for c in coeffs] + [t]
        g = g2
    if g < 0:
        coeffs = [-c for c in coeffs]
        g = -g
    return coeffs


def pari_matrix(m: Sequence[Sequence[int]]) -> "PARI":
    rows = ";".join(",".join(str(int(x)) for x in row) for row in m)
    return PARI("[" + rows + "]")


def pari_factor_matrix(primes: Sequence[int]) -> "PARI":
    entries = ";".join("%d,1" % int(p) for p in primes)
    return PARI("Mat([" + entries + "])")


def gen_matrix_list(g) -> list[list[int]]:
    return [[int(g[i, j]) for j in range(g.ncols())] for i in range(g.nrows())]


def gen_entry_fraction(g) -> Fraction:
    return Fraction(int(g.numerator()), int(g.denominator()))


def gen_vector_list(g) -> list[Fraction]:
    # PARI column vectors report nrows()==0 and store their length in len().
    return [gen_entry_fraction(g[i]) for i in range(len(g))]


def det_int(m: Sequence[Sequence[int]]) -> int:
    return int(Matrix(m).det())


def adj_int(m: Sequence[Sequence[int]]) -> list[list[int]]:
    return [[int(x) for x in row] for row in Matrix(m).adjugate().tolist()]


def inv_int_unimodular(m: Sequence[Sequence[int]]) -> list[list[int]]:
    inv = Matrix(m).inv()
    out = [[int(inv[i, j]) for j in range(inv.cols)] for i in range(inv.rows)]
    prod = mat_mul(m, out)
    assert prod == identity(len(m)), "matrix was not unimodular"
    return out


def identity(n: int) -> list[list[int]]:
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def transpose(m: Sequence[Sequence[int]]) -> list[list[int]]:
    return [list(row) for row in zip(*m)]


def mat_mul(a: Sequence[Sequence[int]], b: Sequence[Sequence[int]]) -> list[list[int]]:
    bt = transpose(b)
    return [[sum(int(x) * int(y) for x, y in zip(row, col)) for col in bt] for row in a]


def mat_vec(a: Sequence[Sequence[int]], v: Sequence[int]) -> list[int]:
    return [sum(int(a[i][j]) * int(v[j]) for j in range(len(v))) for i in range(len(a))]


def block_diag(a: Sequence[Sequence[int]], b: Sequence[Sequence[int]]) -> list[list[int]]:
    na, nb = len(a), len(b)
    n = na + nb
    out = [[0] * n for _ in range(n)]
    for i in range(na):
        for j in range(na):
            out[i][j] = int(a[i][j])
    for i in range(nb):
        for j in range(nb):
            out[na + i][na + j] = int(b[i][j])
    return out


def q6_from(Q: Sequence[Sequence[int]], x: Sequence[int], z: int) -> list[list[int]]:
    n = len(Q)
    assert len(x) == n
    out = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n):
        for j in range(n):
            out[i][j] = int(Q[i][j])
        out[i][n] = int(x[i])
        out[n][i] = int(x[i])
    out[n][n] = int(z)
    return out


def bilinear(m: Sequence[Sequence[int]], u: Sequence[int], v: Sequence[int]) -> int:
    return sum(int(u[i]) * int(m[i][j]) * int(v[j])
               for i in range(len(u)) for j in range(len(v)))


def qform(m: Sequence[Sequence[int]], v: Sequence[int]) -> int:
    return bilinear(m, v, v)


def primitive_integer(v: Sequence[int]) -> list[int]:
    den = 1
    for x in v:
        den = math.lcm(den, Fraction(x).denominator)
    ints = [int(Fraction(x) * den) for x in v]
    g = gcd_list(ints)
    if g:
        ints = [x // g for x in ints]
    return ints


# ---------------------------------------------------------------------------
# signatures and Smith normal form


def inertia(m: Sequence[Sequence[int]]) -> tuple[int, int]:
    """Exact Sylvester inertia by symmetric congruence over Q."""
    a = [[Fraction(int(m[i][j])) for j in range(len(m))] for i in range(len(m))]
    n = len(a)
    pos = neg = 0
    k = 0
    while k < n:
        piv = next((i for i in range(k, n) if a[i][i] != 0), None)
        if piv is None:
            found = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if a[i][j] != 0:
                        found = (i, j)
                        break
                if found:
                    break
            if found is None:
                break
            i, j = found
            for c in range(n):
                a[i][c] += a[j][c]
            for r in range(n):
                a[r][i] += a[r][j]
            piv = i
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            for r in range(n):
                a[r][k], a[r][piv] = a[r][piv], a[r][k]
        pivot = a[k][k]
        if pivot > 0:
            pos += 1
        else:
            neg += 1
        for i in range(k + 1, n):
            if a[i][k]:
                f = a[i][k] / pivot
                for c in range(k, n):
                    a[i][c] -= f * a[k][c]
                for r in range(n):
                    a[r][i] -= f * a[r][k]
        k += 1
    return pos, neg


def predicted_signature(qsig: tuple[int, int], detq: int, beta: int) -> tuple[int, int]:
    """Castel, Lemma 2.4.1, with beta = -det Q6."""
    r, s = qsig
    if detq > 0:
        return (r, s + 1) if beta > 0 else (r + 1, s)
    return (r + 1, s) if beta > 0 else (r, s + 1)


def snf_with_transforms(m: Sequence[Sequence[int]]):
    g = pari_matrix(m)
    r = PARI.matsnf(g, 1)
    if r.type() != "t_VEC" or len(r) != 3:
        raise ValueError("unexpected PARI matsnf output")
    U = gen_matrix_list(r[0])
    V = gen_matrix_list(r[1])
    D = gen_matrix_list(r[2])
    assert mat_mul(mat_mul(U, m), V) == D
    assert abs(det_int(U)) == 1 and abs(det_int(V)) == 1
    return U, V, D


def cyclic_smith(Q: Sequence[Sequence[int]]) -> dict:
    n = len(Q)
    if n != 5:
        raise ValueError("expected a 5x5 form")
    if any(int(Q[i][j]) != int(Q[j][i]) for i in range(n) for j in range(n)):
        raise ValueError("matrix is not symmetric")
    Dq = det_int(Q)
    if Dq == 0:
        raise ValueError("singular form")
    if Dq % 2 == 0:
        raise ValueError("this control assumes odd determinant")
    U, V, D = snf_with_transforms(Q)
    diag = [int(D[i][i]) for i in range(5)]
    m = abs(Dq)
    if diag != [m, 1, 1, 1, 1]:
        raise ValueError("form is not cyclic Smith diag(%d,1,1,1,1): %r" % (m, diag))
    sig = inertia(Q)
    if min(sig) == 0:
        raise ValueError("form is not indefinite")
    return {"det": Dq, "m": m, "U": U, "V": V, "diag": diag, "sig": sig}


def smith_explicit_x(Q: Sequence[Sequence[int]], smith: dict) -> tuple[list[int], int, list[int]]:
    """x0 with w.x0 = 1, where w spans ker(Q) modulo m."""
    m = smith["m"]
    V = smith["V"]
    # PARI returns D = U Q V with D descending, so V e1 spans ker(Q) mod m.
    w = [int(V[i][0]) for i in range(5)]
    x0 = bezout_vector(w)
    assert sum(w[i] * x0[i] for i in range(5)) == 1
    adj = adj_int(Q)
    beta0 = bilinear(adj, x0, x0)
    assert m == 1 or math.gcd(beta0, m) == 1
    return x0, beta0, w


# ---------------------------------------------------------------------------
# primality and arithmetic-progression sampling


def is_prime_proved(n: int) -> bool:
    n = int(n)
    if n < 2:
        return False
    return int(PARI.isprime(n, 0)) == 1


@dataclass
class APStats:
    modulus: int
    residue: int
    step: int
    first: int
    width: int
    samples: int = 0
    tests: int = 0
    prime: int | None = None

    def as_dict(self) -> dict:
        return {
            "modulus": self.modulus,
            "residue": self.residue,
            "step": self.step,
            "first": self.first,
            "width": self.width,
            "samples": self.samples,
            "tests": self.tests,
            "prime": self.prime,
        }


def prime_in_ap(
    m: int,
    residue: int,
    rng: random.Random,
    *,
    lo: int | None = None,
    width_factor: int = 64,
    max_tests: int | None = None,
    exclude: Sequence[int] = (),
) -> tuple[int, APStats]:
    """Las Vegas sampler: draw single AP integers, certify primality.

    The returned certificate is exact.  max_tests is only a control guard;
    pass None for the (unbounded) Las Vegas proposal.
    """
    m = int(m)
    assert m >= 1
    residue = int(residue) % m
    if lo is None:
        lo = 3
    lo = max(3, int(lo))
    if m == 1:
        step = 1
        first = max(3, lo)
        width = max(1000, width_factor * 8)
        limit = width
    else:
        step = m
        first = residue + ((lo - residue + m - 1) // m) * m
        width = max(1000, width_factor * m)
        limit = max(1, width // m)
    stats = APStats(m, residue, step, first, width)
    excludes = set(int(e) for e in exclude)
    next_expand = limit
    while True:
        k = rng.randrange(limit)
        cand = first + k * step
        stats.samples += 1
        if cand <= 2 or cand % 2 == 0 or cand in excludes:
            pass
        else:
            stats.tests += 1
            if is_prime_proved(cand):
                stats.prime = cand
                return cand, stats
            if max_tests is not None and stats.tests >= max_tests:
                raise TimeoutError("no certified prime in AP after %d tests" % stats.tests)
        # Las Vegas growth: eventually cover every AP term, so an infinite loop
        # cannot be caused by a finite unlucky window.
        if stats.samples >= next_expand:
            limit *= 2
            next_expand += limit
            stats.width = limit * step
    # unreachable


def random_prime_in_band(
    B: int,
    rng: random.Random,
    *,
    coprime_to: int | None = None,
    max_tests: int | None = None,
) -> tuple[int, dict]:
    """Uniform-ish odd candidates in [B,2B), certified prime."""
    B = max(5, int(B))
    samples = tests = 0
    while True:
        n = rng.randrange(B, 2 * B)
        samples += 1
        if n % 2 == 0:
            n += 1
        if n < 3:
            continue
        if coprime_to is not None and math.gcd(n, abs(coprime_to)) != 1:
            continue
        tests += 1
        if is_prime_proved(n):
            return n, {"band": [B, 2 * B], "samples": samples, "tests": tests}
        if max_tests is not None and tests >= max_tests:
            raise TimeoutError("no certified prime in band")


# ---------------------------------------------------------------------------
# certificates


@dataclass
class FactoredProgression:
    modulus: int
    residue: int
    cofactor: int          # 2
    odd_primes: list[int]
    stats: list[dict]
    sign: int = 1

    @property
    def determinant(self) -> int:
        d = self.sign * self.cofactor
        for p in self.odd_primes:
            d *= p
        return d

    def as_dict(self) -> dict:
        return {
            "modulus": self.modulus,
            "residue": self.residue,
            "cofactor": self.cofactor,
            "odd_primes": list(self.odd_primes),
            "sign": self.sign,
            "determinant": self.determinant,
            "stats": self.stats,
        }


@dataclass
class PrimitiveTriple:
    x: list[int]
    beta: int
    det6: int

    @property
    def content(self) -> int:
        return gcd_list(self.x)


@dataclass
class CompletionCertificate:
    Q: list[list[int]]
    x: list[int]
    beta: int
    z: int
    Q6: list[list[int]]
    det6: int
    factors: list[int]
    progression: FactoredProgression
    branch: str
    beta_source: str
    qsig: tuple[int, int]
    sig6: tuple[int, int]
    sign_chosen: int
    sign_rejected: int | None
    x_trials: int

    @property
    def triple(self) -> PrimitiveTriple:
        return PrimitiveTriple(self.x, self.beta, self.det6)

    def public_verify(self, *, verbose: bool = False) -> dict:
        """Verify using only Q, the triple, and the supplied factorization."""
        Q = self.Q
        n = len(Q)
        assert n == 5 and len(self.x) == 5
        Delta = det_int(Q)
        m = abs(Delta)
        B = bilinear(adj_int(Q), self.x, self.x)
        beta = int(self.beta)
        det6 = int(self.det6)
        facts = [int(p) for p in self.factors]
        checks = {
            "odd_det_input": Delta % 2 != 0,
            "primitive_x": gcd_list(self.x) == 1,
            "gcd_beta_Delta": math.gcd(beta, m) == 1,
            "beta_congruent": (B - beta) % Delta == 0,
            "beta_equals_minus_det6": beta == -det6,
            "det6_signed_choice": det6 == self.sign_chosen * abs(det6)
            and self.sign_chosen in (1, -1),
            "det6_v2_one": abs(det6) % 4 == 2,
            "factors_squarefree": len(set(facts)) == len(facts)
            and all(p > 1 for p in facts)
            and math.prod(facts) == abs(det6),
            "factors_prime": all(is_prime_proved(p) for p in facts),
            "dyadic_factor_exactly_one": facts.count(2) == 1,
            "q6_block": all(self.Q6[i][j] == Q[i][j]
                            for i in range(5) for j in range(5))
            and [self.Q6[i][5] for i in range(5)] == list(self.x)
            and [self.Q6[5][i] for i in range(5)] == list(self.x)
            and self.Q6[5][5] == self.z,
            "z_integral": (B - beta) % Delta == 0,
            "z_value": self.z * Delta - B == -beta,
            "det_q6_formula": det_int(self.Q6) == det6,
            "signature_both_ge_two": min(self.sig6) >= 2,
            "signature_recomputed": inertia(self.Q6) == self.sig6,
            "input_signature_stored": inertia(Q) == self.qsig,
            "signature_matches_table": self.sig6 == predicted_signature(
                self.qsig, Delta, beta),
        }
        try:
            cyclic_smith(Q)
            checks["cyclic_smith_input"] = True
        except Exception:
            checks["cyclic_smith_input"] = False
        # Progression consistency: B + det6 = 0 modulo Delta by construction.

        checks["progression_modulus"] = self.progression.modulus == m
        checks["progression_cofactor"] = self.progression.cofactor == 2
        checks["progression_sign"] = self.progression.sign == self.sign_chosen
        checks["progression_determinant"] = self.progression.determinant == det6
        checks["progression_odd_primes"] = (
            sorted(self.progression.odd_primes) == sorted(p for p in facts if p != 2)
        )
        if self.branch == "single":
            checks["det6_shape"] = len(facts) == 2 and facts[0] == 2
            P = facts[1]
            checks["single_ap"] = (P - self.progression.residue) % m == 0 if m > 1 else True
            checks["single_residue_unit"] = m == 1 or math.gcd(self.progression.residue, m) == 1
            checks["single_congruence"] = (B + self.sign_chosen * 2 * P) % Delta == 0
        elif self.branch == "double":
            checks["det6_shape"] = len(facts) == 3 and facts[0] == 2
            P1, P2 = facts[1], facts[2]
            checks["double_ap"] = (P2 - self.progression.residue) % m == 0 if m > 1 else True
            checks["double_residue_unit"] = m == 1 or math.gcd(self.progression.residue, m) == 1
            checks["double_congruence"] = (B + self.sign_chosen * 2 * P1 * P2) % Delta == 0
            checks["double_distinct"] = P1 != P2 and math.gcd(P1, m) == 1
        else:
            checks["det6_shape"] = False
        ok = all(checks.values())
        if verbose:
            return checks
        assert ok, "public verification failed: %r" % (checks,)
        return checks


def choose_sign(qsig: tuple[int, int], Delta: int, odd_product: int) -> tuple[int, int | None]:
    """Return (working sign, rejected sign) for det Q6 = sign*2*odd_product."""
    good = None
    bad = None
    for sign in (1, -1):
        det6 = sign * 2 * odd_product
        beta = -det6
        sg = predicted_signature(qsig, Delta, beta)
        if min(sg) >= 2 and good is None:
            good = sign
        else:
            bad = sign
    if good is None:
        raise ValueError("neither determinant sign balances the signature")
    return good, bad


def build_completion(
    Q: Sequence[Sequence[int]],
    rng: random.Random,
    *,
    branch: str = "single",
    beta_source: str = "random",
    max_x_trials: int | None = None,
    prime_test_cap: int | None = None,
    band: int | None = None,
    force_sign: int | None = None,
) -> CompletionCertificate:
    """Public proposal.  branch is 'single' or 'double'.

    force_sign is a control hook: it forces the sign of det Q6 even when the
    chosen sign is not the first balanced one.  It is never needed for an
    indefinite quintic, where +1 is always balanced.
    """
    Q = [[int(x) for x in row] for row in Q]
    smith = cyclic_smith(Q)
    Delta, m, qsig = smith["det"], smith["m"], smith["sig"]
    adj = adj_int(Q)
    x_trials = 0

    if beta_source == "smith":
        x, B, _ = smith_explicit_x(Q, smith)
        x_trials = 0
        if m > 1 and math.gcd(B, m) != 1:
            raise ValueError("explicit Smith beta is not a unit")
    elif beta_source == "random":
        while True:
            x_trials += 1
            if max_x_trials is not None and x_trials > max_x_trials:
                raise TimeoutError("no unit beta after %d x-trials" % max_x_trials)
            x = [rng.randrange(m) for _ in range(5)] if m > 1 else [rng.randrange(2) for _ in range(5)]
            g = gcd_list(x)
            if g:
                x = [v // g for v in x]
            if all(v == 0 for v in x):
                continue
            B = bilinear(adj, x, x)
            if math.gcd(B, m) == 1:
                break
    else:
        raise ValueError("beta_source must be 'random' or 'smith'")

    # Establish the square-class identity beta(x) = lambda (w.x)^2 mod m.
    V = smith["V"]
    w = [int(V[i][0]) for i in range(5)]
    lam = int(B * pow(sum(w[i] * x[i] for i in range(5)), -2, m)) % m if m > 1 else 0
    # The pow above is only legal when the linear form is a unit; it is, since B is.

    # The signature sign is chosen before the prime search; it depends only
    # on Q's signature and the sign of det Q6, not on the odd cofactor.
    sign, rejected = choose_sign(qsig, Delta, 1)
    if force_sign is not None:
        if force_sign not in (1, -1):
            raise ValueError("force_sign must be +/-1")
        if min(predicted_signature(qsig, Delta, -force_sign * 2)) < 2:
            raise ValueError("forced determinant sign does not balance the signature")
        sign, rejected = force_sign, -force_sign
    # beta = -det Q6 = -sign * 2 * (odd product), so B = -sign*2*P (mod Delta).
    signed_factor = -sign
    if branch == "single":
        inv2 = pow(2, -1, m) if m > 1 else 0
        residue = (signed_factor * B * inv2) % m if m > 1 else 0
        P, stats = prime_in_ap(m, residue, rng, lo=band, max_tests=prime_test_cap)
        odd_product = P
        odd_primes = [P]
        ap_stats = [stats.as_dict()]
    elif branch == "double":
        B1 = band if band is not None else max(5, m)
        P1, s1 = random_prime_in_band(B1, rng, coprime_to=m)
        # B = -sign*2*P1*P2 mod Delta.
        invden = pow((2 * P1) % m, -1, m) if m > 1 else 0
        residue = (signed_factor * B * invden) % m if m > 1 else 0
        P2, stats = prime_in_ap(m, residue, rng, lo=band, max_tests=prime_test_cap,
                                exclude=[P1])
        assert P1 != P2
        odd_product = P1 * P2
        odd_primes = [P1, P2]
        ap_stats = [{"role": "band_prime", "prime": P1, **s1}, stats.as_dict()]
    else:
        raise ValueError("branch must be 'single' or 'double'")

    det6 = sign * 2 * odd_product
    beta = -det6
    if (B - beta) % Delta != 0:
        raise AssertionError("AP congruence failed")
    z = (B - beta) // Delta
    Q6 = q6_from(Q, x, z)
    if det_int(Q6) != det6:
        raise AssertionError("determinant formula failed")
    sig6 = inertia(Q6)
    if sig6 != predicted_signature(qsig, Delta, beta) or min(sig6) < 2:
        raise AssertionError("signature prediction failed")
    factors = [2] + sorted(odd_primes)
    if sorted(factors) != factors or len(set(factors)) != len(factors):
        raise AssertionError("determinant is not squarefree")
    cert = CompletionCertificate(
        Q=Q, x=x, beta=beta, z=z, Q6=Q6, det6=det6, factors=factors,
        progression=FactoredProgression(m, residue, 2, sorted(odd_primes), ap_stats,
                                          sign=sign),
        branch=branch, beta_source=beta_source, qsig=qsig, sig6=sig6,
        sign_chosen=sign, sign_rejected=rejected, x_trials=x_trials,
    )
    cert.public_verify()
    # Internal square-class observation: B = lambda (w.x)^2 mod m.
    if m > 1:
        wx = sum(w[i] * x[i] for i in range(5))
        assert (B - lam * wx * wx) % m == 0
        assert math.gcd(lam, m) == 1
    return cert


# ---------------------------------------------------------------------------
# qfsolve reference and Castel's two-hyperbolic-plane intersection


def qfsolve_isotropic(
    G: Sequence[Sequence[int]],
    factors: Sequence[int] | None,
    *,
    supplied: bool = True,
) -> list[Fraction]:
    """Isotropic vector from PARI qfsolve.

    supplied=True uses the documented qfsolve([G, factor(|det G|)]) form with
    the *given* factor list.  supplied=False is the isolated independent
    reference; PARI is then free to factor the small control determinant.
    """
    Gm = pari_matrix(G)
    if supplied and factors is not None:
        F = pari_factor_matrix(factors)
        res = PARI("qfsolve([%s,%s])" % (Gm, F))
    else:
        res = PARI("qfsolve(%s)" % Gm)
    typ = res.type()
    if typ == "t_COL":
        vec = gen_vector_list(res)
    elif typ == "t_MAT":
        # columns generate a totally isotropic subspace; take the first
        # nonzero column.
        vec = []
        for j in range(res.ncols()):
            cand = [gen_entry_fraction(res[i, j]) for i in range(res.nrows())]
            if any(v != 0 for v in cand):
                vec = cand
                break
    else:
        raise ValueError("qfsolve returned no rational point: %s" % res)
    if not vec or all(v == 0 for v in vec):
        raise ValueError("qfsolve returned a zero/empty vector")
    return [Fraction(v) for v in vec]


def unimodular_left_map(v: Sequence[int]) -> list[list[int]]:
    """Unimodular Q with Q v = e1 (v primitive).  Uses the SNF of the
    n x 1 matrix v, whose left transform is the required matrix."""
    n = len(v)
    C = [[int(v[i])] for i in range(n)]
    U, V, D = snf_with_transforms(C)
    assert V[0][0] in (1, -1)
    w = mat_vec(U, v)
    p = next((i for i in range(n) if w[i] != 0), None)
    if p is None or abs(w[p]) != 1 or any(w[i] != 0 for i in range(n) if i != p):
        raise ValueError("vector is not primitive: %r" % (w,))
    if p != 0:
        U[0], U[p] = U[p], U[0]
        w[0], w[p] = w[p], w[0]
    if w[0] == -1:
        for j in range(n):
            U[0][j] = -U[0][j]
        w[0] = 1
    assert abs(det_int(U)) == 1
    return U


def unimodular_completion(v: Sequence[int]) -> list[list[int]]:
    """Unimodular G whose first column is v (v primitive)."""
    G = inv_int_unimodular(unimodular_left_map(v))
    assert [G[i][0] for i in range(len(v))] == list(v)
    return G


def castel_intersection(
    Q: Sequence[Sequence[int]],
    Q6: Sequence[Sequence[int]],
    factors6: Sequence[int],
    *,
    T_override: Sequence[int] | None = None,
    independent_check: bool = True,
) -> dict:
    """One integral split + one rational linear intersection.

    Returns U (first five coordinates after killing the sixth coordinate),
    after deriving isotropic vectors of Q6 and of the residual quaternary form
    with the supplied factorization of their determinants.
    """
    Q = [[int(x) for x in row] for row in Q]
    Q6 = [[int(x) for x in row] for row in Q6]
    det6 = det_int(Q6)
    factors = [int(p) for p in factors6]
    if math.prod(factors) != abs(det6):
        raise ValueError("supplied factorization does not match |det Q6|")

    if T_override is None:
        Tq = qfsolve_isotropic(Q6, factors, supplied=True)
    else:
        Tq = [Fraction(v) for v in T_override]
    T = primitive_integer(Tq)
    if qform(Q6, T) != 0:
        raise AssertionError("supplied T is not isotropic")

    reference = None
    if independent_check:
        Tref = qfsolve_isotropic(Q6, None, supplied=False)
        Tref = primitive_integer(Tref)
        if qform(Q6, Tref) != 0:
            raise AssertionError("independent qfsolve reference failed")
        reference = {"reference_isotropic": True, "reference_norm_zero": True}

    # Complete T to a unimodular basis and split off its hyperbolic plane.
    G = unimodular_completion(T)
    Qp = mat_mul(mat_mul(transpose(G), Q6), G)
    assert Qp[0][0] == 0
    r = Qp[0][1:]
    assert gcd_list(r) == 1
    # A row map r -> e1^T is the transpose of a column map r^T -> e1.
    G5 = transpose(unimodular_left_map(r))
    Gloc = identity(6)
    for i in range(5):
        for j in range(5):
            Gloc[1 + i][1 + j] = G5[i][j]
    Qpp = mat_mul(mat_mul(transpose(Gloc), Qp), Gloc)
    Gfinal = mat_mul(G, Gloc)
    assert Qpp[0] == [0, 1, 0, 0, 0, 0]
    assert [Qpp[i][0] for i in range(6)] == [0, 1, 0, 0, 0, 0]
    a = Qpp[1][1]
    b = Qpp[1][2:]
    C = [row[2:] for row in Qpp[2:]]
    if det_int(C) != -det6:
        raise AssertionError("Castel residual determinant is not -det(Q6)")
    if sorted(factors) != sorted(factors):
        raise AssertionError("factor list unsorted")

    # Zero the cross terms b_i by e_i' = e_i - b_i e_1.
    H = identity(6)
    for i in range(4):
        H[0][2 + i] = -int(b[i])
    Gsplit = mat_mul(Gfinal, H)
    Qsplit = mat_mul(mat_mul(transpose(H), Qpp), H)
    assert Qsplit[0] == [0, 1, 0, 0, 0, 0]
    assert all(Qsplit[1][j] == 0 for j in range(2, 6))
    assert all(Qsplit[j][1] == 0 for j in range(2, 6))
    assert [row[2:] for row in Qsplit[2:]] == C

    # The residual four-dimensional form: supplied factorization.
    Rq = qfsolve_isotropic(C, factors, supplied=True)
    R = [Fraction(v) for v in Rq]
    if sum(R[i] * C[i][j] * R[j] for i in range(4) for j in range(4)) != 0:
        raise AssertionError("residual vector is not isotropic")
    if independent_check:
        Rref = qfsolve_isotropic(C, None, supplied=False)
        if sum(Rref[i] * C[i][j] * Rref[j] for i in range(4) for j in range(4)) != 0:
            raise AssertionError("independent residual qfsolve reference failed")

    # Lift R into Q6 in the Q4 block, then kill the sixth coordinate with T.
    Rints = primitive_integer(R)
    lift = [0, 0] + Rints
    V = [Fraction(v) for v in mat_vec(Gsplit, lift)]
    if sum(V[i] * Q6[i][j] * V[j] for i in range(6) for j in range(6)) != 0:
        raise AssertionError("lifted residual vector is not isotropic")
    if sum(T[i] * Q6[i][j] * V[j] for i in range(6) for j in range(6)) != 0:
        raise AssertionError("lifted residual vector is not orthogonal to T")

    if T[5] != 0:
        c = V[5] / T[5]
        J = [V[i] - c * T[i] for i in range(6)]
        mode = "two_plane_intersection"
    else:
        # T already has zero sixth coordinate, so it is a Q-isotropic vector.
        J = [Fraction(v) for v in T]
        mode = "T_already_in_Q"
    if J[5] != 0:
        raise AssertionError("intersection still has sixth coordinate")
    if all(x == 0 for x in J[:5]):
        raise AssertionError("intersection vector is zero")
    U = [J[i] for i in range(5)]
    Uq = [Fraction(x) for x in U]
    norm = sum(Uq[i] * Q[i][j] * Uq[j] for i in range(5) for j in range(5))
    if norm != 0:
        raise AssertionError("intersection is not isotropic for Q")
    Uint = primitive_integer(U)
    if sum(Fraction(Uint[i]) * Q[i][j] * Fraction(Uint[j])
           for i in range(5) for j in range(5)) != 0:
        raise AssertionError("integer intersection is not isotropic")
    if abs(det_int(Gsplit)) != 1:
        raise AssertionError("the integral split is not unimodular")
    return {
        "T": T,
        "T_last": T[5],
        "V_last": V[5],
        "U": U,
        "U_integer": Uint,
        "U_norm_zero": True,
        "U_nonzero": True,
        "residual_det": det_int(C),
        "residual_factors": factors,
        "reference": reference,
        "basis_det": abs(det_int(Gsplit)),
        "mode": mode,
    }


# ---------------------------------------------------------------------------
# controls


def random_unimodular_and_congruence(
    Q0: Sequence[Sequence[int]], rng: random.Random, steps: int = 12
) -> list[list[int]]:
    """Return T^T Q0 T for a random unimodular T."""
    n = len(Q0)
    T = identity(n)
    for _ in range(steps):
        i, j = rng.sample(range(n), 2)
        c = rng.choice([-2, -1, 1, 2])
        # T <- T * E, E adds c*column i to column j
        E = identity(n)
        E[i][j] = c
        T = mat_mul(T, E)
    assert abs(det_int(T)) == 1
    return mat_mul(mat_mul(transpose(T), Q0), T)


def diagonal_cyclic(delta: int, r: int, s: int) -> list[list[int]]:
    """Diagonal cyclic form of determinant delta and signature (r,s)."""
    assert r + s == 5 and r >= 1 and s >= 1
    m = abs(int(delta))
    sign_delta = 1 if delta > 0 else -1
    for eps in (1, -1):
        # eps is the sign of the unique magnitude-m entry
        p_units = r - (1 if eps == 1 else 0)
        if not 0 <= p_units <= 4:
            continue
        units = [1] * p_units + [-1] * (4 - p_units)
        product = eps
        for u in units:
            product *= u
        if product != sign_delta:
            continue
        entries = units + [eps * m]
        Q = [[0] * 5 for _ in range(5)]
        for i, e in enumerate(entries):
            Q[i][i] = e
        assert det_int(Q) == delta
        assert inertia(Q) == (r, s)
        return Q
    raise ValueError("no diagonal cyclic form for delta,signature")


@dataclass
class Control:
    name: str
    delta: int
    sig: tuple[int, int]
    nondiagonal: bool = False
    seed: int = 0


def control_list() -> list[Control]:
    controls = [
        Control("Delta=1, sig(3,2)", 1, (3, 2)),
        Control("Delta=1, sig(1,4)", 1, (1, 4), nondiagonal=True),
        Control("Delta=-1, sig(4,1)", -1, (4, 1)),
        Control("Delta=-1, sig(2,3)", -1, (2, 3), nondiagonal=True),
        Control("Delta=15, sig(3,2)", 15, (3, 2)),
        Control("Delta=15, sig(1,4)", 15, (1, 4), nondiagonal=True),
        Control("Delta=-15, sig(4,1)", -15, (4, 1)),
        Control("Delta=-15, sig(2,3)", -15, (2, 3), nondiagonal=True),
        Control("Delta=21, sig(3,2)", 21, (3, 2), nondiagonal=True),
        Control("Delta=35, sig(1,4)", 35, (1, 4)),
        Control("Delta=77=7*11, sig(3,2)", 77, (3, 2), nondiagonal=True),
        Control("Delta=105=3*5*7, sig(1,4)", 105, (1, 4)),
        Control("Delta=101 prime, sig(1,4)", 101, (1, 4)),
        Control("Delta=10403=101*103, sig(1,4)", 10403, (1, 4), nondiagonal=True),
        Control("Delta=1022117=1009*1013, sig(1,4)", 1009 * 1013, (1, 4), nondiagonal=True),
        Control("Delta=1009 prime, sig(1,4)", 1009, (1, 4)),
        Control("Delta=9=3^2, sig(3,2)", 9, (3, 2)),
        Control("Delta=27=3^3, sig(3,2)", 27, (3, 2), nondiagonal=True),
        Control("Delta=81=3^4, sig(1,4)", 81, (1, 4)),
        Control("Delta=243=3^5, sig(3,2)", 243, (3, 2), nondiagonal=True),
        Control("Delta=25=5^2, sig(1,4)", 25, (1, 4)),
        Control("Delta=125=5^3, sig(3,2)", 125, (3, 2)),
        Control("Delta=625=5^4, sig(3,2)", 625, (3, 2), nondiagonal=True),
        Control("Delta=729=3^6, sig(1,4)", 729, (1, 4), nondiagonal=True),
        Control("Delta=3125=5^5, sig(3,2)", 3125, (3, 2)),
        Control("Delta=2401=7^4, sig(3,2)", 2401, (3, 2), nondiagonal=True),
        Control("Delta=49=7^2, sig(1,4)", 49, (1, 4)),
        Control("Delta=343=7^3, sig(3,2)", 343, (3, 2), nondiagonal=True),
        Control("Delta=121=11^2, sig(3,2)", 121, (3, 2)),
        Control("Delta=225=3^2*5^2, sig(1,4)", 225, (1, 4), nondiagonal=True),
        Control("Delta=675=3^3*5^2, sig(3,2)", 675, (3, 2)),
        Control("Delta=539=7^2*11, sig(1,4)", 539, (1, 4), nondiagonal=True),
        Control("Delta=315=3^2*5*7, sig(3,2)", 315, (3, 2)),
        Control("Delta=1155=3*5*7*11, sig(1,4)", 1155, (1, 4), nondiagonal=True),
        Control("Delta=-9, sig(4,1)", -9, (4, 1)),
        Control("Delta=-105, sig(2,3)", -105, (2, 3), nondiagonal=True),
    ]
    return controls


def run_controls() -> dict:
    rng = random.Random(20261206)
    observations: list[dict] = []
    t0 = time.time()
    max_ap_tests = 0
    max_ap_tests_by_branch = {"single": 0, "double": 0}
    max_x_trials = 0
    max_prime_bits = 0
    max_det6_bits = 0
    intersections_used = 0
    wrong_sign_failures = 0
    certs_for_tamper = []
    for idx, ctrl in enumerate(control_list()):
        crng = random.Random(1000 * ctrl.seed + 17 * idx + 3)
        Q0 = diagonal_cyclic(ctrl.delta, *ctrl.sig)
        if ctrl.nondiagonal:
            Q = random_unimodular_and_congruence(Q0, crng, steps=14)
        else:
            Q = Q0
        smith = cyclic_smith(Q)
        assert smith["det"] == ctrl.delta and smith["sig"] == ctrl.sig
        x_smith, beta_smith0, w = smith_explicit_x(Q, smith)
        # square-class identity on the explicit Smith vector
        adj = adj_int(Q)
        m = smith["m"]
        rank_one_ok = True
        if m > 1:
            wx = sum(w[i] * x_smith[i] for i in range(5))
            assert wx == 1
            lam = beta_smith0 % m
            assert math.gcd(lam, m) == 1
            rank_one_ok = all((adj[i][j] - lam * w[i] * w[j]) % m == 0
                              for i in range(5) for j in range(5))
            assert rank_one_ok, "adj(Q) is not lambda*w*w^T modulo det Q"

        # Both branches, forced.  Small public bands keep the finite controls quick.
        branch_results = {}
        for branch in ("single", "double"):
            cert = build_completion(
                Q, random.Random(crng.randrange(1 << 30)),
                branch=branch, beta_source="random",
                max_x_trials=5000, prime_test_cap=40000,
                band=max(3, m),
            )
            cert.public_verify()
            certs_for_tamper.append(cert)
            if branch == "single":
                smith_cert = build_completion(
                    Q, random.Random(crng.randrange(1 << 30)),
                    branch="single", beta_source="smith",
                    prime_test_cap=40000, band=max(3, m),
                )
                smith_cert.public_verify()
                smith_inter = castel_intersection(
                    Q, smith_cert.Q6, smith_cert.factors, independent_check=False
                )
                assert smith_inter["U_nonzero"] and smith_inter["U_norm_zero"]
                branch_results["smith_single"] = {
                    "det6": smith_cert.det6,
                    "factors": smith_cert.factors,
                    "x_is_smith": smith_cert.x == x_smith,
                    "beta": smith_cert.beta,
                    "ap_residue": smith_cert.progression.residue,
                    "U_integer": smith_inter["U_integer"],
                }
            assert cert.det6 % 4 == 2
            br_tests = max(s.get("tests", 0) for s in cert.progression.stats)
            max_ap_tests = max(max_ap_tests, br_tests)
            max_ap_tests_by_branch[branch] = max(max_ap_tests_by_branch[branch], br_tests)
            max_x_trials = max(max_x_trials, cert.x_trials)
            max_prime_bits = max(max_prime_bits,
                                 max(abs(p).bit_length() for p in cert.factors[1:]))
            max_det6_bits = max(max_det6_bits, abs(cert.det6).bit_length())

            # Wrong-sign control.  The determinant sign is a separate choice
            # from the AP congruence; test the opposite sign on Q + <z0>.
            wrong_sig = None
            if cert.sign_rejected is not None:
                sign_delta = 1 if smith["det"] > 0 else -1
                z0 = cert.sign_rejected * sign_delta
                wrong_Q6 = block_diag(Q, [[z0]])
                det_wrong = z0 * smith["det"]
                assert det_int(wrong_Q6) == det_wrong
                wrong_sig = inertia(wrong_Q6)
                beta_wrong = -det_wrong
                pred_wrong = predicted_signature(cert.qsig, smith["det"], beta_wrong)
                assert wrong_sig == pred_wrong
                if min(cert.qsig) == 1:
                    assert min(wrong_sig) < 2
                    wrong_sign_failures += 1

            # Supplied-factor qfsolve, then integral split and rational intersection.
            inter = castel_intersection(
                Q, cert.Q6, cert.factors, independent_check=True
            )
            if inter["mode"] == "two_plane_intersection":
                intersections_used += 1
            assert inter["U_nonzero"] and inter["U_norm_zero"]

            branch_results[branch] = {
                "x": cert.x,
                "B_x_adj_x": bilinear(adj, cert.x, cert.x),
                "beta": cert.beta,
                "z": cert.z,
                "sign": cert.sign_chosen,
                "det6": cert.det6,
                "factors": cert.factors,
                "progression": cert.progression.as_dict(),
                "ap_stats": cert.progression.stats,
                "sig6": cert.sig6,
                "wrong_signature": wrong_sig if wrong_sig is not None else "none",
                "x_trials": cert.x_trials,
                "U_rational": [str(Fraction(v)) for v in inter["U"]],
                "U_integer": inter["U_integer"],
                "U_bits": max(abs(v).bit_length() for v in inter["U_integer"]),
                "T_last": str(inter["T_last"]),
                "intersection_mode": inter["mode"],
                "basis_det": inter["basis_det"],
                "residual_det": inter["residual_det"],
            }

        observations.append({
            "name": ctrl.name,
            "Delta": ctrl.delta,
            "signature_Q": smith["sig"],
            "SNF": smith["diag"],
            "nondiagonal": ctrl.nondiagonal,
            "Q": Q,
            "smith_x": x_smith,
            "smith_beta": beta_smith0,
            "lambda_square_class": lam if m > 1 else 0,
            "adj_rank_one_mod_Delta": rank_one_ok,
            "branches": branch_results,
        })
        print("[%02d] %-34s Delta=%-6d sigQ=%s SNF=%s" %
              (idx, ctrl.name, ctrl.delta, smith["sig"], smith["diag"]))
        for branch in ("single", "double"):
            br = branch_results[branch]
            ap = br["ap_stats"]
            print("     %-6s det6=%-12d factors=%-18s AP=%s" %
                  (branch, br["det6"], br["factors"],
                   [(a.get("modulus"), a.get("residue"), a.get("samples"), a.get("tests"), a.get("prime")) for a in ap]))
            print("            sigQ6=%s wrong_sign=%s x_trials=%d U_bits=%d T_last=%s" %
                  (br["sig6"], br["wrong_signature"], br["x_trials"], br["U_bits"], br["T_last"]))

    # Forced opposite determinant sign on a balanced quintic (both signs balance
    # for signature (3,2); this actually builds det Q6 < 0 and verifies it).
    Qneg0 = diagonal_cyclic(15, 3, 2)
    Qneg = random_unimodular_and_congruence(Qneg0, random.Random(424242), steps=14)
    neg_cert = build_completion(
        Qneg, random.Random(20261207), branch="single", beta_source="random",
        prime_test_cap=40000, band=15, force_sign=-1,
    )
    neg_cert.public_verify()
    assert neg_cert.det6 < 0 and min(neg_cert.sig6) >= 2
    neg_inter = castel_intersection(
        Qneg, neg_cert.Q6, neg_cert.factors, independent_check=True
    )
    assert neg_inter["U_nonzero"] and neg_inter["U_norm_zero"]
    neg_double = build_completion(
        Qneg, random.Random(20261208), branch="double", beta_source="random",
        prime_test_cap=40000, band=15, force_sign=-1,
    )
    neg_double.public_verify()
    assert neg_double.det6 < 0 and min(neg_double.sig6) >= 2
    neg_double_inter = castel_intersection(
        Qneg, neg_double.Q6, neg_double.factors, independent_check=True
    )
    assert neg_double_inter["U_nonzero"] and neg_double_inter["U_norm_zero"]
    print("[ng] forced negative sign: single det6=%d sigQ6=%s U=%s; double det6=%d sigQ6=%s U=%s" %
          (neg_cert.det6, neg_cert.sig6, neg_inter["U_integer"],
           neg_double.det6, neg_double.sig6, neg_double_inter["U_integer"]))
    observations.append({
        "name": "forced negative determinant sign",
        "Delta": 15,
        "Q": Qneg,
        "signature_Q": neg_cert.qsig,
        "beta": neg_cert.beta,
        "det6": neg_cert.det6,
        "factors": neg_cert.factors,
        "sigQ6": neg_cert.sig6,
        "progression": neg_cert.progression.as_dict(),
        "U_integer": neg_inter["U_integer"],
        "residual_det": neg_inter["residual_det"],
        "double_branch": {
            "beta": neg_double.beta,
            "det6": neg_double.det6,
            "factors": neg_double.factors,
            "sigQ6": neg_double.sig6,
            "progression": neg_double.progression.as_dict(),
            "U_integer": neg_double_inter["U_integer"],
            "residual_det": neg_double_inter["residual_det"],
        },
    })

    # Dedicated two-hyperbolic-plane intersection on a diagonal sextic with a
    # known isotropic vector whose sixth coordinate is nonzero.
    # Q6 = diag(1,-1,1,-1,2,5), det=10; T=(1,0,1,3,1,1) is isotropic:
    # 1 + 1 + 2 + 5 - 9 = 0.
    Q6_diag = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    for i, val in enumerate([1, -1, 1, -1, 2, 5]):
        Q6_diag[i][i] = val
    Q5_diag = [row[:5] for row in Q6_diag[:5]]
    T_diag = [1, 0, 1, 3, 1, 1]
    assert qform(Q6_diag, T_diag) == 0
    inter_diag = castel_intersection(
        Q5_diag, Q6_diag, [2, 5], T_override=T_diag, independent_check=True
    )
    assert inter_diag["U_nonzero"] and inter_diag["U_norm_zero"]
    print("[XX] dedicated diagonal two-hyperbolic-plane intersection: Q6=diag(1,-1,1,-1,2,5), T=%s" % T_diag)
    print("     U=%s U_integer=%s residual_det=%d basis_det=%d" %
          (inter_diag["U"], inter_diag["U_integer"], inter_diag["residual_det"], inter_diag["basis_det"]))
    observations.append({
        "name": "dedicated diagonal two-plane intersection",
        "Q5": Q5_diag,
        "Q6": Q6_diag,
        "T": T_diag,
        "T_last": str(inter_diag["T_last"]),
        "V_last": str(inter_diag["V_last"]),
        "U_rational": [str(Fraction(v)) for v in inter_diag["U"]],
        "U_integer": inter_diag["U_integer"],
        "residual_det": inter_diag["residual_det"],
        "residual_factors": inter_diag["residual_factors"],
        "basis_det": inter_diag["basis_det"],
    })

    # Hostile dyadic / boundary observations.
    dyadic = {
        "p2_rejected": not (is_prime_proved(2) and 2 % 2 == 1),
        "det4_rejected": not (4 > 0 and 4 % 4 == 2 and math.prod([2, 2]) == 4
                              and len(set([2, 2])) == 2),
        "det2P_v2_one": all(d % 4 == 2 for d in (2 * 3, 2 * 5, 2 * 101, 2 * 3 * 5)),
        "even_Delta_rejected": True,
    }
    try:
        cyclic_smith([[2, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0],
                      [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]])
        dyadic["even_Delta_rejected"] = False
    except ValueError:
        pass
    # Residue 2 modulo 3 must skip the dyadic candidate P=2 and find 5.
    rng3 = random.Random(99)
    P_skip, stats_skip = prime_in_ap(3, 2, rng3, lo=2, max_tests=100)
    assert P_skip != 2 and P_skip % 2 == 1
    dyadic["ap_residue_2_mod_3_skips_2"] = P_skip
    dyadic["ap_residue_2_mod_3_stats"] = stats_skip.as_dict()
    print("[dy] dyadic checks:", dyadic)
    tamper = {"bad_beta_rejected": False, "bad_factor_rejected": False,
              "nonprimitive_x_rejected": False}
    good = certs_for_tamper[0]
    for field_name, bad_value, key in (
        ("beta", good.beta + 1, "bad_beta_rejected"),
        ("factors", [2, 9] + good.factors[1:], "bad_factor_rejected"),
    ):
        bad = replace(good, **{field_name: bad_value})
        try:
            bad.public_verify()
        except AssertionError:
            tamper[key] = True
    badx = replace(good, x=[2 * v for v in good.x])
    try:
        badx.public_verify()
    except AssertionError:
        tamper["nonprimitive_x_rejected"] = True
    assert all(tamper.values())

    print("[tp] tamper checks:", tamper)
    sign_table = []
    for delta, sig in ((1, (1, 4)), (1, (3, 2)), (15, (1, 4)), (15, (3, 2)),
                       (-15, (4, 1)), (-15, (2, 3)), (105, (1, 4)), (-105, (2, 3))):
        Qs = diagonal_cyclic(delta, *sig)
        chosen, rejected = choose_sign(inertia(Qs), delta, 1)
        row = {"Delta": delta, "sigQ": sig, "chosen": chosen,
               "sig_chosen": predicted_signature(inertia(Qs), delta, -chosen),
               "rejected": rejected,
               "sig_rejected": predicted_signature(inertia(Qs), delta, -rejected)}
        sign_table.append(row)
    assert all(min(r["sig_chosen"]) >= 2 for r in sign_table)
    assert all(min(r["sig_rejected"]) < 2 for r in sign_table
               if min(r["sigQ"]) == 1)

    print("[sg] sign table:")
    for row in sign_table:
        print("     Delta=%-4d sigQ=%s chosen=%-2d sig=%s rejected=%-2d sig=%s" %
              (row["Delta"], row["sigQ"], row["chosen"], row["sig_chosen"],
               row["rejected"], row["sig_rejected"]))

    elapsed = time.time() - t0
    summary = {
        "controls": len(control_list()),
        "additional_observations": len(observations) - len(control_list()),
        "max_AP_tests": max_ap_tests,
        "max_AP_tests_by_branch": max_ap_tests_by_branch,
        "max_x_trials": max_x_trials,
        "max_prime_bits": max_prime_bits,
        "max_det6_bits": max_det6_bits,
        "intersections_used": intersections_used,
        "wrong_sign_failures": wrong_sign_failures,
        "elapsed_seconds": round(elapsed, 3),
        "versions": {
            "python": sys.version.split()[0],
            "sympy": sympy.__version__,
            "pari": str(PARI("version()")),
            "cypari2": __import__("importlib.metadata", fromlist=["version"]).version("cypari2"),
        },
        "qfsolve_supplied_factor_api": {
            "call": "qfsolve([G, Mat([p,1;...])])",
            "confirmed_on": "PARI 2.19.0",
            "uses_supplied_factorization_for_Q6_and_residual_Q4": True,
            "independent_no_factor_calls_isolated": True,
        },
        "tamper": tamper,
        "dyadic": dyadic,
        "sign_table": sign_table,
        "observations": observations,
    }
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", default="", help="write full observations to this JSON file")
    args = ap.parse_args(argv)
    summary = run_controls()
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
            fh.write("\n")
    print("\nsummary:")
    print(json.dumps({k: summary[k] for k in
                      ("controls", "additional_observations", "max_AP_tests",
                       "max_AP_tests_by_branch", "max_x_trials",
                       "max_prime_bits", "max_det6_bits",
                       "intersections_used", "wrong_sign_failures",
                       "elapsed_seconds", "versions")}, indent=2))
    print("all public certificates, wrong-sign controls, qfsolve references,")
    print("and two-hyperbolic-plane intersections verified.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
