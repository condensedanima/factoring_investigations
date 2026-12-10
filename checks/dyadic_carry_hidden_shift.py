#!/usr/bin/env python3
"""Dyadic hidden translation with a one-sided low-degree label.

CPython 3, standard library only.  This is an evaluation-oracle check for the
ordinary cyclic hidden-translation problem over Z/2^n with integer addition
throughout.  The setting is motivated by claims/short-log-tapered-dihedral-
states.md; this script is standalone and supersedes no claim.

Problem
-------
Oracles f,g: Z/2^n -> F_2^k (returned as packed bit masks) satisfy

    g(x) = f(x + s mod 2^n)     for all x,

for an unknown s.  The one-sided promise is: every Boolean coordinate of f,
written in the standard binary variables x_0,...,x_{n-1}, has degree at most
d.  No degree bound is assumed for g; integer carries can make its Boolean
degree as large as n-1 (checks below exhibit this).  Noise is out of scope:
both oracles are exact.

The shift is determined exactly modulo the minimal period 2^h of f, and the
solver returns (s mod 2^h, h).  Here h=0 for constant f, otherwise h=b+1
where b is the highest input bit on which any output coordinate of f depends.

Algorithm
---------
1. (Top essential bit.)  For j=n-1,...,0 test the Boolean derivative
   D_j f(x)=f(x) xor f(x xor 2^j).  If bit j is essential then D_j f is a
   nonzero vector function of degree at most d-1, hence it is nonzero on at
   least a 2^{1-d} fraction of inputs; sampling x detects it with that
   probability.  If no j is essential, f is constant and h=0.
2. (Parity recursion, d>=2.)  Put b at the top essential bit and define
   f1(x)=f(x+2^b) xor f(x), g1(x)=g(x+2^b) xor g(x) on Z/2^b.  Since f is
   2^{b+1}-periodic, f1 is the Boolean derivative D_b f; g1(x)=f1(x+s).
   Recursing with degree d-1 gives t=s mod 2^h, where h is the period
   exponent of f1.  Choose v<2^h with c=f1(v)!=0 (expected 2^{d-1} trials,
   using the same support bound).  For m=b-h, slice
        P(y)=f(2^h y+v),  Q(y)=g(2^h y+v-t),   y in Z/2^{m+1}.
   Then P(y)=A(y mod 2^m) xor c*bit_m(y) and Q(y)=P(y+sigma), where
   sigma=(s-t)/2^h mod 2^{m+1}.
3. (Slice recursion.)  If m=0, compare Q(0) with P(0),P(1).  Otherwise
   P2(y)=P(y+2^{m-1}) xor P(y) equals
        D_{m-1} A(y mod 2^{m-1}) xor c*bit_{m-1}(y),
   a degree<=d-1 function on m bits with full period 2^m.  Recursing on
   (P2,Q2) at degree d-1 recovers sigma mod 2^m, i.e. all bits of sigma but
   its top bit.  That top bit is fixed by comparing Q(0) with P(sigma0) and
   P(sigma0+2^m), which differ by c!=0.  Return t+2^h sigma and h_out=b+1.
4. (d=1, affine case.)  f(x)=e xor sum_i a_i x_i (packed vector coefficients).
   Learn e and all a_i in n+1 queries and let b=max{i:a_i!=0}.  If b=0 then
   f depends only on x_0, and g(0)=f(s mod 2).  For b>=1, carries give the
   quarter-period identity
        R(x)=g(x+2^{b-1}) xor g(x) xor a_{b-1}
            = a_b * bit_{b-1}((x+s) mod 2^b).
   R is a half-duty square wave with values 0 and c=a_b.  Binary search on
   [0,2^{b-1}] (endpoint values are complementary) finds a boundary and its
   direction, giving s mod 2^b.  The top bit is fixed by comparing g(0)=f(s)
   with f(s0) and f(s0+2^b).  Return (s mod 2^{b+1}, b+1).

Oracle complexity for fixed d is O(n d 2^d log(1/delta)) evaluations: at each
recursion depth the two subproblems' domain lengths sum to at most twice the
parent's, and each bit test uses O(2^d log(1/delta)) samples.  The recursion
depth is at most d, and no truth table or domain enumeration is used.

Recorded checks (all reproducible; see main()):
  * exhaustive small-n brute force against a minimal-period reference;
  * constants, n=0, d=0, and h=0 (constant derivative) branches;
  * single-bit labels x_b with large b, h=0 and m=b;
  * adversarial integer-carry shifts where g has Boolean degree n-1 while
    d is 1 or 2, and the exact quarter-period square-wave identity;
  * nested slice instances with m>0 at every level for d=2,3,4;
  * large n (up to 64) and d=2,3,4 using callables only, with query counts
    far below 2^n and deterministic period witnesses;
  * repeated solver seeds on the same instance to confirm randomized
    reproducibility.

No noise model is analyzed or tested.
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import random
import sys
import time

__version__ = "1.0"
DEFAULT_SEED = 20261206


class SolverFailure(RuntimeError):
    """A randomized promise check failed.

    With the default log_fail=50 each per-bit derivative test has failure
    probability e^-50, and each nonzero-value search has failure e^-200, so a
    SolverFailure on a promised instance is astronomically unlikely.
    """


class CountingOracle:
    """Wrap a callable and count the evaluations the solver makes."""

    __slots__ = ("fn", "name", "calls")

    def __init__(self, fn, name="oracle"):
        self.fn = fn
        self.name = name
        self.calls = 0

    def __call__(self, x):
        self.calls += 1
        return self.fn(x)


# --------------------------------------------------------------------------
# Solver
# --------------------------------------------------------------------------


class DyadicHiddenShiftSolver:
    """Randomized adaptive solver for g(x)=f(x+s mod 2^n).

    Oracle values are packed F_2^k vectors in Python ints; xor is vector xor.
    `log_fail` is a per-bit negative log failure probability for the random
    derivative tests (natural log; 50 means about e^-50 per bit).
    """

    def __init__(self, rng, log_fail=50.0):
        self.rng = rng
        self.log_fail = log_fail
        self.stats = {"b_tests": 0, "v_trials": 0, "slices": 0}

    # -- derivative search -------------------------------------------------

    def _top_essential_bit(self, f, n, d):
        """Highest input bit on which f depends, or -1 if f is constant.

        For an essential bit j the vector derivative f(x) xor f(x xor 2^j)
        is a nonzero function of degree <= d-1, so it is nonzero on at least
        a 2^{1-d} fraction of inputs.  Inessential bits give the zero
        derivative exactly; there are no false positives.
        """
        samples = max(1, math.ceil((1 << (d - 1)) * self.log_fail))
        for j in range(n - 1, -1, -1):
            bit = 1 << j
            for _ in range(samples):
                x = self.rng.getrandbits(n)
                self.stats["b_tests"] += 1
                if f(x) != f(x ^ bit):
                    return j
        return -1

    # -- public entry ------------------------------------------------------

    def solve(self, f, g, n, d):
        """Return (s mod 2^h, h) for g(x)=f(x+s mod 2^n).

        n is the domain exponent and d the promised Boolean degree bound on f.
        """
        if n <= 0 or d <= 0:
            return (0, 0)
        if d == 1:
            return self._solve_affine(f, g, n)
        b = self._top_essential_bit(f, n, d)
        if b < 0:
            return (0, 0)
        return self._descend(f, g, n, d, b)

    # -- d >= 2 ------------------------------------------------------------

    def _descend(self, f, g, n, d, b):
        mask = (1 << b) - 1
        step = 1 << b

        def f1(x):
            x &= mask
            return f(x + step) ^ f(x)

        def g1(x):
            x &= mask
            return g(x + step) ^ g(x)

        t, h = self.solve(f1, g1, b, d - 1)
        if h > b:
            raise SolverFailure("recursive period exceeded its domain")

        # Choose v<2^h with c=f1(v)!=0.  f1 is nonzero of degree <= d-1
        # on Z/2^h, so its support has density at least 2^{1-d}.
        if h == 0:
            v = 0
            c = f1(0)
            if c == 0:
                raise SolverFailure("essential bit but constant zero derivative")
        else:
            v = None
            c = None
            limit = max(64, 4 * (1 << (d - 1)) * int(self.log_fail))
            for _ in range(limit):
                cand = self.rng.getrandbits(h)
                val = f1(cand)
                self.stats["v_trials"] += 1
                if val != 0:
                    v, c = cand, val
                    break
            if v is None:
                raise SolverFailure("failed to find a nonzero derivative value")

        m = b - h
        size = 1 << (m + 1)
        slice_mask = size - 1
        shift_h = 1 << h

        def P(y):
            y &= slice_mask
            return f(shift_h * y + v)

        def Q(y):
            y &= slice_mask
            return g((shift_h * y + v - t) % (1 << n))

        self.stats["slices"] += 1

        if m == 0:
            q0 = Q(0)
            p0 = P(0)
            p1 = P(1)
            if q0 == p0 and q0 != p1:
                sigma = 0
            elif q0 == p1 and q0 != p0:
                sigma = 1
            else:
                raise SolverFailure("m=0 comparison failed")
        else:
            half = 1 << (m - 1)
            mask2 = (1 << m) - 1

            def P2(y):
                y &= mask2
                return P(y + half) ^ P(y)

            def Q2(y):
                y &= mask2
                return Q(y + half) ^ Q(y)

            sigma0, h2 = self.solve(P2, Q2, m, d - 1)
            if h2 != m:
                raise SolverFailure(
                    "slice derivative lost full period: %d != %d" % (h2, m)
                )
            q0 = Q(0)
            p_lo = P(sigma0)
            p_hi = P(sigma0 + (1 << m))
            if q0 == p_lo and q0 != p_hi:
                sigma = sigma0
            elif q0 == p_hi and q0 != p_lo:
                sigma = sigma0 + (1 << m)
            else:
                raise SolverFailure("top slice-bit comparison failed")

        s_mod = t + shift_h * sigma
        h_out = b + 1
        if not 0 <= s_mod < (1 << h_out):
            raise SolverFailure("returned residue out of range")
        return s_mod, h_out

    # -- d == 1 ------------------------------------------------------------

    def _solve_affine(self, f, g, n):
        """Exact affine case: f(x)=e xor sum_i a_i x_i, integer shifted g."""
        e = f(0)
        coeff = [f(1 << i) ^ e for i in range(n)]

        b = -1
        for i in range(n - 1, -1, -1):
            if coeff[i]:
                b = i
                break
        if b < 0:
            return (0, 0)

        if b == 0:
            q0 = g(0)
            f0 = f(0)
            f1 = f(1)
            if q0 == f0 and q0 != f1:
                return (0, 1)
            if q0 == f1 and q0 != f0:
                return (1, 1)
            raise SolverFailure("affine b=0 comparison failed")

        c = coeff[b]
        a_prev = coeff[b - 1]
        half = 1 << (b - 1)

        def R(x):
            return g(x + half) ^ g(x) ^ a_prev

        lo = 0
        length = half
        r_lo = R(lo)
        if r_lo == R(lo + length):
            raise SolverFailure("degenerate quarter-period square wave")

        # Invariant: R(lo) != R(lo+length).  Halve the interval.
        while length > 1:
            new_length = length >> 1
            mid = lo + new_length
            r_mid = R(mid)
            if r_mid != r_lo:
                length = new_length
            else:
                lo = mid
                r_lo = r_mid
                length = new_length

        r_next = R(lo + 1)
        if r_lo == r_next:
            raise SolverFailure("square-wave boundary not bracketed")
        if r_lo == 0:
            # 0 -> c rising edge: lo+1+s = 2^{b-1} mod 2^b.
            s0 = (half - lo - 1) % (1 << b)
        else:
            if r_lo != c:
                raise SolverFailure("unexpected square-wave value")
            # c -> 0 falling edge: lo+1+s = 0 mod 2^b.
            s0 = (-lo - 1) % (1 << b)

        q0 = g(0)
        p_lo = f(s0)
        p_hi = f(s0 + (1 << b))
        if q0 == p_lo and q0 != p_hi:
            return (s0, b + 1)
        if q0 == p_hi and q0 != p_lo:
            return (s0 + (1 << b), b + 1)
        raise SolverFailure("affine top-bit comparison failed")


# --------------------------------------------------------------------------
# Test helpers
# --------------------------------------------------------------------------


def derive_seed(master, salt):
    """Deterministic 64-bit derivation; nested tuples are folded in order."""
    seed = int(master)
    stack = list(salt) if isinstance(salt, (tuple, list)) else [salt]
    while stack:
        part = stack.pop(0)
        if isinstance(part, (tuple, list)):
            stack = list(part) + stack
            continue
        if isinstance(part, str):
            part = int.from_bytes(part.encode("utf-8"), "little")
        seed = (seed * 1000003 + int(part) + 0x9E3779B9) & ((1 << 64) - 1)
    return seed


def truth_table(fn, n):
    return [fn(x) for x in range(1 << n)]


def minimal_period_exponent(table, n):
    """Smallest h with table[x]=table[(x+2^h) mod 2^n] for all x."""
    size = 1 << n
    for h in range(n + 1):
        period = 1 << h
        if all(table[x] == table[(x + period) % size] for x in range(size)):
            return h
    raise AssertionError("period 2^n should always hold")


def _popcount(x):
    return bin(x).count("1")


def anf_degree(table, n, k):
    """Exact Boolean ANF degree of a packed vector truth table.

    Returns the maximum coordinate degree, or -1 for the identically zero
    vector function.
    """
    size = 1 << n
    best = -1
    for coord in range(k):
        values = [(v >> coord) & 1 for v in table]
        # In-place Moebius transform over the subset lattice.
        for i in range(n):
            step = 1 << i
            for base in range(0, size, step << 1):
                for j in range(base, base + step):
                    values[j + step] ^= values[j]
        for mask, value in enumerate(values):
            if value:
                best = max(best, _popcount(mask))
    return best


def random_low_degree_label(n, d, k, rng, active, force_top_monomial=None):
    """Packed vector label: XOR of random monomials in bits < active.

    Each coordinate has degree <= d.  If force_top_monomial is given, the
    monomial 1<<force_top_monomial appears exactly once in coordinate 0 and
    is removed from the random terms first; this makes bit force_top_monomial
    essential, and, when force_top_monomial=active-1, makes it the top
    essential bit.
    """
    assert 1 <= active <= n
    coords = []
    for coord in range(k):
        terms = []
        for _ in range(rng.randint(1, 2 * d + 2)):
            degree = rng.randint(0, min(d, active))
            mask = 0
            for var in rng.sample(range(active), degree):
                mask |= 1 << var
            terms.append(mask)
        coords.append(terms)
    if force_top_monomial is not None:
        forced = 1 << force_top_monomial
        coords[0] = [t for t in coords[0] if t != forced] + [forced]

    def fn(x):
        out = 0
        for coord, terms in enumerate(coords):
            parity = 0
            for mask in terms:
                if (x & mask) == mask:
                    parity ^= 1
            out |= parity << coord
        return out

    return fn


def nested_label(n, widths, k, rng):
    """Structured label with controlled slice periods.

    widths is strictly decreasing.  At level i:
        F_i(x) = A_i(x mod 2^{w_{i+1}}) xor x_{w_i-1} F_{i+1}(x mod 2^{w_{i+1}})
    with A_i affine and every affine map having nonzero constant term.  The
    base F_last is affine with nonzero top coefficient.  Then F_i has exact
    Boolean degree i+1 (counting from the base) and period 2^{w_i}: it
    depends on bit w_i-1 and on no higher bit.  The final wrapper keeps x to
    widths[0] bits.
    """
    assert widths and all(w >= 1 for w in widths)
    assert all(widths[i] > widths[i + 1] for i in range(len(widths) - 1))
    assert widths[0] <= n

    def affine(width, force_top_nonzero):
        coeff = [rng.randrange(1 << k) for _ in range(width)]
        const = rng.randrange(1, 1 << k)  # nonzero vector, so F_i(0) != 0
        if force_top_nonzero:
            while coeff[-1] == 0:
                coeff[-1] = rng.randrange(1 << k)

        def fn(y):
            val = const
            for i, c in enumerate(coeff):
                if (y >> i) & 1:
                    val ^= c
            return val

        return fn

    funcs = [None] * len(widths)
    funcs[-1] = affine(widths[-1], True)

    for i in range(len(widths) - 2, -1, -1):
        A = affine(widths[i + 1], False)
        nxt = funcs[i + 1]
        top_bit = widths[i] - 1
        low_width = widths[i + 1]

        def F(x, A=A, nxt=nxt, top_bit=top_bit, low_width=low_width):
            low = x & ((1 << low_width) - 1)
            return A(low) ^ (nxt(low) if (x >> top_bit) & 1 else 0)

        funcs[i] = F

    top_mask = (1 << widths[0]) - 1
    f0 = funcs[0]

    def fn(x):
        return f0(x & top_mask)

    return fn


def run_solver_tables(F, G, n, d, seed):
    """Run the solver on truth-table oracles and return counters."""
    size = 1 << n
    fc = CountingOracle(lambda x: F[x % size], "f")
    gc = CountingOracle(lambda x: G[x % size], "g")
    solver = DyadicHiddenShiftSolver(random.Random(seed))
    s_mod, h = solver.solve(fc, gc, n, d)
    return s_mod, h, fc.calls, gc.calls, solver.stats


def _shift_table(table, n, s):
    size = 1 << n
    return [table[(x + s) % size] for x in range(size)]


# --------------------------------------------------------------------------
# Recorded checks
# --------------------------------------------------------------------------


def check_constant_labels(master, quick):
    ns = (0, 1, 2, 5, 16) if quick else (0, 1, 2, 5, 16, 40)
    ds = (0, 1, 2, 3, 4)
    constants = ((1, 0), (1, 1), (2, 2), (2, 3))
    cases = 0
    max_queries = 0
    for n in ns:
        for d in ds:
            for k, value in constants:
                if value >= (1 << k):
                    continue
                f = lambda x, value=value: value
                g = lambda x, value=value: value
                fc = CountingOracle(f, "f")
                gc = CountingOracle(g, "g")
                seed = derive_seed(master, ("constant", n, d, k, value))
                solver = DyadicHiddenShiftSolver(random.Random(seed))
                s_mod, h = solver.solve(fc, gc, n, d)
                assert (s_mod, h) == (0, 0), (n, d, k, value, s_mod, h)
                cases += 1
                max_queries = max(max_queries, fc.calls + gc.calls)
    return {
        "cases": cases,
        "ns": list(ns),
        "ds": list(ds),
        "max_queries": max_queries,
    }


def check_small_brute(master, quick):
    trials = 1 if quick else 3
    ns = range(2, 8) if quick else range(2, 10)
    ds = (1, 2, 3)
    ks = (1, 2)
    cases = 0
    max_queries = 0
    short_period = 0
    constant_labels = 0
    max_slices = 0
    max_v_trials = 0
    for trial in range(trials):
        for n in ns:
            for d in ds:
                for k in ks:
                    seed = derive_seed(master, ("brute", trial, n, d, k))
                    rng = random.Random(seed)
                    active = rng.randint(1, n)
                    f = random_low_degree_label(n, d, k, rng, active)
                    size = 1 << n
                    F = truth_table(f, n)
                    degree = anf_degree(F, n, k)
                    assert degree <= d, (trial, n, d, k, active, degree)

                    s = rng.randrange(size)
                    G = _shift_table(F, n, s)
                    assert all(G[x] == F[(x + s) % size] for x in range(size))

                    h_ref = minimal_period_exponent(F, n)
                    s_mod, h, fq, gq, stats = run_solver_tables(
                        F, G, n, d, derive_seed(master, ("brute-solve", trial, n, d, k))
                    )
                    assert h == h_ref, (
                        "period mismatch",
                        trial,
                        n,
                        d,
                        k,
                        active,
                        s,
                        h,
                        h_ref,
                    )
                    assert s_mod == s % (1 << h_ref), (
                        "residue mismatch",
                        trial,
                        n,
                        d,
                        k,
                        s,
                        s_mod,
                        h_ref,
                    )
                    # The returned residue must itself reproduce g on the
                    # full small domain (period 2^h identifies the shift).
                    assert all(G[x] == F[(x + s_mod) % size] for x in range(size))

                    cases += 1
                    max_queries = max(max_queries, fq + gq)
                    max_slices = max(max_slices, stats["slices"])
                    max_v_trials = max(max_v_trials, stats["v_trials"])
                    if h_ref < n:
                        short_period += 1
                    if h_ref == 0:
                        constant_labels += 1
    return {
        "cases": cases,
        "trials": trials,
        "ns": list(ns),
        "ds": list(ds),
        "ks": list(ks),
        "short_period_cases": short_period,
        "constant_label_cases": constant_labels,
        "max_queries": max_queries,
        "max_slices": max_slices,
        "max_v_trials": max_v_trials,
    }


def check_square_wave_identity(master, quick):
    """Exact check of R(x)=c*bit_{b-1}((x+s) mod 2^b) for affine f."""
    ns = (4, 6, 8) if quick else (4, 6, 8, 10)
    ks = (1, 2)
    cases = 0
    probes = 0
    endpoint_pairs = 0
    for n in ns:
        size = 1 << n
        for trial in range(3):
            seed = derive_seed(master, ("square", n, trial))
            rng = random.Random(seed)
            for k in ks:
                # Random affine label with a forced nonzero top bit b.
                b = rng.randrange(1, n)
                coeff = [rng.randrange(1 << k) for _ in range(n)]
                for i in range(b + 1, n):
                    coeff[i] = 0
                while coeff[b] == 0:
                    coeff[b] = rng.randrange(1 << k)
                const = rng.randrange(1 << k)

                def f(x, coeff=coeff, const=const):
                    val = const
                    for i, c in enumerate(coeff):
                        if (x >> i) & 1:
                            val ^= c
                    return val

                s = rng.randrange(size)
                G = [f((x + s) % size) for x in range(size)]

                def g(x, G=G, size=size):
                    return G[x % size]

                c = coeff[b]
                a_prev = coeff[b - 1]
                half = 1 << (b - 1)

                def R(x):
                    return g(x + half) ^ g(x) ^ a_prev

                r0 = R(0)
                assert r0 == (c if (s >> (b - 1)) & 1 else 0)
                assert R(half) == r0 ^ c, ("square-wave endpoints", n, k, b, s)
                endpoint_pairs += 1

                for _ in range(20):
                    x = rng.randrange(size)
                    expected = c if ((x + s) >> (b - 1)) & 1 else 0
                    assert R(x) == expected, (
                        "square-wave identity",
                        n,
                        k,
                        trial,
                        b,
                        s,
                        x,
                        R(x),
                        expected,
                    )
                    assert R(x + half) == R(x) ^ c
                    probes += 1
                cases += 1
    return {
        "cases": cases,
        "probes": probes,
        "endpoint_pairs": endpoint_pairs,
        "ns": list(ns),
        "ks": list(ks),
    }


def check_single_bit_labels(master, quick):
    """f(x)=x_b: constant derivative branch (h=0), m=b, large b."""
    ns = (16, 32) if quick else (8, 16, 32, 64)
    ds = (1, 2, 3, 4)
    trials = 1 if quick else 2
    cases = 0
    max_queries = 0
    max_slices = 0
    max_v_trials = 0
    h_values = set()
    for n in ns:
        size = 1 << n
        bs = sorted({0, 1, 2, n // 3, n // 2, n - 1})
        for b in bs:
            for d in ds:
                for trial in range(trials):
                    seed = derive_seed(master, ("bit", n, b, d, trial))
                    rng = random.Random(seed)
                    f = lambda x, b=b: (x >> b) & 1
                    s = rng.randrange(size)
                    g = lambda x, s=s, f=f, size=size: f((x + s) % size)

                    # Independent deterministic period checks.
                    for _ in range(4):
                        x = rng.randrange(size)
                        assert f(x) == f((x + (1 << (b + 1))) % size)
                    if b == 0:
                        assert f(0) != f(1)
                    else:
                        witness = False
                        for _ in range(100):
                            x = rng.randrange(size)
                            if f(x) != f((x + (1 << b)) % size):
                                witness = True
                                break
                        assert witness, ("period witness", n, b)

                    fc = CountingOracle(f, "f")
                    gc = CountingOracle(g, "g")
                    solver = DyadicHiddenShiftSolver(
                        random.Random(derive_seed(master, ("bit-solve", n, b, d, trial)))
                    )
                    s_mod, h = solver.solve(fc, gc, n, d)
                    assert h == b + 1, ("h", n, b, d, h)
                    assert s_mod == s % (1 << (b + 1)), ("s", n, b, d, s, s_mod)
                    cases += 1
                    h_values.add(h)
                    max_queries = max(max_queries, fc.calls + gc.calls)
                    max_slices = max(max_slices, solver.stats["slices"])
                    max_v_trials = max(max_v_trials, solver.stats["v_trials"])
    return {
        "cases": cases,
        "ns": list(ns),
        "ds": list(ds),
        "distinct_h": sorted(h_values),
        "max_queries": max_queries,
        "max_slices": max_slices,
        "max_v_trials": max_v_trials,
    }


def check_vector_outputs(master, quick):
    """Two-coordinate labels with c=0b11, exercising vector XOR throughout."""
    ns = (6, 8) if quick else (6, 8, 10)
    cases = 0
    max_queries = 0
    details = []
    for n in ns:
        size = 1 << n
        for b in sorted({0, 1, n // 2, n - 1}):
            for d in (1, 2):
                seed = derive_seed(master, ("vector", n, b, d))
                rng = random.Random(seed)

                def f(x, b=b, d=d):
                    top = (x >> b) & 1
                    out = top | (top << 1)  # both coordinates equal x_b
                    if d == 2 and b >= 2:
                        out ^= (x & 1) & ((x >> 1) & 1)  # degree-2 low term
                    return out

                F = truth_table(f, n)
                degree = anf_degree(F, n, 2)
                assert degree <= d, ("vector degree", n, b, d, degree)
                s = rng.randrange(size)
                G = _shift_table(F, n, s)
                h_ref = minimal_period_exponent(F, n)
                assert h_ref == b + 1, ("vector period", n, b, d, h_ref)
                s_mod, h, fq, gq, stats = run_solver_tables(
                    F, G, n, d, derive_seed(master, ("vector-solve", n, b, d))
                )
                assert h == h_ref and s_mod == s % (1 << h_ref)
                assert all(G[x] == F[(x + s_mod) % size] for x in range(size))
                cases += 1
                max_queries = max(max_queries, fq + gq)
                details.append(
                    {"n": n, "b": b, "d": d, "h": h, "degree": degree}
                )
    return {
        "cases": cases,
        "ns": list(ns),
        "details": details,
        "max_queries": max_queries,
    }


def check_adversarial_carries(master, quick):
    """Integer-carried shifts where g has Boolean degree n-1 but d is 1 or 2."""
    ns = (6, 8) if quick else (6, 8, 10, 12)
    cases = 0
    details = []
    for n in ns:
        size = 1 << n
        top = n - 1
        for s in (size - 1, size - 3):
            # d=1: f is a single top bit; the shifted label is a long
            # interval/threshold function of degree n-1.
            f1 = lambda x, top=top: (x >> top) & 1
            F1 = truth_table(f1, n)
            G1 = _shift_table(F1, n, s)
            deg1 = anf_degree(G1, n, 1)
            assert all(G1[x] == F1[(x + s) % size] for x in range(size))
            assert deg1 > 1, ("shifted degree", n, s, deg1)
            h_ref = minimal_period_exponent(F1, n)
            s_mod, h, fq, gq, stats = run_solver_tables(
                F1, G1, n, 1, derive_seed(master, ("adv1", n, s))
            )
            assert h == h_ref and s_mod == s % (1 << h_ref)
            details.append(
                {"n": n, "label": "x_top", "d": 1, "s": s, "deg_g": deg1, "h": h}
            )
            cases += 1

            # d=2: f=x_0*x_top; g again reaches degree n-1.
            f2 = lambda x, top=top: ((x >> top) & 1) & (x & 1)
            F2 = truth_table(f2, n)
            G2 = _shift_table(F2, n, s)
            deg2 = anf_degree(G2, n, 1)
            assert all(G2[x] == F2[(x + s) % size] for x in range(size))
            assert deg2 > 2, ("shifted degree", n, s, deg2)
            h_ref2 = minimal_period_exponent(F2, n)
            s_mod2, h2, fq2, gq2, stats2 = run_solver_tables(
                F2, G2, n, 2, derive_seed(master, ("adv2", n, s))
            )
            assert h2 == h_ref2 and s_mod2 == s % (1 << h_ref2)
            details.append(
                {"n": n, "label": "x0*x_top", "d": 2, "s": s, "deg_g": deg2, "h": h2}
            )
            cases += 1
    return {"cases": cases, "ns": list(ns), "details": details}


def check_large_random(master, quick):
    """n up to 64, d=2..4, callables only; no full table over the domain."""
    if quick:
        configs = ((48, 20, 2, 1), (48, 20, 3, 2), (64, 24, 4, 1), (40, 40, 2, 1))
        trials = 1
    else:
        configs = (
            (48, 20, 2, 1),
            (48, 20, 3, 2),
            (64, 24, 2, 2),
            (64, 24, 3, 1),
            (64, 24, 4, 2),
            (48, 48, 3, 2),
            (64, 64, 4, 1),
        )
        trials = 2
    cases = 0
    max_queries = 0
    max_ratio = 0.0
    max_slices = 0
    max_v_trials = 0
    for n, width, d, k in configs:
        for trial in range(trials):
            seed = derive_seed(master, ("large", n, width, d, k, trial))
            rng = random.Random(seed)
            f = random_low_degree_label(
                n, d, k, rng, width, force_top_monomial=width - 1
            )
            size = 1 << n
            s = rng.randrange(size)
            g = lambda x, s=s, f=f, size=size: f((x + s) % size)

            # Deterministic independent period witnesses.
            assert f(0) != f(1 << (width - 1)), ("top witness", n, width, seed)
            for _ in range(8):
                x = rng.randrange(size)
                assert f(x) == f((x + (1 << width)) % size)

            fc = CountingOracle(f, "f")
            gc = CountingOracle(g, "g")
            solver = DyadicHiddenShiftSolver(
                random.Random(derive_seed(master, ("large-solve", n, width, d, k, trial)))
            )
            s_mod, h = solver.solve(fc, gc, n, d)
            assert h == width, ("h", n, width, d, k, trial, h)
            assert s_mod == s % (1 << width), (
                "s",
                n,
                width,
                d,
                k,
                trial,
                s,
                s_mod,
            )
            total = fc.calls + gc.calls
            assert total < (1 << 20), ("query budget", n, width, d, total)
            assert total < (1 << width), ("no full active table", total)
            cases += 1
            max_queries = max(max_queries, total)
            max_ratio = max(max_ratio, total / float(size))
            max_slices = max(max_slices, solver.stats["slices"])
            max_v_trials = max(max_v_trials, solver.stats["v_trials"])
    return {
        "cases": cases,
        "configs": [list(c) for c in configs],
        "trials": trials,
        "max_queries": max_queries,
        "max_query_fraction_of_domain": max_ratio,
        "max_slices": max_slices,
        "max_v_trials": max_v_trials,
    }


def check_nested_slices(master, quick):
    """Controlled m>0 at every level: exact degree d and period 2^{widths[0]}."""
    chains = (
        ([24, 10], 32),
        ([30, 15], 48),
        ([30, 12, 4], 40),
        ([36, 20, 9], 56),
        ([34, 14], 40),
        ([42, 24, 12, 5], 64),
        ([36, 18, 8, 3], 48),
    )
    if quick:
        chains = (([24, 10], 32), ([30, 12, 4], 40), ([42, 24, 12, 5], 64))
    trials = 1 if quick else 2
    cases = 0
    max_queries = 0
    max_slices = 0
    max_v_trials = 0
    for widths, n in chains:
        d = len(widths)
        for k in (1, 2):
            for trial in range(trials):
                seed = derive_seed(master, ("nested", n, tuple(widths), k, trial))
                rng = random.Random(seed)
                f = nested_label(n, widths, k, rng)
                size = 1 << n
                w0 = widths[0]
                s = rng.randrange(size)
                g = lambda x, s=s, f=f, size=size: f((x + s) % size)

                # Deterministic period checks from the construction: every
                # affine constant is nonzero, so f(0) != f(2^{w0-1}).
                assert f(0) != f(1 << (w0 - 1)), ("nested top witness", widths)
                for _ in range(8):
                    x = rng.randrange(size)
                    assert f(x) == f((x + (1 << w0)) % size)

                fc = CountingOracle(f, "f")
                gc = CountingOracle(g, "g")
                solver = DyadicHiddenShiftSolver(
                    random.Random(derive_seed(master, ("nested-solve", n, tuple(widths), k, trial)))
                )
                s_mod, h = solver.solve(fc, gc, n, d)
                assert h == w0, ("nested h", n, widths, k, trial, h)
                assert s_mod == s % (1 << w0), (
                    "nested s",
                    n,
                    widths,
                    k,
                    trial,
                    s,
                    s_mod,
                )
                total = fc.calls + gc.calls
                assert total < (1 << 20), ("nested query budget", widths, total)
                cases += 1
                max_queries = max(max_queries, total)
                max_slices = max(max_slices, solver.stats["slices"])
                max_v_trials = max(max_v_trials, solver.stats["v_trials"])
    return {
        "cases": cases,
        "chains": [list(c[0]) for c in chains],
        "trials": trials,
        "max_queries": max_queries,
        "max_slices": max_slices,
        "max_v_trials": max_v_trials,
    }


def check_sparse_derivatives(master, quick):
    """Worst-case support 2^{1-d}: f=x_b*prod_{i<d-1} x_i.

    D_b f is the product of d-1 bits, whose support in Z/2^{d-1} is exactly
    one point; this stresses the 2^{1-d} sampling bounds in the top-bit scan
    and in the nonzero v search at every recursion level.
    """
    small = ((10, 6, 2), (10, 6, 3), (10, 6, 4))
    if quick:
        large = ((32, 16, 2), (40, 20, 4))
        trials = 1
    else:
        large = ((32, 16, 2), (40, 20, 3), (64, 24, 4))
        trials = 2
    cases = 0
    max_queries = 0
    max_v_trials = 0

    def label(b, d):
        def f(x):
            product = 1
            for i in range(d - 1):
                product &= (x >> i) & 1
            return ((x >> b) & 1) & product

        return f

    # Independent small truth-table reference.
    for n, b, d in small:
        seed = derive_seed(master, ("sparse-brute", n, b, d))
        rng = random.Random(seed)
        f = label(b, d)
        size = 1 << n
        F = truth_table(f, n)
        assert anf_degree(F, n, 1) == d, ("sparse degree", n, b, d)
        s = rng.randrange(size)
        G = _shift_table(F, n, s)
        h_ref = minimal_period_exponent(F, n)
        assert h_ref == b + 1, ("sparse period", n, b, d, h_ref)
        s_mod, h, fq, gq, stats = run_solver_tables(
            F, G, n, d, derive_seed(master, ("sparse-brute-solve", n, b, d))
        )
        assert h == h_ref and s_mod == s % (1 << h_ref)
        assert all(G[x] == F[(x + s_mod) % size] for x in range(size))
        cases += 1
        max_queries = max(max_queries, fq + gq)
        max_v_trials = max(max_v_trials, stats["v_trials"])

    # Large callables, with deterministic period witnesses.
    for n, b, d in large:
        size = 1 << n
        for trial in range(trials):
            seed = derive_seed(master, ("sparse-large", n, b, d, trial))
            rng = random.Random(seed)
            f = label(b, d)
            s = rng.randrange(size)
            g = lambda x, s=s, f=f, size=size: f((x + s) % size)

            x0 = (1 << (d - 1)) - 1
            assert ((x0 >> b) & 1) == 0
            assert f(x0) != f(x0 + (1 << b)), ("sparse top witness", n, b, d)
            for _ in range(8):
                x = rng.randrange(size)
                assert f(x) == f((x + (1 << (b + 1))) % size)

            fc = CountingOracle(f, "f")
            gc = CountingOracle(g, "g")
            solver = DyadicHiddenShiftSolver(
                random.Random(derive_seed(master, ("sparse-large-solve", n, b, d, trial)))
            )
            s_mod, h = solver.solve(fc, gc, n, d)
            assert h == b + 1, ("sparse h", n, b, d, h)
            assert s_mod == s % (1 << (b + 1)), ("sparse s", n, b, d, s, s_mod)
            total = fc.calls + gc.calls
            assert total < (1 << 20), ("sparse query budget", n, b, d, total)
            cases += 1
            max_queries = max(max_queries, total)
            max_v_trials = max(max_v_trials, solver.stats["v_trials"])
    return {
        "cases": cases,
        "small": [list(c) for c in small],
        "large": [list(c) for c in large],
        "trials": trials,
        "max_queries": max_queries,
        "max_v_trials": max_v_trials,
    }


def check_constant_derivative_slices(master, quick):
    """f=A(x_low) xor x_b: f1 is constant, so h=0 and m=b.

    The slice P2 then has degree at most d-1 and its own top bit dependence
    comes from the constant derivative c, giving another h=0 level before the
    degree finally drops to the affine base.  This exercises the h=0 branch
    of the parity recursion with d-1>=2, which the single-bit tests reach only
    with A=0.
    """
    small = ((8, 5, 2, 3), (8, 5, 3, 3), (9, 6, 3, 4))
    if quick:
        large = ((32, 24, 3, 10), (40, 30, 4, 12))
        trials = 1
    else:
        large = ((32, 24, 3, 10), (40, 30, 4, 12), (48, 36, 4, 16))
        trials = 2
    cases = 0
    max_queries = 0
    max_slices = 0
    max_v_trials = 0

    # Independent small truth-table reference.
    for n, b, d, low in small:
        seed = derive_seed(master, ("constderiv-brute", n, b, d, low))
        rng = random.Random(seed)
        A = random_low_degree_label(n, d, 1, rng, low)
        f = lambda x, A=A, b=b: A(x) ^ ((x >> b) & 1)
        size = 1 << n
        F = truth_table(f, n)
        assert anf_degree(F, n, 1) <= d
        s = rng.randrange(size)
        G = _shift_table(F, n, s)
        h_ref = minimal_period_exponent(F, n)
        assert h_ref == b + 1, ("constderiv period", n, b, d, low, h_ref)
        s_mod, h, fq, gq, stats = run_solver_tables(
            F, G, n, d, derive_seed(master, ("constderiv-brute-solve", n, b, d, low))
        )
        assert h == h_ref and s_mod == s % (1 << h_ref)
        assert all(G[x] == F[(x + s_mod) % size] for x in range(size))
        cases += 1
        max_queries = max(max_queries, fq + gq)
        max_slices = max(max_slices, stats["slices"])
        max_v_trials = max(max_v_trials, stats["v_trials"])

    # Large callables.
    for n, b, d, low in large:
        size = 1 << n
        for trial in range(trials):
            seed = derive_seed(master, ("constderiv-large", n, b, d, low, trial))
            rng = random.Random(seed)
            A = random_low_degree_label(n, d, 1, rng, low)
            f = lambda x, A=A, b=b: A(x) ^ ((x >> b) & 1)
            s = rng.randrange(size)
            g = lambda x, s=s, f=f, size=size: f((x + s) % size)

            # Deterministic period witnesses: f(0)=A(0), f(2^b)=A(0) xor 1.
            assert f(0) != f(1 << b), ("constderiv top witness", n, b)
            for _ in range(8):
                x = rng.randrange(size)
                assert f(x) == f((x + (1 << (b + 1))) % size)

            fc = CountingOracle(f, "f")
            gc = CountingOracle(g, "g")
            solver = DyadicHiddenShiftSolver(
                random.Random(derive_seed(master, ("constderiv-large-solve", n, b, d, low, trial)))
            )
            s_mod, h = solver.solve(fc, gc, n, d)
            assert h == b + 1, ("constderiv h", n, b, d, low, h)
            assert s_mod == s % (1 << (b + 1)), (
                "constderiv s",
                n,
                b,
                d,
                low,
                s,
                s_mod,
            )
            total = fc.calls + gc.calls
            assert total < (1 << 20), ("constderiv query budget", n, b, d, total)
            cases += 1
            max_queries = max(max_queries, total)
            max_slices = max(max_slices, solver.stats["slices"])
            max_v_trials = max(max_v_trials, solver.stats["v_trials"])
    return {
        "cases": cases,
        "small": [list(c) for c in small],
        "large": [list(c) for c in large],
        "trials": trials,
        "max_queries": max_queries,
        "max_slices": max_slices,
        "max_v_trials": max_v_trials,
    }


def check_reseed_stability(master, quick):
    """Same instance, several solver RNG seeds: identical certified answer."""
    n, d, k, active = 12, 3, 2, 9
    cases = 0
    query_counts = []
    for inst in range(2 if quick else 4):
        seed = derive_seed(master, ("reseed-instance", inst))
        rng = random.Random(seed)
        f = random_low_degree_label(n, d, k, rng, active)
        size = 1 << n
        F = truth_table(f, n)
        s = rng.randrange(size)
        G = _shift_table(F, n, s)
        h_ref = minimal_period_exponent(F, n)
        answers = set()
        for rep in range(3 if quick else 5):
            s_mod, h, fq, gq, stats = run_solver_tables(
                F,
                G,
                n,
                d,
                derive_seed(master, ("reseed-solve", inst, rep)),
            )
            assert h == h_ref and s_mod == s % (1 << h_ref)
            answers.add((s_mod, h))
            query_counts.append(fq + gq)
            cases += 1
        assert answers == {(s % (1 << h_ref), h_ref)}, (inst, answers)
    return {
        "cases": cases,
        "n": n,
        "d": d,
        "k": k,
        "distinct_query_counts": len(set(query_counts)),
        "min_queries": min(query_counts),
        "max_queries": max(query_counts),
    }


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Dyadic hidden-translation solver with one-sided degree promise"
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--quick", action="store_true", help="smaller reproducible suite")
    args = parser.parse_args(argv)

    started = time.time()
    print(
        "dyadic hidden-shift solver v%s  Python %s  %s"
        % (__version__, sys.version.split()[0], platform.platform())
    )
    print("master seed=%d  quick=%s" % (args.seed, args.quick))

    checks = {}
    checks["constants"] = check_constant_labels(args.seed, args.quick)
    print("[PASS] constants: %(cases)d cases, n<=%(max_n)s" % {
        "cases": checks["constants"]["cases"],
        "max_n": max(checks["constants"]["ns"]),
    })

    checks["small_brute"] = check_small_brute(args.seed, args.quick)
    print(
        "[PASS] small_brute: %(cases)d cases (short period %(short_period_cases)d,"
        " constant label %(constant_label_cases)d), max queries %(max_queries)d"
        % checks["small_brute"]
    )

    checks["square_wave"] = check_square_wave_identity(args.seed, args.quick)
    print(
        "[PASS] square_wave identity: %(cases)d affine instances, %(probes)d probes"
        % checks["square_wave"]
    )

    checks["single_bit"] = check_single_bit_labels(args.seed, args.quick)
    print(
        "[PASS] single_bit: %(cases)d cases, h in %(distinct_h)s, max queries %(max_queries)d"
        % checks["single_bit"]
    )

    checks["vector_outputs"] = check_vector_outputs(args.seed, args.quick)
    print(
        "[PASS] vector_outputs: %(cases)d cases, c=0b11 with two coordinates,"
        " max queries %(max_queries)d" % checks["vector_outputs"]
    )

    checks["adversarial"] = check_adversarial_carries(args.seed, args.quick)
    worst = max(checks["adversarial"]["details"], key=lambda d: d["deg_g"])
    print(
        "[PASS] adversarial carries: %(cases)d cases, deg(g) up to %(deg)d at n=%(n)d"
        % {"cases": checks["adversarial"]["cases"], "deg": worst["deg_g"], "n": worst["n"]}
    )

    checks["large_random"] = check_large_random(args.seed, args.quick)
    large = checks["large_random"]
    print(
        "[PASS] large_random: %d cases, max queries %d (%.2e of domain)"
        % (
            large["cases"],
            large["max_queries"],
            large["max_query_fraction_of_domain"],
        )
    )

    checks["nested_slices"] = check_nested_slices(args.seed, args.quick)
    print(
        "[PASS] nested_slices: %(cases)d cases, chains %(chains)s, max queries %(max_queries)d"
        % checks["nested_slices"]
    )

    checks["sparse_derivatives"] = check_sparse_derivatives(args.seed, args.quick)
    print(
        "[PASS] sparse_derivatives: %(cases)d cases, max v-trials %(max_v_trials)d,"
        " max queries %(max_queries)d" % checks["sparse_derivatives"]
    )

    checks["constant_derivative_slices"] = check_constant_derivative_slices(
        args.seed, args.quick
    )
    print(
        "[PASS] constant_derivative_slices: %(cases)d cases, max slices %(max_slices)d,"
        " max queries %(max_queries)d" % checks["constant_derivative_slices"]
    )

    checks["reseed_stability"] = check_reseed_stability(args.seed, args.quick)
    print(
        "[PASS] reseed_stability: %(cases)d runs, query counts in [%(min_queries)d,%(max_queries)d]"
        % checks["reseed_stability"]
    )

    elapsed = time.time() - started
    record = {
        "script": "checks/dyadic_carry_hidden_shift.py",
        "version": __version__,
        "setting": "claims/short-log-tapered-dihedral-states.md (evaluation-oracle specialization; no claim edits)",
        "solver_log_fail": 50.0,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "seed": args.seed,
        "quick": args.quick,
        "checks": checks,
        "elapsed_s": round(elapsed, 4),
        "status": "pass",
    }
    print("RECORD " + json.dumps(record, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
