"""Exact-law sampler for the positive-sign two-register short-log Fourier record.

Run ``python3 checks/short_log_line_sampler.py --check`` for the finite controls.

Conventions and warranty
------------------------
For integers ``A, B >= 1`` and a verified short logarithm ``u`` with
``x = g^u (mod n)``, the reference experiment is the equal-amplitude graph

    |Psi> = (A B)^(-1/2) sum_{a<A, b<B} |a> |b> |g^a x^b>

followed by the ordinary *positive-sign* QFTs of lengths ``A`` and ``B``
(``|a> -> A^(-1/2) sum_j e_A(j a) |j>`` with ``e_A(z)=exp(2 pi i z/A)``) and
a computational-basis measurement of all three registers.  The sampler emits
``(Y, J, K)`` with exactly that law whenever the caller has verified

    x = g^u mod n    and    g^d != 1 mod n for 0 < |d| <= A-1 + |u| (B-1).

The second condition is the *nonwrapping promise*.  The sampler does not
compute, require, or accept the group order, the factorisation, or an
enumeration of a register; it verifies only ``x = g^u`` and the index ranges.
Wrong inputs outside the promise are not detected in general and produce a
different law.

Law used
--------
A uniform forward pair ``(a, b)`` gives ``Y = g^a x^b``.  In the nonwrapping
case the fiber of ``Y`` is the integer line ``a' + u b' = a + u b`` with
``0 <= a' < A``, so the possible ``b'`` form a contiguous interval
``[lo, lo+N)`` of length ``N``.  Conditional on the fiber and on ``J = j``,

    P(K = k | Y, j) = (1/(B N)) | sum_{t=0}^{N-1}
                         exp(2 pi i (k/B - j u/A) (lo+t)) |^2.

The phase of ``lo`` has modulus one, so the law depends on the fiber only
through its length ``N``.  Put ``D = lcm(A,B)``, ``sigma = D/B`` (integer),
``p = j u D/A mod D`` and ``T_k = k sigma - p``.  Then

    P(K = k | Y, j) = s_k / (B N),
    s_k = |sum_{t=0}^{N-1} exp(2 pi i T_k t / D)|^2
        = sin^2(pi N m_k / D) / sin^2(pi m_k / D),      m_k>0,
    s_k = N^2,                                          m_k=0,

where ``m_k = min(|T_k|, D-|T_k|)``.  (``T_k`` is reduced modulo ``D``; the
sine squares are invariant under ``T_k -> +-T_k`` and ``T_k -> T_k + D``.)
The exact identity ``sum_{k<B} s_k = B N`` follows by orthogonality of the
length-``B`` grid; the sampler uses it only in the probability utility below,
not as a normalisation hypothesis.

Rejection proposal
------------------
For ``m>=1``, ``s_k <= min(N^2, D^2/(4 m^2))`` because
``|sin(pi N m/D)| <= 1`` and ``sin(pi m/D) >= 2 m/D`` for ``m <= D/2``.
Bands are ``m=0`` and ``m in [2^l, 2^(l+1))``.  On band ``l`` the constant
envelope ``E_l = min(N^2, D^2/(4*4^l))`` is valid.  The B points
``T_k = k sigma - p`` are an arithmetic progression; the number of them with
``m_k`` in a band is computed exactly by four integer interval counts (there
is at most one ``k`` per residue class modulo ``sigma``).  A band is drawn
with probability proportional to ``count * E_l``, then ``k`` uniformly from
the band, then accepted with probability ``s_k/E_l``.  The accepted ``K`` is
therefore exactly proportional to ``s_k``.

Every proposal uses O(log D) band records of O(log D + log N) bits and O(1)
big-integer operations per selected band; it never enumerates ``B``.  The
envelope overhead is bounded: the exact sum is ``S = B N`` and a dyadic band
is at most four times the pointwise envelope at its nearest distance, while
the pointwise envelope sum is at most ``5 B N`` (plateau and 1/m^2 tail).
Thus the expected number of proposals is at most 20, and each proposal is
polynomial in the bit length.  The constant is deliberately crude; the
finite controls measure the observed acceptance.

Finite precision
----------------
The event ``(Y, J)`` is sampled exactly.  Only the acceptance probability of
the ``K`` draw uses floating point.  For ``eps >= 2^-45`` and
``D, N < 2^900`` the binary64 evaluation is used; its per-draw variation
distance from the exact conditional law is below ``2^-46`` (the sine arguments
are reduced to at most pi/2 before evaluation, and the ratios are formed with
exact integer quotients where cancellation could occur).  For smaller ``eps``,
or for larger integers, an mpmath binary evaluation is used with
``max(80, bit_length(denominator(eps)) + 40)`` bits.  The mpmath block is
guarded by a module lock and wrapped in ``mp.workprec``; importing this module
does not touch mpmath, and every mpmath call restores the previous precision.
The optional ``eps`` argument is therefore a target TV error for the whole word;
see ``k_probabilities`` for the independent high-precision reference law.

The public sampler takes a ``random.Random``-compatible source (``randrange``,
``random`` and, for the strict-eps path, ``getrandbits``).  It is deterministic
given the source.  No factors, order, or long-register enumeration are
required or performed.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from math import gcd, pi, sin
import threading

__all__ = [
    "sample_word",
    "sample_k",
    "fiber_interval",
    "nonwrapping_bound",
    "k_probabilities",
    "k_probability",
]

_DEFAULT_EPS = Fraction(1, 1 << 45)
_MATH_EPS = Fraction(1, 1 << 45)
_MATH_MAX_BITS = 900
_PLAN_CACHE = 16
_MP_LOCK = threading.RLock()


def _lcm(a, b):
    return a // gcd(a, b) * b


def _ceil_div(a, b):
    """ceil(a/b) for b > 0, in exact integer arithmetic."""
    return -((-a) // b)


def _as_eps(eps):
    if eps is None:
        return _DEFAULT_EPS
    try:
        value = Fraction(eps)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError("eps must be a positive rational") from exc
    if not (0 < value <= 1):
        raise ValueError("eps must satisfy 0 < eps <= 1")
    return value


def _check_clocks(A, B):
    if not (isinstance(A, int) and isinstance(B, int)):
        raise TypeError("clock lengths must be integers")
    if A < 1 or B < 1:
        raise ValueError("clock lengths must be positive")


def _law_parameters(A, B, u, j):
    """D = lcm(A,B), sigma = D/B, and p = j u D/A mod D."""
    D = _lcm(A, B)
    sigma = D // B
    p = (j * (u % A) * (D // A)) % D
    return D, sigma, p


def nonwrapping_bound(A, B, u):
    """Sufficient bound on ord(g) for the nonwrapping promise.

    If a verified order (or any verified lower bound on it) is strictly larger
    than this value, distinct integer exponents in the rectangle are distinct
    group powers, which is exactly what the line sampler needs.  The sampler
    itself never asks for the order.
    """
    _check_clocks(A, B)
    return A - 1 + abs(u) * (B - 1)


def fiber_interval(a, b, A, B, u):
    """Return ``(lo, hi, N)`` with ``hi`` exclusive for the integer fiber of Y.

    The fiber is ``{b': 0 <= a + u(b-b') < A, 0 <= b' < B}``.  It is always a
    nonempty contiguous interval because the witness ``b`` itself belongs to
    it.  The result is purely integral and uses no group order.
    """
    _check_clocks(A, B)
    if not (0 <= a < A):
        raise ValueError("a is outside [0,A)")
    if not (0 <= b < B):
        raise ValueError("b is outside [0,B)")
    c = a + u * b
    if u == 0:
        lo, hi = 0, B
    elif u > 0:
        lo = max(0, _ceil_div(c - A + 1, u))
        hi = min(B - 1, c // u) + 1
    else:
        v = -u
        lo = max(0, _ceil_div(-c, v))
        hi = min(B - 1, (A - 1 - c) // v) + 1
    if lo >= hi:
        raise AssertionError("witness is not in its own integer fiber")
    return lo, hi, hi - lo


def _count_t(lo, hi, p, sigma, D):
    """Count t in the inclusive interval [lo,hi] with t = -p (mod sigma)."""
    lo = max(lo, -p)
    hi = min(hi, D - sigma - p)
    if lo > hi:
        return 0
    residue = (-p) % sigma
    first = lo + (residue - lo) % sigma
    if first > hi:
        return 0
    return (hi - first) // sigma + 1


def _band_count(blo, bhi, p, sigma, D):
    """Number of k with m_k in [blo,bhi) (blo >= 1, bhi exclusive)."""
    lo = blo
    hi = bhi - 1
    half = D // 2
    # t >= 0, m=t; t <= D//2
    total = _count_t(max(lo, 0), min(hi, half), p, sigma, D)
    # t >= 0, m=D-t; t > D//2
    total += _count_t(max(D - hi, half + 1), min(D - lo, D - 1), p, sigma, D)
    # t <= 0, m=-t; -t <= D//2
    total += _count_t(max(-hi, -half), min(-lo, 0), p, sigma, D)
    # t <= 0, m=D+t; -t > D//2
    total += _count_t(max(lo - D, -D + 1), min(hi - D, -half - 1), p, sigma, D)
    return total


@lru_cache(maxsize=_PLAN_CACHE)
def _plan(A, B, u, j, N):
    """Immutable envelope plan for the conditional K law.

    The plan depends only on ``(A,B,u mod A,j,N)``; ``sample_k`` passes
    ``u % A`` so that equivalent negative and positive slopes share cache
    entries.  Correctness does not depend on the cache or on canonicalisation.
    """
    _check_clocks(A, B)
    if not (1 <= N <= B):
        raise ValueError("fiber length N must lie in [1,B]")
    D, sigma, p = _law_parameters(A, B, u, j)
    bands = []
    c0 = _count_t(0, 0, p, sigma, D)
    if c0:
        bands.append((-1, 0, 1, c0))
    mmax = D // 2
    l = 0
    while (1 << l) <= mmax:
        blo = 1 << l
        bhi = blo << 1
        if bhi > mmax:
            bhi = mmax + 1
        c = _band_count(blo, bhi, p, sigma, D)
        if c:
            bands.append((l, blo, bhi, c))
        l += 1
    if not bands:
        raise AssertionError("empty envelope: impossible for B >= 1")
    top = max((band[0] for band in bands if band[0] >= 0), default=0)
    scale = 1 << (2 * (top + 1))
    N2 = N * N
    D2 = D * D
    weights = []
    for bl, _, _, count in bands:
        if bl < 0:
            E = N2 * scale
        else:
            term_n = N2 * scale
            term_d = D2 << (2 * (top - bl))
            E = term_n if term_n < term_d else term_d
        weights.append(count * E)
    total = sum(weights)
    return D, sigma, p, tuple(bands), tuple(weights), total


def _sin_pi_abs(t, D):
    """|sin(pi t/D)| for 0 <= t < D, argument kept in [0, pi/2]."""
    t %= D
    if 2 * t > D:
        t = D - t
    if t == 0:
        return 0.0
    return sin(pi * (t / D))


def _accept_ratio_double(N, m, D, band):
    """Binary64 value of s_k/E_band for m > 0 (for m=0 the ratio is 1)."""
    if m == 0:
        return 1.0
    r = (N * m) % D
    num = _sin_pi_abs(r, D)
    den = _sin_pi_abs(m, D)
    if den == 0.0:
        return 0.0
    q = num / den
    if (N * N) << (2 * band + 2) <= D * D:
        z = q / N
    else:
        z = q * ((1 << (band + 1)) / D)
    ratio = z * z
    if ratio > 1.0:
        ratio = 1.0
    elif ratio != ratio:
        return 0.0
    return ratio


def _accept_mp(N, m, D, band, prec, rng):
    """High-precision acceptance test, serialised around mpmath's context."""
    with _MP_LOCK:
        from mpmath import mp

        with mp.workprec(prec):
            if m == 0:
                return True
            r = (N * m) % D
            uu = r
            if 2 * uu > D:
                uu = D - uu
            if uu == 0:
                return False
            num = mp.sin(mp.pi * mp.mpf(uu) / D)
            den = mp.sin(mp.pi * mp.mpf(m) / D)
            q = num / den
            if (N * N) << (2 * band + 2) <= D * D:
                z = q / N
            else:
                z = q * mp.mpf(1 << (band + 1)) / D
            ratio = z * z
            if ratio > 1:
                ratio = mp.mpf(1)
            bits = prec + 16
            threshold = rng.getrandbits(bits)
            return ratio * (1 << bits) >= threshold


def _accept_mode(eps, D, N):
    """None for binary64, otherwise the mpmath working precision in bits."""
    if (
        eps >= _MATH_EPS
        and D.bit_length() <= _MATH_MAX_BITS
        and N.bit_length() <= _MATH_MAX_BITS
    ):
        return None
    return max(80, eps.denominator.bit_length() + 40)


def _band_pieces(blo, bhi, p, sigma, D):
    """Disjoint (first_t, count) pieces for the k set of band [blo,bhi)."""
    pieces = []
    half = D // 2

    def add(lo, hi):
        lo = max(lo, -p)
        hi = min(hi, D - sigma - p)
        if lo > hi:
            return
        residue = (-p) % sigma
        first = lo + (residue - lo) % sigma
        if first > hi:
            return
        pieces.append((first, (hi - first) // sigma + 1))

    add(max(blo, 0), min(bhi - 1, half))
    add(max(D - (bhi - 1), half + 1), min(D - blo, D - 1))
    add(max(-(bhi - 1), -half), min(-blo, 0))
    add(max(blo - D, -D + 1), min((bhi - 1) - D, -half - 1))
    return pieces


def sample_k(a, b, A, B, u, j, rng, *, eps=_DEFAULT_EPS):
    """Draw K conditional on the fiber of the forward witness ``(a,b)`` and on J.

    ``(a, b)`` must satisfy ``0 <= a < A`` and ``0 <= b < B``; it is used only
    through the contiguous fiber length ``N``.  ``j`` must be in ``[0,A)``.
    The returned integer lies in ``[0,B)`` and follows the exact positive-sign
    conditional law described in the module docstring, up to the finite
    precision declared by ``eps``.  The same ``Y`` and fiber are retained:
    this routine never resamples the forward pair.
    """
    _check_clocks(A, B)
    eps = _as_eps(eps)
    if not (0 <= j < A):
        raise ValueError("j must lie in [0,A)")
    _, _, N = fiber_interval(a, b, A, B, u)
    D, sigma, p = _law_parameters(A, B, u % A, j)
    if N == 1:
        # A one-point fiber has s_k=1 at every k: K is exactly uniform.
        return rng.randrange(B)
    if N == B and p % sigma == 0:
        # Full fiber at an exact integer centre: the law is the point mass
        # at the unique k with T_k=0.
        return p // sigma
    D, sigma, p, bands, weights, total = _plan(A, B, u % A, j, N)
    mode = _accept_mode(eps, D, N)
    while True:
        draw = rng.randrange(total)
        acc = 0
        chosen = 0
        for chosen in range(len(bands)):
            weight = weights[chosen]
            if draw < acc + weight:
                break
            acc += weight
        bl, blo, bhi, count = bands[chosen]
        if bl < 0:
            # m=0: s_k=N^2=E_0, so this proposal is accepted with certainty.
            return p // sigma
        pieces = _band_pieces(blo, bhi, p, sigma, D)
        pick = rng.randrange(count)
        t = 0
        for first, piece_count in pieces:
            if pick < piece_count:
                t = first + pick * sigma
                break
            pick -= piece_count
        else:  # pragma: no cover - internal consistency guard
            raise AssertionError("envelope band count disagrees with its pieces")
        k = (t + p) // sigma
        if not (0 <= k < B):  # pragma: no cover - internal consistency guard
            raise AssertionError("sampled K outside [0,B)")
        if mode is None:
            m = min(abs(t), D - abs(t))
            if rng.random() < _accept_ratio_double(N, m, D, bl):
                return k
        else:
            m = min(abs(t), D - abs(t))
            if _accept_mp(N, m, D, bl, mode, rng):
                return k


def sample_word(n, g, x, A, B, u, rng, *, eps=_DEFAULT_EPS):
    """Draw ``(Y, J, K)`` from the positive-sign two-register Fourier record.

    ``u`` must be a *verified* short logarithm, ``x == g^u (mod n)``, and the
    caller must hold the nonwrapping promise (see ``nonwrapping_bound``); no
    order, factorisation, or long register is requested or enumerated.  ``u``
    may be zero or negative (negative ``u`` requires ``g`` invertible mod n).
    The returned work label is the actual forward value, so the same
    ``(a,b)`` witness drives both Y and the conditional K draw.
    """
    _check_clocks(A, B)
    eps = _as_eps(eps)
    if not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")
    if gcd(g % n, n) != 1:
        raise ValueError("g must be a unit modulo n for the nonwrapping line law")
    x %= n
    try:
        expected = pow(g, u, n)
    except ValueError as exc:
        raise ValueError("g is not invertible modulo n for negative u") from exc
    if expected % n != x:
        raise ValueError("x != g^u mod n; short logarithm not verified")
    a = rng.randrange(A)
    b = rng.randrange(B)
    y = (pow(g, a, n) * pow(x, b, n)) % n
    j = rng.randrange(A)
    k = sample_k(a, b, A, B, u, j, rng, eps=eps)
    return y, j, k


# k-probability utilities -------------------------------------------------


def _check_probability_args(A, B, u, j, N):
    _check_clocks(A, B)
    if not (1 <= N <= B):
        raise ValueError("fiber length N must lie in [1,B]")
    if not (0 <= j < A):
        raise ValueError("j must lie in [0,A)")


def _k_prob_float(k, A, B, u, j, N):
    D, sigma, p = _law_parameters(A, B, u, j)
    t = k * sigma - p
    m = min(abs(t), D - abs(t))
    if m == 0:
        weight = N * N
    else:
        weight = (_sin_pi_abs((N * m) % D, D) / _sin_pi_abs(m, D)) ** 2
    return float(weight / (B * N))


def k_probability(k, A, B, u, j, N, *, dps=50):
    """Conditional probability of one K value, to the requested TV precision.

    The law depends only on the fiber length ``N`` (not on its start) under
    the nonwrapping promise.  ``dps=None`` uses binary64; otherwise mpmath is
    run at ``dps`` decimal digits inside ``mp.workprec`` with a module lock.
    The result is returned as a Python float; its absolute error is at most a
    few ulps plus the requested precision slack.
    """
    _check_probability_args(A, B, u, j, N)
    if not (0 <= k < B):
        raise ValueError("k must lie in [0,B)")
    if dps is None:
        return _k_prob_float(k, A, B, u, j, N)
    prec = max(80, int(dps * 3.321928094887362) + 24)
    with _MP_LOCK:
        from mpmath import mp

        with mp.workprec(prec):
            D, sigma, p = _law_parameters(A, B, u, j)
            t = k * sigma - p
            m = min(abs(t), D - abs(t))
            if m == 0:
                weight = mp.mpf(N) ** 2
            else:
                r = (N * m) % D
                uu = r
                if 2 * uu > D:
                    uu = D - uu
                if uu == 0:
                    weight = mp.mpf(0)
                else:
                    weight = (
                        mp.sin(mp.pi * mp.mpf(uu) / D)
                        / mp.sin(mp.pi * mp.mpf(m) / D)
                    ) ** 2
            return float(weight / (B * N))


def k_probabilities(A, B, u, j, N, *, dps=50):
    """Return the exact conditional K law for k=0..B-1 as a list of floats.

    Intended for modest ``B`` in tests.  With ``dps=None`` the closed form is
    evaluated in binary64; otherwise mpmath is used at ``dps`` decimal digits
    inside ``mp.workprec``.  The returned probabilities are normalised by the
    exact identity ``sum_k s_k = B N`` rather than by numerically summing s_k.
    """
    _check_probability_args(A, B, u, j, N)
    if dps is None:
        return [_k_prob_float(k, A, B, u, j, N) for k in range(B)]
    prec = max(80, int(dps * 3.321928094887362) + 24)
    values = []
    with _MP_LOCK:
        from mpmath import mp

        with mp.workprec(prec):
            D, sigma, p = _law_parameters(A, B, u, j)
            for k in range(B):
                t = k * sigma - p
                m = min(abs(t), D - abs(t))
                if m == 0:
                    weight = mp.mpf(N) ** 2
                else:
                    r = (N * m) % D
                    uu = r
                    if 2 * uu > D:
                        uu = D - uu
                    if uu == 0:
                        weight = mp.mpf(0)
                    else:
                        weight = (
                            mp.sin(mp.pi * mp.mpf(uu) / D)
                            / mp.sin(mp.pi * mp.mpf(m) / D)
                        ) ** 2
                values.append(float(weight / (B * N)))
    return values


# Finite controls ---------------------------------------------------------


def _checks():
    import cmath
    import sys
    import time
    from collections import Counter, defaultdict
    from random import Random

    fails = []

    def check(name, ok, detail=""):
        print(("PASS " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
        if not ok:
            fails.append(name)

    def brute_fiber(a, b, A, B, u):
        pairs = [
            (a + u * (b - bp), bp)
            for bp in range(B)
            if 0 <= a + u * (b - bp) < A
        ]
        return pairs

    def direct_fiber_law(A, B, u, j, N, dps):
        """Direct complex geometric sum on the fiber interval, independent path."""
        D, sigma, p = _law_parameters(A, B, u, j)
        out = []
        if dps is None:
            for k in range(B):
                acc = 0j
                base = cmath.exp(2j * cmath.pi * ((k * sigma - p) % D) / D)
                z = 1 + 0j
                for _ in range(N):
                    acc += z
                    z *= base
                out.append((acc.real * acc.real + acc.imag * acc.imag) / (B * N))
            return out
        from mpmath import mp

        with mp.workprec(dps):
            for k in range(B):
                acc = mp.mpc(0)
                step = mp.exp(2j * mp.pi * mp.mpf((k * sigma - p) % D) / D)
                z = mp.mpc(1)
                for _ in range(N):
                    acc += z
                    z *= step
                out.append(float(abs(acc) ** 2 / (B * N)))
        return out

    def tv(a, b):
        return 0.5 * sum(abs(x - y) for x, y in zip(a, b))

    print("CPython", sys.version.split()[0])
    t0 = time.perf_counter()

    # 1. Fiber intervals against direct enumeration, including signed u.
    small = [
        (8, 4, 3),
        (8, 4, -2),
        (8, 4, 0),
        (8, 8, 1),
        (4, 8, 2),
        (6, 10, -3),
        (12, 18, 5),
        (8, 1, 2),
        (1, 8, 2),
        (1, 1, 0),
        (7, 7, -2),
        (16, 4, 7),
        (8, 4, 11),
        (8, 4, -13),
        (4, 8, -7),
    ]
    fiber_ok = True
    for A, B, u in small:
        for a in range(A):
            for b in range(B):
                lo, hi, N = fiber_interval(a, b, A, B, u)
                pairs = brute_fiber(a, b, A, B, u)
                want_lo = min(bp for _, bp in pairs)
                want_hi = max(bp for _, bp in pairs) + 1
                fiber_ok &= (lo, hi, N) == (want_lo, want_hi, len(pairs))
                fiber_ok &= (hi - lo == N)
    check("fiber intervals match direct enumeration", fiber_ok)

    # 2. Closed-form conditional law against a direct geometric sum, and the
    #    full explicit positive-sign QFT joint for small clocks.
    law_ok = True
    joint_ok = True
    for A, B, u in [(8, 4, 3), (8, 4, -2), (8, 4, 0), (6, 10, 3),
                    (10, 6, -3), (8, 4, -13), (4, 8, -7)]:
        seen = set()
        for a in range(A):
            for b in range(B):
                lo, hi, N = fiber_interval(a, b, A, B, u)
                if (lo, N) in seen:
                    continue
                seen.add((lo, N))
                for j in range(A):
                    closed = k_probabilities(A, B, u, j, N, dps=60)
                    direct = direct_fiber_law(A, B, u, j, N, None)
                    if tv(closed, direct) > 1e-11:
                        law_ok = False
    check("closed form matches direct fiber sum", law_ok)

    # 2b. Envelope construction: exact band counts, pointwise domination, and
    #     the proved constant overhead (the weights share a common scale).
    plan_ok = True
    worst_overhead = 0.0
    for A, B, u in small:
        for j in range(A):
            for N in range(1, B + 1):
                D, sigma, p, bands, weights, total = _plan(A, B, u % A, j, N)
                hist = Counter()
                ms = []
                for k in range(B):
                    t = k * sigma - p
                    m = min(abs(t), D - abs(t))
                    ms.append(m)
                    hist[-1 if m == 0 else m.bit_length() - 1] += 1
                counts = {bl: c for bl, _, _, c in bands}
                if dict(hist) != counts:
                    plan_ok = False
                wmap = {bl: w for (bl, _, _, _), w in zip(bands, weights)}
                top = max((bl for bl in counts if bl >= 0), default=0)
                scale = 1 << (2 * (top + 1))
                emap = {}
                for bl, blo, bhi, c in bands:
                    if bl >= 0:
                        pieces = _band_pieces(blo, bhi, p, sigma, D)
                        if sum(q for _, q in pieces) != c:
                            plan_ok = False
                    want = N * N * scale if bl < 0 else min(
                        N * N * scale, (D * D) << (2 * (top - bl))
                    )
                    emap[bl] = want
                    if wmap[bl] != c * want:
                        plan_ok = False
                for k, m in enumerate(ms):
                    if m == 0:
                        w = N * N
                    else:
                        w = (_sin_pi_abs((N * m) % D, D) / _sin_pi_abs(m, D)) ** 2
                    bl = -1 if m == 0 else m.bit_length() - 1
                    if w * scale > emap[bl] * (1 + 1e-9) + 1e-9:
                        plan_ok = False
                overhead = total / (scale * B * N)
                worst_overhead = max(worst_overhead, overhead)
                if not (1 - 1e-9 <= overhead <= 20 + 1e-9):
                    plan_ok = False
    check("envelope bands, domination, and constant overhead", plan_ok,
          f"worst 1/acceptance {worst_overhead:.3f}")

    # Explicit QFT joint on n=101, g=2 with no wrapping for these boxes.
    def explicit_joint(A, B, u, n=101, g=2):
        x = pow(g, u, n)
        groups = defaultdict(list)
        for a in range(A):
            for b in range(B):
                groups[(pow(g, a, n) * pow(x, b, n)) % n].append((a, b))
        ea = [[cmath.exp(2j * cmath.pi * j * a / A) for a in range(A)] for j in range(A)]
        eb = [[cmath.exp(2j * cmath.pi * k * b / B) for b in range(B)] for k in range(B)]
        law = {}
        for y, pairs in groups.items():
            for j in range(A):
                for k in range(B):
                    acc = 0j
                    for a, b in pairs:
                        acc += ea[j][a] * eb[k][b]
                    law[(y, j, k)] = (acc.real * acc.real + acc.imag * acc.imag) / (
                        A * A * B * B
                    )
        return law, groups

    for A, B, u in [(8, 4, 3), (8, 4, -2), (6, 10, 3), (8, 4, -13)]:
        n, g = 101, 2
        x = pow(g, u, n)
        bound = nonwrapping_bound(A, B, u)
        order = next(d for d in range(1, n) if pow(g, d, n) == 1)
        check(
            f"explicit-QFT fixture A={A} B={B} u={u} is nonwrapping",
            order > bound,
            f"ord={order} > {bound}",
        )
        joint, groups = explicit_joint(A, B, u, n, g)
        total = sum(joint.values())
        if abs(total - 1) > 1e-10:
            joint_ok = False
        for (y, j, k), p in joint.items():
            N = len(groups[y])
            want = (N / (A * B)) * (1 / A) * k_probability(k, A, B, u, j, N, dps=55)
            if abs(p - want) > 1e-10:
                joint_ok = False
                break
        if not joint_ok:
            break
    check("explicit positive-sign QFT joint matches fiber formula", joint_ok)

    # 3. Sampling against exact conditional laws on hostile small boxes.
    hostile = [
        (8, 4, 3),
        (8, 4, -2),
        (8, 4, 0),
        (8, 8, 1),
        (16, 8, 5),
        (4, 8, 2),
        (6, 10, 3),
        (12, 18, -5),
        (8, 1, 2),
        (1, 8, 2),
        (1, 1, 0),
        (3, 5, -2),
        (8, 4, -13),
        (4, 8, -7),
        (1024, 4, 1),  # large clock, near-integer and exact-integer centers
    ]
    sample_ok = True
    worst = 0.0
    for A, B, u in hostile:
        lengths = sorted({fiber_interval(a, b, A, B, u)[2]
                          for a in range(min(A, 32))
                          for b in range(B)})
        # Keep one witness per available fiber length.
        witnesses = {}
        for a in range(min(A, 32)):
            for b in range(B):
                lo, hi, N = fiber_interval(a, b, A, B, u)
                witnesses.setdefault(N, (a, b))
        js = {0, min(1, A - 1), A // 2, A - 1, min(2, A - 1)}
        # Add frequencies that hit exact, near-exact and wrapped centres.
        D, sigma, _ = _law_parameters(A, B, u, 1)
        targets = {0, 1, sigma // 2 if sigma > 1 else 0, max(0, sigma - 1),
                   max(0, D - sigma), D - 1}
        for j in range(min(A, 64)):
            _, _, pj = _law_parameters(A, B, u, j)
            if pj in targets or pj % max(1, sigma) == 0:
                js.add(j)
            if len(js) >= 8:
                break
        for N in lengths[:6]:
            a, b = witnesses[N]
            for j in sorted(js):
                exact = k_probabilities(A, B, u, j, N, dps=55)
                T = 20000 if B <= 8 else 12000
                rng = Random(1000 + 17 * A + 3 * B + 7 * u + 11 * j + N)
                cnt = [0] * B
                for _ in range(T):
                    cnt[sample_k(a, b, A, B, u, j, rng)] += 1
                freq = [c / T for c in cnt]
                value = tv(freq, exact)
                worst = max(worst, value)
                limit = 0.012 * (B / 8) ** 0.5 + 0.02
                if value > limit:
                    sample_ok = False
                    print(f"  bad K TV A={A} B={B} u={u} N={N} j={j}: {value:.4f}")
                    break
            if not sample_ok:
                break
        if not sample_ok:
            break
    check("conditional K sampler against exact law", sample_ok,
          f"worst TV {worst:.5f}")

    # 4. Whole-word TV against the explicit positive-sign QFT.
    word_ok = True
    for A, B, u in [(8, 4, 3), (8, 4, -2)]:
        n, g = 101, 2
        x = pow(g, u, n)
        joint, groups = explicit_joint(A, B, u, n, g)
        T = 60000
        rng = Random(9000 + A + B + u)
        cnt = Counter()
        for _ in range(T):
            cnt[sample_word(n, g, x, A, B, u, rng, eps=Fraction(1, 1 << 45))] += 1
        seen = set(cnt) | set(joint)
        value = 0.5 * sum(abs(cnt.get(cell, 0) / T - joint.get(cell, 0.0))
                          for cell in seen)
        if value > 0.035:
            word_ok = False
            print(f"  bad word TV A={A} B={B} u={u}: {value:.4f}")
        if set(cnt) - set(joint):
            word_ok = False
    check("whole word against explicit QFT", word_ok)

    # 5. Huge A, small B: direct fiber amplitudes are still enumerable.
    huge_ok = True
    A = 1 << 300
    B = 8
    n = 3 ** 200
    g = 2
    u = 5
    order = 2 * 3 ** 199
    if not order > nonwrapping_bound(A, B, u):
        huge_ok = False
    x = pow(g, u, n)
    for a, b, label in [(0, 0, "singleton"), (0, 2, "partial"),
                        (0, 7, "full"), (A - 1, 7, "edge singleton")]:
        lo, hi, N = fiber_interval(a, b, A, B, u)
        for j in [0, 1, 2, A // 2, A - 1]:
            exact = direct_fiber_law(A, B, u, j, N, 120)
            T = 4000
            rng = Random(20000 + 13 * j + N)
            cnt = [0] * B
            for _ in range(T):
                cnt[sample_k(a, b, A, B, u, j, rng, eps=Fraction(1, 1 << 45))] += 1
            value = 0.5 * sum(abs(cnt[k] / T - exact[k]) for k in range(B))
            if value > 0.05:
                huge_ok = False
                print(f"  bad huge-A {label} N={N} j={j}: {value:.4f}")
    rng = Random(31415)
    for _ in range(8):
        y, j, k = sample_word(n, g, x, A, B, u, rng,
                              eps=Fraction(1, 1 << 45))
        if not (0 <= y < n and 0 <= j < A and 0 <= k < B):
            huge_ok = False
    check("huge A (2^300), small B: draws match direct amplitudes", huge_ok)

    # 6. Huge B: exact special cases and local probabilities.
    huge_b_ok = True
    B = 1 << 300
    n = 3 ** 400
    g = 2
    # N=1: K is exactly uniform even with arbitrary shifts.
    A = B
    u = 1
    a, b = 0, 0
    _, _, N = fiber_interval(a, b, A, B, u)
    if N != 1:
        huge_b_ok = False
    for j in [0, 1, 123456789]:
        T = 12000
        rng = Random(30000 + j % 97)
        bins = [0] * 64
        for _ in range(T):
            k = sample_k(a, b, A, B, u, j, rng)
            if not (0 <= k < B):
                huge_b_ok = False
                break
            bins[k % 64] += 1
        value = 0.5 * sum(abs(c / T - 1 / 64) for c in bins)
        if value > 0.04:
            huge_b_ok = False
            print(f"  bad huge-B uniform j={j}: {value:.4f}")
    # N=B and integer centre: exact point mass at K=0.
    a, b = A - 1, 0
    _, _, N = fiber_interval(a, b, A, B, u)
    if N != B:
        huge_b_ok = False
    for _ in range(60):
        rng = Random(7 * _ + 3)
        if sample_k(a, b, A, B, u, 0, rng) != 0:
            huge_b_ok = False
            break
    check("huge B (2^300): uniform singleton and exact-centre point mass", huge_b_ok)

    # 7. Huge B, full fiber, half-integer centre and near-integer centre.
    huge_half_ok = True
    B = 1 << 200
    A = B << 1
    n = 3 ** 400
    g = 2
    u = 1
    a, b = 0, B - 1
    _, _, N = fiber_interval(a, b, A, B, u)
    if N != B:
        huge_half_ok = False
    j = 1  # sigma=2, p=1: centre at k=1/2; two equal leading peaks
    T = 16000
    rng = Random(444)
    cnt = Counter()
    for _ in range(T):
        cnt[sample_k(a, b, A, B, u, j, rng)] += 1
    for k in [0, 1, 2, 3, B // 2, B - 1]:
        want = k_probability(k, A, B, u, j, N, dps=50)
        got = cnt.get(k, 0) / T
        if abs(got - want) > 0.02:
            huge_half_ok = False
            print(f"  bad huge-B half k={k}: got {got} want {want}")
    # Near-integer centre: sigma=2^200, p=1, N=B; mass concentrates at K=0.
    sigma = 1 << 200
    B = 1 << 200
    A = B * sigma
    a, b = 0, B - 1
    _, _, N = fiber_interval(a, b, A, B, u)
    if N != B:
        huge_half_ok = False
    j = 1
    want0 = k_probability(0, A, B, u, j, N, dps=50)
    if not want0 > 1 - 1e-12:
        huge_half_ok = False
        print(f"  unexpected near-integer mass {want0}")
    rng = Random(555)
    for _ in range(80):
        if sample_k(a, b, A, B, u, j, rng) != 0:
            huge_half_ok = False
            break
    check("huge B: half-integer local masses and near-integer concentration",
          huge_half_ok)

    # 8. Strict eps path, precision hygiene, and probability-utility precision.
    strict_ok = True
    A, B, u = 8, 4, 3
    a, b, j = 0, 3, 1
    _, _, N = fiber_interval(a, b, A, B, u)
    exact = k_probabilities(A, B, u, j, N, dps=80)
    if tv(exact, direct_fiber_law(A, B, u, j, N, None)) > 1e-11:
        strict_ok = False
    try:
        from mpmath import mp

        before = mp.dps
        T = 1500
        rng = Random(777)
        cnt = [0] * B
        for _ in range(T):
            cnt[sample_k(a, b, A, B, u, j, rng,
                         eps=Fraction(1, 1 << 80))] += 1
        after = mp.dps
        if after != before:
            strict_ok = False
        value = 0.5 * sum(abs(cnt[k] / T - exact[k]) for k in range(B))
        if value > 0.09:
            strict_ok = False
            print(f"  bad strict-eps TV {value:.4f}")
    except ImportError:
        pass
    check("strict eps path and mpmath precision hygiene", strict_ok)

    # 9. No hidden long-register enumeration: a full-fiber 2^400 clock with a
    #    half-integer centre draws promptly and uses the non-shortcut path.
    started = time.perf_counter()
    Bbig = 1 << 400
    Abig = Bbig << 1
    ub = 1
    ab, bb = 0, Bbig - 1
    r = Random(999)
    for _ in range(5):
        sample_k(ab, bb, Abig, Bbig, ub, 12345, r)
    elapsed = time.perf_counter() - started
    check("huge-B draws do not enumerate the register", elapsed < 20.0,
          f"{elapsed:.3f}s for five 2^400-clock full-fiber draws")

    print(f"finite checks finished in {time.perf_counter() - t0:.1f}s")
    if fails:
        print("FAILED:", ", ".join(fails))
        raise SystemExit(1)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    import sys

    if "--check" in sys.argv[1:]:
        _checks()
    else:
        print("usage: python3 checks/short_log_line_sampler.py --check")
