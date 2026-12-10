"""Packed separable-root decision and small public-input factor extraction.

Run:
    python3 checks/separable_root_decision.py

Finite construction checked here.  With one anchor A = U and hash bits v,
H_j = D_j U^{v_j}, the raw bin product is

    G0(X) = (X^2 - A) * prod_j (X^2 - A H_j).

At an odd prime p (p not dividing the units), G0 has a root mod p exactly
when p is NOT in the bin: a square A already gives a root; if A is nonsquare
and some H_j is nonsquare then A H_j is square; and G0 has no root exactly
when A is nonsquare and every H_j is square.  Hence, by CRT, a unit-
discriminant product with the same local roots has a root mod N iff the bin
is empty.

G0 itself may have repeated factors modulo p, so it is never passed to the
decision oracle.  The query product F is packed.  For a relation query it
starts with the torsor polynomial f_T; for an occupancy query it starts
with 1.  Each radicand b (the A or A H_j above) is then placed as

    ((X - s)^2 - b k^2),       k a unit, s a shift,

with k and s chosen until the resultant of this quadratic against the
current product is a unit modulo N.  The quadratic has a root mod p iff b is
square mod p, so local root existence is unchanged; the resultant condition
makes every factor coprime to the others modulo every p | N.  The final
product therefore has gcd(disc(F), N) = 1, and that is asserted at the
decision interface before F is scanned.  The resultant is computed
efficiently by reducing P(s+Y) modulo Y^2 - b k^2 and taking the norm; the
radicand list is stored and the packed product is recompiled per query.

For chi = L_t - j L_u, the fixed field of ker(chi) inside Q(zeta_M),
M = lcm(t,u), is built by exact small-conductor Gaussian periods.  A
monogenic generator is regenerated until gcd(disc, N) = 1; nonunit
candidates are discarded and never reach the oracle.  Then f_T has a root
mod p iff chi(p) = 1, so F = packed(f_T, bin radicands) has a root mod N
iff every prime in the bin has chi(p) = 1.  On a singleton bin this is the
local ratio query; on a collision it is the conjunction.

For singleton bins the fired ratios determine the local log vector up to a
pivot.  The public aggregates y_t = L_t(N) are solved for the weighted
columns; CRT over d || l-1 and over the target primes l = 3,7,11 reconstructs
W_i = p_i^{e_i}; product/primality validation checks N.

The extraction touches N only through public operations: x mod N scans,
y_t = L_t(N), CRT and the packed unit-discriminant guard.  No runtime file
inputs are read.  The target product 3*7*11 = 231 exceeds each individual
fixture prime power.  The torsor polynomials are exact Gaussian periods, not
a claimed compact polynomial-time implementation.  No coefficient or
discriminant factor is used for recovery; the gcds below are only unit tests
or packing guards.
"""
from __future__ import annotations

import itertools
import sys
import time
from functools import cache
from math import gcd, lcm, prod
from typing import NamedTuple


# --------------------------------------------------------------- number theory

def factor_trial(n: int) -> list[tuple[int, int]]:
    """Exact trial factorization for public small moduli and test predictions."""
    out: list[tuple[int, int]] = []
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


@cache
def is_prime(n: int) -> bool:
    """Exact trial division for the tiny public candidate values."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


@cache
def primitive(t: int) -> int:
    factors = [p for p, _ in factor_trial(t - 1)]
    return next(g for g in range(2, t)
                if all(pow(g, (t - 1) // p, t) != 1 for p in factors))


@cache
def log_table(t: int, d: int) -> dict[int, int]:
    g = primitive(t)
    xi = pow(g, (t - 1) // d, t)
    table: dict[int, int] = {}
    z = 1
    for e in range(d):
        table[z] = e
        z = z * xi % t
    assert len(table) == d, (t, d, len(table))
    return table


def L(t: int, d: int, x: int) -> int:
    """L_{t,d}(x) = log_xi(x^{(t-1)/d}), xi = primitive(t)^{(t-1)/d}."""
    x %= t
    assert x != 0 and gcd(x, t) == 1, (t, d, x)
    return log_table(t, d)[pow(x, (t - 1) // d, t)]


def legendre(p: int, a: int) -> int:
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def crt(pairs: list[tuple[int, int]]) -> tuple[int, int]:
    modulus = prod(m for _, m in pairs)
    value = 0
    for r, m in pairs:
        part = modulus // m
        value = (value + r * part * pow(part, -1, m)) % modulus
    return value, modulus


def integer_nth_root(n: int, k: int) -> int:
    if k == 1:
        return n
    lo, hi = 1, 1 << ((n.bit_length() + k - 1) // k)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def prime_power(W: int) -> tuple[int, int] | None:
    if W == 1:
        return (1, 0)
    if W < 1:
        return None
    for e in range(W.bit_length(), 0, -1):
        base = integer_nth_root(W, e)
        if base >= 2 and base ** e == W and is_prime(base):
            return (base, e)
    return None


def validate_factor_record(values: list[int], N: int, slots: int
                           ) -> tuple[list[tuple[int, int]] | None, str | None]:
    if len(values) > slots:
        return None, "too many slots"
    pairs: list[tuple[int, int]] = []
    bases: set[int] = set()
    product = 1
    for W in values:
        if W == 1:
            continue
        if W < 1 or W > N:
            return None, f"out of range: {W}"
        pp = prime_power(W)
        if pp is None:
            return None, f"not a prime power: {W}"
        p, e = pp
        if p in bases:
            return None, f"repeated base: {p}"
        bases.add(p)
        pairs.append((p, e))
        product *= W
    if product != N:
        return None, f"product mismatch: {product} != {N}"
    pairs.sort()
    return pairs, None


# ------------------------------------------------------ polynomial arithmetic

def poly_mul(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return out


def poly_mul_mod(a: list[int], b: list[int], N: int) -> list[int]:
    a = [c % N for c in a]
    b = [c % N for c in b]
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % N
    return out


def poly_eval_mod(a: list[int], x: int, N: int) -> int:
    y = 0
    for c in reversed(a):
        y = (y * x + c) % N
    return y


def poly_deriv(a: list[int]) -> list[int]:
    return [i * a[i] for i in range(1, len(a))]


def has_root_mod(poly: list[int], N: int) -> bool:
    """Dense root-existence scan; test-scale decision only."""
    poly = [c % N for c in poly]
    for x in range(N):
        if poly_eval_mod(poly, x, N) == 0:
            return True
    return False


def roots_mod(poly: list[int], p: int) -> list[int]:
    poly = [c % p for c in poly]
    return [x for x in range(p) if poly_eval_mod(poly, x, p) == 0]


def raw_product(radicands: tuple[int, ...], modulus: int | None = None
                ) -> list[int]:
    """The unpacked product of the quadratics X^2 - b."""
    poly = [1]
    for b in radicands:
        factor = [-b, 0, 1]
        if modulus is None:
            poly = poly_mul(poly, factor)
        else:
            poly = poly_mul_mod(poly, [c % modulus for c in factor], modulus)
    return poly


# --------------------------------------------------- exact discriminant

def det_bareiss(matrix: list[list[int]]) -> int:
    n = len(matrix)
    if n == 0:
        return 1
    A = [row[:] for row in matrix]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            pivot = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if pivot is None:
                return 0
            A[k], A[pivot] = A[pivot], A[k]
            sign = -sign
        pv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = A[i][j] * pv - A[i][k] * A[k][j]
                assert num % prev == 0, (k, num, prev)
                A[i][j] = num // prev
        prev = pv
        for i in range(k + 1, n):
            A[i][k] = 0
    return sign * A[n - 1][n - 1]


def resultant(f: list[int], g: list[int]) -> int:
    m = len(f) - 1
    n = len(g) - 1
    assert m >= 0 and n >= 0
    if m == 0:
        return f[0] ** n
    if n == 0:
        return g[0] ** m
    size = m + n
    matrix: list[list[int]] = []
    for i in range(n):
        row = [0] * size
        row[i:i + len(f)] = f[:]
        matrix.append(row)
    for i in range(m):
        row = [0] * size
        row[i:i + len(g)] = g[:]
        matrix.append(row)
    return det_bareiss(matrix)


def discriminant(f: list[int]) -> int:
    n = len(f) - 1
    assert n >= 1 and f[-1] != 0
    r = resultant(f, poly_deriv(f))
    if (n * (n - 1) // 2) % 2:
        r = -r
    assert r % f[-1] == 0, (f, r)
    return r // f[-1]


# ------------------------------------------- cyclotomic rings and periods

@cache
def divisors(n: int) -> tuple[int, ...]:
    return tuple(d for d in range(1, n + 1) if n % d == 0)


def poly_div_exact(num: list[int], den: list[int]) -> list[int]:
    num = num[:]
    db = len(den) - 1
    lead = den[-1]
    q = [0] * (len(num) - db)
    for i in range(len(num) - 1, db - 1, -1):
        c = num[i]
        assert c % lead == 0, (c, lead)
        c //= lead
        q[i - db] = c
        if c:
            for j in range(db + 1):
                num[i - db + j] -= c * den[j]
    assert all(x == 0 for x in num[:db]), num[:db]
    return q


@cache
def cyclotomic(n: int) -> tuple[int, ...]:
    if n == 1:
        return (-1, 1)
    num = [-1] + [0] * (n - 1) + [1]
    den = [1]
    for d in divisors(n):
        if d < n:
            den = poly_mul(den, list(cyclotomic(d)))
    return tuple(poly_div_exact(num, den))


@cache
def build_monomials(M: int) -> tuple[tuple[int, ...], int, tuple[tuple[int, ...], ...]]:
    Phi = cyclotomic(M)
    deg = len(Phi) - 1
    mono: list[tuple[int, ...]] = []
    first = [0] * deg
    first[0] = 1
    mono.append(tuple(first))
    for _ in range(1, M):
        prev = mono[-1]
        carry = prev[deg - 1]
        nxt = [0] * deg
        for i in range(1, deg):
            nxt[i] = prev[i - 1]
        if carry:
            for i in range(deg):
                nxt[i] -= carry * Phi[i]
        mono.append(tuple(nxt))
    return Phi, deg, tuple(mono)


def vec_mul(u: tuple[int, ...] | list[int],
            v: tuple[int, ...] | list[int],
            Phi: tuple[int, ...]) -> list[int]:
    d = len(u)
    prod = [0] * (2 * d - 1)
    for i, ai in enumerate(u):
        if ai:
            for j, bj in enumerate(v):
                if bj:
                    prod[i + j] += ai * bj
    for k in range(2 * d - 2, d - 1, -1):
        c = prod[k]
        if c:
            for i in range(d):
                prod[k - d + i] -= c * Phi[i]
    return prod[:d]


def find_cycle_perm(M: int, reps: list[int], idx_of: dict[int, int]
                    ) -> tuple[list[int], int]:
    q = len(reps)
    if q == 1:
        return [0], 1
    for u in range(2, M):
        if gcd(u, M) != 1:
            continue
        perm = [idx_of[(u * rep) % M] for rep in reps]
        if len(set(perm)) < q:
            continue
        seen: set[int] = set()
        x = 0
        cycle: list[int] = []
        while x not in seen:
            seen.add(x)
            cycle.append(x)
            x = perm[x]
        if len(cycle) == q:
            return perm, u
    raise AssertionError(("no cycle generator", M, q))


class PeriodData(NamedTuple):
    Phi: tuple[int, ...]
    deg: int
    etas: tuple[tuple[int, ...], ...]
    reps: tuple[int, ...]
    q: int
    perm: tuple[int, ...]


def period_data(M: int, d: int, H: tuple[int, ...]) -> PeriodData:
    Phi, deg, mono = build_monomials(M)
    units = tuple(a for a in range(M) if gcd(a, M) == 1)
    assert len(units) % len(H) == 0
    reps: list[int] = []
    covered: set[int] = set()
    idx_of: dict[int, int] = {}
    for a in units:
        if a in covered:
            continue
        idx = len(reps)
        reps.append(a)
        for h in H:
            b = (a * h) % M
            covered.add(b)
            idx_of[b] = idx
    assert len(reps) * len(H) == len(units), (M, d, len(H), len(reps))
    q = len(reps)
    etas: list[tuple[int, ...]] = []
    for b in reps:
        eta = [0] * deg
        for h in H:
            v = mono[(b * h) % M]
            for i, c in enumerate(v):
                eta[i] += c
        etas.append(tuple(eta))
    perm = [0]
    if q > 1:
        perm, _ = find_cycle_perm(M, reps, idx_of)
    return PeriodData(Phi, deg, tuple(etas), tuple(reps), q, tuple(perm))


def orbit_min_poly(data: PeriodData, c: list[int]) -> tuple[int, ...] | None:
    q = data.q
    roots: list[list[int]] = []
    cur = list(range(q))
    for _ in range(q):
        vec = [0] * data.deg
        for b in range(q):
            if c[b]:
                eta = data.etas[cur[b]]
                for i in range(data.deg):
                    vec[i] += c[b] * eta[i]
        roots.append(vec)
        cur = [data.perm[x] for x in cur]
    for i in range(q):
        for j in range(i + 1, q):
            if roots[i] == roots[j]:
                return None
    coefficients: list[list[int]] = [[1] + [0] * (data.deg - 1)]
    for eta in roots:
        new = [[0] * data.deg for _ in range(len(coefficients) + 1)]
        for k, old in enumerate(coefficients):
            for i in range(data.deg):
                new[k + 1][i] += old[i]
            prod_vec = vec_mul(eta, old, data.Phi)
            for i in range(data.deg):
                new[k][i] -= prod_vec[i]
        coefficients = new
    f: list[int] = []
    for vec in coefficients:
        if any(c != 0 for c in vec[1:]):
            return None
        f.append(vec[0])
    if len(f) - 1 != q or f[-1] == 0:
        return None
    return tuple(f)


# ---------------------------------------------------------- packed products

MASK64 = (1 << 64) - 1


class SmallRNG:
    """Deterministic public pseudo-random stream for packing choices."""

    def __init__(self, seed: int):
        self.state = (seed & MASK64) or 1

    def next(self) -> int:
        self.state = (6364136223846793005 * self.state
                      + 1442695040888963407) & MASK64
        return self.state >> 11


def shift_poly_mod(P: list[int], s: int, N: int) -> list[int]:
    """Return P(s+Y) with coefficients reduced modulo N."""
    Q: list[int] = []
    for c in reversed(P):
        c %= N
        if not Q:
            Q = [c]
        else:
            new = [0] * (len(Q) + 1)
            for i, qi in enumerate(Q):
                new[i] = (new[i] + qi * s) % N
                new[i + 1] = (new[i + 1] + qi) % N
            new[0] = (new[0] + c) % N
            Q = new
    return Q or [0]


def norm_mod(P: list[int], s: int, d: int, N: int) -> int:
    """Norm of P(s+Y) modulo Y^2-d, i.e. Res(P(X), (X-s)^2-d), mod N."""
    Q = shift_poly_mod(P, s, N)
    even = odd = 0
    dpow = 1
    for j, c in enumerate(Q):
        if j % 2 == 0:
            even = (even + c * dpow) % N
        else:
            odd = (odd + c * dpow) % N
            dpow = dpow * d % N
    return (even * even - d * odd * odd) % N


class TorsorEngine:
    """Public rows, packed query products, and a unit-disc oracle guard."""

    def __init__(self, N: int):
        self.N = N
        self.oracle_calls = 0
        self.packed_products = 0
        self.accepted_torsors = 0
        self.regenerated = 0
        self.rejected_periods = 0
        self._period_cache: dict[tuple[int, int, tuple[int, ...]], PeriodData] = {}
        self._torsor_cache: dict[tuple[int, int, tuple[int, ...]],
                                tuple[tuple[int, ...], int, object]] = {}
        self._packed_cache: dict[tuple[tuple[int, ...], tuple[int, ...] | None],
                                 tuple[tuple[int, ...], int]] = {}

    # ---------------------------------------------------------- oracle
    def decide(self, poly: list[int] | tuple[int, ...], label: object = ()) -> bool:
        """The only public root-decision interface; asserts unit disc first."""
        disc = discriminant(list(poly))
        g = gcd(abs(disc), self.N)
        if g != 1:
            raise AssertionError(("nonunit product reached the oracle",
                                  self.N, label, g))
        self.oracle_calls += 1
        return has_root_mod(list(poly), self.N)

    # ------------------------------------------------------ torsor polys
    def character_values(self, t: int, u: int, j: int, d: int
                         ) -> tuple[int, list[int], tuple[int, ...]]:
        M = t if t == u else lcm(t, u)
        values = [0] * M
        for a in range(M):
            if gcd(a, M) != 1:
                continue
            values[a] = (L(t, d, a % t) - j * L(u, d, a % u)) % d
        units = tuple(a for a in range(M) if gcd(a, M) == 1)
        H = tuple(a for a in units if values[a] % d == 0)
        return M, values, H

    def _period(self, M: int, d: int, H: tuple[int, ...]) -> PeriodData:
        key = (M, d, H)
        data = self._period_cache.get(key)
        if data is None:
            data = period_data(M, d, H)
            self._period_cache[key] = data
        return data

    def _candidates(self, q: int) -> list[list[int]]:
        cands: list[list[int]] = [[1] + [0] * (q - 1)]
        for i in range(q):
            for k in range(q):
                if i == k:
                    continue
                c = [0] * q
                c[i] = 1
                c[k] = -1
                cands.append(c)
        for i in range(q):
            for k in range(q):
                if i == k:
                    continue
                c = [0] * q
                c[i] = 1
                c[k] = 1
                cands.append(c)
        extras = ([1, 2] + [0] * (q - 2),
                  [1, 0, 1] + [0] * (q - 3) if q >= 3 else [],
                  [1, 2, 3] + [0] * (q - 3) if q >= 3 else [],
                  [2, 1] + [0] * (q - 2))
        for c in extras:
            if len(c) == q:
                cands.append(list(c))
        return cands

    def torsor_polynomial(self, t: int, u: int, j: int, d: int
                          ) -> tuple[tuple[int, ...], int, object]:
        """Return a monogenic torsor polynomial with unit disc at N.

        Nonunit candidates are discarded here and never reach decide().
        """
        M, _, H = self.character_values(t, u, j, d)
        key = (M, d, H)
        cached = self._torsor_cache.get(key)
        if cached is not None:
            return cached
        data = self._period(M, d, H)
        if data.q == 1:
            result = ((0, 1), 1, "trivial-X")
            self._torsor_cache[key] = result
            self.accepted_torsors += 1
            return result
        for c in self._candidates(data.q):
            f = orbit_min_poly(data, c)
            if f is None or len(f) - 1 != data.q:
                continue
            disc = discriminant(list(f))
            g = gcd(abs(disc), self.N)
            desc = ("period" if c == [1] + [0] * (data.q - 1) else tuple(c))
            if g != 1:
                if desc == "period":
                    self.rejected_periods += 1
                continue
            if desc != "period":
                self.regenerated += 1
            self.accepted_torsors += 1
            result = (f, disc, desc)
            self._torsor_cache[key] = result
            return result
        raise AssertionError(("no unit-discriminant generator", M, d, self.N))

    # ----------------------------------------------------- packing
    def _pack_seed(self, radicands: tuple[int, ...], base: tuple[int, ...] | None
                   ) -> int:
        seed = 0x9E3779B97F4A7C15 ^ self.N
        for c in base or ():
            seed = (seed * 1000003 + (c % self.N)) & MASK64
        for b in radicands:
            seed = (seed * 1000003 + (b % self.N)) & MASK64
        return seed or 1

    def _pack_quadratic(self, P: list[int], b: int, rng: SmallRNG
                        ) -> tuple[int, int, int]:
        N = self.N
        if gcd(b, N) != 1:
            raise AssertionError(("nonunit radicand", b, N))
        for _ in range(4000):
            k = 1 + rng.next() % (N - 1)
            if gcd(k, N) != 1:
                continue
            s = rng.next() % N
            d = (b % N) * (k * k % N) % N
            if gcd(d, N) != 1:
                continue
            if gcd(norm_mod(P, s, d, N), N) == 1:
                return k, s, d
        for k in range(1, min(N, 64)):
            if gcd(k, N) != 1:
                continue
            for s in range(min(N, 128)):
                d = (b % N) * (k * k % N) % N
                if gcd(d, N) != 1:
                    continue
                if gcd(norm_mod(P, s, d, N), N) == 1:
                    return k, s, d
        raise AssertionError(("packing failed", N, b))

    def packed_product(self, radicands: tuple[int, ...],
                       base: tuple[int, ...] | None = None
                       ) -> tuple[int, ...]:
        """Recompile the packed product from its radicands and optional f_T."""
        key = (tuple(radicands), tuple(base) if base is not None else None)
        cached = self._packed_cache.get(key)
        if cached is not None:
            return cached[0]
        P = [c % self.N for c in (base if base is not None else [1])]
        if base is not None:
            base_disc = discriminant(P)
            if gcd(abs(base_disc), self.N) != 1:
                raise AssertionError(("nonunit base polynomial", self.N))
        if not radicands:
            raise AssertionError("packed product needs at least one radicand")
        rng = SmallRNG(self._pack_seed(radicands, base))
        for b in radicands:
            k, s, d = self._pack_quadratic(P, b, rng)
            Q = [(s * s - d) % self.N, (-2 * s) % self.N, 1]
            P = poly_mul_mod(P, Q, self.N)
        disc = discriminant(P)
        g = gcd(abs(disc), self.N)
        if g != 1:
            raise AssertionError(("packed product has nonunit disc",
                                  self.N, radicands, g))
        self.packed_products += 1
        self._packed_cache[key] = (tuple(P), disc)
        return tuple(P)

    def occupancy(self, radicands: tuple[int, ...], label: object = ()) -> bool:
        F = self.packed_product(radicands)
        return self.decide(F, ("occupancy", label))

    def relation_query(self, radicands: tuple[int, ...], t: int, u: int,
                       j: int, d: int, label: object = ()) -> bool:
        f, _, _ = self.torsor_polynomial(t, u, j, d)
        F = self.packed_product(radicands, base=f)
        return self.decide(F, ("relation", label, t, u, j, d))


# ------------------------------------------------------------ bin system

class Bin(NamedTuple):
    g: int
    v: tuple[int, ...]
    radicands: tuple[int, ...]
    empty: bool


def bin_radicands(N: int, U: int, D: list[int], v: tuple[int, ...]
                  ) -> tuple[int, ...]:
    A = U % N
    radicands = [A]
    for Dj, vj in zip(D, v):
        H = (Dj * pow(A, vj, N)) % N
        radicands.append((A * H) % N)
    return tuple(radicands)


def build_bins(engine: TorsorEngine, U: list[int], D: list[int]) -> list[Bin]:
    if len(U) != 1:
        raise AssertionError("single-anchor formula; >1 anchor needs the "
                             "earlier-anchor square terms")
    bins: list[Bin] = []
    for g in range(1, len(U) + 1):
        for v in itertools.product((0, 1), repeat=len(D)):
            radicands = bin_radicands(engine.N, U[g - 1], D, v)
            empty = engine.occupancy(radicands, (g, v))
            bins.append(Bin(g, v, radicands, empty))
    return bins


def bin_contains(p: int, g: int, v: tuple[int, ...],
                 U: list[int], D: list[int]) -> bool:
    """Predicted membership for assertions only; uses p, not the reduction."""
    A = U[g - 1] % p
    if legendre(p, A) != -1:
        return False
    for Dj, vj in zip(D, v):
        H = (Dj * pow(A, vj, p)) % p
        if legendre(p, H) != 1:
            return False
    return True


# ---------------------------------------------------------- decoding

class AmbiguousBin(Exception):
    """A bin has no single consistent local ratio (collision or no pivot)."""


def collect_ratio_columns(engine: TorsorEngine, bins: list[Bin],
                          rows_by_d: dict[int, list[int]]
                          ) -> tuple[list[Bin], dict[int, dict]]:
    nonempty = [b for b in bins if not b.empty]
    data: dict[int, dict] = {}
    for d, rows in rows_by_d.items():
        assert all((t - 1) % d == 0 for t in rows), (d, rows)
        assert all(gcd(t, engine.N) == 1 for t in rows), (d, rows)
        ys = {t: L(t, d, engine.N) for t in rows}
        cols: list[dict] = []
        for b in nonempty:
            pivot = None
            for u in rows:
                unit = True
                for j in range(d):
                    if j == 1:
                        continue
                    if engine.relation_query(b.radicands, u, u, j, d,
                                             (b.g, b.v)):
                        unit = False
                        break
                if unit:
                    pivot = u
                    break
            if pivot is None:
                raise AmbiguousBin(("no unit pivot", d, b.g, b.v))
            ratios: dict[int, int] = {}
            for t in rows:
                fired = [j for j in range(d)
                         if engine.relation_query(b.radicands, t, pivot, j, d,
                                                  (b.g, b.v))]
                if len(fired) != 1:
                    raise AmbiguousBin(("no single ratio", d, b.g, b.v,
                                        t, pivot, fired))
                ratios[t] = fired[0]
            cols.append({"bin": b, "pivot": pivot, "ratios": ratios})
        data[d] = {"rows": rows, "ys": ys, "cols": cols}
    return nonempty, data


def solve_mod(rows: list[int], ys: dict[int, int],
              cols: list[dict], d: int) -> list[int]:
    b = len(cols)
    if b == 0:
        return []
    R = [[col["ratios"][t] % d for col in cols] for t in rows]
    y = [ys[t] % d for t in rows]
    m = len(rows)
    A = [R[i][:] + [y[i]] for i in range(m)]
    pivot_cols: list[int] = []
    rank = 0
    for c in range(b):
        pivot = next((i for i in range(rank, m) if A[i][c] % d), None)
        if pivot is None:
            continue
        A[rank], A[pivot] = A[pivot], A[rank]
        inv = pow(A[rank][c], -1, d)
        A[rank] = [(x * inv) % d for x in A[rank]]
        for i in range(m):
            if i != rank and A[i][c] % d:
                factor = A[i][c] % d
                A[i] = [(A[i][j] - factor * A[rank][j]) % d
                        for j in range(b + 1)]
        pivot_cols.append(c)
        rank += 1
        if rank == m:
            break
    for i in range(rank, m):
        if all(A[i][j] % d == 0 for j in range(b)) and A[i][b] % d != 0:
            raise AmbiguousBin(("inconsistent aggregate system", d, A[i]))
    if len(pivot_cols) < b:
        raise AmbiguousBin(("rank-deficient aggregate system", d,
                            len(pivot_cols), b))
    w = [0] * b
    for i, c in enumerate(pivot_cols):
        w[c] = A[i][b] % d
    for i, t in enumerate(rows):
        assert sum(R[i][c] * w[c] for c in range(b)) % d == y[i] % d
    return w


TARGETS: dict[int, tuple[int, ...]] = {3: (2,), 7: (2, 3), 11: (2, 5)}


def decode_columns(nonempty: list[Bin], data: dict[int, dict]) -> list[int]:
    """Solve weighted columns and CRT the individual target powers."""
    xvals: dict[tuple[int, int, int], int] = {}
    for d, info in data.items():
        w = solve_mod(info["rows"], info["ys"], info["cols"], d)
        for ci, col in enumerate(info["cols"]):
            for ell, ds in TARGETS.items():
                if d in ds:
                    xvals[(ci, ell, d)] = col["ratios"][ell] * w[ci] % d
    Ws: list[int] = []
    for ci, _ in enumerate(nonempty):
        residues: list[tuple[int, int]] = []
        for ell, ds in TARGETS.items():
            X, _ = crt([(xvals[(ci, ell, d)], d) for d in ds])
            gell = primitive(ell)
            residues.append((pow(gell, X, ell), ell))
        W, modulus = crt(residues)
        assert W < modulus, (W, modulus)
        Ws.append(W)
    return Ws


# ------------------------------------------------------------- fixtures

ROWS_BY_D: dict[int, list[int]] = {
    2: [3, 7, 11],
    3: [7, 19],
    5: [11, 31],
}
U_MAIN = [5]             # single anchor; no earlier-anchor condition
D_MAIN = [2]             # 13 -> v=1, 17 -> v=0
U_CONTROL = [5]
D_CONTROL = [4]          # both primes in v=0; v=1 empty
TARGET_PRODUCT = prod(TARGETS)


def check(name: str, condition: bool, detail: str = "") -> None:
    if not condition:
        raise AssertionError(f"{name}" + (f": {detail}" if detail else ""))
    print(f"PASS {name}" + (f" [{detail}]" if detail else ""))


# ------------------------------------------------------------------ checks

def check_main(N: int) -> TorsorEngine:
    engine = TorsorEngine(N)
    bins = build_bins(engine, U_MAIN, D_MAIN)
    primes = [p for p, _ in factor_trial(N)]

    occupancy_bad: list[str] = []
    for b in bins:
        expected_empty = not any(bin_contains(p, b.g, b.v, U_MAIN, D_MAIN)
                                 for p in primes)
        if b.empty != expected_empty:
            occupancy_bad.append(f"bin {b.g}{b.v} empty={b.empty}")
        raw = raw_product(b.radicands)
        packed = engine.packed_product(b.radicands)
        for p in primes:
            raw_root = has_root_mod(raw, p)
            packed_root = has_root_mod(list(packed), p)
            member = bin_contains(p, b.g, b.v, U_MAIN, D_MAIN)
            if raw_root != (not member):
                occupancy_bad.append(f"raw root {p} {b.g}{b.v}")
            if packed_root != raw_root:
                occupancy_bad.append(f"packed root {p} {b.g}{b.v}")
    check(f"N={N} occupancy", not occupancy_bad,
          f"bins={len(bins)}, all occupied, packed decisions, local roots; "
          f"errors={occupancy_bad[:3]}")
    if any(b.empty for b in bins):
        raise AssertionError("main fixture lost an occupied bin")
    if not all(legendre(p, U_MAIN[0]) == -1 for p in primes):
        raise AssertionError("single anchor is not nonsquare at every prime")

    nonempty, data = collect_ratio_columns(engine, bins, ROWS_BY_D)
    relation_bad: list[str] = []
    true_rails = 0
    false_rails = 0
    for d, info in data.items():
        rows = info["rows"]
        for col in info["cols"]:
            b = col["bin"]
            members = [p for p in primes
                       if bin_contains(p, b.g, b.v, U_MAIN, D_MAIN)]
            if len(members) != 1:
                relation_bad.append(f"not singleton {d} {b.g}{b.v}")
                continue
            p = members[0]
            pivot = col["pivot"]
            pivot_value = L(pivot, d, p % pivot)
            if pivot_value == 0:
                relation_bad.append(f"zero pivot {d} {b.g}{b.v}")
                continue
            rawG = raw_product(b.radicands)
            rawG_root = has_root_mod(rawG, p)
            for t in rows:
                expected = L(t, d, p % t) * pow(pivot_value, -1, d) % d
                if col["ratios"][t] != expected:
                    relation_bad.append(f"ratio {d} {p} {t}")
                f, _, _ = engine.torsor_polynomial(t, pivot, expected, d)
                packed = engine.packed_product(b.radicands, base=f)
                # Local verification only; the mod-N oracle is engine.decide.
                if has_root_mod(list(packed), p) != (rawG_root
                                                     or has_root_mod(list(f), p)):
                    relation_bad.append(f"packed relation root {d} {p} {t}")
                wrong = (expected + 1) % d
                if engine.relation_query(b.radicands, t, pivot, wrong, d,
                                         (b.g, b.v)):
                    relation_bad.append(f"false rail {d} {p} {t}")
                true_rails += 1
                false_rails += 1
    check(f"N={N} relation ratios", not relation_bad,
          f"d={sorted(data)}; {true_rails} true rails, "
          f"{false_rails} false rails; errors={relation_bad[:3]}")

    primitive.cache_clear()
    log_table.cache_clear()
    original_factor = globals()["factor_trial"]
    factor_calls: list[int] = []

    def spy_factor(n: int) -> list[tuple[int, int]]:
        factor_calls.append(n)
        return original_factor(n)

    globals()["factor_trial"] = spy_factor
    try:
        Ws = decode_columns(nonempty, data)
    finally:
        globals()["factor_trial"] = original_factor
    check(f"N={N} extraction made no local factor query",
          N not in factor_calls,
          f"trial divisions={sorted(set(factor_calls))}")

    pairs, error = validate_factor_record(Ws, N, len(bins))
    known = sorted(factor_trial(N))
    extraction_ok = (pairs == known and error is None
                     and prod(Ws) == N
                     and all(W < TARGET_PRODUCT for W in Ws))
    check(f"N={N} extraction", extraction_ok,
          f"Ws={Ws}, pairs={pairs}, errors={error}")

    accepted = list(engine._torsor_cache.values())
    unit_ok = (bool(accepted)
               and all(gcd(abs(disc), N) == 1 for _, disc, _ in accepted)
               and engine.packed_products > 0
               and engine.rejected_periods >= 1
               and engine.regenerated >= 1)
    check(f"N={N} unit-disc interface", unit_ok,
          f"decisions={engine.oracle_calls}, "
          f"packed={engine.packed_products}, "
          f"regenerated={engine.regenerated}, "
          f"rejected_periods={engine.rejected_periods}")
    return engine


def check_controls() -> TorsorEngine:
    engine = TorsorEngine(221)
    bins = build_bins(engine, U_CONTROL, D_CONTROL)
    primes = [p for p, _ in factor_trial(221)]
    collision = next(b for b in bins if b.v == (0,))
    empty = next(b for b in bins if b.v == (1,))
    occupancy_ok = (not collision.empty and empty.empty
                    and all(bin_contains(p, collision.g, collision.v,
                                         U_CONTROL, D_CONTROL)
                            for p in primes)
                    and not any(bin_contains(p, empty.g, empty.v,
                                             U_CONTROL, D_CONTROL)
                                for p in primes))
    for b in (collision, empty):
        raw = raw_product(b.radicands)
        packed = engine.packed_product(b.radicands)
        for p in primes:
            member = bin_contains(p, b.g, b.v, U_CONTROL, D_CONTROL)
            raw_root = has_root_mod(raw, p)
            # Local verification only; the mod-N oracle is engine.decide.
            if raw_root != (not member):
                occupancy_ok = False
            if has_root_mod(list(packed), p) != raw_root:
                occupancy_ok = False
    check("control collision/empty occupancy", occupancy_ok,
          "v=0 collision nonempty, v=1 empty, packed local roots match")

    relation_ok = (
        engine.relation_query(collision.radicands, 7, 11, 1, 2,
                              (collision.g, collision.v))
        and not engine.relation_query(collision.radicands, 3, 7, 1, 2,
                                      (collision.g, collision.v))
        and not engine.relation_query(collision.radicands, 3, 7, 0, 2,
                                      (collision.g, collision.v))
    )
    check("control collision conjunction", relation_ok,
          "one true pair, two false pairs across the two primes")

    rejected = False
    try:
        collect_ratio_columns(engine, bins, ROWS_BY_D)
    except AmbiguousBin as exc:
        rejected = "no single ratio" in str(exc)
    check("control collision rejected as singleton", rejected,
          "ratio collection refuses the collision")
    check("control empty-bin relation",
          engine.relation_query(empty.radicands, 3, 7, 0, 2,
                                (empty.g, empty.v)),
          "G has a root at both primes")
    return engine


def hensel_lift(f: list[int], p: int, e: int, root: int) -> int:
    modulus = p
    target = p ** e
    root %= p
    assert poly_eval_mod(f, root, p) == 0
    assert poly_eval_mod(poly_deriv(f), root, p) % p != 0
    while modulus < target:
        new_modulus = min(modulus * modulus, target)
        fr = poly_eval_mod(f, root, new_modulus)
        fpr = poly_eval_mod(poly_deriv(f), root, new_modulus)
        root = (root - fr * pow(fpr, -1, new_modulus)) % new_modulus
        modulus = new_modulus
    return root


def check_lifts() -> None:
    N = 2873
    engine = TorsorEngine(N)
    bins = build_bins(engine, U_CONTROL, D_CONTROL)
    empty = next(b for b in bins if b.empty)
    G = raw_product(empty.radicands)
    r13 = roots_mod(G, 13)[0]
    lift13 = hensel_lift(G, 13, 2, r13)
    r17 = roots_mod(G, 17)[0]
    combined, _ = crt([(lift13, 169), (r17, 17)])
    G_ok = (poly_eval_mod(G, lift13, 169) == 0
            and poly_eval_mod(G, combined, N) == 0)
    f, _, _ = engine.torsor_polynomial(31, 11, 1, 5)
    rf = roots_mod(list(f), 13)[0]
    lift_f = hensel_lift(list(f), 13, 2, rf)
    f_ok = poly_eval_mod(list(f), lift_f, 169) == 0
    check("simple lifts and CRT", G_ok and f_ok,
          f"G root {r13}->{lift13}, CRT {combined}; "
          f"torsor root {rf}->{lift_f}")


def main() -> int:
    started = time.perf_counter()
    print("command: python3 checks/separable_root_decision.py")
    engines = [check_main(221), check_main(2873)]
    control_engine = check_controls()
    check_lifts()
    elapsed = time.perf_counter() - started
    all_engines = engines + [control_engine]
    decisions = sum(e.oracle_calls for e in all_engines)
    packed = sum(e.packed_products for e in all_engines)
    torsors = sum(e.accepted_torsors for e in all_engines)
    regenerated = sum(e.regenerated for e in all_engines)
    print(f"SUMMARY decisions={decisions} packed={packed} "
          f"torsors={torsors} regenerated={regenerated} "
          f"elapsed={elapsed:.2f}s")
    print("ALL PACKED-UNIT-DISCRIMINANT CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
