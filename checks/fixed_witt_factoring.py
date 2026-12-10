"""Fixed-Witt quaternary reduction: exact finite checks.

Run: python3 checks/fixed_witt_factoring.py

Scope. For odd N with more than one prime factor and gcd(N,D)=1, the public
challenge is

    N, k in {1,2}, M = P1 P2, Q = <1, kN, -M, -D k M N>,

where P1 != P2 are primes 3 mod 8, (-kN/Pi) = +1, M = v^2 mod N for a
private uniform root v, and P1,P2 are produced by the masked prime-pair
sampler with t = 1.  Given a primitive rational zero (X,Y,Z,W) of Q, the
check exercises the exits

  * a proper gcd of any coordinate with N;
  * Z a unit: r = X/Z is a root of M, compared with v;
  * N | Z: gcd(X,N) before division (nonsquarefree N included);
  * after N | X,Z, a unit W gives s = Y/(vW) with s^2 = D mod N;
  * W,Y nonunits: gcd checks, or the primitive normalization contradiction;
  * two independent roots of the fixed D are compared for a proper gcd.

The point oracle.  PARI/GP qfsolve is used only to produce exact fixture
points and to exhibit its scalar no-point return.  qfsolve is a declared
finite exact oracle: its local solubility tests and determinant work can
expose the factors of N (the determinant of Q contains N), and this check
does not bound its cost.  It is never used as the reduction; every
arithmetic step below is exact integer/rational arithmetic, and the
reduction receives only the public data and the point.

What is checked.  Masked prime-pair data and congruences; a finite sweep of
all odd N<200 with more than one distinct prime factor through the N|Z,
unit-W exit; every reduction exit on deterministic algebraic/CRT fixtures;
exact qfsolve points on small fixtures; the zero-vector rejection (zero vs.
point); the sqrt(D) root uniformity across independent masked challenges;
determinant squareclasses
D = 1, -1, 2, -2, 3, 5, M on a fixed modulus; the isotropic-line extraction
from a j-plane in H^(j-1) perp Q by rational linear algebra; and an
end-to-end recursive factorization on representative N.

No claims.  These are finite, reproducible checks on listed inputs with
fixed seeds.  The timing numbers are one-run observations, not asymptotic
or benchmark claims.  No bit-complexity bound is asserted here: qfsolve is
a finite exact reference oracle whose cost this check does not bound, and
the script does not bound the bit cost of the prime search, the rational
parametrizations, or the reduction on growing input.

Sources: claims/prescribed-square-prime-pair-compression.md,
log/2026-12-06-joint-ray-norm-packets.md and
claims/fixed-witt-space-factoring-hardness.md.
"""
from dataclasses import dataclass
from fractions import Fraction
from importlib.metadata import version as dist_version
from math import gcd, lcm
from platform import python_version
from random import Random
from time import perf_counter

try:
    from cypari2 import Pari
except ImportError as exc:  # pragma: no cover - environment check
    raise SystemExit('this check requires cypari2/PARI: %s' % exc) from exc


# ---------------------------------------------------------------------------
# Integer arithmetic


_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact deterministic Miller-Rabin on the fixture range (< 2**64)."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    if n >= 1 << 64:
        raise ValueError('fixture prime test is certified only below 2**64')
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def jacobi(a, n):
    """Jacobi symbol (a/n), n odd positive."""
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def crt_mod_8(residue, N):
    """The unique c in [0,8N) with c = residue mod N and c = 3 mod 8."""
    k = ((3 - residue) * pow(N, -1, 8)) % 8
    c = residue + N * k
    assert c % N == residue % N and c % 8 == 3
    return c


def integer_root(n, e):
    """Floor of the positive e-th root, exact binary search."""
    if e == 1:
        return n
    lo, hi = 1, 1 << ((n.bit_length() + e - 1) // e + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** e <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def perfect_power(n):
    """Return (base, exponent) with exponent >= 2 maximal, or None."""
    for e in range(n.bit_length(), 1, -1):
        a = integer_root(n, e)
        if a > 1 and a ** e == n:
            return a, e
    return None


def is_rational_square(n):
    a = integer_root(n, 2)
    return a * a == n


def distinct_prime_factors(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


def primitive_point(point):
    """Clear denominators and divide the common content.

    The zero tuple stays zero; this is the only normalization used before
    the reduction reads residues modulo N.
    """
    den = 1
    for x in point:
        den = lcm(den, Fraction(x).denominator)
    ints = [int(Fraction(x) * den) for x in point]
    g = 0
    for x in ints:
        g = gcd(g, abs(x))
    if g > 1:
        ints = [x // g for x in ints]
    return tuple(ints)


# ---------------------------------------------------------------------------
# Rational linear algebra (fixed small dimension)


def nullspace(matrix):
    """Rational basis of the nullspace, rows as lists of Fractions."""
    a = [[Fraction(x) for x in row] for row in matrix]
    m = len(a)
    n = len(a[0]) if m else 0
    pivots = []
    r = 0
    for c in range(n):
        p = None
        for i in range(r, m):
            if a[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        f = a[r][c]
        a[r] = [x / f for x in a[r]]
        for i in range(m):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [a[i][j] - f * a[r][j] for j in range(n)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    out = []
    for free in range(n):
        if free in pivots:
            continue
        v = [Fraction(0)] * n
        v[free] = 1
        for i, c in enumerate(pivots):
            v[c] = -a[i][free]
        out.append(v)
    return out


def rank(matrix):
    """Exact rational rank."""
    a = [[Fraction(x) for x in row] for row in matrix]
    m = len(a)
    n = len(a[0]) if m else 0
    r = 0
    for c in range(n):
        p = None
        for i in range(r, m):
            if a[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        f = a[r][c]
        a[r] = [x / f for x in a[r]]
        for i in range(m):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [a[i][j] - f * a[r][j] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


# ---------------------------------------------------------------------------
# The public form and the masked prime-pair challenge


def q_diagonal(N, k, M, D):
    """The named public form Q = <1, kN, -M, -D k M N>.

    D is the residual determinant squareclass.  The log's equation (3) is
    the special case D=2, k=1; the general D is the fixed-Witt form.
    """
    return (1, k * N, -M, -D * k * M * N)


def q_value(diagonal, point):
    return sum(a * x * x for a, x in zip(diagonal, point))


def form_determinant(N, k, M, D):
    return D * (k * M * N) ** 2


@dataclass(frozen=True)
class Challenge:
    N: int
    k: int
    P1: int
    P2: int
    M: int
    v: int
    tries: int


def masked_prime_pair(N, k, seed):
    """The t=1 masked prime-pair sampler, with exact small-fixture tests.

    Draws independent uniform units s,v, sets b1=s and b2=v^2/s, lifts each
    residue to c_i = b_i mod N, 3 mod 8, and j_i uniform in [B,2B),
    B=N^3, P_i=c_i+8N j_i.  Retains distinct primes with (-kN/P_i)=+1.
    """
    if k not in (1, 2):
        raise ValueError('k must be 1 or 2')
    if k == 1 and is_rational_square(N):
        # P = 3 mod 8 gives (-1/P) = -1 and (N/P) = 1 when N is a square,
        # so (-N/P) = -1 for every eligible prime.  Only k = 2 can succeed.
        raise ValueError('k=1 is impossible for a rational square N; use k=2')
    rng = Random(seed)
    B = N ** 3
    trials = 0
    while True:
        trials += 1
        s = rng.randrange(1, N)
        if gcd(s, N) != 1:
            continue
        v = rng.randrange(1, N)
        if gcd(v, N) != 1:
            continue
        b1 = s
        b2 = (v * v * pow(s, -1, N)) % N
        c1 = crt_mod_8(b1, N)
        c2 = crt_mod_8(b2, N)
        j1 = rng.randrange(B, 2 * B)
        j2 = rng.randrange(B, 2 * B)
        P1 = c1 + 8 * N * j1
        P2 = c2 + 8 * N * j2
        if P1 == P2:
            continue
        if not (is_prime(P1) and is_prime(P2)):
            continue
        if jacobi(-k * N, P1) != 1 or jacobi(-k * N, P2) != 1:
            continue
        M = P1 * P2
        assert M % N == v * v % N
        assert P1 % 8 == 3 and P2 % 8 == 3
        assert P1 % (8 * N) == c1 and P2 % (8 * N) == c2
        return Challenge(N, k, P1, P2, M, v, trials)


def masked_challenge(N, seed):
    """The public sampler: draw k in {1,2}, then the two prime candidates.

    For a rational square N the k=1 branch is empty (see the guard above),
    so it is skipped; the returned challenge still has a sampler-chosen k.
    """
    rng = Random(seed)
    while True:
        k = rng.randrange(1, 3)
        if k == 1 and is_rational_square(N):
            continue
        return masked_prime_pair(N, k, rng.randrange(1 << 63))


# ---------------------------------------------------------------------------
# Declared finite point oracle: PARI/GP qfsolve
#
# This is fixture machinery.  qfsolve may examine/factor the determinant
# (which contains N); this check does not bound its cost.


class PointOracle:
    def __init__(self):
        self.pari = Pari()

    def version(self):
        return str(self.pari.version())

    def solve(self, diagonal):
        """Return ('point', tuple of Fractions) or ('no_point', scalar)."""
        expr = 'qfsolve(matdiagonal(%s))' % (
            str([int(a) for a in diagonal]).replace(' ', ''))
        out = self.pari(expr)
        typ = out.type()
        if typ == 't_COL':
            return 'point', tuple(Fraction(str(out[i])) for i in range(len(out)))
        if typ == 't_MAT':
            if out.ncols() == 0:
                return 'no_point', str(out)
            return 'point', tuple(Fraction(str(out[i, 0])) for i in range(out.nrows()))
        return 'no_point', str(out)


# ---------------------------------------------------------------------------
# The reduction on a primitive rational point


@dataclass(frozen=True)
class Reduction:
    kind: str
    divisor: int | None = None
    root: int | None = None
    comparison: int | None = None
    method: str | None = None
    reason: str | None = None


def reduce_point(N, k, M, D, v, point, previous_root=None):
    """Full factoring reduction for one rational zero of Q.

    previous_root stores an earlier root s of D modulo N from an independent
    challenge.  Its comparison with the new root is a plain gcd.
    """
    assert N > 1 and N % 2 == 1
    assert k in (1, 2) and gcd(N, D) == 1
    assert gcd(v, N) == 1 and v * v % N == M % N
    if previous_root is not None:
        assert previous_root * previous_root % N == D % N
    X, Y, Z, W = primitive_point(point)
    if (X, Y, Z, W) == (0, 0, 0, 0):
        return Reduction('reject', reason='zero vector is not a point')

    diagonal = q_diagonal(N, k, M, D)
    if q_value(diagonal, (X, Y, Z, W)) != 0:
        return Reduction('reject', reason='point is not on Q')

    gZ = gcd(abs(Z), N)
    if gZ == 1:
        # Z is a unit, hence X is a unit too.  Any proper gcd still splits.
        for coord, name in ((X, 'X'), (Y, 'Y'), (W, 'W')):
            g = gcd(abs(coord), N)
            if 1 < g < N:
                return Reduction('split', divisor=g, method='gcd_' + name)
        r = (X * pow(Z, -1, N)) % N
        assert r * r % N == M % N
        g = gcd((r - v) % N, N)
        if 1 < g < N:
            return Reduction('split', divisor=g, root=r, method='unit_root')
        return Reduction('unit_root', root=r, comparison=g, method='unit_root')

    if gZ != N:
        return Reduction('split', divisor=gZ, method='gcd_Z')

    # No proper gcd was found and Z is not a unit: N | Z.  For nonsquarefree
    # N, test gcd(X,N) before dividing by N.
    gX = gcd(abs(X), N)
    if 1 < gX < N:
        return Reduction('split', divisor=gX, method='gcd_X_pre')
    assert gX == N, 'Z nonunit forces X nonunit'

    X0, Z0 = X // N, Z // N
    assert k * (Y * Y - D * M * W * W) == N * (M * Z0 * Z0 - X0 * X0)

    gW = gcd(abs(W), N)
    gY = gcd(abs(Y), N)
    if 1 < gW < N:
        return Reduction('split', divisor=gW, method='gcd_W')
    if 1 < gY < N:
        return Reduction('split', divisor=gY, method='gcd_Y')
    if gW != 1:
        # W nonunit.  Then N | Y^2, and a proper gcd(Y,N) was handled above;
        # otherwise all four coordinates are divisible by N, contradicting
        # primitive normalization.
        assert gY == N
        return Reduction('reject', reason='all four coordinates divisible by N')
    assert gY == 1

    s = (Y * pow(W, -1, N) * pow(v, -1, N)) % N
    assert s * s % N == D % N

    if previous_root is not None:
        g = gcd((s - previous_root) % N, N)
        if 1 < g < N:
            return Reduction('split', divisor=g, root=s,
                             method='sqrtD_compare')
        return Reduction('sqrtD', root=s, comparison=g,
                         method='sqrtD_compare')
    return Reduction('sqrtD', root=s, method='sqrtD')


def reduction_label(out):
    text = out.method or out.kind
    if out.divisor is not None:
        text += ' divisor=%d' % out.divisor
    if out.comparison is not None:
        text += ' gcd=%d' % out.comparison
    return text


# ---------------------------------------------------------------------------
# Algebraic point constructions (no oracle after a base point)


def conic_points(coeffs, base, radius=7):
    """Rational points on a diagonal ternary conic through a base point.

    Lines through the base point meet the conic in one further rational
    point; only rational arithmetic is used.
    """
    A, B, C = coeffs
    base = primitive_point(base)

    def q(v):
        return A * v[0] ** 2 + B * v[1] ** 2 + C * v[2] ** 2

    def bil(v, w):
        return A * v[0] * w[0] + B * v[1] * w[1] + C * v[2] * w[2]

    for a in range(-radius, radius + 1):
        for b in range(-radius, radius + 1):
            for c in range(-radius, radius + 1):
                direction = (a, b, c)
                if direction == (0, 0, 0):
                    continue
                ql = q(direction)
                bl = bil(base, direction)
                if ql == 0 or bl == 0:
                    continue
                t = Fraction(-2 * bl, ql)
                yield primitive_point(tuple(Fraction(base[i]) + t * direction[i]
                                            for i in range(3)))


def t_point_with_unit_c(oracle, N, k, M):
    """A point of x^2+kNy^2=M z^2 with z a unit modulo N."""
    base = oracle.solve((1, k * N, -M))
    if base[0] != 'point':
        return None
    candidates = [primitive_point(base[1])]
    candidates.extend(conic_points((1, k * N, -M), base[1]))
    for point in candidates:
        if gcd(abs(point[2]), N) == 1:
            assert (point[0] ** 2 + k * N * point[1] ** 2
                    == M * point[2] ** 2)
            return point
    return None


class QuadricParam:
    """Rational parametrization of Q=0 from one isotropic q0.

    Writes Q = H(q0,q1) perp W2, then P = q0 + b q1 + w with
    b = -Q(w)/2.  All arithmetic is rational.
    """

    def __init__(self, diagonal, q0):
        self.q = tuple(diagonal)
        self.n = len(self.q)
        self.q0 = [Fraction(x) for x in q0]
        assert self.qval(self.q0) == 0

        q1 = None
        for j in range(self.n):
            a = self.q0[j] * self.q[j]
            if a != 0:
                q1 = [Fraction(0)] * self.n
                q1[j] = 1 / a
                break
        assert q1 is not None
        c = self.qval(q1) / 2
        self.q1 = [q1[i] - c * self.q0[i] for i in range(self.n)]
        assert self.qval(self.q1) == 0
        assert self.bil(self.q0, self.q1) == 1
        rows = [[self.q0[i] * self.q[i] for i in range(self.n)],
                [self.q1[i] * self.q[i] for i in range(self.n)]]
        self.w2 = nullspace(rows)
        assert len(self.w2) == self.n - 2

    def qval(self, v):
        return sum(self.q[i] * v[i] * v[i] for i in range(self.n))

    def bil(self, v, w):
        return sum(self.q[i] * v[i] * w[i] for i in range(self.n))

    def point(self, u, v):
        w = [u * self.w2[0][i] + v * self.w2[1][i] for i in range(self.n)]
        b = -self.qval(w) / 2
        p = [self.q0[i] + b * self.q1[i] + w[i] for i in range(self.n)]
        assert self.qval(p) == 0
        return p


def ordered_pairs(limit):
    pairs = [(0, 0)]
    for radius in range(1, limit + 1):
        for u in range(-radius, radius + 1):
            for v in range(-radius, radius + 1):
                if max(abs(u), abs(v)) == radius:
                    pairs.append((u, v))
    return pairs


# ---------------------------------------------------------------------------
# Isotropic-line extraction from a j-plane in H^(j-1) perp Q


def ambient_gram(diagonal, e):
    """Gram matrix of H^e perp Q, vector order H blocks then Q."""
    n = 2 * e + len(diagonal)
    G = [[0] * n for _ in range(n)]
    for i in range(e):
        G[2 * i][2 * i + 1] = 1
        G[2 * i + 1][2 * i] = 1
    for i, a in enumerate(diagonal):
        G[2 * e + i][2 * e + i] = a
    return G


def hyperbolic_basis(e, n):
    lagrangian = [[0] * n for _ in range(e)]
    dual = [[0] * n for _ in range(e)]
    for i in range(e):
        lagrangian[i][2 * i] = 1
        dual[i][2 * i + 1] = 1
    return lagrangian, dual


def graph_lagrangian(e, n, S):
    """Rows e_i + sum_j S_ij f_j; S skew-symmetric gives an isotropic plane."""
    rows = []
    for i in range(e):
        row = [0] * n
        row[2 * i] = 1
        for j in range(e):
            if S[i][j]:
                row[2 * j + 1] = S[i][j]
        rows.append(row)
    return rows


def gram_bilinear(G, v, w):
    return sum(v[i] * G[i][j] * w[j]
               for i in range(len(v)) for j in range(len(v)))


def extract_isotropic_line(G, L, U, qdim=4):
    """Rational linear algebra of the claim's j-plane extraction.

    L is a known Lagrangian of H^e; U is a totally isotropic (e+1)-plane.
    Returns (q, c, dimW) where q is the nonzero isotropic Q-coordinate
    projection of U cap L^perp and c=dim(U cap L).
    """
    e = len(L)
    j = len(U)
    n = len(G)

    # L^perp
    lt = [[sum(L[i][t] * G[t][s] for t in range(n)) for s in range(n)]
          for i in range(e)]
    lperp = nullspace(lt)
    assert len(lperp) == n - e

    # U cap L^perp: coefficients alpha in U with alpha U G L^T = 0.
    bmat = [[sum(U[a][t] * G[t][s] * L[b][s]
                 for t in range(n) for s in range(n))
             for b in range(e)] for a in range(j)]
    bmat_t = [[bmat[a][b] for a in range(j)] for b in range(e)]
    coeffs = nullspace(bmat_t)
    W = [[sum(coeff[a] * U[a][s] for a in range(j)) for s in range(n)]
         for coeff in coeffs]

    c = rank(U) + rank(L) - rank(U + L)
    assert len(W) >= c + 1, (len(W), c)

    qgram = [[G[n - qdim + i][n - qdim + jj] for jj in range(qdim)]
             for i in range(qdim)]
    for w in W:
        q = w[n - qdim:]
        if any(x != 0 for x in q):
            assert gram_bilinear(G, w, w) == 0
            assert gram_bilinear(qgram, q, q) == 0
            return q, c, len(W)
    raise AssertionError('projection to Q vanished on all of U cap L^perp')


def skew_matrix(e, zero_rows=()):
    S = [[0] * e for _ in range(e)]
    for i in range(e):
        for j in range(i + 1, e):
            if i in zero_rows or j in zero_rows:
                continue
            S[i][j] = 1
            S[j][i] = -1
    return S


# ---------------------------------------------------------------------------
# Checks


def check_masked_generation():
    print('== masked prime-pair generation ==')
    rows = []
    for N, k in ((15, 1), (15, 2), (33, 1), (33, 2), (35, 1), (35, 2),
                 (45, 1), (45, 2), (63, 1), (63, 2), (75, 1), (75, 2),
                 (105, 1), (105, 2), (143, 1), (143, 2), (147, 1),
                 (147, 2), (175, 1), (175, 2), (225, 2)):
        t0 = perf_counter()
        c = masked_prime_pair(N, k, 1000 + 10 * N + k)
        dt = perf_counter() - t0
        B = N ** 3
        assert c.P1 != c.P2
        assert is_prime(c.P1) and is_prime(c.P2)
        assert c.P1 % 8 == 3 and c.P2 % 8 == 3
        assert c.P1 >= 8 * N * B and c.P1 < 16 * N * B + 8 * N
        assert c.P2 >= 8 * N * B and c.P2 < 16 * N * B + 8 * N
        assert c.M == c.P1 * c.P2
        assert c.M % N == c.v * c.v % N
        assert jacobi(-k * N, c.P1) == 1
        assert jacobi(-k * N, c.P2) == 1
        assert gcd(c.v, N) == 1
        rows.append((N, k, c.P1, c.P2, c.tries, dt))
    for N, k, P1, P2, tries, dt in rows:
        print('  N=%-4d k=%d  P1=%-13d P2=%-13d tries=%-4d %8.3f ms'
              % (N, k, P1, P2, tries, 1000 * dt))
    try:
        masked_prime_pair(225, 1, 999)
    except ValueError as exc:
        print('  square-modulus guard for k=1:', exc)
    else:
        raise AssertionError('k=1 unexpectedly succeeded for a square N')
    auto = masked_challenge(225, 314159)
    assert auto.k == 2 and auto.M % 225 == auto.v * auto.v % 225
    print('  sampler-chosen k on N=225: k=%d, tries=%d' % (auto.k, auto.tries))
    print('  all congruences, primality, splitting and M=v^2 held.')
    return rows


def check_small_composite_sweep(limit=200):
    """Every odd N < limit with more than one distinct prime factor.

    For each, the explicit D=M point (0,M,0,1) exercises the N|Z, unit-W
    exit and returns the private root v.  This is a finite sweep, not a
    claim about all N.
    """
    print('== finite sweep: every odd N < %d with >1 prime factor ==' % limit)
    count = 0
    for N in range(9, limit, 2):
        if len(distinct_prime_factors(N)) < 2:
            continue
        k = 2 if is_rational_square(N) else 1
        c = masked_prime_pair(N, k, 20000 + 10 * N)
        out = reduce_point(N, k, c.M, c.M, c.v, (0, c.M, 0, 1))
        assert out.kind == 'sqrtD' and out.root == c.v
        assert out.root * out.root % N == c.M % N
        count += 1
    print('  %d moduli; each D=M point returned the private root of M.' % count)
    return count


def check_oracle_zero_vs_point(oracle):
    print('== zero vs. point (declared qfsolve oracle) ==')
    kind, value = oracle.solve((1, 1, 1, 1))
    print('  anisotropic x^2+y^2+z^2+w^2:', kind, value)
    assert kind == 'no_point'
    kind2, value2 = oracle.solve((1, 1, 1, -7))
    print('  locally obstructed x^2+y^2+z^2-7w^2:', kind2, value2)
    assert kind2 == 'no_point'
    kind3, value3 = oracle.solve((1, -1, 1, 1))
    print('  isotropic x^2-y^2+z^2+w^2:', kind3, value3)
    assert kind3 == 'point' and any(x != 0 for x in value3)
    print('  scalar qfsolve returns are classified as no-point, never coerced.')
    N, k = 15, 1
    c = masked_prime_pair(N, k, 12345)
    zero = reduce_point(N, k, c.M, c.M, c.v, (0, 0, 0, 0))
    real = reduce_point(N, k, c.M, c.M, c.v, (0, c.M, 0, 1))
    print('  zero vector on Q:', zero.kind, '-', zero.reason)
    print('  nonzero point on Q:', real.kind, '/', real.method)
    assert zero.kind == 'reject'
    assert real.kind == 'sqrtD' and real.root == c.v
    return kind, kind3


def check_explicit_exits():
    print('== explicit reduction exits ==')
    coverage = {}
    detail = []

    def record(key, N, data):
        coverage.setdefault(key, (N, data))

    for N in (15, 33, 45, 63, 75, 105, 143, 147, 175, 225):
        assert N % 2 == 1 and len(distinct_prime_factors(N)) > 1
        k = 2 if is_rational_square(N) else 1
        c = masked_prime_pair(N, k, 2000 + 10 * N)
        M, v = c.M, c.v
        assert gcd(N, M) == 1

        # D=M: the exact point (0,M,0,1) is an N|Z point with unit W.
        point = (0, M, 0, 1)
        out = reduce_point(N, k, M, M, v, point)
        assert out.kind == 'sqrtD' and out.root == v
        assert q_value(q_diagonal(N, k, M, M), point) == 0
        record('sqrtD_explicit', N, (point, out))

        if N == 15:
            # The same projective point with denominators and with a common
            # content must primitive-normalize to the same reduction.
            for scale in (Fraction(1, 2), 3):
                scaled = tuple(Fraction(x) * scale for x in point)
                red = reduce_point(N, k, M, M, v, scaled)
                assert red.kind == out.kind and red.root == out.root
            print('  primitive normalization: P/2 and 3P reduce as P.')

        # Unit branch and other gcd exits, built by rational parametrization
        # of the same Q from the explicit isotropic point (0,M,0,1).
        diagonal = q_diagonal(N, k, M, M)
        param = QuadricParam(diagonal, point)
        found_here = {}
        for u, w in ordered_pairs(7):
            p = primitive_point(param.point(u, w))
            if all(x == 0 for x in p):
                continue
            out = reduce_point(N, k, M, M, v, p)
            if out.kind == 'split':
                key = ('unit_root_split' if out.method == 'unit_root'
                       else out.method)
                if key == 'unit_root_split' and key not in found_here:
                    primes = distinct_prime_factors(N)
                    match = [q for q in primes
                             if (out.root - v) % q == 0]
                    differ = [q for q in primes if q not in match]
                    print('  CRT unit-root split N=%d: r matches v at %s, '
                          'differs at %s' % (N, match, differ))
                if key not in found_here:
                    found_here[key] = (p, out)
                record(key, N, (p, out))
            elif out.kind == 'unit_root':
                key = 'unit_root_nosplit'
                if key not in found_here:
                    found_here[key] = (p, out)
                record(key, N, (p, out))
            if len(found_here) >= 6:
                break
        detail.append((N, sorted(found_here)))
        del M, v, c, diagonal, param

    for N, keys in detail:
        print('  N=%-4d exits found: %s' % (N, ', '.join(keys)))
    print('  global coverage:')
    for key in sorted(coverage):
        N, (point, out) = coverage[key]
        size = max(len(str(abs(x))) for x in point)
        print('    %-20s N=%-4d %-28s max|coord| digits=%d'
              % (key, N, reduction_label(out), size))
    for key in ('sqrtD_explicit', 'unit_root_split', 'unit_root_nosplit',
                'gcd_Z', 'gcd_X_pre', 'gcd_Y', 'gcd_W'):
        assert key in coverage, 'missing exit fixture: ' + key
    return coverage


def check_second_sqrtD():
    print('== independent second root of the fixed D ==')
    oracle = PointOracle()
    rows = []
    for N in (15, 33, 45, 63, 75, 105, 143, 147, 175):
        previous = None
        found = None
        roots = []
        for rnd in range(16):
            c = masked_prime_pair(N, 1, 5000 + 100 * N + rnd)
            tp = t_point_with_unit_c(oracle, N, 1, c.M)
            assert tp is not None
            a, b, z = tp
            assert gcd(z, N) == 1
            point = (N * b, a, 0, z)
            assert q_value(q_diagonal(N, 1, c.M, 1), point) == 0
            out = reduce_point(N, 1, c.M, 1, c.v, point, previous)
            if out.kind == 'sqrtD' and previous is None:
                previous = out.root
                roots.append(out.root)
                continue
            if out.kind == 'split' and out.method == 'sqrtD_compare':
                found = (rnd, previous, out.root, out.divisor)
                roots.append(out.root)
                break
            if out.kind == 'sqrtD':
                roots.append(out.root)
                assert out.comparison in (1, N)
        assert found is not None, ('no sqrtD comparison split', N)
        g = found[3]
        assert 1 < g < N
        rows.append((N, roots, found))
        match = [q for q in distinct_prime_factors(N)
                 if (found[1] - found[2]) % q == 0]
        print('  N=%-4d roots=%s  gcd=%d  rounds=%d  agree at %s'
              % (N, roots, g, found[0] + 1, match))
    # A deterministic algebraic pair: one fixed challenge, two points of
    # x^2+Ny^2=Mz^2 with different roots r=a/z, hence different stored
    # roots s=r/v of D=1.
    N = 15
    c = masked_prime_pair(N, 1, 5000 + 100 * N)
    M, v = c.M, c.v
    base = oracle.solve((1, N, -M))
    assert base[0] == 'point'
    candidates = [primitive_point(base[1])]
    candidates.extend(conic_points((1, N, -M), base[1]))
    by_root = {}
    for a, b, z in candidates:
        if gcd(abs(z), N) != 1:
            continue
        s = (a * pow(z, -1, N) * pow(v, -1, N)) % N
        assert s * s % N == 1
        by_root.setdefault(s, (N * b, a, 0, z))
    split_pair = None
    roots = list(by_root)
    for i in range(len(roots)):
        for j in range(i + 1, len(roots)):
            g = gcd((roots[i] - roots[j]) % N, N)
            if 1 < g < N:
                split_pair = (roots[i], roots[j], g)
                break
        if split_pair:
            break
    assert split_pair is not None
    r1, r2, g = split_pair
    first = reduce_point(N, 1, M, 1, v, by_root[r1])
    second = reduce_point(N, 1, M, 1, v, by_root[r2], first.root)
    print('  algebraic pair N=%d: stored roots %d,%d gcd=%d -> %s'
          % (N, r1, r2, g, second.method))
    assert first.kind == 'sqrtD'
    assert second.kind == 'split' and second.method == 'sqrtD_compare'
    assert second.divisor == g

    # Storing the same root twice is a no-split comparison.
    tp = t_point_with_unit_c(oracle, N, 1, M)
    point = (N * tp[1], tp[0], 0, tp[2])
    first = reduce_point(N, 1, M, 1, v, point)
    second = reduce_point(N, 1, M, 1, v, point, first.root)
    print('  same stored root:', second.kind, second.comparison)
    assert second.kind == 'sqrtD' and second.comparison == N
    print('  root uniformity is also counted in the next section.')
    return rows


def check_sqrtD_uniformity():
    print('== sqrt(D) root counts over independent masked challenges ==')
    oracle = PointOracle()
    for N in (15, 45):
        units = [x for x in range(1, N) if gcd(x, N) == 1]
        roots_of_one = sorted({x for x in units if x * x % N == 1})
        counts = {s: 0 for s in roots_of_one}
        samples = 64
        for rnd in range(samples):
            c = masked_prime_pair(N, 1, 7000 + 100 * N + rnd)
            tp = t_point_with_unit_c(oracle, N, 1, c.M)
            assert tp is not None
            point = (N * tp[1], tp[0], 0, tp[2])
            out = reduce_point(N, 1, c.M, 1, c.v, point)
            assert out.kind == 'sqrtD'
            assert out.root in counts
            counts[out.root] += 1
        print('  N=%-4d samples=%d roots=%s counts=%s'
              % (N, samples, roots_of_one, [counts[s] for s in roots_of_one]))
        assert all(counts[s] > 0 for s in roots_of_one)
        mean = samples / len(roots_of_one)
        assert all(abs(counts[s] - mean) <= mean for s in roots_of_one)
    print('  finite counts only; no distribution claim.')


def check_determinant_classes():
    print('== rank-four determinant squareclasses ==')
    N, k = 143, 1
    c = masked_prime_pair(N, k, 9000 + N)
    M, v = c.M, c.v
    oracle = PointOracle()
    # The W=0 point depends only on T=<1,kN,-M>, not on D.
    base = oracle.solve((1, k * N, -M))
    assert base[0] == 'point'
    point = primitive_point(base[1]) + (0,)
    for D in (1, -1, 2, -2, 3, 5, M, -M):
        assert gcd(N, D) == 1
        diagonal = q_diagonal(N, k, M, D)
        det = 1
        for a in diagonal:
            det *= a
        assert det == form_determinant(N, k, M, D)
        assert q_value(diagonal, point) == 0
        out = reduce_point(N, k, M, D, v, point)
        print('  D=%-14d det=D(kMN)^2  W=0 point size=%2d  reduction=%s'
              % (D, max(len(str(abs(x))) for x in point),
                 reduction_label(out)))
    print('  all listed D are coprime to N and give isotropic public forms.')


def check_public_oracle_points():
    print('== exact qfsolve points on small public fixtures ==')
    oracle = PointOracle()
    rows = []
    cases = ((15, 1, 1), (15, 2, None), (33, 1, 1), (45, 1, 2),
             (75, 1, 1), (105, 1, None), (143, 1, 2))
    for N, k, Dfix in cases:
        seed = 11000 + 10 * N + k
        c = masked_prime_pair(N, k, seed)
        M, v = c.M, c.v
        D = M if Dfix is None else Dfix
        diagonal = q_diagonal(N, k, M, D)
        t0 = perf_counter()
        kind, value = oracle.solve(diagonal)
        dt = perf_counter() - t0
        assert kind == 'point'
        point = primitive_point(value)
        assert any(x != 0 for x in point)
        assert q_value(diagonal, point) == 0
        out = reduce_point(N, k, M, D, v, point)
        rows.append((N, k, D, point, out, dt))
        shown = ', '.join(str(x) for x in value)
        print('  N=%-4d k=%d D=%-14s seed=%d point=(%s)'
              % (N, k, str(D), seed, shown))
        print('       Q=<%d,%d,%d,%d>; Q(point)=0, reduction=%s, '
              'qfsolve %.3f ms'
              % (diagonal + (reduction_label(out), 1000 * dt)))
    print('  qfsolve is a declared finite reference oracle; it may use '
          'determinant factorization and is not part of the reduction.')
    return rows


def check_extraction():
    print('== isotropic line from a j-plane in H^(j-1) perp Q (e=j-1) ==')
    N, k, D = 15, 1, 747587 * 492563
    M = D
    diagonal = q_diagonal(N, k, M, D)
    q0 = (0, M, 0, 1)
    assert q_value(diagonal, q0) == 0
    rows = []
    for e in (1, 2, 3, 4):
        n = 2 * e + 4
        G = ambient_gram(diagonal, e)
        L, Lstar = hyperbolic_basis(e, n)
        q0amb = [0] * n
        q0amb[2 * e + 1] = M
        q0amb[2 * e + 3] = 1
        other_q = primitive_point(QuadricParam(diagonal, q0).point(1, 0))
        other_amb = [0] * n
        for i, x in enumerate(other_q):
            other_amb[2 * e + i] = x

        cases = []
        # U = L + q0: U cap L is all of L.
        zero_S = [[0] * e for _ in range(e)]
        cases.append(('L+q0', graph_lagrangian(e, n, zero_S),
                      [q0amb[:]]))
        # U = L_S + q0 with S skew: transverse for full rank, and for e odd
        # the skew matrix is singular.
        S = skew_matrix(e)
        cases.append(('graph+q0', graph_lagrangian(e, n, S), [q0amb[:]]))
        # Adversarial: a zero row keeps one planted line in U cap L, and
        # q0 + e_i is still isotropic because e_i is orthogonal to L_S.
        if e >= 2:
            S0 = skew_matrix(e, zero_rows=(0,))
            shifted = q0amb[:]
            shifted[0] += 1
            cases.append(('graph+q0+e1', graph_lagrangian(e, n, S0),
                          [shifted]))
        # A known dual Lagrangian and q0; the extraction must not rely on
        # U being transverse to the chosen L.
        cases.append(('Lstar+q0', [row[:] for row in Lstar], [q0amb[:]]))
        # A different isotropic line of Q, not the planted q0.
        cases.append(('graph+otherq', graph_lagrangian(e, n, skew_matrix(e)),
                      [other_amb[:]]))
        cases.append(('L+otherq', graph_lagrangian(e, n, zero_S),
                      [other_amb[:]]))

        for name, L_U, extra in cases:
            U = [row[:] for row in L_U] + [row[:] for row in extra]
            assert len(U) == e + 1
            for v in L:
                assert gram_bilinear(G, v, v) == 0
            for v in U:
                assert gram_bilinear(G, v, v) == 0
            for i in range(len(U)):
                for j in range(i, len(U)):
                    assert gram_bilinear(G, U[i], U[j]) == 0
            q, c, dimW = extract_isotropic_line(G, L, U)
            assert any(x != 0 for x in q)
            qgram = [[G[n - 4 + i][n - 4 + j] for j in range(4)]
                     for i in range(4)]
            assert gram_bilinear(qgram, q, q) == 0
            rows.append((e, name, c, dimW, q))
            print('  e=%d %-12s dim(U cap L)=%d dim(U cap Lperp)=%d '
                  'extracted=%s' % (e, name, c, dimW,
                                    tuple(str(x) for x in q)))

    # A nonsplit quaternary residual: determinant squareclass 2, still
    # isotropic through a W=0 point.  The extraction is the same rational
    # linear algebra; the splitness of Q is not used.
    oracle = PointOracle()
    base = oracle.solve((1, k * N, -M))
    assert base[0] == 'point'
    q0n = primitive_point(base[1]) + (0,)
    diagonal2 = q_diagonal(N, k, M, 2)
    assert q_value(diagonal2, q0n) == 0
    for e in (2, 3):
        n = 2 * e + 4
        G = ambient_gram(diagonal2, e)
        L, _ = hyperbolic_basis(e, n)
        q0amb = [0] * n
        for i, x in enumerate(q0n):
            q0amb[2 * e + i] = x
        for name, L_U in (('graph+q0n', graph_lagrangian(e, n, skew_matrix(e))),
                          ('L+q0n', graph_lagrangian(
                              e, n, [[0] * e for _ in range(e)]))):
            U = L_U + [q0amb[:]]
            for v in U:
                assert gram_bilinear(G, v, v) == 0
            for i in range(len(U)):
                for j in range(i, len(U)):
                    assert gram_bilinear(G, U[i], U[j]) == 0
            q, c, dimW = extract_isotropic_line(G, L, U)
            assert any(x != 0 for x in q)
            qgram = [[G[n - 4 + i][n - 4 + j] for j in range(4)]
                     for i in range(4)]
            assert gram_bilinear(qgram, q, q) == 0
            rows.append((e, name + '_D2', c, dimW, q))
            print('  e=%d %-12s dim(U cap L)=%d dim(U cap Lperp)=%d '
                  'extracted=%s' % (e, name + '_D2', c, dimW,
                                    tuple(str(x) for x in q)))
    print('  all extraction steps used rational linear algebra only.')
    return rows


def check_full_factorization():
    print('== end-to-end recursive factorization ==')
    oracle = PointOracle()
    fixture_factors = {
        27: [3, 3, 3],
        49: [7, 7],
        81: [3, 3, 3, 3],
        125: [5, 5, 5],
        225: [3, 3, 5, 5],
        15: [3, 5],
        33: [3, 11],
        35: [5, 7],
        45: [3, 3, 5],
        63: [3, 3, 7],
        75: [3, 5, 5],
        105: [3, 5, 7],
        143: [11, 13],
        147: [3, 7, 7],
        175: [5, 5, 7],
    }

    def factor(n, seed):
        if n == 1:
            return []
        if is_prime(n):
            return [n]
        pp = perfect_power(n)
        if pp is not None:
            base, exp = pp
            return factor(base, seed * 17 + 3) * exp
        stored = None
        for rnd in range(20):
            c = masked_prime_pair(n, 1, seed + rnd)
            tp = t_point_with_unit_c(oracle, n, 1, c.M)
            if tp is None:
                continue
            a, b, z = tp
            if gcd(z, n) != 1:
                continue
            point = (n * b, a, 0, z)
            out = reduce_point(n, 1, c.M, 1, c.v, point, stored)
            if out.kind == 'split':
                g = out.divisor
                assert 1 < g < n and n % g == 0
                return factor(g, seed * 101 + 5) + factor(n // g, seed * 101 + 7)
            if out.kind == 'sqrtD':
                if stored is None:
                    stored = out.root
        raise RuntimeError('factorization did not reach a split for N=%d' % n)

    rows = []
    for N in fixture_factors:
        t0 = perf_counter()
        got = sorted(factor(N, 13000 + N))
        dt = perf_counter() - t0
        assert got == fixture_factors[N], (N, got)
        rows.append((N, got, dt))
        print('  N=%-4d factors=%-16s %8.3f ms' % (N, got, 1000 * dt))
    print('  all recursive factorizations matched the listed fixture factors.')
    return rows


def check_timing():
    print('== one-run timing observations (not a benchmark) ==')
    N, k = 45, 1
    c = masked_prime_pair(N, k, 15000 + N)
    point = (0, c.M, 0, 1)
    reps = 2000
    t0 = perf_counter()
    for _ in range(reps):
        out = reduce_point(N, k, c.M, c.M, c.v, point)
    dt = perf_counter() - t0
    assert out.kind == 'sqrtD'
    print('  reduction of (0,M,0,1), N=%d: %.3f us/call (%d calls)'
          % (N, 1e6 * dt / reps, reps))

    N = 15
    D = 747587 * 492563
    diagonal = q_diagonal(N, 1, D, D)
    e = 3
    n = 2 * e + 4
    G = ambient_gram(diagonal, e)
    L, _ = hyperbolic_basis(e, n)
    S = skew_matrix(e)
    q0 = [0] * n
    q0[2 * e + 1] = D
    q0[2 * e + 3] = 1
    U = graph_lagrangian(e, n, S) + [q0]
    reps = 1000
    t0 = perf_counter()
    for _ in range(reps):
        q, cc, ww = extract_isotropic_line(G, L, U)
    dt = perf_counter() - t0
    print('  j-plane extraction e=%d: %.3f us/call (%d calls)'
          % (e, 1e6 * dt / reps, reps))


def main():
    started = perf_counter()
    print('CPython', python_version(), '| cypari2',
          dist_version('cypari2'), '| PARI', PointOracle().version())
    print('seeds are fixed; all arithmetic outside qfsolve is exact.')
    check_masked_generation()
    check_small_composite_sweep()
    oracle = PointOracle()
    check_oracle_zero_vs_point(oracle)
    check_explicit_exits()
    check_second_sqrtD()
    check_sqrtD_uniformity()
    check_determinant_classes()
    check_public_oracle_points()
    check_extraction()
    check_full_factorization()
    check_timing()
    print('== summary ==')
    print('masked challenges, every listed reduction exit, second sqrt(D), '
          'zero-vs-point,')
    print('determinant classes, public qfsolve points, j-plane extraction and '
          'recursive')
    print('factorization completed on the listed fixtures. Finite checks only; '
          'no claims.')
    print('total wall clock: %.3f s (one run; host-dependent)'
          % (perf_counter() - started))


if __name__ == '__main__':
    main()
