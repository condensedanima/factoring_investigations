"""Exact Gross-lattice slot for a fixed maximal quaternion order.

Run ``python3 checks/quaternion_gross_slot.py`` (SageMath 10.10).

The public chart is ``B = (-m, -t)`` with the quaternion generators
``i^2 = -m``, ``j^2 = -t`` and ``k = i j``.  A basis matrix has rows in the
coordinates ``1, i, j, k``.  ``maximal_chart(m, t)`` returns the finite split
set and a maximal order containing the presentation order ``Z[1,i,j,ij]``.
``GrossTrial(m, t, ram, A, cap).trial(n)`` returns ``None`` or a rational
vector ``[0,x,y,z]`` of reduced norm ``n`` with one common raw mass for every
``0 <= n <= cap``.

The transfer is the class-first shortcut: an aligned class trial is run
before the seed, the two-sided radical ideals at the division primes are
available (and are used for every supplied nonzero orientation bit), an
integral quadratic ideal is multiplied in, the right order is computed by
linear algebra, and all unital ring isomorphisms of that order onto the fixed
order are enumerated.  A uniform isomorphism is used, followed by the
thinning ``o_D/(2^|Sigma| w_D)`` that makes the mass of each target embedding
exactly ``a(kappa)/(2 |Aut(A)|)``.  In the shortcut the radical bit does not
change the right order and the complete isomorphism list already contains
its packet, so the public trial takes the canonical bit; taking an extra
uniform bit as a probability would divide every point mass by ``o_D``.  No
input ``n`` is factored, and no target-sized catalogue is built.
"""
import os as _os
import sys as _sys
from collections import Counter
from itertools import product
from math import ceil, floor, gcd, isqrt, lcm, log2, prod
from random import SystemRandom

from sage.all import QQ, ZZ, QuaternionAlgebra, identity_matrix, matrix, vector

_HERE = _os.path.dirname(_os.path.abspath(__file__))
if _HERE not in _sys.path:
    _sys.path.insert(0, _HERE)

from aligned_class_proposal import class_proposal, prime
from unfactored_quaternion_embedding import (
    compatible,
    embedding,
    hilbert,
    mult,
    ord_unit,
)


# ---------------------------------------------------------------------------
# elementary lattice and quaternion arithmetic


def _nrd(x, m, t):
    a, b, c, d = x
    return a * a + m * b * b + t * c * c + m * t * d * d


def _trd(x):
    return 2 * x[0]


def _lattice_basis(rows):
    """Z-basis (rows) of the lattice spanned by the rational rows."""
    rows = [vector(QQ, r) for r in rows]
    if not rows:
        raise ValueError('empty generating set')
    d = 1
    for r in rows:
        d = lcm(d, r.denominator())
    M = matrix(ZZ, [[int(QQ(c) * d) for c in r] for r in rows])
    H = M.hermite_form(include_zero_rows=False)
    return matrix(QQ, H) / d


def _in_lattice(x, L):
    return (vector(QQ, x) * L.inverse()).denominator() == 1


def _is_full_rank(L):
    return L.nrows() == 4 and L.ncols() == 4 and L.det() != 0


def _is_order(L, m, t):
    """A unital integral order: contains 1, closed, integral trace form."""
    if not _is_full_rank(L):
        return False
    if not _in_lattice((1, 0, 0, 0), L):
        return False
    inv = L.inverse()
    rows = L.rows()
    for x in rows:
        if _nrd(x, m, t).denominator() != 1:
            return False
        for y in rows:
            if (mult(x, y, m, t) * inv).denominator() != 1:
                return False
            # nrd(x+y) - nrd(x) - nrd(y) = trd(x * conj(y))
            if (_nrd(x + y, m, t) - _nrd(x, m, t) - _nrd(y, m, t)).denominator() != 1:
                return False
    return True


def _left_multiplication(g, m, t):
    cols = [mult(g, vector(QQ, e), m, t) for e in identity_matrix(QQ, 4).rows()]
    return matrix(QQ, 4, 4, lambda i, j: cols[j][i])


def _intersect_lattices(lattices):
    """Intersection of rational full-rank row lattices."""
    den = 1
    for L in lattices:
        den = lcm(den, L.denominator())
    modules = [
        (ZZ ** 4).span([vector(ZZ, row) for row in (den * L).change_ring(ZZ).rows()])
        for L in lattices
    ]
    inter = modules[0]
    for M in modules[1:]:
        inter = inter.intersection(M)
    return matrix(QQ, inter.basis_matrix()) / den


def _right_order(I, m, t):
    """{b in B : I b subset I} for a full-rank lattice I."""
    pre = []
    for g in I.rows():
        Mg = _left_multiplication(g, m, t)
        pre.append(matrix(QQ, [(I.row(j) * Mg.inverse().transpose()) for j in range(4)]))
    return _intersect_lattices(pre)


def _gram(B, m, t):
    n = B.nrows()
    return matrix(
        QQ, n, n,
        lambda i, j: (_nrd(B.row(i) + B.row(j), m, t)
                      - _nrd(B.row(i), m, t) - _nrd(B.row(j), m, t)) / 2,
    )


def _reduce_basis(B, m, t):
    """LLL-reduce the positive norm Gram; rows of B are basis elements."""
    G = _gram(B, m, t)
    T = G.LLL_gram()          # T^t G T is reduced
    U = T.transpose()
    return U * B, U * G * U.transpose()


def _ldl(G):
    n = G.nrows()
    L = identity_matrix(QQ, n)
    d = [QQ(0)] * n
    for i in range(n):
        for j in range(i):
            s = G[i, j]
            for k in range(j):
                s -= L[i, k] * L[j, k] * d[k]
            L[i, j] = s / d[j]
        s = G[i, i]
        for k in range(i):
            s -= L[i, k] * L[i, k] * d[k]
        d[i] = s
    return L, d


def _enum_short(G, bound):
    """All integer coefficient vectors with c G c^t <= bound."""
    n = G.nrows()
    L, d = _ldl(G)
    df = [float(x) for x in d]
    Lf = [[float(L[i, j]) for j in range(n)] for i in range(n)]
    c = [0] * n
    out = []

    def rec(i, partial):
        if i < 0:
            out.append(tuple(c))
            return
        off = sum(Lf[j][i] * c[j] for j in range(i + 1, n))
        rem = bound - partial
        if rem < -1e-7:
            return
        b = (max(0.0, rem / df[i])) ** 0.5
        lo = ceil(-off - b - 1e-9)
        hi = floor(-off + b + 1e-9)
        for ci in range(lo, hi + 1):
            y = ci + off
            nxt = partial + df[i] * y * y
            if nxt <= bound + 1e-6:
                c[i] = ci
                rec(i - 1, nxt)

    rec(n - 1, 0.0)
    return out


def _element_bank(B, m, t, bound):
    """Map (norm, trace) -> list of elements of the lattice, norm <= bound."""
    G = _gram(B, m, t)
    bank = {}
    for c in _enum_short(G, bound):
        x = sum((c[i] * B.row(i) for i in range(B.nrows())),
                vector(QQ, [0, 0, 0, 0]))
        if _nrd(x, m, t) > bound:
            continue
        key = (_nrd(x, m, t), _trd(x))
        bank.setdefault(key, []).append(x)
    return bank


def _multiplication_table(B, m, t):
    inv = B.inverse()
    n = B.nrows()
    return [[mult(B.row(i), B.row(j), m, t) * inv for j in range(n)]
            for i in range(n)]


def _order_isomorphisms(A1, m1, t1, A2, m2, t2, B1=None):
    """All unital ring isomorphisms A1 -> A2, as images of a reduced basis.

    Every returned tuple ``(y0,...,y3)`` consists of elements of ``A2`` and
    satisfies ``sum u_j y_j = 1`` and all products of the multiplication
    table.  The list is exactly the set of unital ring isomorphisms.
    """
    if B1 is None:
        B1, G1 = _reduce_basis(A1, m1, t1)
    else:
        G1 = _gram(B1, m1, t1)
    B2, G2 = _reduce_basis(A2, m2, t2)

    Nmax = max(_nrd(B1.row(i), m1, t1) for i in range(4))
    bank1 = _element_bank(B1, m1, t1, Nmax)
    bank2 = _element_bank(B2, m2, t2, Nmax)
    # An isomorphism preserves reduced norm and trace exactly, so the two
    # truncated theta series have to agree before any image is enumerated.
    sig1 = {k: len(v) for k, v in bank1.items()}
    sig2 = {k: len(v) for k, v in bank2.items()}
    if sig1 != sig2:
        return []

    lists = []
    for i in range(4):
        key = (_nrd(B1.row(i), m1, t1), _trd(B1.row(i)))
        cand = bank2.get(key, [])
        if not cand:
            return []
        lists.append(cand)

    table = _multiplication_table(B1, m1, t1)
    u1 = vector(QQ, [1, 0, 0, 0]) * B1.inverse()
    if u1.denominator() != 1:
        raise RuntimeError('reduced basis does not contain 1 integrally')
    inv2 = B2.inverse()
    one = vector(QQ, [1, 0, 0, 0])
    out = []
    for ys in product(*lists):
        ok = True
        for i in range(4):
            for j in range(4):
                rhs = sum((table[i][j][k] * ys[k] for k in range(4)),
                          vector(QQ, [0, 0, 0, 0]))
                if mult(ys[i], ys[j], m2, t2) != rhs:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        if sum((u1[k] * ys[k] for k in range(4)), vector(QQ, [0, 0, 0, 0])) != one:
            continue
        Y = matrix(QQ, ys)
        Y2 = Y * inv2
        if Y2.denominator() != 1 or abs(Y2.det()) != 1:
            continue
        out.append(ys)
    return out


# ---------------------------------------------------------------------------
# local charts


def _trial_factor(n):
    """Trial division; only used for the small fixed chart parameters."""
    n = abs(int(n))
    fac = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def _ramified_primes(m, t):
    """Finite division primes of B = (-m, -t), by Hilbert symbols."""
    fac = _trial_factor(2 * m * t)
    return tuple(p for p in sorted(fac) if hilbert(-m, -t, p) == -1)


def _reduced_discriminant(A, m, t):
    """sqrt(det of the reduced trace form) of the lattice A."""
    G = _gram(A, m, t)  # half trace form
    from sage.all import sqrt
    val = 16 * G.det()
    if val < 0:
        val = -val
    root = sqrt(val)
    return root


def _local_degree(D, p):
    """Residue degree f_p of the quadratic field Q(sqrt(D)) at p in B."""
    v, u = ord_unit(D, p)
    if p != 2:
        if v == 1:
            return 1
        if v == 0 and u % p != 0:
            return 2
        raise ValueError('local order not admissible at %d' % p)
    if v % 2:
        return 1
    if v == 0:
        return 2 if u % 8 == 5 else 1
    if v == 2:
        return 1
    raise ValueError('local order not admissible at 2')


def _w_D(D):
    if D == -4:
        return 4
    if D == -3:
        return 6
    return 2


def maximal_chart(m, t):
    """Return (ram, A) for B = (-m, -t).

    ``ram`` is the sorted tuple of finite division primes and ``A`` is a
    maximal order whose rows are coordinates in ``1, i, j, ij``.  The
    returned order contains the presentation order ``Z[1,i,j,ij]``.  Chart
    construction only factors the fixed numeric parameters ``m, t``.
    """
    m, t = int(m), int(t)
    if m <= 0 or t <= 0:
        raise ValueError('positive integer m and t required')
    B = QuaternionAlgebra(QQ, -m, -t)
    ram = tuple(sorted(int(p) for p in B.ramified_primes()))
    O = B.maximal_order()
    A = matrix(QQ, O.basis_matrix())
    P = identity_matrix(QQ, 4)
    if not all(_in_lattice(x, A) for x in P.rows()):
        raise RuntimeError('maximal order does not contain the presentation order')
    if not _is_order(A, m, t):
        raise RuntimeError('constructed lattice is not an integral order')
    if abs(A.det()) * 4 * m * t != prod(ram):
        raise RuntimeError('constructed order has the wrong discriminant')
    if _reduced_discriminant(A, m, t) ** 2 != prod(ram) ** 2:
        raise RuntimeError('constructed order is not maximal')
    return ram, A


# ---------------------------------------------------------------------------
# the slot


class GrossTrial:
    """One exact Gross-lattice trial with a common raw mass up to ``cap``."""

    def __init__(self, m, t, ram, A, cap):
        self.m = int(m)
        self.t = int(t)
        if self.m <= 0 or self.t <= 0:
            raise ValueError('positive integer m and t required')
        self.ram = tuple(sorted(int(p) for p in ram))
        if len(self.ram) != len(set(self.ram)):
            raise ValueError('ram must be a tuple of distinct primes')
        if any(not prime(p) for p in self.ram):
            raise ValueError('ram must consist of primes')
        self.cap = int(cap)
        if self.cap < 1:
            raise ValueError('cap >= 1 required')
        self.A = matrix(QQ, A)
        if not _is_order(self.A, self.m, self.t):
            raise ValueError('A is not an integral order')
        if abs(self.A.det()) * 4 * self.m * self.t != prod(self.ram):
            raise ValueError('A does not have the maximal discriminant')
        if _reduced_discriminant(self.A, self.m, self.t) ** 2 != prod(self.ram) ** 2:
            raise ValueError('A is not maximal')

        self._BA, self._GA = _reduce_basis(self.A, self.m, self.t)
        self._aut = _order_isomorphisms(
            self.A, self.m, self.t, self.A, self.m, self.t, B1=self._BA)
        if not self._aut:
            raise RuntimeError('the identity is not among the enumerated automorphisms')
        self._n_aut = len(self._aut)
        self._W = 2 * self._n_aut

        M = self.cap
        self.Y = 4 * M + 4
        self.L = 8 * ceil(log2(2 * self.Y))
        self.Z = 1 << self.L
        self.H = 1 + ((M.bit_length() - 1) // 2)
        root = isqrt(M)
        self.k0 = self.Z // (256 * (root if root * root == M else root + 1))

    # -- small exact helpers ------------------------------------------------

    def _radical_ideal(self, S, m, t, p):
        """Two-sided radical P_p of the maximal order S at p."""
        den = S.denominator()
        AI = (S * den).change_ring(ZZ)
        lifts = []
        for coeff in product(range(p), repeat=4):
            x = sum((QQ(c) / den) * AI[j] for j, c in enumerate(coeff))
            n = _nrd(vector(QQ, x), m, t)
            if n.denominator() == 1 and int(n) % p == 0:
                lifts.append(vector(QQ, x))
        rows = [(QQ(p) / den) * AI[j] for j in range(4)] + lifts
        return _lattice_basis(rows)

    def _transfer(self, D, form, rng, seed=None, eps=None, full=False):
        """Deterministic ideal -> right order -> isomorphism -> point part.

        Returns ``None`` on the empty-isomorphism branch, otherwise
        ``(v, o_D)`` where ``v`` is the unthinned Gross vector in ``A`` and
        ``o_D = prod f_p``.  With ``full=True`` returns a dict containing the
        intermediate seed, right order and isomorphism list.
        """
        t_prim = -D
        if seed is None:
            seed = embedding(D, self.ram, rng)
        if seed is None:
            return None
        ms, ts, S = seed
        if ms != t_prim:
            raise RuntimeError('seed has the wrong quadratic discriminant')

        a, b, c = [int(x) for x in form]
        if b * b - 4 * a * c != D:
            raise RuntimeError('form has the wrong discriminant')
        J = _lattice_basis([
            vector(QQ, [a, 0, 0, 0]),
            vector(QQ, [-QQ(b) / 2, QQ(1) / 2, 0, 0]),
        ])

        if eps is None:
            # The right order and the full isomorphism packet are independent
            # of the two-sided radical bit in this shortcut: every unital
            # isomorphism already occurs in the list.  Using a random bit as
            # an extra probability would divide the mass by o_D and can make
            # the required thinning exceed one.  The canonical bit keeps the
            # stated o_D/(2^|Sigma| w_D) thinning exact.  Callers may still
            # supply every nonzero bit, as the controls do.
            eps = (0,) * len(self.ram)
        eps = tuple(int(e) for e in eps)
        if len(eps) != len(self.ram):
            raise ValueError('one orientation per division prime required')
        for p, e in zip(self.ram, eps):
            if not 0 <= e < _local_degree(D, p):
                raise ValueError('orientation out of range')

        T = S
        oD = 1
        for p, e in zip(self.ram, eps):
            oD *= _local_degree(D, p)
            if e:
                P = self._radical_ideal(S, ms, ts, p)
                T = _lattice_basis([mult(x, y, ms, ts) for x in T.rows()
                                    for y in P.rows()])

        I = _lattice_basis([mult(x, y, ms, ts) for x in T.rows()
                            for y in J.rows()])
        if not _is_full_rank(I):
            raise RuntimeError('the twisted ideal lost rank')
        Ap = _right_order(I, ms, ts)
        if not _is_order(Ap, ms, ts):
            raise RuntimeError('right order is not an order')
        if abs(Ap.det()) * 4 * ms * ts != prod(self.ram):
            raise RuntimeError('right order is not maximal')

        v0 = vector(QQ, [0, 1, 0, 0])  # the embedded Gross vector i
        sflag = D % 2
        theta = (vector(QQ, [sflag, 0, 0, 0]) + v0) / 2
        if not _in_lattice(v0, Ap) or not _in_lattice(theta, Ap):
            raise RuntimeError('the embedded quadratic generator is missing')

        Bp, _ = _reduce_basis(Ap, ms, ts)
        isos = _order_isomorphisms(Ap, ms, ts, self.A, self.m, self.t, B1=Bp)
        if not isos:
            return None
        ys = isos[rng.randrange(len(isos))]
        cvec = v0 * Bp.inverse()
        if cvec.denominator() != 1:
            raise RuntimeError('embedded vector is not in the reduced basis')
        v = sum((cvec[j] * ys[j] for j in range(4)),
                vector(QQ, [0, 0, 0, 0]))
        if v[0] != 0 or _nrd(v, self.m, self.t) != t_prim:
            raise RuntimeError('transported vector has the wrong norm or trace')
        if full:
            return {'v': v, 'oD': oD, 'seed': seed, 'Ap': Ap,
                    'isos': isos, 'eps': eps, 'form': form}
        return v, oD

    def packet(self, D, form, eps=None, seed=None, rng=None):
        """Deterministic downstream hook for controls.

        Runs the ideal, right-order and isomorphism part without the class
        trial or the content proposal.  Returns ``None`` if no isomorphism
        exists, otherwise a dict with the transported point ``v``, ``oD``,
        the right order, the isomorphism list and the chosen orientation.
        """
        if rng is None:
            rng = SystemRandom()
        return self._transfer(int(D), form, rng, seed=seed, eps=eps, full=True)

    # -- public trial -------------------------------------------------------

    def trial(self, n, rng=None):
        """One slot; returns a rational vector or None."""
        if rng is None:
            rng = SystemRandom()
        n = int(n)
        if n < 0:
            return None
        if n > self.cap:
            return None
        M = self.cap
        Y, L, Z, H, k0 = self.Y, self.L, self.Z, self.H, self.k0

        if n == 0:
            # The unique zero gets the common prime-band mass.
            v = rng.randrange(Y + 1, 2 * Y + 1)
            if not prime(v):
                return None
            if rng.randrange(18 * self._W * H * (L + 1) * Z) >= k0:
                return None
            return vector(QQ, [0, 0, 0, 0])

        # Unique content, with the raw mass 1/(H d) for each permitted d.
        j = rng.randrange(H)
        lo = 1 << j
        d = rng.randrange(lo, 2 * lo)
        if rng.randrange(d) >= lo:
            return None
        if n % (d * d):
            return None
        t_prim = n // (d * d)
        if t_prim <= 0 or t_prim % 4 not in (0, 3):
            return None
        D = -t_prim
        if any(not compatible(D, p) for p in self.ram):
            return None

        # Class first: no seed work is done unless the alignment succeeds.
        kappa = d * k0
        form = class_proposal(D, Y, kappa, rng, L)
        if form is None:
            return None

        out = self._transfer(D, form, rng)
        if out is None:
            return None
        v, oD = out
        wD = _w_D(D)
        if rng.randrange((1 << len(self.ram)) * wD) >= oD:
            return None
        return d * v


def _brute_gross_shell(A, m, t, norm):
    """Primitive Gross vectors of the given positive norm, by brute force."""
    rows = [2 * x - _trd(x) * vector(QQ, [1, 0, 0, 0]) for x in A.rows()]
    G = _lattice_basis(rows)
    if G.nrows() != 3:
        raise RuntimeError('unexpected Gross lattice rank')
    gram = _gram(G, m, t)
    inv = gram.inverse()
    bounds = [isqrt(int(norm * inv[i, i]) + 1) + 2 for i in range(3)]
    s = norm % 2
    out = []
    for c in product(*[range(-bounds[i], bounds[i] + 1) for i in range(3)]):
        if gcd(*[abs(x) for x in c]) != 1:
            continue
        v = sum((c[i] * G.row(i) for i in range(3)), vector(QQ, [0, 0, 0, 0]))
        if _nrd(v, m, t) != norm:
            continue
        if _in_lattice((vector(QQ, [s, 0, 0, 0]) + v) / 2, A):
            out.append(v)
    return out


def _unit_count(A, m, t):
    B, _ = _reduce_basis(A, m, t)
    bank = _element_bank(B, m, t, 1)
    return sum(len(v) for k, v in bank.items() if k[0] == 1)


def controls():
    print('Python', __import__('platform').python_version(),
          'SageMath', __import__('sage.version', fromlist=['version']).version)
    from random import Random
    from sage.misc.randstate import set_random_seed
    set_random_seed(20261208)
    rng = Random(20261208)

    # --- charts, maximality, unit groups ---------------------------------
    charts = [(1, 1), (1, 11), (11, 23), (3, 130), (4, 17)]
    chart_data = {}
    for m, t in charts:
        ram, A = maximal_chart(m, t)
        assert tuple(sorted(int(p) for p in ram)) == tuple(sorted(_ramified_primes(m, t)))
        assert _is_order(A, m, t)
        assert abs(A.det()) * 4 * m * t == prod(ram)
        assert _reduced_discriminant(A, m, t) ** 2 == prod(ram) ** 2
        w = _unit_count(A, m, t)
        chart_data[(m, t)] = (ram, A, w)
        print('chart m=%d t=%d ram=%s units=%d det=%s' % (m, t, ram, w, A.det()))
    units = {chart_data[k][2] for k in charts}
    assert len(units) >= 3
    print('Charts: maximal, presentation order contained, unit counts', sorted(units))

    # --- both non-Hurwitz maximal order types for ram = 11 ----------------
    B11 = QuaternionAlgebra(QQ, -1, -11)
    O0 = B11.maximal_order()
    O1 = None
    for _ in range(80):
        I = O0.random_ideal(side='left')
        O2 = I.right_order()
        if not O2.is_maximal():
            continue
        try:
            O2.isomorphism_to(O0)
        except Exception:
            O1 = O2
            break
    assert O1 is not None
    A0 = matrix(QQ, O0.basis_matrix())
    A1 = matrix(QQ, O1.basis_matrix())
    r0, _ = maximal_chart(1, 11)
    assert _order_isomorphisms(A0, 1, 11, A0, 1, 11)
    assert _order_isomorphisms(A1, 1, 11, A1, 1, 11)
    assert not _order_isomorphisms(A0, 1, 11, A1, 1, 11)
    assert not _order_isomorphisms(A1, 1, 11, A0, 1, 11)
    print('ram=11: two non-isomorphic maximal types separated exactly;',
          'Aut counts', len(_order_isomorphisms(A0, 1, 11, A0, 1, 11)),
          len(_order_isomorphisms(A1, 1, 11, A1, 1, 11)))

    # --- exact packet identity against brute Gross counts -----------------
    # For each type j, sum_j e_j w_D/w_j = o_D h(D).
    types = [A0, A1]
    hD = {-11: 1, -12: 1, -15: 2, -20: 2}
    for D, h in hD.items():
        tprim = -D
        wD = _w_D(D)
        oD = prod(_local_degree(D, p) for p in (11,))
        left = 0
        counts = []
        for A in types:
            w = _unit_count(A, 1, 11)
            e = len(_brute_gross_shell(A, 1, 11, tprim))
            counts.append(e)
            left += e * wD / w
        assert left == oD * h, (D, left, oD * h, counts)
        print('D=%d h=%d o_D=%d brute e=(%s), packet sum=%s'
              % (D, h, oD, ','.join(map(str, counts)), left))

    # --- deterministic ideal -> right order -> Gross point ----------------
    # Hurwitz chart: every target embedding is hit by exactly three of the
    # 24 unital isomorphisms, and all eight primitive norm-three vectors
    # occur.  This exercises class, orientation, radical, ideal and matching.
    ram, A = maximal_chart(1, 1)
    slot = GrossTrial(1, 1, ram, A, 64)
    seed = embedding(-3, ram, Random(77))
    forms = [(1, 1, 1), (7, 5, 1)]
    brute3 = _brute_gross_shell(A, 1, 1, 3)
    assert len(brute3) == 8
    for form in forms:
        for eps in ((0,), (1,)):
            out = slot._transfer(-3, form, Random(5), seed=seed, eps=eps,
                                 full=True)
            assert out is not None
            sms, sts, _ = out['seed']
            Bp, _ = _reduce_basis(out['Ap'], sms, sts)
            cvec = vector(QQ, [0, 1, 0, 0]) * Bp.inverse()
            images = []
            for ys in out['isos']:
                images.append(sum((cvec[j] * ys[j] for j in range(4)),
                                  vector(QQ, [0, 0, 0, 0])))
            cnt = Counter(tuple(v) for v in images)
            assert set(cnt) == {tuple(v) for v in brute3}
            assert set(cnt.values()) == {3}
    print('Hurwitz D=-3: two forms and both orientations hit all 8 primitive',
          'norm-3 points, multiplicity 3 per point')

    # D = -4 (w_D = 4) and D = -7 (w_D = 2), generic unit groups.
    for m, t, D in ((4, 17, -4), (7, 71, -7)):
        ram2, A2c = maximal_chart(m, t)
        slot2 = GrossTrial(m, t, ram2, A2c, 64)
        seed2 = embedding(D, ram2, Random(21))
        out = slot2._transfer(D, (5, 4, 1) if D == -4 else (2, 1, 1),
                              Random(8), seed=seed2, eps=(0,) * len(ram2),
                              full=True)
        assert out is not None
        brute = _brute_gross_shell(A2c, m, t, -D)
        sms, sts, _ = out['seed']
        Bp, _ = _reduce_basis(out['Ap'], sms, sts)
        cvec = vector(QQ, [0, 1, 0, 0]) * Bp.inverse()
        images = [sum((cvec[j] * ys[j] for j in range(4)),
                      vector(QQ, [0, 0, 0, 0])) for ys in out['isos']]
        cnt = Counter(tuple(v) for v in images)
        assert set(cnt) == {tuple(v) for v in brute}
        assert len(set(cnt.values())) == 1
        print('D=%d chart (%d,%d): %d isomorphisms cover %d Gross points, '
              'multiplicity %d' % (D, m, t, len(out['isos']), len(brute),
                                   next(iter(cnt.values()))))

    # --- exact multiplicity and packet identity, multi-prime and h > 1 ----
    def packet_multiset(slot, D, forms, seed):
        agg = Counter()
        for form in forms:
            out = slot.packet(D, form, eps=(0,) * len(slot.ram),
                              seed=seed, rng=Random(5))
            if out is None:
                continue
            sms, sts, _ = out['seed']
            Bp, _ = _reduce_basis(out['Ap'], sms, sts)
            cvec = vector(QQ, [0, 1, 0, 0]) * Bp.inverse()
            for ys in out['isos']:
                v = sum((cvec[j] * ys[j] for j in range(4)),
                        vector(QQ, [0, 0, 0, 0]))
                agg[tuple(v)] += 1
        return agg

    # Three division primes: D = -3 has o_D = 4, w_D = 6 and h = 1.
    ram, A = maximal_chart(3, 130)
    slot3 = GrossTrial(3, 130, ram, A, 64)
    seed3 = embedding(-3, ram, Random(9))
    agg = packet_multiset(slot3, -3, [(1, 1, 1)], seed3)
    brute = _brute_gross_shell(A, 3, 130, 3)
    expected = (1 << (len(ram) - 1)) * _w_D(-3) // prod(
        _local_degree(-3, p) for p in ram)
    assert set(agg) == {tuple(v) for v in brute}
    assert set(agg.values()) == {expected}
    print('D=-3 chart (3,130): %d points, packet multiplicity %d (expected %d)'
          % (len(agg), next(iter(agg.values())), expected))

    # ram = 11, D = -15 has h = 2 and o_D = 2; both reduced forms are used.
    B11 = QuaternionAlgebra(QQ, -1, -11)
    A11 = matrix(QQ, B11.maximal_order().basis_matrix())
    slot11 = GrossTrial(1, 11, (11,), A11, 64)
    seed11 = embedding(-15, (11,), Random(7))
    agg = packet_multiset(slot11, -15, [(1, 1, 4), (2, 1, 2)], seed11)
    brute = _brute_gross_shell(A11, 1, 11, 15)
    expected = (1 << 0) * _w_D(-15) // _local_degree(-15, 11)
    assert set(agg) == {tuple(v) for v in brute}
    assert set(agg.values()) == {expected}
    print('D=-15 chart ram=11: both ideal classes cover all %d points, '
          'multiplicity %d (expected %d)'
          % (len(agg), next(iter(agg.values())), expected))

    # The second ram = 11 type is not conjugate to A11 and does not contain
    # the fixed presentation order; the slot still samples its Gross lattice.
    slot11b = GrossTrial(1, 11, (11,), A1, 64)
    agg = packet_multiset(slot11b, -15, [(1, 1, 4), (2, 1, 2)], seed11)
    brute = _brute_gross_shell(A1, 1, 11, 15)
    assert set(agg) == {tuple(v) for v in brute}
    assert set(agg.values()) == {1}
    print('D=-15 second ram=11 type: all %d points covered, multiplicity 1'
          % len(agg))

    # --- the public zero coin is common and lies at the same mass ---------
    # The exact value of P_Y is not computed; only its use is exercised.
    zero_hits = 0
    for _ in range(200):
        z = slot.trial(0, rng)
        if z is not None:
            assert z == vector(QQ, [0, 0, 0, 0])
            zero_hits += 1
    print('Public zero coin exercised (%d hits in 200; frequency is not a test);'
          ' every hit is the zero vector.' % zero_hits)
    print('All Gross slot controls passed.')


if __name__ == '__main__':
    controls()
