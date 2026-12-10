"""Deterministic sparse shift equivalence over explicit finite fields.

solve(p, modulus, n, f, g)
    p is prime; modulus is the little-endian coefficient tuple of a monic
    irreducible P(z) over F_p (use (0, 1) for F_p itself).  Field elements are
    packed as sum c_i p**i, 0 <= c_i < p.  f and g are dictionaries from
    length-n tuples of nonnegative exponents to packed coefficients.  Return
    None when {a in K^n : f(X+a) = g(X)} is empty, otherwise (offset, basis)
    whose affine F_p-span in K^n is exactly that set.

The algorithm is the digit/Frobenius separation, freezing, descending-degree
filtration and compressed coefficient-row construction of
claims/sparse-shifts-all-finite-fields.md.  It is deterministic and uses
polynomial-size arithmetic; there is no enumeration of K^n, no PIT oracle,
and no factorization.

solve_bounded(modulus, n, pairs)
    The same filtration for a coefficient ring Z/modulus, where modulus is an
    integer (prime or squarefree) and pairs is a list of (f, g) dictionaries
    with exponents already bounded and grouped by frozen coordinates.  It
    solves over all translations in (Z/modulus)^n.  If an elimination pivot
    is a nonzero nonunit, NonUnit(gcd(pivot, modulus)) is raised so a caller
    can split the modulus by CRT.

The independent controls are run with

    python3 checks/test_sparse_shift_finite_fields.py
"""

from collections import defaultdict
from math import gcd

__all__ = ["NonUnit", "solve", "solve_bounded"]


class NonUnit(Exception):
    """An elimination step needed the inverse of a nonzero nonunit.

    ``divisor`` is ``gcd(pivot, modulus)`` and satisfies 1 < divisor < modulus
    for a squarefree modulus when this exception is raised.
    """

    def __init__(self, divisor):
        self.divisor = int(divisor)
        super().__init__(f"nonunit pivot divisor {self.divisor}")


# --------------------------------------------------------------- polynomials
def _poly_trim(poly, p):
    while poly and poly[-1] % p == 0:
        poly.pop()
    return poly


def _poly_divmod(a, b, p):
    a = [c % p for c in a]
    b = [c % p for c in b]
    _poly_trim(a, p)
    _poly_trim(b, p)
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    inv_lead = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        d = len(a) - len(b)
        c = (a[-1] * inv_lead) % p
        q[d] = c
        if c:
            for i, bi in enumerate(b):
                a[d + i] = (a[d + i] - c * bi) % p
        _poly_trim(a, p)
    return _poly_trim(q, p), a


def _poly_mul(a, b, p):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return _poly_trim(out, p)


def _poly_sub(a, b, p):
    out = [0] * max(len(a), len(b))
    for i in range(len(out)):
        out[i] = ((a[i] if i < len(a) else 0) -
                  (b[i] if i < len(b) else 0)) % p
    return _poly_trim(out, p)


def _poly_mod(a, modulus_poly, p):
    """Reduce a modulo a monic modulus_poly (little-endian coefficients)."""
    e = len(modulus_poly) - 1
    if e <= 0:
        return []
    a = [c % p for c in a]
    _poly_trim(a, p)
    if len(a) <= e:
        return a
    for d in range(len(a) - 1, e - 1, -1):
        c = a[d] % p
        if c:
            for i in range(e):
                a[d - e + i] = (a[d - e + i] - c * modulus_poly[i]) % p
    return _poly_trim(a[:e], p)


def _poly_extgcd(a, b, p):
    """Return (g, s) with s*a + t*b = g over F_p for some unused t."""
    old_r = _poly_trim([c % p for c in a], p)
    r = _poly_trim([c % p for c in b], p)
    old_s, s = [1], [0]
    while r:
        q, rem = _poly_divmod(old_r, r, p)
        old_r, r = r, rem
        ns = _poly_sub(old_s, _poly_mul(q, s, p), p)
        old_s, s = s, ns
    return old_r, old_s


# ------------------------------------------------------------------- fields
class _FiniteField:
    """K = F_p[z]/(P), elements packed in base p with e = deg P digits."""

    def __init__(self, p, modulus):
        p = int(p)
        if p < 2:
            raise ValueError("p must be prime")
        mod = tuple(int(c) % p for c in modulus)
        if len(mod) < 2:
            raise ValueError("modulus must have positive degree")
        if mod[-1] != 1:
            raise ValueError("modulus must be monic")
        e = len(mod) - 1
        self.p = p
        self.e = e
        self.char = p
        self.modulus = mod
        self.size = p ** e
        self.zero = 0
        self.one = 1
        self._ppow = [p ** i for i in range(e)]
        self._frob_cols = None
        self._inv_cache = {}

    # -- basic arithmetic -------------------------------------------------
    def add(self, a, b):
        if self.e == 1:
            return (a + b) % self.p
        res = 0
        pk = 1
        for _ in range(self.e):
            res += ((a % self.p + b % self.p) % self.p) * pk
            a //= self.p
            b //= self.p
            pk *= self.p
        return res

    def neg(self, a):
        if self.e == 1:
            return (-a) % self.p
        res = 0
        pk = 1
        for _ in range(self.e):
            res += ((-(a % self.p)) % self.p) * pk
            a //= self.p
            pk *= self.p
        return res

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        if self.e == 1:
            return (a * b) % self.p
        da = [0] * self.e
        db = [0] * self.e
        for i in range(self.e):
            da[i] = a % self.p
            a //= self.p
            db[i] = b % self.p
            b //= self.p
        prod = [0] * (2 * self.e - 1)
        for i, ai in enumerate(da):
            if ai:
                for j, bj in enumerate(db):
                    if bj:
                        prod[i + j] = (prod[i + j] + ai * bj) % self.p
        for d in range(2 * self.e - 2, self.e - 1, -1):
            c = prod[d] % self.p
            if c:
                for i in range(self.e):
                    prod[d - self.e + i] = (
                        prod[d - self.e + i] - c * self.modulus[i]
                    ) % self.p
        res = 0
        pk = 1
        for i in range(self.e):
            res += (prod[i] % self.p) * pk
            pk *= self.p
        return res

    def scalar_mul(self, c, a):
        c %= self.p
        if self.e == 1:
            return (c * a) % self.p
        res = 0
        pk = 1
        for _ in range(self.e):
            res += ((a % self.p) * c % self.p) * pk
            a //= self.p
            pk *= self.p
        return res

    def pow(self, a, k):
        k = int(k)
        if k == 0:
            return self.one
        if self.e == 1:
            return pow(a % self.p, k, self.p)
        a %= self.size
        res = 1
        base = a
        while k:
            if k & 1:
                res = self.mul(res, base)
            k >>= 1
            if k:
                base = self.mul(base, base)
        return res

    def inv(self, a):
        a %= self.size
        if self.e == 1:
            return pow(a, -1, self.p)  # detects zero; F_p is a field
        cached = self._inv_cache.get(a)
        if cached is not None:
            return cached
        g, s = _poly_extgcd(self._to_poly(a), list(self.modulus), self.p)
        if len(g) != 1 or g[0] == 0:
            raise ValueError("modulus is not irreducible")
        inv_g = pow(g[0], -1, self.p)
        s = [(c * inv_g) % self.p for c in s]
        s = _poly_mod(s, self.modulus, self.p)
        val = self._from_poly(s)
        self._inv_cache[a] = val
        return val

    # -- coordinates and Frobenius ---------------------------------------
    def _to_poly(self, a):
        out = [0] * self.e
        for i in range(self.e):
            out[i] = a % self.p
            a //= self.p
        return out

    def _from_poly(self, poly):
        res = 0
        for i in range(self.e - 1, -1, -1):
            c = (poly[i] % self.p) if i < len(poly) else 0
            res = res * self.p + c
        return res

    def basis_element(self, l):
        return self._ppow[l]

    def component(self, a, l):
        return (a // self._ppow[l]) % self.p

    def frobenius(self, a):
        if self.e == 1:
            return a % self.p
        if self._frob_cols is None:
            self._frob_cols = [
                self.pow(self._ppow[l], self.p) for l in range(self.e)
            ]
        res = 0
        for l in range(self.e):
            d = (a // self._ppow[l]) % self.p
            if d:
                res = self.add(res, self.scalar_mul(d, self._frob_cols[l]))
        return res

    def frob_power(self, a, j):
        if self.e == 1:
            return a % self.p
        j %= self.e
        for _ in range(j):
            a = self.frobenius(a)
        return a


class _ModRing:
    """The coefficient ring Z/A, with explicit nonunit detection."""

    def __init__(self, modulus):
        a = int(modulus)
        if a <= 0:
            raise ValueError("modulus must be a positive integer")
        self.char = a
        self.modulus = a
        self.zero = 0
        self.one = 1 % a
        self._unit_cache = {}

    def add(self, a, b):
        return (a + b) % self.char

    def neg(self, a):
        return (-a) % self.char

    def sub(self, a, b):
        return (a - b) % self.char

    def mul(self, a, b):
        return (a * b) % self.char

    def scalar_mul(self, c, a):
        return (c * a) % self.char

    def pow(self, a, k):
        return pow(a % self.char, int(k), self.char)

    def is_unit(self, a):
        a %= self.char
        cached = self._unit_cache.get(a)
        if cached is None:
            cached = gcd(a, self.char) == 1
            self._unit_cache[a] = cached
        return cached

    def inv(self, a):
        a %= self.char
        try:
            return pow(a, -1, self.char)
        except ValueError:
            d = gcd(a, self.char) if a else self.char
            raise NonUnit(d) from None


# --------------------------------------------------- sparse vector echelons
class _VectorSpan:
    """A generating set of an R-submodule of R**W, kept in sparse echelon form.

    Vectors are dictionaries index -> ring element with nonzero entries only.
    Insertion with unit pivots performs an invertible change of generators; if
    a pivot is a nonzero nonunit, NonUnit is raised (in Z/A).  The stored
    pivot vectors generate exactly the module spanned by the inserted vectors.
    """

    __slots__ = ("ring", "pivots")

    def __init__(self, ring):
        self.ring = ring
        self.pivots = {}

    def add(self, vector):
        ring = self.ring
        v = {i: c for i, c in vector.items() if c}
        while v:
            idx = min(v)
            c = v[idx]
            pivot = self.pivots.get(idx)
            if pivot is None:
                inv = ring.inv(c)
                self.pivots[idx] = {
                    j: ring.mul(val, inv) for j, val in v.items()
                }
                return True
            for j, val in pivot.items():
                nv = ring.sub(v.get(j, ring.zero), ring.mul(c, val))
                if nv:
                    v[j] = nv
                else:
                    v.pop(j, None)
        return False

    def basis(self):
        return list(self.pivots.values())

    def __bool__(self):
        return bool(self.pivots)


def _apply_diagonal(ring, table, vector):
    out = {}
    for nu, val in vector.items():
        d = table.get(nu)
        if d is not None:
            r = ring.mul(d, val)
            if r:
                out[nu] = r
    return out


def _diagonal_tables(ring, U, B, j, limit):
    """Tables[v][nu] = [Y_j^v] (Y_j + B[nu][j])**U[nu][j], 0 <= v <= limit.

    Zero entries are omitted.  Binomial coefficients are reduced in the
    characteristic of the coefficient ring.
    """
    W = len(U)
    maxu = 0
    for u in U:
        if u[j] > maxu:
            maxu = u[j]
    limit = min(limit, maxu)
    tables = [{} for _ in range(limit + 1)]
    mod = ring.char
    for nu in range(W):
        u = U[nu][j]
        lim = min(limit, u)
        b = B[nu][j]
        binoms = [1] * (lim + 1)
        for v in range(lim):
            binoms[v + 1] = binoms[v] * (u - v) // (v + 1)
        # power is b**(u-v), beginning at v = lim and multiplied by b.
        power = ring.pow(b, u - lim)
        for v in range(lim, -1, -1):
            c = binoms[v] % mod
            if c:
                d = ring.mul(c, power)
                if d:
                    tables[v][nu] = d
            power = ring.mul(power, b)
    return tables


def _row_vectors(ring, U, B, M, degree):
    """Spanning set of coefficient vectors of degree-'degree' monomials.

    U[nu] is the exponent tuple of product term nu, B[nu] its shift tuple.
    The recurrence spans the coefficient vectors of all monomials of the
    requested total degree over the coefficient ring, without enumerating the
    monomials.
    """
    W = len(U)
    if W == 0 or degree < 0:
        return []

    if degree == 0:
        w = {nu: ring.one for nu in range(W)}
        for j in range(M):
            table = _diagonal_tables(ring, U, B, j, 0)[0]
            w = {
                nu: ring.mul(d, w[nu])
                for nu, d in table.items()
                if nu in w
            }
            if not w:
                return []
        return [w]

    # prev0 is the single degree-zero vector for the prefix processed so far.
    prev0 = {nu: ring.one for nu in range(W)}
    prev_spans = [None] * (degree + 1)
    for j in range(M):
        tables = _diagonal_tables(ring, U, B, j, degree)
        table0 = tables[0]
        cur0 = {
            nu: ring.mul(d, prev0[nu])
            for nu, d in table0.items()
            if nu in prev0
        }
        cur_spans = [None] * (degree + 1)
        maxv = len(tables) - 1
        for h in range(1, degree + 1):
            span = _VectorSpan(ring)
            for v in range(min(h, maxv) + 1):
                if h == v:
                    if prev0:
                        vec = _apply_diagonal(ring, tables[v], prev0)
                        if vec:
                            span.add(vec)
                else:
                    previous = prev_spans[h - v]
                    if previous is not None:
                        table = tables[v]
                        for vec in previous.basis():
                            image = _apply_diagonal(ring, table, vec)
                            if image:
                                span.add(image)
            cur_spans[h] = span
        prev0 = cur0
        prev_spans = cur_spans

    span = prev_spans[degree]
    return span.basis() if span is not None else []


# ------------------------------------------------------------- term lists
def _build_terms(ring, F, G, shift_offset, shift_columns, M):
    """Build the product-term list for residual plus all column polynomials.

    A term records (u, b, contributions): u is its exponent tuple, b its
    shift tuple, and contributions is a tuple of (slot, coefficient) pairs.
    Slot 0 is the residual T_offset F - G; slot s (1-based) is the column
    T_{h_s} F - F.  Terms with no contribution are dropped.
    """
    U = []
    B = []
    C = []
    zero_shift = tuple(ring.zero for _ in range(M))
    r = len(shift_columns)
    for coeff, u in F:
        U.append(u)
        B.append(shift_offset)
        C.append(((0, coeff),))
        for s, shift in enumerate(shift_columns, 1):
            U.append(u)
            B.append(shift)
            C.append(((s, coeff),))
        if r:
            U.append(u)
            B.append(zero_shift)
            C.append(tuple((s, ring.neg(coeff)) for s in range(1, r + 1)))
    for coeff, u in G:
        U.append(u)
        B.append(zero_shift)
        C.append(((0, ring.neg(coeff)),))
    return U, B, C


# --------------------------------------------------------- linear systems
def _solve_fp(rows, rhs, width, p):
    """Solve a linear system over F_p; return (particular, nullspace) or None."""
    mat = [[int(x) % p for x in row] + [int(b) % p]
           for row, b in zip(rows, rhs)]
    nrows = len(mat)
    rank = 0
    pivots = []
    for col in range(width):
        pivot_row = None
        for i in range(rank, nrows):
            if mat[i][col] % p:
                pivot_row = i
                break
        if pivot_row is None:
            continue
        mat[rank], mat[pivot_row] = mat[pivot_row], mat[rank]
        inv = pow(mat[rank][col] % p, -1, p)
        mat[rank] = [(x * inv) % p for x in mat[rank]]
        for i in range(nrows):
            if i != rank and mat[i][col] % p:
                factor = mat[i][col] % p
                mat[i] = [(x - factor * y) % p
                          for x, y in zip(mat[i], mat[rank])]
        pivots.append((col, rank))
        rank += 1
        if rank == nrows:
            break
    for row in mat:
        if row[width] % p and not any(row[c] % p for c in range(width)):
            return None
    particular = [0] * width
    for col, row in pivots:
        particular[col] = mat[row][width] % p
    pivot_cols = {col for col, _ in pivots}
    nullspace = []
    for free in range(width):
        if free in pivot_cols:
            continue
        vec = [0] * width
        vec[free] = 1
        for col, row in pivots:
            vec[col] = (-mat[row][free]) % p
        nullspace.append(vec)
    return particular, nullspace


def _solve_ring(rows, rhs, width, ring):
    """Solve a linear system over Z/A using unit pivots.

    Raises NonUnit when a nonzero pivot has no inverse.  Otherwise returns
    (particular, generators-of-kernel) or None for an inconsistent system.
    """
    mat = [[x for x in row] + [b] for row, b in zip(rows, rhs)]
    nrows = len(mat)
    rank = 0
    pivots = []
    for col in range(width):
        pivot_row = None
        pivot_val = None
        for i in range(rank, nrows):
            val = mat[i][col]
            if val:
                if ring.is_unit(val):
                    pivot_row = i
                    pivot_val = val
                    break
                if pivot_row is None:
                    pivot_row = i
                    pivot_val = val
        if pivot_row is None:
            continue
        inv = ring.inv(pivot_val)  # raises NonUnit if this is a nonunit
        mat[rank], mat[pivot_row] = mat[pivot_row], mat[rank]
        mat[rank] = [ring.mul(x, inv) for x in mat[rank]]
        for i in range(nrows):
            if i != rank and mat[i][col]:
                factor = mat[i][col]
                mat[i] = [
                    ring.sub(x, ring.mul(factor, y))
                    for x, y in zip(mat[i], mat[rank])
                ]
        pivots.append((col, rank))
        rank += 1
        if rank == nrows:
            break
    for row in mat:
        if row[width] and not any(row[c] for c in range(width)):
            return None
    particular = [ring.zero] * width
    for col, row in pivots:
        particular[col] = mat[row][width]
    pivot_cols = {col for col, _ in pivots}
    nullspace = []
    for free in range(width):
        if free in pivot_cols:
            continue
        vec = [ring.zero] * width
        vec[free] = ring.one
        for col, row in pivots:
            vec[col] = ring.neg(mat[row][free])
        nullspace.append(vec)
    return particular, nullspace


# ------------------------------------------------------------- utilities
def _digits(x, p):
    out = []
    while x:
        out.append(x % p)
        x //= p
    return out


def _clean_poly(poly, n, size):
    out = {}
    for exponent, coeff in poly.items():
        exponent = tuple(int(a) for a in exponent)
        if len(exponent) != n:
            raise ValueError("exponent length does not match n")
        if any(a < 0 for a in exponent):
            raise ValueError("exponents must be nonnegative")
        c = int(coeff) % size
        if c:
            out[exponent] = c
    return out


def _standard_basis_field(field, n):
    basis = []
    for i in range(n):
        for l in range(field.e):
            vec = [0] * n
            vec[i] = field.basis_element(l)
            basis.append(tuple(vec))
    return basis


def _standard_basis_ring(n):
    basis = []
    for i in range(n):
        vec = [0] * n
        vec[i] = 1
        basis.append(tuple(vec))
    return basis


def _linear_combine_field(field, coeffs, vectors, n):
    out = [0] * n
    for c, vec in zip(coeffs, vectors):
        if c:
            for i in range(n):
                out[i] = field.add(out[i], field.scalar_mul(c, vec[i]))
    return out


def _linear_combine_ring(ring, coeffs, vectors, n):
    out = [ring.zero] * n
    for c, vec in zip(coeffs, vectors):
        if c:
            for i in range(n):
                out[i] = ring.add(out[i], ring.mul(c, vec[i]))
    return out


# ---------------------------------------------------------------- the solver
def solve(p, modulus, n, f, g):
    """All shifts a in K^n with f(X+a) = g(X), as None or (offset, basis).

    K = F_p[z]/(modulus).  The returned basis is F_p-linearly independent and
    its affine span with the offset is exactly the solution set.
    """
    field = _FiniteField(p, modulus)
    n = int(n)
    f = _clean_poly(f, n, field.size)
    g = _clean_poly(g, n, field.size)

    if not f and not g:
        return tuple([0] * n), _standard_basis_field(field, n)
    if not f or not g:
        return None

    s = len(f)
    t = len(g)
    st = s * t

    f_terms = []
    for exponent, coeff in f.items():
        f_terms.append((coeff, exponent,
                        tuple(_digits(a, field.p) for a in exponent)))
    g_terms = []
    for exponent, coeff in g.items():
        g_terms.append((coeff, exponent,
                        tuple(_digits(a, field.p) for a in exponent)))

    # A digit >= st on either side forces its whole original coordinate to 0.
    frozen = set()
    if st <= field.p - 1:
        for _, _, digit_tuple in f_terms:
            for i, ds in enumerate(digit_tuple):
                if any(d >= st for d in ds):
                    frozen.add(i)
        for _, _, digit_tuple in g_terms:
            for i, ds in enumerate(digit_tuple):
                if any(d >= st for d in ds):
                    frozen.add(i)
    frozen_sorted = tuple(sorted(frozen))
    unfrozen = [i for i in range(n) if i not in frozen]

    def block_key(exponent):
        return tuple(exponent[i] for i in frozen_sorted)

    f_blocks = defaultdict(list)
    g_blocks = defaultdict(list)
    for coeff, exponent, digit_tuple in f_terms:
        f_blocks[block_key(exponent)].append((coeff, digit_tuple))
    for coeff, exponent, digit_tuple in g_terms:
        g_blocks[block_key(exponent)].append((coeff, digit_tuple))

    blocks = []
    for key in sorted(set(f_blocks) | set(g_blocks)):
        f_part = f_blocks.get(key, [])
        g_part = g_blocks.get(key, [])
        positions = set()
        for _, digit_tuple in f_part + g_part:
            for i in unfrozen:
                ds = digit_tuple[i]
                for j, d in enumerate(ds):
                    if d:
                        positions.add((i, j))
        variables = sorted(positions)
        F = []
        for coeff, digit_tuple in f_part:
            u = tuple(
                digit_tuple[i][j] if j < len(digit_tuple[i]) else 0
                for (i, j) in variables
            )
            F.append((coeff, u))
        G = []
        for coeff, digit_tuple in g_part:
            u = tuple(
                digit_tuple[i][j] if j < len(digit_tuple[i]) else 0
                for (i, j) in variables
            )
            G.append((coeff, u))
        blocks.append((variables, F, G))

    D = 0
    for _, F, G in blocks:
        for _, u in F + G:
            total = sum(u)
            if total > D:
                D = total

    offset = [0] * n
    basis = []
    for i in unfrozen:
        for l in range(field.e):
            vec = [0] * n
            vec[i] = field.basis_element(l)
            basis.append(tuple(vec))

    for level in range(D, -1, -1):
        rows = []
        rhs = []
        r = len(basis)
        for variables, F, G in blocks:
            M = len(variables)
            shift_offset = tuple(
                field.frob_power(offset[i], j) for (i, j) in variables
            )
            shift_columns = [
                tuple(field.frob_power(basis[idx][i], j)
                      for (i, j) in variables)
                for idx in range(r)
            ]
            U, B, contributions = _build_terms(
                field, F, G, shift_offset, shift_columns, M
            )
            if not U:
                continue
            representative_rows = _row_vectors(field, U, B, M, level)
            for w in representative_rows:
                out = [field.zero] * (r + 1)
                for nu, value in w.items():
                    for slot, coeff in contributions[nu]:
                        out[slot] = field.add(
                            out[slot], field.mul(value, coeff)
                        )
                for l in range(field.e):
                    coeffs = [
                        field.component(out[slot], l)
                        for slot in range(1, r + 1)
                    ]
                    right = field.component(field.neg(out[0]), l)
                    if any(coeffs) or right:
                        rows.append(coeffs)
                        rhs.append(right)
        solution = _solve_fp(rows, rhs, r, field.p)
        if solution is None:
            return None
        particular, nullspace = solution
        if any(particular):
            new_offset = _linear_combine_field(
                field, particular, basis, n
            )
            offset = [field.add(offset[i], new_offset[i]) for i in range(n)]
        basis = [
            tuple(_linear_combine_field(field, coeffs, basis, n))
            for coeffs in nullspace
        ]

    return tuple(offset), basis


def solve_bounded(modulus, n, pairs):
    """Bounded formal shift equivalence over Z/modulus.

    pairs is a list of (f, g) dictionaries on the same n bounded exponent
    coordinates; all translations in (Z/modulus)^n are considered.  Returns
    None or (offset, generators) with the same meaning as solve.  A needed
    inversion of a nonzero nonunit raises NonUnit(gcd).
    """
    ring = _ModRing(modulus)
    n = int(n)

    cleaned = []
    for f, g in pairs:
        cf = _clean_poly(f, n, ring.char)
        cg = _clean_poly(g, n, ring.char)
        if not cf and not cg:
            continue
        if not cf or not cg:
            return None
        cleaned.append((cf, cg))

    if not cleaned:
        return tuple([ring.zero] * n), _standard_basis_ring(n)

    blocks = []
    D = 0
    for cf, cg in cleaned:
        F = [(coeff, tuple(int(a) for a in exponent))
             for exponent, coeff in cf.items()]
        G = [(coeff, tuple(int(a) for a in exponent))
             for exponent, coeff in cg.items()]
        for _, u in F + G:
            total = sum(u)
            if total > D:
                D = total
        blocks.append((F, G))

    offset = [ring.zero] * n
    basis = _standard_basis_ring(n)

    for level in range(D, -1, -1):
        rows = []
        rhs = []
        r = len(basis)
        for F, G in blocks:
            shift_offset = tuple(offset)
            shift_columns = [tuple(vec) for vec in basis]
            U, B, contributions = _build_terms(
                ring, F, G, shift_offset, shift_columns, n
            )
            if not U:
                continue
            representative_rows = _row_vectors(ring, U, B, n, level)
            for w in representative_rows:
                out = [ring.zero] * (r + 1)
                for nu, value in w.items():
                    for slot, coeff in contributions[nu]:
                        out[slot] = ring.add(
                            out[slot], ring.mul(value, coeff)
                        )
                coeffs = list(out[1:])
                right = ring.neg(out[0])
                if any(coeffs) or right:
                    rows.append(coeffs)
                    rhs.append(right)
        solution = _solve_ring(rows, rhs, r, ring)
        if solution is None:
            return None
        particular, nullspace = solution
        if any(particular):
            new_offset = _linear_combine_ring(ring, particular, basis, n)
            offset = [ring.add(offset[i], new_offset[i]) for i in range(n)]
        basis = [
            tuple(_linear_combine_ring(ring, coeffs, basis, n))
            for coeffs in nullspace
        ]

    return tuple(offset), basis
