"""Exact uniform shells for every fixed positive definite rank r >= 4 form.

Given the integral Hessian F (symmetric, even diagonal) and an integer n,
return a uniform integer vector with Q(x) = x^t F x / 2 = n, or None when the
shell is empty.  The algorithm follows the quaternary outer construction:
Gram LLL, exact LDL^t, the Gross-lattice chart

    v = K (a1 q1 Y1 i + a2 q2 Y2 j + q1 q2 Y3 ij),   z_j = S Y_j,
    T0 Q = nrd(v) + sum_{j>=4} b_j z_j^2,

forced-power normalization at the anisotropic primes of a quaternary form,
and the class-first Gross slot (imported from quaternion_gross_slot.py).
On large normalized shells every accepted point has the same raw mass; the
exhaustive scan is used only to certify emptiness and never as a sample
source.  Small bounded shells are enumerated deterministically, which is an
exact uniform sampler and does not affect the asymptotic path.

Run: python3 checks/quaternary_uniform_shell.py
Requires SageMath and checks/quaternion_gross_slot.py.
"""
import inspect
from itertools import product
from math import gcd, isqrt, lcm, prod
from platform import python_version
from random import Random, SystemRandom

from sage.all import (QQ, ZZ, Matrix, hilbert_symbol)
from sage.version import version as sage_version_string

try:
    from quaternion_gross_slot import GrossTrial, maximal_chart
except Exception as exc:  # clearer diagnostics than a bare ImportError
    GrossTrial = None
    maximal_chart = None
    GROSS_IMPORT_ERROR = exc
else:
    GROSS_IMPORT_ERROR = None

FAST_BOX = 200_000       # deterministic small-shell path
LOCAL_NODE_BUDGET = 300_000


def _hessian(F):
    M = Matrix(ZZ, F)
    r = M.nrows()
    if r != M.ncols() or r < 4:
        raise ValueError('need a square Hessian of rank at least four')
    if M != M.transpose():
        raise ValueError('Hessian must be symmetric')
    for i in range(r):
        if M[i, i] % 2:
            raise ValueError('Hessian diagonal entries must be even')
    if not M.is_positive_definite():
        raise ValueError('Hessian must be positive definite')
    return M


def _content(F):
    r = F.nrows()
    g = 0
    for i in range(r):
        g = gcd(g, int(F[i, i] // 2))
    for i in range(r):
        for j in range(i + 1, r):
            g = gcd(g, int(F[i, j]))
    return g


def _q_value(F, x):
    r = F.nrows()
    s = 0
    for i in range(r):
        s += int(F[i, i]) * x[i] * x[i]
        for j in range(i + 1, r):
            s += 2 * int(F[i, j]) * x[i] * x[j]
    return s // 2


def _gram_lll(F):
    """Tracked integral Gram LLL.  Rows U are the new basis in the old one."""
    r = F.nrows()
    U = Matrix(ZZ, [[int(i == j) for j in range(r)] for i in range(r)])
    delta = QQ(3) / QQ(4)

    def gs():
        G = U * F * U.transpose()
        mu = [[QQ(0)] * r for _ in range(r)]
        d = [QQ(0)] * r
        for i in range(r):
            for j in range(i):
                mu[i][j] = (QQ(G[i, j]) -
                            sum(mu[i][l] * mu[j][l] * d[l]
                                for l in range(j))) / d[j]
            d[i] = QQ(G[i, i]) - sum(mu[i][l] ** 2 * d[l]
                                     for l in range(i))
        return mu, d

    k = 1
    while k < r:
        for j in range(k - 1, -1, -1):
            mu, d = gs()
            q = (mu[k][j] + QQ(1) / QQ(2)).floor()
            if q:
                U[k, :] = U[k, :] - q * U[j, :]
        mu, d = gs()
        if d[k] >= (delta - mu[k][k - 1] ** 2) * d[k - 1]:
            k += 1
        else:
            row = U[k, :]
            U[k, :] = U[k - 1, :]
            U[k - 1, :] = row
            k = max(1, k - 1)
    G = U * F * U.transpose()
    assert abs(int(U.det())) == 1
    return U, G


def _ldl(G):
    r = G.nrows()
    L = Matrix(QQ, r, r)
    for i in range(r):
        L[i, i] = 1
    D = [QQ(0)] * r
    for i in range(r):
        D[i] = QQ(G[i, i]) - sum(L[i, k] ** 2 * D[k] for k in range(i))
        if D[i] <= 0:
            raise ValueError('Hessian is not positive definite')
        for j in range(i + 1, r):
            L[j, i] = (QQ(G[j, i]) -
                       sum(L[j, k] * L[i, k] * D[k]
                           for k in range(i))) / D[i]
    if Matrix(QQ, G) != L * Matrix.diagonal(QQ, D) * L.transpose():
        raise ArithmeticError('LDL decomposition failed')
    return L, D


def _gross_lattice(A):
    """Return (denominator, HNF basis) of G = {2x-trd(x): x in A}."""
    rows = [[QQ(2) * QQ(A[i, j]) for j in (1, 2, 3)]
            for i in range(4)]
    den = 1
    for row in rows:
        for v in row:
            den = lcm(den, int(QQ(v).denominator()))
    M = Matrix(ZZ, [[int(QQ(v) * den) for v in row] for row in rows])
    H = M.hermite_form(include_zero_rows=False)
    if H.nrows() != 3:
        raise ArithmeticError('Gross lattice is not full rank')
    return den, H


def _gross_coordinates(q, den, H):
    """Coordinates of q (length three) in the integer lattice H, or None."""
    target = den * Matrix(QQ, 3, 1, q)
    try:
        c = H.transpose().solve_right(target)
    except Exception:
        return None
    out = []
    for v in c.list():
        if QQ(v).denominator() != 1:
            return None
        out.append(int(v))
    return out


def _gross_scale(A, chart_vectors):
    den, H = _gross_lattice(A)
    s = 1
    for q in chart_vectors:
        target = den * Matrix(QQ, 3, 1, q)
        c = H.transpose().solve_right(Matrix(QQ, target))
        d = 1
        for v in c.list():
            d = lcm(d, int(QQ(v).denominator()))
        s = lcm(s, d)
    return s, den, H


def _in_gross(v, den, H):
    if v[0] != 0:
        return False
    return _gross_coordinates([QQ(v[1]), QQ(v[2]), QQ(v[3])], den, H) is not None


def _is_square_Qp(a, p):
    a = abs(int(a))
    if a == 0:
        return True
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    if v % 2:
        return False
    if p == 2:
        return a % 8 == 1
    return pow(a % p, (p - 1) // 2, p) == 1


def _v_p(a, p):
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v


def _prime_factors(m):
    m = abs(int(m))
    out = []
    d = 2
    while d * d <= m:
        if m % d == 0:
            out.append(d)
            while m % d == 0:
                m //= d
        d = 3 if d == 2 else d + 2
    if m > 1:
        out.append(m)
    return out


def _anisotropic_primes(D, Delta):
    """Finite anisotropic primes of a quaternary form; none in rank >= 5.

    A four-dimensional form is anisotropic at a good prime only if its
    determinant is a square and its associated quaternion algebra is
    division.  D is the LDL diagonal.
    """
    if len(D) >= 5:
        return []
    if len(D) != 4:
        raise ValueError('quaternary chart requires four pivots')
    out = []
    for p in _prime_factors(2 * int(Delta)):
        if not _is_square_Qp(Delta, p):
            continue
        alpha = QQ(D[1]) / QQ(D[0])
        beta = QQ(D[2]) / QQ(D[0])
        if hilbert_symbol(QQ(-alpha), QQ(-beta), p) == -1:
            out.append(p)
    return out


def _squarefree_split(a):
    """Return (squarefree part, removed square root)."""
    a = int(a)
    sf = ZZ(a).squarefree_part()
    q = isqrt(a // int(sf))
    assert int(sf) * q * q == a
    return int(sf), q


def _chart_data(F):
    """All fixed data of the Gross chart, with squarefree chart algebra m,t."""
    r = F.nrows()
    U, G = _gram_lll(F)
    L, D = _ldl(G)
    d = [1]
    for j in range(1, r + 1):
        dj = G[:j, :j].det()
        if dj <= 0:
            raise ValueError('Hessian is not positive definite')
        d.append(int(dj))
    e = 2 * d[1] * d[2] * d[3]
    Acoef = [QQ(e) / QQ(2) * QQ(d[j]) / QQ(d[j - 1])
             for j in range(1, r + 1)]
    for j in range(3):
        if Acoef[j].denominator() != 1:
            raise ArithmeticError('first three pivots are not integral')
    a1, a2, a3 = (int(Acoef[0]), int(Acoef[1]), int(Acoef[2]))
    tail_den = 1
    for j in range(3, r):
        tail_den = lcm(tail_den, int(Acoef[j].denominator()))

    m0 = a2 * a3
    t0 = a3 * a1
    m, q1 = _squarefree_split(m0)
    t, q2 = _squarefree_split(t0)
    # v = K (a1 q1 Y1 i + a2 q2 Y2 j + q1 q2 Y3 ij)
    chart_vectors = [[a1 * q1, 0, 0],
                     [0, a2 * q2, 0],
                     [0, 0, q1 * q2]]
    if maximal_chart is None:
        raise RuntimeError('checks/quaternion_gross_slot.py is required for '
                           'the Gross chart: %s' % GROSS_IMPORT_ERROR)
    ram, A = maximal_chart(ZZ(m), ZZ(t))
    A = Matrix(QQ, A)
    s_min, den, H = _gross_scale(A, chart_vectors)
    Ulog = L.transpose()
    S = 1
    for v in Ulog.list():
        S = lcm(S, int(QQ(v).denominator()))
    K = S * lcm(tail_den, s_min)
    A0 = a1 * a2 * a3
    T0 = K * K * A0 * e
    b = []
    for j in range(3, r):
        val = (QQ(K) / QQ(S)) ** 2 * QQ(A0) * Acoef[j]
        if val.denominator() != 1:
            raise ArithmeticError('tail coefficient is not integral')
        b.append(int(val))
    C = U.transpose() * Ulog.inverse()      # x = C Y
    return {
        'r': r, 'U': U, 'G': G, 'L': L, 'D': D, 'd': d, 'e': e,
        'Acoef': Acoef, 'a1': a1, 'a2': a2, 'a3': a3, 'q1': q1, 'q2': q2,
        'm': m, 't': t, 'ram': ram, 'A': A, 's_min': s_min,
        'K': K, 'A0': A0, 'T0': T0, 'b': b, 'C': C, 'S': S,
        'den': den, 'H': H, 'tail_den': tail_den,
    }


def _tail_bounds(chart, u):
    e = chart['e']
    S = chart['S']
    bounds = []
    for j in range(3, chart['r']):
        A = chart['Acoef'][j]
        num = S * S * e * u * int(A.denominator())
        den = int(A.numerator())
        bounds.append(isqrt(num // den) if num >= 0 else 0)
    return bounds


def _reduced_bounds(G, u):
    if u == 0:
        return [0] * G.nrows()
    inv = Matrix(QQ, G).inverse()
    out = []
    for i in range(G.nrows()):
        val = 2 * u * inv[i, i]
        out.append(isqrt(int(val.numerator()) // int(val.denominator())))
    return out


def _box_bounds(F, u):
    """Original-coordinate bounds; retained for independent cross-checks."""
    if u == 0:
        return [0] * F.nrows()
    inv = Matrix(QQ, F).inverse()
    out = []
    for i in range(F.nrows()):
        val = 2 * u * inv[i, i]
        out.append(isqrt(int(val.numerator()) // int(val.denominator())))
    return out


def _box_iter(bounds):
    return product(*[range(-b, b + 1) for b in bounds])


def _reduced_shell(F, u, U=None, G=None):
    if U is None or G is None:
        U, G = _gram_lll(F)
    out = []
    for y in _box_iter(_reduced_bounds(G, u)):
        x = U.transpose() * Matrix(ZZ, F.nrows(), 1, y)
        xx = [int(x[i, 0]) for i in range(F.nrows())]
        if _q_value(F, xx) == u:
            out.append(tuple(xx))
    return out


def _brute_shell(F, u):
    return _reduced_shell(F, u)


def _has_primitive_solution_mod_p2(F, u, p):
    """Exact test for a primitive solution modulo p^2.

    For a residue x0 mod p the linear derivative test decides all lifts:
    if F x0 is nonzero mod p, some digit vector t solves the congruence;
    otherwise Q(x0+p t) = Q(x0) mod p^2.  Enumerating x0 modulo p is exact.
    Returning True on a budget overflow is conservative and only skips a
    forced-power reduction; it never changes the sampled shell.
    """
    r = F.nrows()
    if p ** r > LOCAL_NODE_BUDGET:
        return True
    p2 = p * p
    Fm = [[int(F[i, j]) % p for j in range(r)] for i in range(r)]
    target = int(u) % p2
    target_p = int(u) % p
    for x in product(range(p), repeat=r):
        if all(v == 0 for v in x):
            continue
        qx = _q_value(F, x)
        if qx % p != target_p:
            continue
        grad = False
        for i in range(r):
            if sum(Fm[i][j] * x[j] for j in range(r)) % p:
                grad = True
                break
        if grad:
            return True
        if qx % p2 == target:
            return True
    return False


def _strip_forced(F, u, bad_primes):
    """Remove every common p-factor certified by primitive nonrepresentability.

    If no primitive vector solves Q = u modulo p^2, every integral solution is
    divisible by p, so x = p y gives a bijection to the shell at u/p^2.
    """
    c = 1
    changed = True
    while changed:
        changed = False
        for p in bad_primes:
            if u % (p * p):
                continue
            if _has_primitive_solution_mod_p2(F, u, p):
                continue
            u //= p * p
            c *= p
            changed = True
            break
    return u, c


def _normalize(F, u):
    """Forced anisotropic powers followed by the exact primitive descent."""
    Delta = int(F.det())
    bad = _prime_factors(2 * Delta)
    D = _ldl(_gram_lll(F)[1])[1]
    anis = _anisotropic_primes(D, Delta)
    c = 1
    for p in anis:
        s = _v_p(Delta, p)
        exp = max(0, (_v_p(u, p) - 2 * s) // 2)
        c *= p ** exp
    if c > 1:
        u //= c * c
    u, c2 = _strip_forced(F, u, bad)
    return u, c * c2


def _make_trial(chart, u):
    if GrossTrial is None:
        raise RuntimeError('checks/quaternion_gross_slot.py is required: %s'
                           % GROSS_IMPORT_ERROR)
    cap = max(1, int(chart['T0']) * int(u))
    return GrossTrial(ZZ(chart['m']), ZZ(chart['t']), chart['ram'],
                      chart['A'], ZZ(cap))


def _recover_slot(chart, v, z):
    """Invert an accepted raw Gross slot to integral Q-coordinates."""
    v = list(v)
    if len(v) != 4 or v[0] != 0:
        return None
    K = chart['K']
    Y = [QQ(v[1]) / (K * chart['a1'] * chart['q1']),
         QQ(v[2]) / (K * chart['a2'] * chart['q2']),
         QQ(v[3]) / (K * chart['q1'] * chart['q2'])]
    Y.extend(QQ(zj) / chart['S'] for zj in z)
    x = chart['C'] * Matrix(QQ, chart['r'], 1, Y)
    if any(QQ(x[i, 0]).denominator() != 1 for i in range(chart['r'])):
        return None
    return [int(x[i, 0]) for i in range(chart['r'])], Y


def _call_trial(trial, m, rng):
    """Call the agreed trial, accepting either trial(n, rng) or trial(n)."""
    mode = getattr(trial, '_omp_trial_takes_rng', None)
    if mode is None:
        try:
            mode = len(inspect.signature(trial.trial).parameters) >= 2
        except (TypeError, ValueError):
            mode = None
        try:
            trial._omp_trial_takes_rng = mode
        except Exception:
            pass
    if mode is True:
        return trial.trial(ZZ(m), rng)
    if mode is False:
        return trial.trial(ZZ(m))
    try:
        return trial.trial(ZZ(m), rng)
    except TypeError:
        return trial.trial(ZZ(m))


def _try_slot(chart, trial, u, rng):
    z = []
    for B in _tail_bounds(chart, u):
        z.append(rng.randrange(-B, B + 1))
    m = int(chart['T0']) * int(u)
    for bj, zj in zip(chart['b'], z):
        m -= bj * zj * zj
    if m < 0:
        return None
    v = _call_trial(trial, m, rng)
    if v is None:
        return None
    got = _recover_slot(chart, v, z)
    if got is None:
        return None
    xx, Y = got
    # The returned Gross vector must have exactly the chart norm.
    expect = (chart['K'] ** 2 * chart['A0'] *
              (chart['a1'] * Y[0] ** 2 + chart['a2'] * Y[1] ** 2 +
               chart['a3'] * Y[2] ** 2))
    if expect != m:
        return None
    if _q_value(chart['F'], xx) != u:
        return None
    return xx


def _sample_small(F, u, rng, U=None, G=None):
    pts = _reduced_shell(F, u, U, G)
    if not pts:
        return None
    return list(rng.choice(pts))


def sample_positive_shell(Hessian, n, rng=None):
    """Uniform x with Q(x)=n, or None.  Rank r >= 4, fixed integral form."""
    F = _hessian(Hessian)
    r = F.nrows()
    n = int(n)
    if n < 0:
        return None
    if n == 0:
        return [0] * r
    g = _content(F)
    if g == 0:
        raise ValueError('zero form')
    if n % g:
        return None
    F0 = F / g
    u0 = n // g
    if u0 == 0:
        return [0] * r
    u, c = _normalize(F0, u0)
    if u == 0:
        return [0] * r
    rng = SystemRandom() if rng is None else rng
    U, G = _gram_lll(F0)
    rbounds = _reduced_bounds(G, u)
    if prod(2 * b + 1 for b in rbounds) <= FAST_BOX:
        x = _sample_small(F0, u, rng, U, G)
        return None if x is None else [int(c * xi) for xi in x]

    # Large normalized shell: one full random slot per failed attempt, with
    # one deterministic box point per failure.  A scan witness stops only the
    # scan; it is never returned as the sample.
    chart = _chart_data(F0)
    chart['F'] = F0
    trial = _make_trial(chart, u)
    scan = (U.transpose() * Matrix(ZZ, r, 1, y) for y in _box_iter(rbounds))
    witness = False
    while True:
        x = _try_slot(chart, trial, u, rng)
        if x is not None:
            return [int(c * xi) for xi in x]
        if not witness:
            try:
                y = next(scan)
            except StopIteration:
                return None
            yy = tuple(int(y[i, 0]) for i in range(r))
            if _q_value(F0, yy) == u:
                witness = True


def _chart_identity_points(F, u, chart):
    """Exact finite comparison of the chart/slot map with a small shell.

    Every actual shell point is mapped to its integer scaled coordinates W=S Y,
    its Gross vector and tail, then recovered through _recover_slot.  A small
    converse box checks that integral recovered points already lie in the shell.
    """
    a1, a2, a3 = chart['a1'], chart['a2'], chart['a3']
    q1, q2 = chart['q1'], chart['q2']
    e, S = chart['e'], chart['S']
    brute = _brute_shell(F, u)
    brute_set = set(brute)
    zbox = _tail_bounds(chart, u)
    out = []
    for x in brute:
        Y = chart['C'].inverse() * Matrix(QQ, chart['r'], 1, x)
        W = [S * Y[i, 0] for i in range(chart['r'])]
        if any(QQ(v).denominator() != 1 for v in W):
            raise AssertionError('integral point did not scale integrally')
        z = tuple(int(W[3 + j]) for j in range(chart['r'] - 3))
        if any(abs(z[j]) > zbox[j] for j in range(len(z))):
            raise AssertionError('shell point outside tail box')
        Y = [QQ(W[i]) / S for i in range(chart['r'])]
        v = [0, chart['K'] * a1 * q1 * Y[0],
             chart['K'] * a2 * q2 * Y[1],
             chart['K'] * q1 * q2 * Y[2]]
        if not _in_gross(v, chart['den'], chart['H']):
            raise AssertionError('chart vector is not in the Gross lattice')
        rec = _recover_slot(chart, v, z)
        if rec is None or rec[0] != list(x):
            raise AssertionError('slot did not recover the shell point')
        lhs = (chart['K'] ** 2 * chart['A0'] *
               (a1 * Y[0] ** 2 + a2 * Y[1] ** 2 + a3 * Y[2] ** 2))
        for bj, zj in zip(chart['b'], z):
            lhs += bj * zj * zj
        if lhs != chart['T0'] * _q_value(F, x):
            raise AssertionError('chart norm identity failed')
        out.append((tuple(x), tuple(v), z))

    # Converse in a fixed small box: any integral point is already a solution.
    Wb = [min(isqrt((S * S * e * u) // a), 4) for a in (a1, a2, a3)]
    Zb = [min(b, 4) for b in zbox]
    for W in product(*[range(-b, b + 1) for b in Wb]):
        energy = a1 * W[0] ** 2 + a2 * W[1] ** 2 + a3 * W[2] ** 2
        if energy > S * S * e * u:
            continue
        for z in product(*[range(-b, b + 1) for b in Zb]):
            tail = sum(chart['Acoef'][3 + j] * z[j] ** 2
                       for j in range(len(z)))
            if energy + tail != S * S * e * u:
                continue
            Y = [QQ(W[i]) / S for i in range(3)] + [QQ(v) / S for v in z]
            v = [0, chart['K'] * a1 * q1 * Y[0],
                 chart['K'] * a2 * q2 * Y[1],
                 chart['K'] * q1 * q2 * Y[2]]
            if not _in_gross(v, chart['den'], chart['H']):
                continue
            rec = _recover_slot(chart, v, z)
            if rec is not None and tuple(rec[0]) not in brute_set:
                raise AssertionError('slot produced a non-solution')
    return out


def controls():
    global FAST_BOX
    print('Python', python_version(), 'SageMath', sage_version_string)
    rng = Random(481516)

    # Gram LLL and the exact chart identity for a family of small forms.
    forms = [
        Matrix(ZZ, [[2, 0, 0, 0], [0, 2, 0, 0],
                    [0, 0, 14, 0], [0, 0, 0, 14]]),
        Matrix(ZZ, [[2, 2, 0, 0], [2, 4, 0, 0],
                    [0, 0, 2, 0], [0, 0, 0, 2]]),
        Matrix(ZZ, [[2, 0, 1, 0], [0, 4, 0, 1],
                    [1, 0, 6, 0], [0, 1, 0, 8]]),
        Matrix(ZZ, [[2, 1, 0, 0], [1, 4, 1, 0],
                    [0, 1, 6, 1], [0, 0, 1, 8]]),
    ]
    for F in forms:
        U, G = _gram_lll(F)
        assert abs(int(U.det())) == 1
        assert G == U * F * U.transpose()
        L, D = _ldl(G)
        for j in range(1, F.nrows() + 1):
            assert int(G[:j, :j].det()) == int(prod(D[:j]))
        e = 2 * int(G[:1, :1].det()) * int(G[:2, :2].det()) * int(G[:3, :3].det())
        Acoef = [QQ(e) / QQ(2) * QQ(G[:j, :j].det()) / QQ(G[:j - 1, :j - 1].det())
                 for j in range(1, F.nrows() + 1)]
        for x in product(range(-2, 3), repeat=F.nrows()):
            Y = L.transpose() * (U.inverse().transpose() * Matrix(ZZ, F.nrows(), 1, x))
            lhs = sum(Acoef[i] * Y[i, 0] ** 2 for i in range(F.nrows()))
            if lhs != e * _q_value(F, x):
                raise AssertionError('eQ diagonalization failed')
    print('Gram LLL and LDL^t identity passed on four quaternary forms.')

    # Forced powers and the empty but locally represented family.
    F77 = Matrix(ZZ, [[2, 0, 0, 0], [0, 2, 0, 0],
                      [0, 0, 14, 0], [0, 0, 0, 14]])
    empty_checks = [3, 147, 3 * 7 ** 4, 3 * 7 ** 20, 3 * 7 ** 101]
    for n in empty_checks:
        got = sample_positive_shell(F77, n, rng)
        if got is not None:
            raise AssertionError('x^2+y^2+7z^2+7w^2 wrongly represented %s' % n)
    print('Empty locally represented 3*7^(2k) shells rejected through k=101.')
    for k in (2, 5, 20, 101):
        u, c = _normalize(F77, 3 * 7 ** (2 * k))
        assert (u, c) == (3, 7 ** (k - 2) * 7 ** 2)
    F4 = Matrix(ZZ, 2 * Matrix.identity(4))
    for k in (4, 10, 50):
        u, c = _normalize(F4, 4 ** k)
        assert (u, c) == (256, 2 ** (k - 4))
    print('Anisotropic power normalization at 7 and 2 passed.')
    for n in (1, 4, 16, 64):
        got = sample_positive_shell(F4, n, rng)
        assert got is not None and _q_value(F4, got) == n
    print('Sum-of-four-squares dyadic anisotropic samples passed.')
    F3 = Matrix(ZZ, [[2, 0, 0, 0], [0, 2, 0, 0],
                     [0, 0, 6, 0], [0, 0, 0, 6]])
    for k in (2, 5):
        assert _normalize(F3, 3 ** (2 * k)) == (1, 3 ** k)
    for n in (3, 9, 3 ** 10, 3 ** 21):
        got = sample_positive_shell(F3, n, rng)
        assert got is not None and _q_value(F3, got) == n
    print('Odd anisotropic-3 power normalization and samples passed.')

    # Huge forced power with a nonempty shell.
    for k in (1, 3, 20, 101):
        n = 7 ** (2 * k)
        got = sample_positive_shell(F77, n, rng)
        if got is None or _q_value(F77, got) != n:
            raise AssertionError('power shell 7^(2k) failed')
        if not (got[0] == 0 and got[2] == got[3] == 0 or
                got[1] == 0 and got[2] == got[3] == 0):
            raise AssertionError('unexpected representation of 7^(2k)')
    print('Nonempty 7^(2k) powers sampled through k=101.')

    # Cross-term convention and nonsquare determinant.
    Fcross = Matrix(ZZ, [[2, 2, 0, 0], [2, 6, 0, 0],
                         [0, 0, 2, 0], [0, 0, 0, 2]])
    assert not ZZ(Fcross.det()).is_square()
    for n in (1, 2, 3, 4, 5, 8, 9):
        brute = set(_brute_shell(Fcross, n))
        if brute:
            for _ in range(4):
                got = sample_positive_shell(Fcross, n, rng)
                assert got is not None and tuple(got) in brute
        else:
            assert sample_positive_shell(Fcross, n, rng) is None
    print('Even cross-term, nonsquare determinant shell agreement passed.')
    shell = _brute_shell(Fcross, 1)
    assert shell
    seen = set()
    for _ in range(40 * len(shell)):
        got = sample_positive_shell(Fcross, 1, rng)
        assert got is not None
        seen.add(tuple(got))
    assert seen == set(shell)
    print('Seeded full support coverage passed.')

    # Coupled nonsquare determinant with all four coordinates coupled.
    Fcp = Matrix(ZZ, [[4, 2, 2, 2], [2, 6, 2, 2],
                      [2, 2, 8, 2], [2, 2, 2, 12]])
    assert Fcp.is_positive_definite() and not ZZ(Fcp.det()).is_square()
    for n in (1, 2, 3, 5, 7):
        brute = set(_brute_shell(Fcp, n))
        if brute:
            got = sample_positive_shell(Fcp, n, rng)
            assert got is not None and tuple(got) in brute
        else:
            assert sample_positive_shell(Fcp, n, rng) is None
    print('Coupled nonsquare determinant shell agreement passed.')

    # Polynomial content: dividing out 2 must preserve the shell bijection.
    Fdouble = 2 * F77
    assert sample_positive_shell(Fdouble, 3, rng) is None
    assert sample_positive_shell(Fdouble, 2 * 3 * 7 ** 8, rng) is None
    for k in (0, 2, 9):
        n = 2 * 7 ** (2 * k)
        got = sample_positive_shell(Fdouble, n, rng)
        assert got is not None and _q_value(Fdouble, got) == n
    print('Polynomial content division passed.')

    # Big unimodular shear: LLL must return to bounded numerical height.
    V = Matrix(ZZ, [[1, 10 ** 6, 3 ** 7, 5 ** 5],
                    [0, 1, 10 ** 5, 7 ** 4],
                    [0, 0, 1, 11 ** 3],
                    [0, 0, 0, 1]])
    Fshear = V.transpose() * F77 * V
    assert Fshear.det() == F77.det()
    U, G = _gram_lll(Fshear)
    assert max(abs(int(x)) for x in G.list()) <= 10 ** 4
    for n in (7, 49, 3 * 7 ** 10):
        got = sample_positive_shell(Fshear, n, rng)
        if n == 3 * 7 ** 10:
            assert got is None
        else:
            assert got is not None and _q_value(Fshear, got) == n
            x = V * Matrix(ZZ, 4, 1, got)
            assert _q_value(F77, [int(v) for v in x.list()]) == n
    print('Large unimodular shear reduced and sampled correctly.')

    # Rank five and a coupled rank-six control.
    F5 = Matrix(ZZ, [[2, 1, 0, 0, 0], [1, 4, 0, 0, 0],
                     [0, 0, 2, 0, 0], [0, 0, 0, 4, 0],
                     [0, 0, 0, 0, 6]])
    assert F5.is_positive_definite()
    for n in (1, 2, 3, 6):
        brute = set(_brute_shell(F5, n))
        if brute:
            got = sample_positive_shell(F5, n, rng)
            assert got is not None and tuple(got) in brute
        else:
            assert sample_positive_shell(F5, n, rng) is None
    F6 = Matrix(ZZ, [[2, 2, 0, 0, 0, 0], [2, 4, 0, 0, 0, 0],
                     [0, 0, 2, 0, 0, 0], [0, 0, 0, 2, 0, 0],
                     [0, 0, 0, 0, 4, 0], [0, 0, 0, 0, 0, 6]])
    for n in (1, 2, 4):
        got = sample_positive_shell(F6, n, rng)
        if got is not None:
            assert _q_value(F6, got) == n
    print('Rank five and rank six controls passed.')

    # Exact chart and imported-trial controls, requiring the shared API.
    if maximal_chart is None or GrossTrial is None:
        raise RuntimeError(
            'required checks/quaternion_gross_slot.py is missing or lacks '
            'GrossTrial/maximal_chart (%s); independent controls passed but '
            'the imported Gross-slot controls cannot run' % GROSS_IMPORT_ERROR)
    Fchart = Matrix(ZZ, [[2, 1, 0, 0], [1, 4, 1, 0],
                         [0, 1, 6, 1], [0, 0, 1, 8]])
    for n in (1, 2, 3):
        brute = set(_brute_shell(Fchart, n))
        got = sample_positive_shell(Fchart, n, rng)
        assert (got is None) == (not brute)
        if got is not None:
            assert tuple(got) in brute
    chart = _chart_data(Fchart)
    chart['F'] = Fchart
    for u in (1, 2, 3):
        brute = set(_brute_shell(Fchart, u))
        orig = set(x for x in _box_iter(_box_bounds(Fchart, u))
                   if _q_value(Fchart, x) == u)
        if brute != orig:
            raise AssertionError('reduced/original shell mismatch')
        slots = _chart_identity_points(Fchart, u, chart)
        slot_x = set(x for x, _, _ in slots)
        if brute != slot_x:
            raise AssertionError('chart preimage mismatch at u=%s' % u)
        if len({(v, z) for _, v, z in slots}) != len(slots):
            raise AssertionError('raw slot map is not injective')
        for x, v, z in slots:
            # The accepted raw slot must invert to the same Q-coordinate.
            recovered = _recover_slot(chart, v, z)
            assert recovered is not None and recovered[0] == list(x)
            # Independent identity check without the inversion just used.
            Y = chart['C'].inverse() * Matrix(QQ, chart['r'], 1, x)
            vv = [0, chart['K'] * chart['a1'] * chart['q1'] * Y[0, 0],
                  chart['K'] * chart['a2'] * chart['q2'] * Y[1, 0],
                  chart['K'] * chart['q1'] * chart['q2'] * Y[2, 0]]
            assert tuple(vv) == v
            assert _in_gross(v, chart['den'], chart['H'])
            lhs = (chart['K'] ** 2 * chart['A0'] *
                   (chart['a1'] * Y[0, 0] ** 2 +
                    chart['a2'] * Y[1, 0] ** 2 +
                    chart['a3'] * Y[2, 0] ** 2))
            for bj, zj in zip(chart['b'], z):
                lhs += bj * zj * zj
            assert lhs == chart['T0'] * _q_value(Fchart, x)
        print('Exact chart preimage: u=%d has %d solutions, %d slots' %
              (u, len(brute), len(slots)))
    fchart_slots = slots
    fchart_slot_u = u

    # The same exact chart comparison at the coupled nonsquare form and at a
    # rank-five form (the first three pivots stay in the Gross chart).
    for label, Gform, us in (('coupled quaternary', Fcp, (1, 2, 3)),
                             ('rank five', F5, (1, 2, 3))):
        gchart = _chart_data(Gform)
        gchart['F'] = Gform
        for u in us:
            brute = set(_brute_shell(Gform, u))
            if not brute:
                continue
            slots = _chart_identity_points(Gform, u, gchart)
            if set(x for x, _, _ in slots) != brute:
                raise AssertionError('%s chart mismatch at u=%s' % (label, u))
        print('Exact %s chart preimage passed.' % label)

    # A deterministic accepted raw slot: an oracle returns exactly the Gross
    # vector of a known shell point, so no stochastic hit is involved.
    if fchart_slots:
        slot_u = fchart_slot_u
        x, v, z = fchart_slots[0]
        m = chart['T0'] * slot_u - sum(bj * zj * zj
                                       for bj, zj in zip(chart['b'], z))
        class Oracle:
            def __init__(self, vec, norm):
                self.vec, self.norm = vec, norm

            def trial(self, target, _rng):
                return self.vec if int(target) == self.norm else None

        class Fixed:
            def __init__(self, values):
                self.values = list(values)

            def randrange(self, a, b):
                return self.values.pop(0)

        got = _try_slot(chart, Oracle(v, m), slot_u, Fixed(z))
        assert got == list(x)
    print('Deterministic accepted-slot inversion passed.')

    # Deterministic integration with the imported trial's zero-norm branch.
    # The trial's prime-band and thinning decisions are forced by a tiny rng;
    # no rare stochastic hit is involved.
    class ZeroRng:
        def __init__(self, first):
            self.values = [first, 0]

        def randrange(self, *args):
            return self.values.pop(0)

    F77chart = _chart_data(F77)
    F77chart['F'] = F77
    for u in (7, 28):
        trial = _make_trial(F77chart, u)
        Y = trial.Y
        p = int(ZZ(Y + 1).next_prime())
        assert Y < p <= 2 * Y + 1
        zero = _call_trial(trial, 0, ZeroRng(p))
        assert zero is not None and all(QQ(v) == 0 for v in zero)
        z = (1,) if u == 7 else (2,)
        got = _recover_slot(F77chart, zero, z)
        assert got is not None and _q_value(F77, got[0]) == u
    print('Real Gross-trial zero-norm branch and recovery passed.')

    # The same forced zero slot through the whole large-shell path: the tail
    # coin returns the boundary value, the imported prime-band draw returns the
    # next prime, and the thinning coin returns zero.  No stochastic rarity.
    class SlotRng:
        def randrange(self, *args):
            if len(args) == 2:
                a, b = args
                if a <= 0 and b <= 3:
                    return b - 1
                return int(ZZ(a).next_prime())
            return 0

    saved = FAST_BOX
    try:
        FAST_BOX = 0
        got = sample_positive_shell(F77, 7, SlotRng())
    finally:
        FAST_BOX = saved
    assert got is not None and _q_value(F77, got) == 7
    print('Deterministic full random-path integration passed.')


if __name__ == '__main__':
    controls()
