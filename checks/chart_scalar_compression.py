"""Run: python3 checks/chart_scalar_compression.py (Python 3.14, SymPy 1.14).
Expected: all rounded chart controls passed. compress() uses certified rational
bounds on a rectangular chart; symmetric positive-semidefinite comparisons or
root isolation provide such bounds without a global optimization.
"""
import sympy as sp


def exact(A):
    return A.applyfunc(sp.expand)


def psd(A):
    """Hermitian rational PSD by positive pivots, including zero pivots."""
    if A != A.H:
        return False
    while A.rows:
        pivots = list(A.diagonal())
        if any(p < 0 for p in pivots):
            return False
        k = next((i for i, p in enumerate(pivots) if p > 0), None)
        if k is None:
            return A == sp.zeros(A.rows)
        rest = [i for i in range(A.rows) if i != k]
        v = A.extract(rest, [k])
        A = exact(A.extract(rest, rest) - v*v.H/pivots[k])
    return True


def rounded(Z, mesh):
    def rnd(a):
        return mesh*sp.floor(a/mesh + sp.S.Half)
    return Z.applyfunc(lambda z: rnd(sp.re(z)) + sp.I*rnd(sp.im(z)))


def dyadic_below(x):
    return sp.Rational(1, 2**max(0, x.q.bit_length() - x.p.bit_length() + 1))


def compress(As, r, eps, sigma, b, L):
    """Return an exactly idempotent projector with absolute residual <= eps.

    sigma is a positive lower bound on sigma_min([C_i]); b and L bound the
    stacked operator norms of the top and bottom blocks. All are rational.
    On return the projector and an unnormalized full-rank graph are rational.
    """
    n = As[0].rows
    m = n-r
    eps, sigma, b, L = map(sp.Rational, (eps, sigma, b, L))
    if r < 1 or m < r*len(As) or eps <= 0 or sigma <= 0 or min(b, L) < 0:
        raise ValueError('invalid chart dimensions or scalar bounds')
    if not all(A.shape == (n, n) and A == A.H for A in As):
        raise ValueError('Hermitian input required')
    B = sp.Matrix.vstack(*(A[:r, :r] for A in As))
    if B == sp.zeros(*B.shape):
        Y = sp.eye(n)[:, :r]
        return Y*Y.H, Y
    D = [A[r:, r:] for A in As]
    C = sp.Matrix.hstack(*(A[r:, :r] for A in As))
    G = exact(C.H * C)
    if (2*b*L > sigma**2 or not psd(exact(G - sigma**2*sp.eye(G.rows)))
            or not psd(exact(b**2*sp.eye(r) - B.H*B))
            or not psd(exact(L**2*sp.eye(m) - sum((H.H*H for H in D), sp.zeros(m))))):
        raise ValueError('invalid contraction certificate')
    R = exact(C*G.inv())
    rho = b/sigma
    M = max(sum(abs(sp.re(x)) + abs(sp.im(x)) for x in A.row(i)) for A in As for i in range(n))
    target = eps/(4*M*(1+rho))
    delta = min(rho/4, target/2)
    mesh = dyadic_below(delta/(2*m*r))
    Z = sp.zeros(m, r)
    tail = rho
    while tail > target:
        q = sp.Matrix.vstack(*(exact(Z.H*H*Z) for H in D))
        Z = rounded(exact(-R*(B+q)/2), mesh)
        tail /= 2
    Y = sp.eye(r).col_join(Z)
    return exact(Y * exact(Y.H*Y).inv() * Y.H), Y


def controls():
    I = sp.I
    r, m = 2, 4
    B1 = sp.diag(1, -1)/8
    B2 = sp.Matrix([[0, 1+I], [1-I, 0]])/8
    D1 = sp.diag(1, -1, 1, -1)/8
    D2 = sp.Matrix([[0, 0, 1+I, 0], [0, 0, 0, -I], [1-I, 0, 0, 0], [0, I, 0, 0]])/8
    Cs = [sp.eye(m)[:, 0:2], sp.eye(m)[:, 2:4]]
    As = [B.row_join(C.H).col_join(C.row_join(D)) for B, C, D in zip((B1, B2), Cs, (D1, D2))]
    assert As[0]*As[1] != As[1]*As[0]
    # The graph solving only the linearized equations is not a code.
    Y0 = sp.eye(r).col_join(-sp.Matrix.vstack(B1, B2)/2)
    assert any(exact(Y0.H*A*Y0) != sp.zeros(r) for A in As)
    eps = sp.Rational(1, 2**24)
    P, Y = compress(As, r, eps, 1, sp.Rational(1, 4), sp.Rational(1, 2))
    assert exact(P*P-P) == sp.zeros(6) and P == P.H and sp.trace(P) == 2
    G = exact(Y.H*Y)
    for A in As:
        Q = exact(Y.H*A*Y)
        assert psd(exact(eps*G - Q)) and psd(exact(eps*G + Q))
    try:
        compress([As[0], As[0]], r, eps, 1, sp.Rational(1, 4), sp.Rational(1, 2))
    except ValueError as e:
        assert str(e) == 'invalid contraction certificate'
    else:
        raise AssertionError('dependent cross blocks should not certify')


if __name__ == '__main__':
    controls()
    print('all rounded chart controls passed')
