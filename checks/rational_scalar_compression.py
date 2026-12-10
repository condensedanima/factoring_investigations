"""Run: python3 checks/rational_scalar_compression.py (Python 3.14, SymPy 1.14).
Expected: all rational compression controls passed. Finite controls, not a quinary solver.
"""
from math import gcd

import sympy as sp


def projector(V):
    return (V * (V.H * V).inv() * V.H).applyfunc(sp.expand)


def grouping(n, r, h):
    g = min(r, (n - 2 * r) // h)
    k, extra = divmod(r, g)
    return [k + (i < extra) for i in range(g)]


def threshold_controls():
    x = sp.Symbol('x')
    C = sp.Matrix([[0, 1, 0], [1, 0, 1], [0, 1, 1]])
    f = C.charpoly(x).as_poly()
    assert f.as_expr() == x**3 - x**2 - 2*x + 1 and f.is_irreducible
    assert all(f.count_roots(a, b) == 1 for a, b in [(-2, -1), (0, 1), (1, 2)])
    for r in range(3, 50):
        n = 3*r - 3
        sorted_blocks = sorted([0, 1, 2] * (r - 1))
        assert sorted_blocks[r-1] == sorted_blocks[n-r] == 1
        for h, r0, cap in [(1, 3, 3), (3, 5, 7)]:
            if r < r0:
                continue
            for n in (3*r-2, 3*r-1, 4*r, 8*r):
                groups = grouping(n, r, h)
                assert sum(groups) == r and min(groups) >= 1 and max(groups) <= cap
                assert sum(2*k+h for k in groups) <= n
                # Include maximally unbalanced inertia on either side.
                for p in (r, n-r):
                    assert p >= sum(groups) and n-p >= sum(groups)
    # At the repaired endpoint for r=5, adding 0 opens a rational interval.
    # The middle cubic root is >1/4: the middle interval starts at 0, and
    # f is decreasing from 0 through 1/4 with f(1/4)>0.
    assert f.count_roots(0, sp.Rational(1, 4)) == 0


def gaussian_switch():
    I = sp.I
    U = sp.Matrix([[1+I, -1], [1, 1-I]])
    assert (U.H*U).applyfunc(sp.expand) == 3*sp.eye(2)
    A = sp.diag(1, 1, -3, -3, 0)
    V = sp.diag(U.col_join(sp.eye(2)), sp.eye(1))
    P = projector(V)
    assert (P*A*P).applyfunc(sp.expand) == sp.zeros(5) and P.rank() == 3 and P != P.conjugate()
    # Over Q, x^2+y^2=3(z^2+w^2) forces all four primitive coordinates to
    # be divisible by 3: first x,y, then z,w after dividing by 3.
    assert [(a, b) for a in range(3) for b in range(3) if (a*a+b*b) % 3 == 0] == [(0, 0)]
    H = sp.diag(1, 1, -3)
    u = sp.Matrix([1+I, 1, 1])
    v = sp.Matrix([0, 1, 0])
    v -= (v.H*H*v)[0]*u/2
    w = (sp.Matrix.hstack(u, v).H*H).nullspace()[0]
    w /= sp.Matrix.hstack(u, v, w).det()
    S = sp.Matrix.hstack(u, v, w)
    assert (S.H*H*S).applyfunc(sp.expand) == sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 3]])


def phase_mask(r):
    # A small soluble model for the extractor; no prime-pair sampler is tested.
    N, M, v = 35, 39, 12
    assert v*v % N == M % N
    T = sp.diag(1, N, -M)
    S = sp.zeros(3); S[0, 2], S[2, 0] = sp.I, -sp.I
    W = sp.zeros(3); W[1, 2], W[2, 1] = sp.I, -sp.I
    cores = (T, S, W, -T-S-W)
    pos = (2, 1, 1, 1)
    private = [r-1-p for p in pos]
    n = 5*(r-1)-2
    As = [sp.diag(B, sp.zeros(r-1), *[sp.eye(k) if j == i else sp.zeros(k)
                                        for j, k in enumerate(private)]) for i, B in enumerate(cores)]
    assert all(A.shape == (n, n) for A in As)
    assert sum(As, sp.zeros(n)) == sp.diag(sp.zeros(r+2), sp.eye(sum(private)))
    assert sp.Matrix.hstack(*(A.reshape(n*n, 1) for A in (sp.eye(n), *As))).rank() == 5
    t = sp.Matrix([2, 1, 1] + [0]*(n-3))
    V = sp.Matrix.hstack((1-2*sp.I)*t, sp.eye(n)[:, 3:3+r-1])
    P = projector(V)
    assert P.rank() == r and all(P*A*P == sp.zeros(n) for A in As)
    core = next(P[:3, j] for j in range(n) if P[:3, j] != sp.zeros(3, 1))
    x, y = (sp.cancel(core[j]/core[2]) for j in (0, 1))
    assert x.is_Rational and y.is_Rational and x*x + N*y*y == M
    assert gcd(int(x)-v, N) == 5
    # Omitting a phase test would admit a complex ratio not giving a rational point.
    bad = sp.Matrix([2*sp.I, 1, 1])
    assert (bad.H*T*bad)[0] == 0 and (bad.H*W*bad)[0] == 0 and (bad.H*S*bad)[0] != 0


if __name__ == '__main__':
    threshold_controls()
    gaussian_switch()
    for rank in (3, 5):
        phase_mask(rank)
    print('all rational compression controls passed')
