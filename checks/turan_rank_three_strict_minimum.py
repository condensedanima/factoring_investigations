"""Exact strict positive local minimum of the compression variance (SymPy 1.14).

Run with Python 3. Expected: rank-3 coordinate plane is stationary with energy 16,
and all 36 leading Hessian minors are positive.
The argument and graph coordinates are in log/2026-12-06-turan-hessian-obstruction.md.
"""

import sympy as sp

M, I = sp.Matrix, sp.I
D = [sp.diag(1, -1, 0), M([[-2, -1, 0], [-1, 1, 0], [0, 0, 1]]),
     M([[-1, -I, 0], [I, 1, -I], [0, I, 0]])]
Cstar = M([[0, 2, 1, 1, I, 0], [0, -1, 1, I, 1, -I],
           [1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0],
           [0, 0, 0, 0, -I, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0],
           [0, 0, 0, 0, 0, 1]])
Cs = [Cstar[3*i:3*i+3, :].H for i in range(3)]
weights = [
    [217, 217, 0, 0, 793, 19, -359, 259, 324, 217, 0, 0, 0, 0, -1175, -1087, 5009, -754, -1490, -127, 232, 246, 497, -166, -829, 5649, -1060, -451, 967, -863, 1563, -1865, 1104, 1426, 1482, -2132],
    [264, 264, 0, 0, 838, 283, 71, 102, 382, 264, 0, 0, 0, 0, -121, 97, 2337, -97, -928, -296, 468, -128, -38, 96, -311, 1883, -96, -782, 694, -312, 1, -925, 225, 336, 1731, -407],
    [10, 10, 0, 0, -352, -454, -44, 252, -307, 10, 0, 0, 0, 0, -666, 162, -157, -19, 11, 600, 591, 29, 1321, -246, -51, 719, -701, 345, -343, -598, 940, 298, 351, 147, -1746, -940],
]

def hermitian(w):
    out = sp.zeros(6)
    coeff = iter(w)
    for a in range(6):
        out[a, a] = next(coeff)
        for b in range(a):
            x, y = next(coeff), next(coeff)
            out[a, b], out[b, a] = x + I*y, x - I*y
    return out

F = list(map(hermitian, weights))
t = 2**30
# The three measured matrices are [[D_i, t*C_i^*], [t*C_i, t*F_i]].

def realify(a):
    x, y = a.as_real_imag()
    return x.row_join(-y).col_join(y.row_join(x))

def rows(arr):
    return M.vstack(*(v.reshape(1, v.rows*v.cols) for v in arr))

def positive_leading_minors(G):
    """One fraction-free elimination yields all the leading principal minors."""
    assert G == G.T
    A = [[int(x) for x in row] for row in G.tolist()]
    last = 1
    for k in range(len(A)):
        pivot = A[k][k]
        if pivot <= 0:
            raise ValueError(f"leading minor {k+1} is {pivot}")
        for i in range(k+1, len(A)):
            for j in range(i, len(A)):
                num = pivot*A[i][j] - A[k][i]*A[k][j]
                new, rem = divmod(num, last)
                assert rem == 0
                A[i][j] = new
        last = pivot
    return len(A)

if __name__ == "__main__":
    assert all(d.H == d and d.trace() == 0 for d in D)
    assert all(f.H == f for f in F)
    good = [0, 1, 3]
    assert all(f.extract(good, good) == scalar*sp.eye(3)
               for f,scalar in zip(F,(217,264,10)))
    assert sum((c*d for c,d in zip(Cs,D)), sp.zeros(6,3)) == sp.zeros(6,3)
    Z = []
    for a in range(6):
        for b in range(3):
            z = sp.zeros(6,3)
            z[a,b] = 1
            Z.extend((z, I*z))
    Zr = list(map(realify,Z)); V = rows(Zr)
    W = sp.zeros(36); Q = sp.zeros(36)
    S = sum((d*d for d in D), sp.zeros(3))
    for c,d,f in zip(Cs,D,F):
        U = [c.H*z+z.H*c for z in Z]
        Vc = rows([realify(3*u-u.trace()*sp.eye(3)) for u in U])
        W += Vc*Vc.T
        ff, dd = realify(f), realify(d)
        Q += rows([ff*z*dd for z in Zr])*V.T
    Sreal = realify(S)
    R = rows([z*Sreal for z in Zr])*V.T
    # This Gram matrix represents 18 times the quadratic coefficient.
    G = t*t*W + 18*t*Q - 18*R
    print(f"n=9, rank=3, d=4, energy={S.trace()}, positive leading minors={positive_leading_minors(G)}")
