#!/usr/bin/env python3
"""Exact check of the stronger 27-lines construction on a cyclic marked cubic surface.

Run:  sage checks/cyclic_marked_cubic_surface.py

Context: the arithmetic setting is the Shanks family of
claims/shanks-cubic-probe-rerandomization.md; the quaternary smooth-cubic
route being strengthened is that of claims/smooth-cubic-point-search-factoring.md.
The 27-line construction is the stronger four-coordinate marked-surface form.

Setup (all inputs fixed below).
  K = Q[x]/(x^3 - 6x^2 - 9x - 1), the Shanks cubic at t = 6.  Its
  discriminant is (t^2 + 3t + 9)^2 = 63^2, so K/Q is cyclic cubic.
  sigma is the order-three automorphism sigma(x) = -1/(1+x).
  a = 15 = 3*5, with 3 totally ramified and 5 split completely in K
  (the mixed composite-supported target).  h = x + 2 has norm a.
  The twisted projective action is g(v) = M sigma(v) with
  M(X,Y,Z) = (aZ,X,Y);  M^3 = a I, so g^3 = a I projectively.

  Centers: the three coordinate vertices e1,e2,e3 and the orbit
  b, g(b), g^2(b) for b = (1:2:3).  The six points are distinct, no
  three are collinear, and no conic passes through all six.

  V is the four-dimensional K-space of ternary cubics through the six
  centers.  T(f)(v) = a sigma(f)(M^{-1} v) is semilinear with T^3 = 1.
  A Q-basis f0..f3 of the T-fixed space V^T (four-dimensional over Q)
  is a K-basis of V.  The unique quaternary cubic relation
  F(f0,..,f3) = 0 is rational; F = 0 is the image cubic surface S.
  The projective eigenvector v = (a/h, sigma^{-1}(h), 1) satisfies
  g(v) = h v, and z = (f0(v):..:f3(v)) is a rational point on S
  because sigma(z) = (h^3/a) z.

  The 27 lines over K are the six exceptional lines (first-order parts
  at the centers), the fifteen secants through pairs of centers, and
  the six conics through five centers.  They are computed by exact
  K-linear algebra.  Expected counts: 27 distinct lines, all on F,
  permuted by sigma in 9 orbits of size 3, with no rational line.

The check uses exact arithmetic in K and Q only (no floating point).
"""

from collections import Counter
from itertools import combinations, combinations_with_replacement

from sage.all import NumberField, PolynomialRing, QQ, matrix, vector


def main():
    # ------------------------------------------------------------------ field
    t = 6
    Rt = PolynomialRing(QQ, "T")
    T = Rt.gen()
    f = T**3 - t * T**2 - (t + 3) * T - 1
    D = t**2 + 3 * t + 9
    assert f.is_irreducible()
    assert f.discriminant() == D**2
    K = NumberField(f, "x")
    x = K.gen()
    assert K.discriminant() == D**2
    sig = K.hom(-1 / (1 + x), K)
    assert sig(x) != x
    assert sig(sig(sig(x))) == x

    a = 2 * t + 3
    h = x + 2
    assert h.norm() == a == 15
    fac3 = list(K.ideal(3).factor())
    fac5 = list(K.ideal(5).factor())
    assert len(fac3) == 1 and fac3[0][1] == 3   # 3 totally ramified
    assert len(fac5) == 3 and all(e == 1 for _, e in fac5)  # 5 split
    print("K = Q[x]/(x^3 - 6x^2 - 9x - 1), disc = 63^2, sigma(x) = -1/(1+x)")
    print("a = 15 = 3*5 (3 ramified, 5 split); h = x + 2, Norm(h) =", h.norm())

    P2 = PolynomialRing(K, names=("u", "v", "w"))
    u, v, w = P2.gens()

    # ------------------------------------------------------- points and action
    e1 = vector(K, [1, 0, 0])
    e2 = vector(K, [0, 1, 0])
    e3 = vector(K, [0, 0, 1])

    def g(vv):
        vv = vector(K, vv)
        sv = vector(K, [sig(c) for c in vv])
        return vector(K, [a * sv[2], sv[0], sv[1]])

    b = vector(K, [1, 2, 3])
    centers = [e1, e2, e3, b, g(b), g(g(b))]
    assert all(g(g(g(c))) == a * c for c in centers)
    assert g(e1) == e2 and g(e2) == e3 and g(e3) == a * e1
    assert g(b) == centers[4] and g(centers[4]) == centers[5]
    assert g(centers[5]) == a * b
    print("centers:", [(c[0], c[1], c[2]) for c in centers])

    for i, j in combinations(range(6), 2):
        assert centers[i].cross_product(centers[j]) != 0, "centers not distinct"
    for i, j, k in combinations(range(6), 3):
        assert matrix(K, 3, 3, [centers[i], centers[j], centers[k]]).det() != 0, \
            "three centers collinear"
    conic_monomials = [u**2, u * v, u * w, v**2, v * w, w**2]
    Mconic = matrix(K, 6, 6, [[m(*p) for m in conic_monomials] for p in centers])
    assert Mconic.det() != 0, "all six centers on a conic"
    print("six centers distinct, no three collinear, not conconic")

    # ------------------------------------------- cubics through the six centers
    monomials = [u**3, u**2 * v, u**2 * w, u * v**2, u * v * w,
                 u * w**2, v**3, v**2 * w, v * w**2, w**3]
    Eval = matrix(K, 6, 10, [[m(*p) for m in monomials] for p in centers])
    assert Eval.rank() == 6
    V = Eval.right_kernel()
    assert V.dimension() == 4
    basisV = list(V.basis())
    B = matrix(K, 10, 4, [[basisV[j][i] for j in range(4)] for i in range(10)])
    assert B.rank() == 4
    print("space of cubics through the six centers: dimension 4")

    # T(f)(v) = a sigma(f(M^{-1}v));  M^{-1}(X,Y,Z) = (Y, Z, X/a).
    def sig_poly(p):
        out = P2.zero()
        for exp, c in p.dict().items():
            out += sig(c) * u**exp[0] * v**exp[1] * w**exp[2]
        return out

    def T_poly(p):
        return a * sig_poly(p.subs({u: v, v: w, w: u / a}))

    A = matrix(K, 4, 4)
    for j, vb in enumerate(basisV):
        fj = sum(vb[i] * monomials[i] for i in range(10))
        cvec = vector(K, [T_poly(fj).monomial_coefficient(m) for m in monomials])
        assert (Eval * cvec).is_zero(), "T does not preserve V"
        coord = B.solve_right(cvec)
        for i in range(4):
            A[i, j] = coord[i]
    Asig = matrix(K, 4, 4, [[sig(A[i, j]) for j in range(4)] for i in range(4)])
    Asig2 = matrix(K, 4, 4, [[sig(sig(A[i, j])) for j in range(4)] for i in range(4)])
    assert A * Asig * Asig2 == matrix.identity(K, 4), "T^3 != 1"

    # T is sigma-semilinear: on a coordinate vector c it acts by c -> A sigma(c).
    # Solve c = A sigma(c) for the Q-fixed space (12 Q-unknowns, 12 equations).
    cols = []
    for j in range(4):
        for k in range(3):
            c = [K.zero()] * 4
            c[j] = x**k
            sc = [sig(c[i]) for i in range(4)]
            res = [c[i] - sum(A[i, jj] * sc[jj] for jj in range(4)) for i in range(4)]
            col = []
            for i in range(4):
                vv = res[i].vector()          # coordinates in the basis 1,x,x^2
                col.extend([vv[0], vv[1], vv[2]])
            cols.append(col)
    Mfix = matrix(QQ, 12, 12, cols).transpose()
    assert Mfix.rank() == 8
    ker = Mfix.right_kernel()
    assert ker.dimension() == 4
    fpolys = []
    for kb in ker.basis():
        cs = [K(sum(QQ(kb[3 * j + k]) * x**k for k in range(3))) for j in range(4)]
        fp = sum(cs[j] * sum(basisV[j][i] * monomials[i] for i in range(10))
                 for j in range(4))
        assert T_poly(fp) == fp
        fpolys.append(fp)
    Fmat = matrix(K, 10, 4, [[fp.monomial_coefficient(m) for fp in fpolys]
                             for m in monomials])
    assert Fmat.rank() == 4, "f0..f3 do not form a K-basis of V"
    assert all(fp(*c) == 0 for fp in fpolys for c in centers)
    print("T-fixed space: Q-dimension 4; f0..f3 is a K-basis of V")

    # -------------------------------------------- quaternary image equation F
    P3 = PolynomialRing(K, names=("W0", "W1", "W2", "W3"))
    W0, W1, W2, W3 = P3.gens()
    W = [W0, W1, W2, W3]
    quat = [W[i] * W[j] * W[k]
            for i, j, k in combinations_with_replacement(range(4), 3)]
    assert len(quat) == 20

    def expand_relation(Q):
        out = P2.zero()
        for exp, c in Q.dict().items():
            term = K(c)
            for i in range(4):
                term *= fpolys[i]**exp[i]
            out += term
        return out

    deg9 = [u**i * v**j * w**(9 - i - j)
            for i in range(10) for j in range(10 - i)]
    assert len(deg9) == 55
    relmat = matrix(K, 55, 20,
                    [[expand_relation(q).monomial_coefficient(m) for q in quat]
                     for m in deg9])
    assert relmat.rank() == 19
    relker = relmat.right_kernel()
    assert relker.dimension() == 1, "degree-three relation is not unique"
    F = sum(relker.basis()[0][i] * quat[i] for i in range(20))
    assert F != 0
    assert expand_relation(F).is_zero(), "F(f0,..,f3) != 0"
    assert all(sig(K(c)) == K(c) for c in F.dict().values()), "F is not rational"
    assert F.monomial_coefficient(W0**3) != 0
    F = F / F.monomial_coefficient(W0**3)
    grads = [F.derivative(Wi) for Wi in W]
    assert P3.ideal(grads).dimension() == 0, "image cubic is singular"
    print("image cubic F: unique rational relation, smooth surface in P^3")

    # ------------------------------------------------- descended rational point
    sig_inv_h = sig(sig(h))                    # sigma^{-1}(h), since sigma^3 = 1
    vdesc = vector(K, [a / h, sig_inv_h, 1])
    assert vdesc[0] != 0 and vdesc[1] != 0
    gvdesc = vector(K, [a * sig(vdesc[2]), sig(vdesc[0]), sig(vdesc[1])])
    assert gvdesc == h * vdesc, "v is not an eigenvector g(v) = h v"
    assert all(vdesc.cross_product(c) != 0 for c in centers), "v is a center"
    z = vector(K, [fp(*vdesc) for fp in fpolys])
    assert not z.is_zero(), "descended point has zero image"
    assert F(*z) == 0
    sz = vector(K, [sig(c) for c in z])
    assert sz == (h**3 / a) * z, "sigma(z) != (h^3/a) z"
    i0 = next(i for i in range(4) if z[i] != 0)
    zproj = [z[i] / z[i0] for i in range(4)]
    assert all(sig(c) == c for c in zproj)

    def to_rational(c):
        assert sig(c) == c
        vv = c.vector()
        assert vv[1] == 0 and vv[2] == 0
        return QQ(vv[0])

    zq = [to_rational(c) for c in zproj]
    assert F(*zq) == 0
    print("descended rational point:", zq)

    # ------------------------------------------------------------- 27 lines
    Rst = PolynomialRing(K, names=("s", "r"))
    s, r = Rst.gens()

    def plucker(A, B):
        p = [A[i] * B[j] - A[j] * B[i]
             for i in range(4) for j in range(i + 1, 4)]
        nz = next((i for i, q in enumerate(p) if q != 0), None)
        assert nz is not None
        return tuple(q / p[nz] for q in p)

    def line_from_linear_forms(L1, L2):
        M = matrix(K, 2, 4, [L1, L2])
        assert M.rank() == 2
        P = M.right_kernel().basis()
        assert len(P) == 2
        return P[0], P[1], plucker(P[0], P[1])

    lines = []          # (label, normalized Plücker tuple, L1, L2)

    # (a) exceptional lines: first-order parts at each center
    for idx, c in enumerate(centers):
        rows = []
        for rvar in range(3):
            var = [u, v, w][rvar]
            rows.append([fpolys[k].derivative(var)(*c) for k in range(4)])
        kk = matrix(K, 3, 4, rows).right_kernel()
        assert kk.dimension() == 2, ("exceptional", idx, kk.dimension())
        L1, L2 = kk.basis()
        _, _, pl = line_from_linear_forms(L1, L2)
        lines.append((f"E{idx}", pl, L1, L2))

    # (b) secants through pairs of centers: restrict the cubics to the line
    for i, j in combinations(range(6), 2):
        ci, cj = centers[i], centers[j]
        xvec = [s * ci[k] + r * cj[k] for k in range(3)]
        rows = []
        for k in range(4):
            poly = fpolys[k](*xvec)
            rows.append([poly.monomial_coefficient(s**(3 - dd) * r**dd)
                         for dd in range(4)])
        # sum_k L_k f_k(s ci + r cj) = 0 for all (s,r)
        Mline = matrix(K, 4, 4, [[rows[k][dd] for k in range(4)]
                                 for dd in range(4)])
        kk = Mline.right_kernel()
        assert kk.dimension() == 2, ("secant", i, j, kk.dimension())
        L1, L2 = kk.basis()
        _, _, pl = line_from_linear_forms(L1, L2)
        lines.append((f"L{i}{j}", pl, L1, L2))

    # (c) conics through five centers: reduce the cubics modulo the conic
    lower = []
    for d in range(4):
        for i in range(d + 1):
            for j in range(d + 1 - i):
                lower.append(u**i * v**j * w**(d - i - j))
    for omit in range(6):
        five = [centers[i] for i in range(6) if i != omit]
        qker = matrix(K, 5, 6, [[m(*p) for m in conic_monomials]
                                for p in five]).right_kernel()
        assert qker.dimension() == 1, ("conic", omit, qker.dimension())
        q = sum(qker.basis()[0][i] * conic_monomials[i] for i in range(6))
        assert q != 0
        assert all(q(*p) == 0 for p in five)
        # the conic is smooth because no three of the five points are collinear
        Aq = q.monomial_coefficient(u**2)
        Bq = q.monomial_coefficient(u * v)
        Cq = q.monomial_coefficient(u * w)
        Dq = q.monomial_coefficient(v**2)
        Eq = q.monomial_coefficient(v * w)
        Fq = q.monomial_coefficient(w**2)
        Mq = matrix(K, 3, 3, [[Aq, Bq / 2, Cq / 2],
                              [Bq / 2, Dq, Eq / 2],
                              [Cq / 2, Eq / 2, Fq]])
        assert Mq.det() != 0, "degenerate conic through five centers"
        gb = P2.ideal(q).groebner_basis()
        reduced = [fp.reduce(gb) for fp in fpolys]
        # L(f) is divisible by q exactly when its normal form is zero
        Mred = matrix(K, len(lower), 4,
                      [[rp.monomial_coefficient(m) for rp in reduced]
                       for m in lower])
        kk = Mred.right_kernel()
        assert kk.dimension() == 2, ("conic kernel", omit, kk.dimension())
        L1, L2 = kk.basis()
        _, _, pl = line_from_linear_forms(L1, L2)
        lines.append((f"C{omit}", pl, L1, L2))

    assert len(lines) == 27
    assert sum(1 for lab, _, _, _ in lines if lab[0] == "E") == 6
    assert sum(1 for lab, _, _, _ in lines if lab[0] == "L") == 15
    assert sum(1 for lab, _, _, _ in lines if lab[0] == "C") == 6

    plist = [pl for _, pl, _, _ in lines]
    assert len(set(plist)) == 27, "the 27 lines are not distinct"
    # A smooth cubic surface has at most 27 lines; 27 distinct lines on
    # the smooth surface F are therefore its complete line configuration.

    # every constructed line is contained in F
    for lab, pl, L1, L2 in lines:
        A1, B1 = matrix(K, 2, 4, [L1, L2]).right_kernel().basis()
        poly = F(*[s * A1[i] + r * B1[i] for i in range(4)])
        assert poly.is_zero(), f"line {lab} is not contained in F"
    print("27 lines: 6 exceptional + 15 secants + 6 conics; "
          "distinct and contained in F")

    # ------------------------------------------------ Galois action on lines
    def sig_vec(vv):
        return vector(K, [sig(c) for c in vv])

    def conjugate_plucker(L1, L2):
        P = matrix(K, 2, 4, [sig_vec(L1), sig_vec(L2)]).right_kernel().basis()
        assert len(P) == 2
        return plucker(P[0], P[1])

    plindex = {pl: i for i, pl in enumerate(plist)}
    perm = []
    for lab, pl, L1, L2 in lines:
        pls = conjugate_plucker(L1, L2)
        assert pls in plindex, f"conjugate of {lab} is not among the 27 lines"
        perm.append(plindex[pls])

    labels = [lab for lab, _, _, _ in lines]
    index_map = {0: 1, 1: 2, 2: 0, 3: 4, 4: 5, 5: 3}
    expected = {}
    for i in range(6):
        expected[f"E{i}"] = f"E{index_map[i]}"
    for i, j in combinations(range(6), 2):
        ii, jj = sorted((index_map[i], index_map[j]))
        expected[f"L{i}{j}"] = f"L{ii}{jj}"
    for omit in range(6):
        expected[f"C{omit}"] = f"C{index_map[omit]}"
    for i, lab in enumerate(labels):
        assert labels[perm[i]] == expected[lab], (lab, labels[perm[i]])
    assert all(expected[lab] != lab for lab in labels)

    seen = set()
    cycles = []
    for i in range(27):
        if i in seen:
            continue
        cyc = []
        j = i
        while j not in seen:
            seen.add(j)
            cyc.append(j)
            j = perm[j]
        cycles.append(cyc)
    assert len(cycles) == 9
    assert all(len(cyc) == 3 for cyc in cycles)
    assert Counter(len(cyc) for cyc in cycles) == Counter({3: 9})

    # a rational line would have a sigma-fixed normalized Plücker vector
    for lab, pl, _, _ in lines:
        assert not all(sig(K(q)) == K(q) for q in pl), f"rational line {lab}"
    print("sigma-action: 9 Galois triples, 0 rational lines")
    print("ALL CHECKS PASSED")


main()
