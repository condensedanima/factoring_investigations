#!/usr/bin/env python3
"""Exact controls for the mixed Eichler order, CM collisions and 3-isogeny chains.

Run: python3 checks/shimura_varieties_attack.py  (SageMath and cypari2 required).
Expected: the last line is 'all exact controls passed'. Public readouts never
receive a factor of n. Hilbert polynomials and expanded resultants are reference
algorithms, not polynomial-bit-time routines.
"""
from functools import cache
from itertools import combinations
from math import gcd, isqrt
import sys

from sage.all import (BrandtModule, GF, Matrix, PolynomialRing, QQ, ZZ,
                      QuaternionAlgebra, identity_matrix, pari, prime_range)
from sage.env import SAGE_VERSION


def chi(a, t):
    return int(pari.kronecker(a, t))


@cache
def H(d):
    return pari.polclass(d)


def basis_order(B, elements):
    """Z-span, not Q-span. No factorization and no maximal-order routine."""
    rows = Matrix(QQ, [u.coefficient_tuple() for u in elements])
    den = rows.denominator()
    mat = Matrix(ZZ, den * rows).hermite_form(include_zero_rows=False)
    return B.quaternion_order([B(list(v / den)) for v in mat.rows()])


def public_order(n, d):
    """d = +t, t=1 mod 8, or d = -t, t=7 mod 8; (-n/t)=1."""
    t = abs(d)
    b = int(GF(t)(-n).sqrt())
    b = min(b, t - b)
    B = QuaternionAlgebra(QQ, d, -n)
    i, j, ij = B.gens()
    w = (1 + i) / 2
    x = i * (b + j) / t
    O = basis_order(B, [B.one(), w, j, w*j, x])
    assert O.discriminant() == n and x*x == (d//t)*((b*b+n)//t)
    return O, b, x


def primitive_pair(O, x):
    rows = Matrix(QQ, [O.quaternion_algebra().one().coefficient_tuple(),
                       x.coefficient_tuple()]) * O.basis_matrix().inverse()
    A = Matrix(ZZ, rows)
    return gcd(*(int(A.matrix_from_columns(J).det()) for J in combinations(range(4), 2))) == 1


def maximal_controls(O, x, t, split):
    """Labelled validation only: build both strict overorders at the known split prime."""
    B = O.quaternion_algebra()
    i, j, _ = B.gens()
    u = int(GF(split)(-t).sqrt())
    ms = [basis_order(B, [*O.basis(), (i+a)*j/split]) for a in (u, -u)]
    assert all(M.discriminant() == B.discriminant() for M in ms)
    assert ms[0].basis_matrix() != ms[1].basis_matrix()
    for M in ms:
        assert primitive_pair(M, j) and primitive_pair(M, x)
        assert abs((O.basis_matrix()*M.basis_matrix().inverse()).det()) == split


def resultant_factor(n, d, e):
    return gcd(n, int(H(d).polresultant(H(e)) % n))


def complementary_factor(n, t, b):
    w = isqrt(n+b*b)
    if w*w == n+b*b:
        return gcd(n, w-b)
    return resultant_factor(n, -t, -4*((n+b*b)//t))


def ideal_count(n, t):
    # Column HNF ((a,b),(0,d)); stability under (1+sqrt(-t))/2 gives
    # a=d*A, b=d*k, A|k^2+k+(t+1)/4. This enumerates actual ideals.
    return sum((k*k+k+(t+1)//4) % a == 0
               for d in range(1, isqrt(n)+1) if n % (d*d) == 0
               for a in (n//(d*d),) for k in range(a))


def kry_control(n, t, r, s):
    assert ideal_count(n,t) == 0 and ideal_count(s,t) == 2 and ideal_count(r,t) == 0
    # Product form of exp(a_n/4) in the mixed semiprime case.
    a = QQ.one()
    for d in range(1, n+1):
        if n % d == 0:
            a *= QQ(d)**(-chi(d, t))
    assert a == r*r


def factor_from_genus(n, g):
    for e4 in range(5):
        for e3 in range(5):
            sm = n+1-(12*(g-1)+3*e4+4*e3)
            delta = sm*sm-4*n
            if delta >= 0 and isqrt(delta)**2 == delta:
                a = (sm-isqrt(delta))//2
                if 1 < a < n and n % a == 0:
                    return a
    raise AssertionError('no factors fit the genus')


def diagonal_control(n, r, s):
    # For t=7, both endpoints rational. Compute Phi_{rs}(c,c) mod rs
    # from the exact tower resultant Res_Z(Phi_r(c,Z),Phi_s(Z,c)).
    # Supplying r,s is only an independent control of this particular readout.
    c = -3375
    M = [pari.polmodular(u).subst('y', c) for u in (r,s)]
    assert gcd(n, int(M[0].polresultant(M[1]) % n)) == r
    assert M[1](c) == 0 and int(M[0](c) % s) != 0  # horizontal vs inert


PHI = pari.polmodular(3)
COEFF = tuple(tuple(int(PHI.polcoef(i, 'x').polcoef(j, 'y')) for j in range(5))
              for i in range(5))


def transfer(f):
    return PHI.polresultant(f, 'x').subst('y', 'x')


def supersingular_graph(r):
    # Independent of Brandt matrices: edges are actual roots of Phi_3, counted
    # as kernels (including loops and automorphisms). Start from the CM -7 j.
    K = GF(r*r, name='a')
    ring = PolynomialRing(K, 'z')
    seed = K(-3375)
    nodes, ix, rows = [seed], {seed: 0}, []
    for u in nodes:
        powers = [K.one(), u, u*u, u**3, u**4]
        spec = ring([sum(a*pw for a,pw in zip(co, powers)) for co in COEFF])
        roots = spec.roots()
        assert sum(m for _,m in roots) == 4
        edges = {}
        for v,m in roots:
            if v not in ix:
                ix[v] = len(nodes)
                nodes.append(v)
            edges[ix[v]] = m
        rows.append(edges)
    A = Matrix(ZZ, len(nodes), len(nodes), {(i,j):m for i,ds in enumerate(rows) for j,m in ds.items()})
    w = [3 if u == 0 else (2 if u == K(1728) else 1) for u in nodes]
    assert sum(QQ(1)/a for a in w) == QQ(r-1)/12
    assert all(A[i,j]*w[j] == A[j,i]*w[i] for i in range(len(w)) for j in range(i))
    assert A.charpoly() == BrandtModule(r).hecke_matrix(3).charpoly()
    return A, ix[K(16581375)]


def chain_controls():
    # These exact integer eliminants are constructed from the public letters
    # only, without either hidden prime. F_j includes paths with backtracking.
    polys = [H(-7)]
    for _ in range(3):
        polys.append(transfer(polys[-1]))
    assert polys[1] == H(-63)
    assert polys[2] == H(-7)**4 * H(-567)
    vals = [int(f(16581375)) for f in polys]
    cyc = [H(-7*9**k) for k in range(4)]
    assert polys[3] == cyc[1]**7 * cyc[3]
    assert [int(f.poldegree()) for f in cyc] == [1,4,12,36]
    assert all(int(f(16581375) % 11) for f in cyc)
    print('3-chain degrees:', [int(f.poldegree()) for f in polys])
    examples = []
    for r in map(int, prime_range(5, 900)):
        if chi(r,7) != -1:
            continue
        hits = [k for k, v in enumerate(vals) if v % r == 0]
        if hits and hits[0] not in [x[0] for x in examples]:
            examples.append((hits[0],r))
    assert sorted(k for k,_ in examples) == list(range(4))
    for k,r in sorted(examples):
        s, n = 11, 11*r
        assert chi(s,7) == 1 and gcd(n, vals[k]) == r
        A, end = supersingular_graph(r)
        assert all(((A**j)[0,end] > 0) == (v % r == 0) for j,v in enumerate(vals))
        L = 8*n.bit_length()
        assert min((A**L).list()) > 0
        prev, cur = A, A*A-4*identity_matrix(ZZ,A.nrows())
        for j in range(2,L+1):
            if j < len(cyc):
                assert (cur[0,end] > 0) == (int(cyc[j](16581375) % r) == 0)
            if j < L:
                prev,cur = cur, A*cur-3*prev
        assert min(cur.list()) > 0 and sum(cur.row(0)) == 4*3**(L-1)
        print(f'N={n}: first 3-walk at k={k}; gcd={gcd(n, vals[k])}; vertices={A.nrows()}; every entry positive at L={L}')
    # N=33 has a factor equal to the Hecke letter; it is handled by initial gcd.
    assert gcd(33, 3) == 3


def compact_controls():
    # Tu, Lemmas 22-23. The primitive (3,3) equation includes points at infinity.
    x,y,z = (pari(v) for v in ('x','y','z'))
    a = -2*(x-1)*(x*x-6*x+25)
    b = x**3+3*x*x+11*x+25
    P = y**3+4*y*y+144*y+80
    assert a.polresultant(b) == -2**14*5**4
    assert P.poldisc() == -2**8*5**3*7**3
    raw = (a-y*b).polresultant((a-z*b).subst('x',-x), 'x')
    scale = raw.polcoef(3,'y').polcoef(3,'z')
    assert abs(int(scale)) == 2**9*5**2
    C = (raw/scale).subst('y',x).subst('z',y)
    assert C.polcoef(3,'x') == P
    # The four odd pullbacks of the branch values of f are not invariant
    # under z -> -z; the elliptic duplication/isogeny shortcut fails.
    odd = (x-5)*(x**3-3*x*x+11*x-25)
    pull = (7*a+4*b)*(a**3+4*a*a*b+144*a*b*b+80*b**3)
    quotient = (pull/odd).factor()
    assert all(int(e) % 2 == 0 for e in quotient[1])
    assert odd.gcd(odd.subst('x',-x)).poldegree() == 0
    f, d = pari(1), 1   # homogeneous binary form Y (the CM endpoint at infinity)
    scalars = []
    for k in range(1,6):
        lost = d-int(f.poldegree())  # multiplicity at x=infinity
        f = (f.polresultant(C,'x')*P**lost).subst('y',x)
        d *= 3
        c = int(f.polcoef(d,'x'))
        assert (c != 0) == bool(k % 2)
        if c:
            scalars.append((k,c))
    cases = []
    for k,c in scalars:
        assert all(c%s for s in prime_range(3,500) if chi(-35,s) == 1)
        inert = [int(r) for r in prime_range(3,500) if chi(-35,r) == -1 and c%r == 0
                 and not any(earlier % r == 0 for j,earlier in scalars if j < k)]
        for r in inert:
            assert gcd(11*r,c) == r
            cases.append((k,r))
    assert cases == [(5,19),(5,23)]
    for _,r in cases:
        K = GF(r*r,'a')
        S = PolynomialRing(K,'v')
        nodes, ix, edges = [None], {None:0}, {}
        for i,u in enumerate(nodes):
            spec = S([K(int(P.polcoef(j,'y'))) if u is None else
                      sum(K(int(C.polcoef(h,'x').polcoef(j,'y')))*u**h for h in range(4))
                      for j in range(4)])
            roots = list(spec.roots())
            if spec.degree() < 3:
                roots.append((None,3-spec.degree()))
            assert sum(m for _,m in roots) == 3
            for v,m in roots:
                if v not in ix:
                    ix[v] = len(nodes)
                    nodes.append(v)
                edges[i,ix[v]] = m
        graph = Matrix(ZZ,len(nodes),len(nodes),edges)
        assert [j for j in (1,3,5) if (graph**j)[0,0]] == [5]
        assert (graph**(12*((11*r).bit_length()+1)+1))[0,0] > 0
    print('compact X^35/W35: first odd return length and factor:', cases)


def public_reference(n):
    """Public input only. Intentionally slow CM resultant evaluator."""
    t = 7
    while True:
        if pari.isprime(t):
            g = gcd(t,n)
            if 1 < g < n:
                return g
            if chi(n,t) == -1:
                b = int(GF(t)(-n).sqrt())
                b = min(b,t-b)
                g = complementary_factor(n,t,b)
                return g if 1 < g < n else resultant_factor(n,-t,-4*n)
        t += 8


def small_geometry():
    # Labelled arithmetic controls, not calls to the factor-blind construction.
    for p,q in [(3,5),(5,11),(7,13),(11,13),(17,23),(29,31)]:
        n = p*q
        e3 = (1-chi(-3,p))*(1-chi(-3,q))
        e4 = (1-chi(-4,p))*(1-chi(-4,q))
        g = 1+(QQ(p-1)*(q-1))/12-QQ(e3)/3-QQ(e4)/4
        assert g == pari.mfdim([n,2],0) and factor_from_genus(n,int(g)) in (p,q)
        if q == 13:
            assert BrandtModule(q).hecke_matrix(p) == Matrix(ZZ, [[p+1]])
            assert g == p  # two components joined by p+1 unweighted edges
    n = 55
    got = set()
    for t in map(int, prime_range(17, 220)):
        if t % 8 != 1 or chi(n,t) != 1:
            continue
        O,_,_ = public_order(n,t)
        got.add(int(O.quaternion_algebra().discriminant()))
        j = O.quaternion_algebra().gens()[1]
        assert j.reduced_norm() == n and primitive_pair(O,j)
        assert all(j*x*(~j) in O for x in O.basis())
    assert got == {1,n}
    # Siegel genus-two cyclic similitude degree via an actual line count in Sp4.
    # Each Lagrangian has r+1 projective lines, each line has r+1 Lagrangian extensions.
    for r in (3,5):
        from sage.all import VectorSpace
        V = VectorSpace(GF(r),4)
        def sympl(x,y):
            return x[0]*y[2]+x[1]*y[3]-x[2]*y[0]-x[3]*y[1]
        lag = sum(sympl(*U.basis()) == 0 for U in V.subspaces(2))
        assert lag == (r+1)*(r*r+1)
    rm = Matrix(ZZ, [[1,1],[1,0]])
    assert rm == rm.transpose() and rm*rm == rm+identity_matrix(ZZ,2)
    assert rm.change_ring(GF(3)).charpoly().is_irreducible()
    print('newspace/genus, Cerednik banana graphs, both indefinite branches, genus-two Lagrangians: matched')


def main():
    print('CPython', sys.version.split()[0], 'Sage', SAGE_VERSION, 'PARI', list(pari('version()'))[:3])
    for p,q,t in [(3,11,7),(5,11,7),(11,13,7),(11,17,7),(5,7,79),
                  (23,37,47),(23,41,31),(29,47,71),(31,53,79)]:
        n=p*q
        assert chi(n,t) == -1
        r,s = (p,q) if chi(p,t) == -1 else (q,p)
        O,b,x = public_order(n,-t)
        B = O.quaternion_algebra()
        assert B.discriminant() == r and primitive_pair(O,x)
        maximal_controls(O,x,t,s)
        assert resultant_factor(n,-t,-4*n) == r
        a = complementary_factor(n,t,b)
        if isqrt(n+b*b)**2 == n+b*b:
            assert 1 < a < n and n % a == 0
        else:
            assert a == r
        kry_control(n,t,r,s)
        print(f'N={n} t={t} b={b} m={(n+b*b)//t} discr(B)={r} overindex={s} CM-gcd={r} complementary={a}')
        if t == 7 and max(p,q) <= 13:
            diagonal_control(n,r,s)
    assert chi(15,7) == 1 and resultant_factor(15,-7,-60) == 15
    small_geometry()
    chain_controls()
    compact_controls()
    assert public_reference(55) == 5
    print('all exact controls passed')


if __name__ == '__main__':
    if len(sys.argv) == 2:
        print(public_reference(int(sys.argv[1])))
    else:
        main()
