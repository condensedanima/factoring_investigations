"""Python 3.14, SymPy 1.14. Run: python3 checks/exponential_scalar_readout.py
Expected: t=4: 3 scalar conjugates; t=5: 10 scalar conjugates; all controls passed.
A fourth CRT prime makes distinct moment values testable without numerical roots.
"""
from itertools import combinations, product
from math import comb, prod
from random import Random

import sympy as sp


x = sp.Symbol('x')


def mod(A, p):
    return A.applyfunc(lambda a: int(a) % p)


def irreducible(deg, p, used, rng):
    while True:
        g = sp.Poly.from_list([1] + [rng.randrange(p) for _ in range(deg)], x, modulus=p)
        if g not in used and g.is_irreducible:
            return g


def symmetric_model(t, p, degrees, rng):
    factors = []
    for d in degrees:
        factors.append(irreducible(d, p, factors, rng))
    g = prod(factors)
    X = sp.zeros(t)
    for i in range(t-1):
        X[i+1, i] = 1
    for i in range(t):
        X[i, -1] = -int(g.nth(i)) % p
    power = sp.eye(t); tr = []
    for _ in range(3*t):
        tr.append(int(power.trace()) % p)
        power = mod(power*X, p)
    squares = {i*i % p for i in range(1, p)}
    while True:
        b = [rng.randrange(p) for _ in range(t)]
        G = sp.Matrix(t, t, lambda i, j: sum(v*tr[i+j+k] for k, v in enumerate(b)) % p)
        if int(G.det()) % p in squares:
            break
    assert mod(G*X - X.T*G, p) == sp.zeros(t)
    Z = sp.eye(t); unit = []; other = []
    nu = next(i for i in range(1, p) if i not in squares)
    while Z.cols:
        D = mod(Z.T*G*Z, p)
        i = next((k for k in range(Z.cols) if D[k, k]), None)
        if i is None:
            i, j = next((k, l) for k in range(Z.cols) for l in range(k) if D[k, l])
            Z[:, i] += Z[:, j]
        v = Z[:, i]
        val = int((v.T*G*v)[0]) % p
        target = 1 if val in squares else nu
        scale = next(a for a in range(1, p) if val*a*a % p == target)
        (unit if target == 1 else other).append(mod(scale*v, p))
        Z.col_del(i)
        Z = mod(Z - v*(v.T*G*Z)*pow(val, -1, p), p)
    assert len(other) % 2 == 0
    a, c = next((a, c) for a, c in product(range(p), repeat=2) if nu*(a*a+c*c) % p == 1)
    for i in range(0, len(other), 2):
        u, v = other[i:i+2]
        unit.extend([mod(a*u+c*v, p), mod(-c*u+a*v, p)])
    Q = sp.Matrix.hstack(*unit)
    assert mod(Q.T*G*Q, p) == sp.eye(t)
    H = mod(Q.T*G*X*Q, p)
    assert H == H.T and sp.Poly(H.charpoly(x).as_expr(), x, modulus=p) == g
    return H


def split_values(roots, p):
    t = len(roots)
    c = [pow(prod(a-b for b in roots if b != a) % p, -1, p) for a in roots]
    assert all(sum(w*pow(a, j, p) for w, a in zip(c, roots)) % p == 0 for j in range(t-1))
    vals = set()
    for I in combinations(range(t), t//2):
        den = sum(c[i] for i in I) % p
        if not den:
            return None
        vals.add(sum(c[i]*roots[i] for i in I)*pow(den, -1, p) % p)
    return vals


def galois_control(t, rng):
    deg7 = [2, t-2] if t % 2 else [2, t-3, 1]
    Hs = [symmetric_model(t, p, degs, rng) for p, degs in zip((3, 5, 7), ([t], [t-1, 1], deg7))]
    # On this local splitting fiber all unordered sign partitions really do
    # give distinct residues for the single first moment, not just tuples.
    expected = comb(t, t//2) // (1 if t % 2 else 2)
    p = 1009
    while True:
        roots = rng.sample(range(p), t)
        vals = split_values(roots, p)
        if vals is not None and len(vals) == expected:
            break
    Hs.append(sp.diag(*roots))
    primes = [3, 5, 7, p]; N = prod(primes)
    H = mod(sum((A*(N//q)*pow(N//q, -1, q) for q, A in zip(primes, Hs)), sp.zeros(t)), N)
    assert H == H.T and all(mod(H, q) == A for q, A in zip(primes, Hs))
    f = H.charpoly(x).as_poly()
    assert f.is_irreducible and f.count_roots(-sp.oo, sp.oo) == t
    for q, expected_degrees in zip(primes, ([t], [t-1, 1], deg7, [1]*t)):
        G = sp.Poly(f.as_expr(), x, modulus=q)
        factors = G.factor_list()[1]
        assert all(k == 1 for _, k in factors)
        assert sorted(g.degree() for g, _ in factors) == sorted(expected_degrees)
    print(f't={t}: {len(vals)} scalar conjugates')


def high_rank_frame():
    roots = [-3, -1, 2, 5, 8]
    t = len(roots); r = t-1
    c = [sp.Rational(1, prod(a-b for b in roots if b != a)) for a in roots]
    A = [i for i in range(t) if c[i] > 0]; a = sum(c[i] for i in A)
    n = t*(r-1)
    assert n == (t-1)*r-1
    J = sp.zeros(n, r)
    for i in range(t):
        if i in A:
            for j in range(r-1):
                J[i*(r-1)+j, j] = sp.sqrt(c[i]/a)
        else:
            J[i*(r-1), r-1] = sp.sqrt(-c[i]/a)
    T = sp.kronecker_product(sp.diag(*roots), sp.eye(r-1))
    for k in range(t-1):
        mu = sum(c[i]*roots[i]**k for i in A)/a
        assert J.T*(T**k)*J == mu*sp.eye(r)
    missing = J.T*(T**(t-1))*J
    assert missing[0, 0]-missing[-1, -1] == 1/a
    parts = [J[i*(r-1):(i+1)*(r-1), :].T*J[i*(r-1):(i+1)*(r-1), :] for i in range(t)]
    Ds = [(R - R.trace()*sp.eye(r)/r)/w for R, w in zip(parts, c)]
    assert all(R.rank() < r for R in parts) and all(D == Ds[0] for D in Ds)


def commutant_control():
    H = sp.diag(1, 1, 2, 2, 3, 3, 4, 4)
    A = sp.diag(*[sp.Matrix([[j, 1], [1, -1]]) for j in range(1, 5)])
    B = sp.diag(*[sp.Matrix([[j*j, sp.I], [-sp.I, 1]]) for j in range(1, 5)])
    As = (sp.eye(8), A, B)
    assert A*B != B*A and all(H*M == M*H for M in As)
    e = sp.ones(8, 1)
    krylov = sp.Matrix.hstack(*[(H**j)*e for j in range(4)])
    assert krylov.rank() == 4
    equations = sp.Matrix.vstack(*[e.T*M*krylov for M in As])
    g = equations.nullspace()[0]
    z = sum((g[j]*H**j for j in range(4)), sp.zeros(8)).diagonal()
    u = sp.Matrix([sp.sqrt(max(0, a)) for a in z]); v = sp.Matrix([sp.sqrt(max(0, -a)) for a in z])
    assert (u.T*u)[0] == (v.T*v)[0] > 0
    for M in As:
        assert (u.H*M*v)[0] == 0 and sp.expand((u.H*M*u - v.H*M*v)[0]) == 0


def single_pole(k):
    p = int(sp.nextprime(4*k*2**k))
    weights = [2**j for j in range(k-1)] + [2**(k-1)-1]
    centers = list(range(1, k+1)); roots = []
    for i, (b, w) in enumerate(zip(centers, weights)):
        h = pow(w*prod((b-c)**2 for j, c in enumerate(centers) if i != j), -1, p)
        roots.extend([b, b+p*h])
    # Derivatives of the split model, not assumptions about their signs.
    scaled = []
    for a in roots:
        fp = prod(a-b for b in roots if b != a)
        assert fp % p == 0 and (fp//p) % p != 0
        scaled.append(pow(fp//p, -1, p))
    assert scaled == [z % p for w in weights for z in (-w, w)]
    zero_den = [U for U in combinations(range(2*k), k) if sum(scaled[i] for i in U) % p == 0]
    if k % 2:
        assert len(zero_den) == 2 and set(zero_den[0]).isdisjoint(zero_den[1])
        assert all(sum(scaled[i]*roots[i] for i in U) % p for U in zero_den)
    else:
        # With even k there are also both-or-neither selections: not the theorem.
        assert len(zero_den) > 2
    if k == 3:
        matrices = [symmetric_model(6, q, deg, Random(q)) for q, deg in
                    [(3, [6]), (5, [5, 1]), (7, [2, 3, 1])]] + [sp.diag(*roots)]
        moduli = (3, 5, 7, p**3); total = prod(moduli)
        H = mod(sum((A*(total//q)*pow(total//q, -1, q) for A, q in zip(matrices, moduli)), sp.zeros(6)), total)
        f = H.charpoly(x).as_poly()
        for a in roots:
            assert int(f.eval(a)) % p**3 == 0
            assert pow((int(f.diff().eval(a))//p) % p, -1, p) == scaled[roots.index(a)]


if __name__ == '__main__':
    rng = Random(651703)
    for t in (4, 5):
        galois_control(t, rng)
    for k in (3, 4, 5, 7):
        single_pole(k)
    high_rank_frame()
    commutant_control()
    print('all controls passed')
