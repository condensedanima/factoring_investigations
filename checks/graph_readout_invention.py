"""CPython 3.14, standard library. Run: python3 checks/graph_readout_invention.py

Exact local laws of powered Jacobi words on the norm-one torus T of a cyclic
cubic, at a split prime (T = {(a,b,(ab)^-1)}, law T^2 against law T) and at an
inert prime (T = norm-one group of F_q^3, one law), for EVERY value of the
public exponent. Hidden split coordinates and known primes are diagnostics
only. The three-term word Norm(1+u+u^N/sigma(u)) and six relatives are scanned.
Finite counts, not an asymptotic bound or an algorithm for large N.
Expected final line starts with PASS.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def primes(n):
    return [r for r in range(5, n + 1) if is_prime(r)]


def legendre(v, r):
    return 0 if v == 0 else (1 if pow(v, (r - 1) // 2, r) == 1 else -1)


def least(x, m):
    x %= m
    return min(x, m - x)


def factor(n):
    out, d = [], 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


# ---------------- split prime: T_r = {(a,b,(ab)^-1)} ----------------
KINDS = ('tri', 'rawN', 'prod', 'powered', 'quad', 'shifted', 'trace')


def split_scan(r, kinds):
    """Per exponent e (u^N acts as u^e on each split coordinate) and word: the
    difference E(T^2)-E(T) of the mean Legendre sign on nonzero values, and the
    T^2 mean. M(u)_i = u_i^e/u_{i-1} in coordinates (a,b,c=(ab)^-1):
    tri     Norm(1+u+M(u))            rawN    Norm(1+u+u^N)
    prod    Norm(1+u)Norm(1+M(u))     powered Norm(1+M(u))
    quad    Norm(1+u+M(u)^2)          shifted Norm(1+u+sigma(M(u)))
    trace   Tr(1+u+M(u))"""
    m = r - 1
    L = [legendre(v, r) for v in range(r)]
    v = list(range(1, r))
    sq = [a for a in v if L[a] == 1]
    P = [[1] * r]
    for k in range(1, m):
        P.append([x * a % r for x, a in zip(P[k - 1], range(r))])
    INV = P[m - 1]
    out = {k: [] for k in kinds}
    for e in range(m):
        PE, PE1, PEm, PEmn = P[e], P[(e + 1) % m], P[-e % m], P[(-e - 1) % m]
        acc = {k: [0, 0, 0, 0] for k in kinds}  # T: sum, count; T^2: sum, count (nonzero signs)
        for a in v:
            ae, ae1, aem, ainv = PE[a], PE1[a], PEm[a], INV[a]
            for bs, law in (((v, 1), (sq, 0)) if L[a] == 1 else ((v, 1),)):
                M0 = [ae1 * b % r for b in bs]
                M1 = [ainv * PE[b] % r for b in bs]
                M2 = [aem * PEmn[b] % r for b in bs]
                C = [ainv * INV[b] % r for b in bs]
                rows = []
                if 'tri' in kinds:
                    rows.append(('tri', [(1 + a + x) % r for x in M0], [(1 + b + y) % r for b, y in zip(bs, M1)],
                                 [(1 + c + z) % r for c, z in zip(C, M2)]))
                if 'rawN' in kinds:
                    rows.append(('rawN', [(1 + a + ae) % r] * len(bs), [(1 + b + PE[b]) % r for b in bs],
                                 [(1 + c + z) % r for c, z in zip(C, M2)]))
                if 'prod' in kinds:
                    rows.append(('prod', [(1 + a) * (1 + x) % r for x in M0],
                                 [(1 + b) * (1 + y) % r for b, y in zip(bs, M1)],
                                 [(1 + c) * (1 + z) % r for c, z in zip(C, M2)]))
                if 'powered' in kinds:
                    rows.append(('powered', [(1 + x) % r for x in M0], [(1 + y) % r for y in M1], [(1 + z) % r for z in M2]))
                if 'quad' in kinds:
                    rows.append(('quad', [(1 + a + x + x * x) % r for x in M0],
                                 [(1 + b + y + y * y) % r for b, y in zip(bs, M1)],
                                 [(1 + c + z + z * z) % r for c, z in zip(C, M2)]))
                if 'shifted' in kinds:
                    rows.append(('shifted', [(1 + a + y) % r for y in M1], [(1 + b + z) % r for b, z in zip(bs, M2)],
                                 [(1 + c + x) % r for c, x in zip(C, M0)]))
                for k, xr, yr, zr in rows:
                    A = acc[k]
                    i = 0 if law else 2
                    for x, y, z in zip(xr, yr, zr):
                        s = L[x] * L[y] * L[z]
                        if s:
                            A[i] += s
                            A[i + 1] += 1
                if 'trace' in kinds:
                    A = acc['trace']
                    i = 0 if law else 2
                    for b, c, x, y, z in zip(bs, C, M0, M1, M2):
                        s = L[(3 + a + b + c + x + y + z) % r]
                        if s:
                            A[i] += s
                            A[i + 1] += 1
        for k in kinds:
            s1, n1, s0, n0 = acc[k]
            e0 = Fraction(s0, n0)
            out[k].append((e0 - Fraction(s1, n1), e0))
    return out


def split_counts(r, e):
    """Sign counts of Norm(1+u+M(u)), M(u)_i=u_i^e/u_{i-1}, on T^2 and on T."""
    L = [legendre(v, r) for v in range(r)]
    c0, c1 = Counter(), Counter()
    for a in range(1, r):
        ai, ae1 = pow(a, r - 2, r), pow(a, e + 1, r)
        for b in range(1, r):
            c = pow(a * b, r - 2, r)
            g = (1 + a + ae1 * b) % r
            g = g * (1 + b + ai * pow(b, e, r)) % r
            g = g * (1 + c + a * pow(a * b, -e - 1, r)) % r
            s = L[g]
            c1[s] += 1
            if L[a] == 1 and L[b] == 1:
                c0[s] += 1
    return c0, c1


# ---------------- inert prime: T_q = norm-one group of F_q^3 ----------------
class Cubic:
    """F_q^3 = F_q[x]/(x^3+A2 x^2+A1 x+A0), the first irreducible monic cubic with
    nonzero constant term; sigma is the q-power map."""

    def __init__(self, q):
        self.q, self.h, self.one, self.n = q, q * q + q + 1, (1, 0, 0), q ** 3 - 1
        self.A = next(((-a0 % q, -a1 % q, -a2 % q)
                       for a2, a1, a0 in product(range(q), range(q), range(1, q))
                       if all((x**3+a2*x*x+a1*x+a0) % q for x in range(q))))
        f1 = self.power((0, 1, 0), q)
        self.F = (self.one, f1, self.mul(f1, f1))
        self.U = None

    def mul(self, c, d):
        q = self.q
        A0, A1, A2 = self.A
        u = (c[1] * d[2] + c[2] * d[1]) % q
        w = c[2] * d[2] % q
        return ((c[0] * d[0] + A0 * u + A2 * A0 * w) % q,
                (c[0] * d[1] + c[1] * d[0] + A1 * u + (A0 + A1 * A2) * w) % q,
                (c[0] * d[2] + c[1] * d[1] + c[2] * d[0] + A2 * u + (A1 + A2 * A2) * w) % q)

    def power(self, x, k):
        y = self.one
        while k:
            if k & 1:
                y = self.mul(y, x)
            k >>= 1
            if k:
                x = self.mul(x, x)
        return y

    def frob(self, c):
        q = self.q
        f0, f1, f2 = self.F
        return tuple((c[0] * f0[i] + c[1] * f1[i] + c[2] * f2[i]) % q for i in range(3))

    def norm(self, x):
        y = self.frob(x)
        b = self.mul(self.mul(x, y), self.frob(y))
        assert b[1] == b[2] == 0
        return b[0]

    def order(self, x, n):
        o = n
        for s in set(factor(n)):
            while o % s == 0 and self.power(x, o // s) == self.one:
                o //= s
        return o

    def torus(self):
        """List U with U[k]=g^k, g of order h, and w with sigma(g)=g^w."""
        if self.U is None:
            g = None
            for t in range(2, self.n + 1):
                y = (t % self.q, t // self.q % self.q, t // (self.q * self.q) % self.q)
                if self.order(self.power(y, self.q - 1), self.h) == self.h:
                    g = self.power(y, self.q - 1)
                    break
            U, e = [], self.one
            for _ in range(self.h):
                U.append(e)
                e = self.mul(e, g)
            assert e == self.one and len(set(U)) == self.h
            self.U, self.g = U, g
            self.w = U.index(self.frob(g))
            assert pow(self.w, 3, self.h) == 1
        return self.U, self.w


def inert_scan(q, kinds=('tri', 'prod', 'trace')):
    """Per exponent A (M(u)=u^A on T_q, A runs over all residues): the mean over
    T_q of the Legendre sign on nonzero values of
    tri: Norm(1+u+M(u)); prod: Norm(1+u)Norm(1+M(u)); trace: Tr(1+u+M(u)).
    Norm(1+u+u^A) for all A is the same family as tri, since sigma(u)^A = u^(Aq)."""
    F = Cubic(q)
    U, w = F.torus()
    h = F.h
    L = [legendre(v, q) for v in range(q)]
    n1 = [L[F.norm((1 + u[0], u[1], u[2]))] for u in U] if 'prod' in kinds else ()
    tr = [u[0]+f[0]+F.frob(f)[0] for u in U for f in (F.frob(u),)] if 'trace' in kinds else ()
    if 'tri' in kinds:
        # chi_q(Norm(v)) equals the quadratic character in F_(q^3).
        # Tabulate field squares, not the h-by-h table of pairs of torus points.
        signs = [-1] * (q**3)
        for v in product(range(q), repeat=3):
            a, b, c = F.mul(v, v)
            signs[a+q*(b+q*c)] = 1
        signs[0] = 0
    res = {k: [] for k in kinds}
    for A in range(h):
        idx = [(i * A) % h for i in range(h)]
        for k in kinds:
            if k == 'tri':
                values = (signs[(1+a+d) % q + q*((b+e) % q + q*((c+f) % q))]
                          for (a,b,c), j in zip(U, idx) for d,e,f in (U[j],))
                nz = [s for s in values if s]
            elif k == 'prod':
                nz = [n1[i] * n1[j] for i, j in enumerate(idx) if n1[i] and n1[j]]
            else:
                nz = [L[t] for t in ((3 + tr[i] + tr[j]) % q for i, j in enumerate(idx)) if t]
            res[k].append(Fraction(sum(nz), len(nz)))
    return res, w


def inert_counts(q, A):
    """Sign counts of Norm(1+u+M(u)) on T_q, M(u)=u^A."""
    F = Cubic(q)
    U, _ = F.torus()
    L = [legendre(v, q) for v in range(q)]
    c = Counter()
    for u in U:
        mv = F.power(u, A)
        c[L[F.norm(((1 + u[0] + mv[0]) % q, (u[1] + mv[1]) % q, (u[2] + mv[2]) % q))]] += 1
    return c


def tv(P, Q, unit):
    K = [-1, 1] if unit else [-1, 0, 1]
    tp, tq = sum(P[j] for j in K), sum(Q[j] for j in K)
    return Fraction(sum(abs(Fraction(P[j], tp) - Fraction(Q[j], tq)) for j in K), 2)


def global_tv(c0, c1, cq, unit):
    laws = []
    for C in (c0, c1):
        G = Counter()
        for a, x in C.items():
            for b, y in cq.items():
                G[a * b] += x * y
        laws.append(G)
    return tv(*laws, unit)


def main():
    # 1. The local models reproduce the twelve numbers of shanks_unselected_graph.py.
    expected = {187: {(0, 1): (Fraction(9, 100), Fraction(891, 358576)), (0, 2): (Fraction(9, 100), Fraction(405, 358576)),
                      (1, 0): (Fraction(3, 256), Fraction(3, 51205)), (2, 0): (Fraction(3, 256), Fraction(3, 4655))},
                209: {(0, 1): (Fraction(3, 25), Fraction(207, 19304)), (0, 2): (Fraction(3, 25), Fraction(9, 19304)),
                      (1, 0): (Fraction(1, 36), Fraction(3, 494)), (2, 0): (Fraction(1, 36), Fraction(3, 494))},
                323: {(0, 1): (Fraction(9, 256), Fraction(148, 294767)), (0, 2): (Fraction(9, 256), Fraction(1924, 1473835)),
                      (1, 0): (Fraction(1, 36), Fraction(1836, 307307)), (2, 0): (Fraction(260, 8289), Fraction(6588, 307307))}}
    for N, table in expected.items():
        p, q = [r for r in primes(N) if N % r == 0]
        c0, c1 = split_counts(p, N % (p - 1))
        d0, d1 = split_counts(q, N % (q - 1))
        for kind in (1, 2):
            cq = inert_counts(q, (N - pow(q, kind, q * q + q + 1)) % (q * q + q + 1))
            cp = inert_counts(p, (N - pow(p, kind, p * p + p + 1)) % (p * p + p + 1))
            assert tuple(global_tv(c0, c1, cq, u) for u in (False, True)) == table[(0, kind)]
            assert tuple(global_tv(d0, d1, cp, u) for u in (False, True)) == table[(kind, 0)]
    print('local models reproduce all 12 screens at N=187,209,323')

    # 2. Exhaust the exponents in these finite prime ranges.
    worst_s = Fraction(0)
    for r in primes(131):
        worst_s = max(worst_s, max(abs(g) for g, _ in split_scan(r, ('tri',))['tri']) * r)
    worst_i, tri_inert = Fraction(0), {}
    for q in primes(31):
        mu = inert_scan(q, ('tri',))[0]['tri']
        tri_inert[q] = mu
        worst_i = max(worst_i, max(abs(x) for x in mu) * q)
    print(f'three-term, all exponents: max |split gap|*p for p<=131 is {float(worst_s):.2f}; '
          f'max |inert mean|*q for q<=31 is {float(worst_i):.2f}')
    assert worst_s <= 15 and worst_i <= 6

    # 3. Compare the seven specified words at these five split primes.
    family_p = (13, 19, 31, 43, 61)
    for r in family_p:
        m, half = r - 1, (r - 1) // 2
        for k, d in split_scan(r, KINDS).items():
            for e, (gap, _) in enumerate(d):
                big = abs(gap) * r > 15
                low = min(least(e + s * half + t, m) for s in (0, 1, -1) for t in (0, 1)) <= 14
                tuned = gcd(e * (e + 1), m) >= half
                assert not big or low or tuned, (r, k, e, float(gap) * r)
            if k == 'prod' and r >= 17:
                assert d[half][1] == 1 and d[half][0] >= Fraction(1, 2), (r, d[half])
    print('seven words: every |split gap|*p>15 at p in', family_p,
          'has effective degree <=14 or gcd(e(e+1),p-1)>=(p-1)/2; at e=(p-1)/2 the binomial product is identically +1 on T^2 with gap >= 1/2')

    # 4. Check the six square exponents for the product; measure the other means.
    worst = {'tri': Fraction(0), 'prod': Fraction(0), 'trace': Fraction(0)}
    for q in (7, 11, 13, 17, 19, 23, 29):
        h = q * q + q + 1
        res, w = inert_scan(q, ('tri', 'prod', 'trace'))
        formal = {s % h for s in (1, -1, w, -w, w * w, -w * w)}
        if q == 7:
            field = Cubic(q)
            U, _ = field.torus()
            for exponent in (0, 1, q+1):
                direct = []
                for u in U:
                    v = field.power(u, exponent)
                    z = ((1+u[0]+v[0]) % q, (u[1]+v[1]) % q, (u[2]+v[2]) % q)
                    z1 = field.frob(z)
                    sign = legendre((z[0]+z1[0]+field.frob(z1)[0]) % q, q)
                    if sign:
                        direct.append(sign)
                assert res['trace'][exponent] == Fraction(sum(direct), len(direct))
        for k in ('tri', 'prod', 'trace'):
            for A, mu in enumerate(res[k]):
                if k == 'prod' and A in formal:
                    assert mu == 1
                else:
                    worst[k] = max(worst[k], abs(mu) * q)
    assert max(worst[k] for k in ('tri', 'prod')) <= 12
    print('inert relatives, all exponents: max |mu_q|*q outside the six formal squares:',
          {k: float(x) for k, x in worst.items()})

    # 5. True exponents on mixed pairs: the product of local factors is below 90/N.
    worst_joint = Fraction(0)
    for p in (11, 17, 31, 43, 61):
        dp = split_scan(p, ('tri',))['tri']
        for q in (7, 13, 19, 23, 29, 31):
            if p != q:
                N = p * q
                for kind in (1, 2):
                    A = (N - pow(q, kind, q * q + q + 1)) % (q * q + q + 1)
                    worst_joint = max(worst_joint, abs(dp[N % (p - 1)][0] * tri_inert[q][A]) * N)
    print(f'mixed pairs, true exponents: max |split gap * inert mean|*N is {float(worst_joint):.4f}')
    assert worst_joint <= 90

    # 6. One example of a public exponent reaching the half-order residue.
    N = 37 * 73
    assert (N - 1) % 36 == 0 and (N - 1) // 2 % 36 == 18 == (37 - 1) // 2
    print('N=37*73: (N-1)/2 is tuned at 37 because 36 | N-1, the Pollard p-1 exponent')

    # 7. Frobenius-masked square Y(x)=x^N sigma(x): a square at the inert prime for every unit
    # x, pair-product coordinate signs at the split prime, norm Norm(x)^(N+1) at both primes.
    for q in (5, 7, 11):
        F = Cubic(q)
        gamma = next(y for t in range(2, F.n + 1)
                     for y in [(t % q, t // q % q, t // (q * q) % q)] if F.order(y, F.n) == F.n)
        N, x = 37 * q, F.one
        for _ in range(F.n):
            Y = F.mul(F.power(x, N % F.n), F.frob(x))
            assert F.power(Y, F.n // 2) == F.one and F.norm(Y) == pow(F.norm(x), N + 1, q)
            x = F.mul(x, gamma)
    q = 13
    for p in (5, 7, 11):
        L = [legendre(v, p) for v in range(p)]
        N = p * q
        for a in range(1, p):
            for b in range(1, p):
                for c in range(1, p):
                    x = (a, b, c)
                    Y = tuple(pow(x[i], q, p) * x[i - 1] % p for i in range(3))
                    assert [L[y] for y in Y] == [L[x[i]] * L[x[i - 1]] for i in range(3)]
                    assert Y[0] * Y[1] * Y[2] % p == pow(a * b * c, N + 1, p)
    print('masked square x^N sigma(x): square at the inert prime, pair-product signs at the split prime')

    # 8. A finite check of the two curve equations at the listed short exponents.
    for p in primes(61):
        for e in range(1, isqrt(p) - 1):
            assert any(((1 + a) ** e - pow(a, e * e, p) * (1 + a - pow(a, e + 1, p))) % p for a in range(2, p))
    print('distinct-curve witnesses for the sampled exponents below isqrt(p)-1, p<=61')
    print('PASS: finite exponent scans, conditioned trace control, tuned product and masked-square checks')


if __name__ == '__main__':
    main()
