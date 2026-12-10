"""Incomplete cyclic characters and two zeta separators. Run:
    python3 checks/global_split_invariants.py
Requires fpylll, SymPy, and PARI/GP. No other repository code or files.
Exact fixtures and parameters are below. Expected last line: all checks passed.
The enumeration is not a test of AGP's asymptotic theorem, and the reference
Euler factors and simulated oracle labels DO use small, known factorizations.
The CRT list decoder itself receives only powered residues and public bounds.
"""
from fractions import Fraction
from itertools import combinations, product
from math import exp, gcd, isqrt, lcm, log, log1p, prod
from platform import python_version
from subprocess import run

import fpylll
import sympy as sp
from fpylll import IntegerMatrix, LLL


def prime_table(n):
    flags = bytearray(b'\x01') * (n + 1)
    flags[:2] = b'\x00\x00'
    for r in range(2, isqrt(n) + 1):
        if flags[r]:
            flags[r*r::r] = bytes((n - r*r) // r + 1)
    return flags


def harmonic_budget():
    L = 240
    primes = [p for p, flag in enumerate(prime_table(L)) if flag]
    for cap in (2, 5, 11, 23):
        M = lcm(*range(1, cap+1))
        divisors = [b for b in range(1, L+1) if M % b == 0]
        exact = sum(Fraction(gcd(p-1, M), p-1) for p in primes)
        expanded = sum(Fraction(int(sp.totient(b)), b*h)
                       for b in divisors for h in range(1, (L-1)//b+1)
                       if b*h+1 in primes)
        assert exact == expanded
        weighted = sum(gcd(p-1, M)*log(p)/(p-1) for p in primes)
        smooth = sum(all(int(r) <= cap for r in sp.factorint(j)) for j in range(1, L+1))
        assert weighted <= log(L)*(1+log(L))*smooth
    print('harmonic budget: exact divisor expansion for four degree caps')


def targets():
    # Scaled analogue of the AGP band: two distinct prime divisors in (150,300].
    y, k, x = 300, 2, 180_000
    flags = prime_table(2*x)
    pool = [r for r in range(y//2+1, y+1) if flags[r]]
    pairs = list(combinations(pool, k))
    inc = {}
    for marks in pairs:
        s = prod(marks)
        for c in range((x-1)//s + 1, (2*x-1)//s + 1):
            ell = c*s + 1
            if flags[ell]:
                inc.setdefault(ell, []).append(marks)
    actual = {ell: tuple(r for r in pool if (ell-1) % r == 0)
              for ell in range(x+1, 2*x+1) if flags[ell]}
    assert {ell for ell, rr in actual.items() if len(rr) >= k} == inc.keys()
    assert all(set(groups) == set(combinations(actual[ell], k))
               for ell, groups in inc.items())
    # Exceptional divisor and subfamily multiplicity bounds, including nonsquarefree ones.
    for d in (4, pool[0], pool[0]**2, pool[0]*pool[1]):
        assert sum(prod(marks) % d == 0 for marks in pairs)*len(pool) <= k*len(pairs)
    rows = [(ell, marks[0]) for ell, marks in sorted(inc.items())]
    assert all(prod(marks) < ell-1 for ell, marks in rows)  # no full target
    harmonic_budget()
    print(f'band: {len(pool)} primes, {len(pairs)} products, {len(rows)} target primes')
    return rows


def labels(rows, w):
    # Reference input generator only; one order-r projection per mark.
    return [(ell, [(r, pow(w, (ell-1)//r, ell)) for r in marks])
            for ell, marks in rows]


def coset_equations(observations):
    out = []
    for ell, parts in observations:
        s = prod(r for r, _ in parts)
        c = (ell-1)//s
        h = 1
        for r, value in parts:
            assert pow(value, r, ell) == 1
            h = (h * pow(value, pow(s//r, -1, r), ell)) % ell
        out.append((ell, c, h))  # every residue in the list satisfies X**c = h
    return out


def recover(bound, observations):
    """Public binomial remainder lattice; no individual logarithms or factorization of bound."""
    equations = coset_equations(observations)
    P = prod(ell for ell, _, _ in equations)
    S = max(c for _, c, _ in equations)
    d = 2*S
    # Exact sufficient unscaled LLL certificate: sqrt(d+1) 2^(d/4) N^d sqrt(P) < P.
    assert (d+1)**2 * 2**d * bound**(4*d) < P**2
    crt = {ell: (P//ell)*pow(P//ell, -1, ell) for ell, _, _ in equations}
    M = IntegerMatrix(d+1, d+1)
    for j in range(d+1):
        lead = prod(ell for ell, c, _ in equations if c > j)
        corrections = [0]*j
        for ell, c, h in equations:
            if j >= c:
                q, rem = divmod(j, c)
                corrections[rem] -= (lead*pow(h, q, ell) % ell)*crt[ell]
        for i, val in enumerate(corrections):
            M[j, i] = (val + P//2) % P - P//2
        M[j, j] = lead
    assert prod(M[j, j] for j in range(d+1)) == prod(ell**c for ell, c, _ in equations)
    LLL.reduction(M, delta=.99, eta=.51, method='proved', float_type='mpfr',
                  precision=2*P.bit_length()+128)
    H = [int(M[0, j]) for j in range(d+1)]
    assert any(H)
    for ell, c, h in equations:
        assert all(sum(H[j]*pow(h, j//c, ell) for j in range(i, d+1, c)) % ell == 0
                   for i in range(c))
    assert (d+1)*sum(v*v for v in H)*bound**(2*d) < P**2
    x = sp.Symbol('x')
    poly = sp.Poly.from_list(H[::-1], x, domain=sp.ZZ)
    return {int(z) for z in poly.ground_roots() if z.is_Integer and 1 < z <= bound}


def degree_check():
    rows = targets()
    powers = (17**3, 23**2, 29)
    N = prod(powers)
    # A missing exponent is never supplied: distinct residues always remain in the coset.
    for w in powers:
        obs = labels(rows, w)
        eqs = coset_equations(obs)
        assert all(c > 1 and h == pow(w, c, ell) for ell, c, h in eqs)
        ell, c, h = eqs[0]
        residues = [v for v in range(1, ell) if pow(v, c, ell) == h]
        assert len(residues) == c and w % ell in residues
        roots = recover(N, obs)
        assert w in roots and all(N % z or z == w for z in roots)
    # r=3 divides e_0 and 9 divides ell-1. The degree-three rows still recover
    # all weighted logs; one column of the answer is identically zero.
    primes = (17, 23, 29)
    exps = (3, 2, 1)
    r = 3
    ts = (7, 13, 19, 31, 37, 43, 61, 67)
    assert any((t-1) % (r*r) == 0 for t in ts)
    def entry(t, v):
        h = pow(int(sp.primitive_root(t)), (t-1)//r, t)
        return {pow(h, i, t): i for i in range(r)}[pow(v, (t-1)//r, t)]
    table = [[entry(t, p) for p in primes] for t in ts]
    assert any(int(sp.Matrix([table[j] for j in ids]).det()) % r
               for ids in combinations(range(len(table)), 3))
    unitrows = [next(v for v in table if v[i]) for i in range(len(primes))]
    # These ratios are exactly what label-by-label relation-zero decisions return.
    cols = [[next(j for j in range(r) if (v[i]-j*unitrows[i][i]) % r == 0)
             for i in range(len(primes))] for v in table]
    sol = [scale for scale in product(range(r), repeat=3) if
           all(sum(a*b for a, b in zip(row, scale)) % r == entry(t, N)
               for t, row in zip(ts, cols))]
    assert len(sol) == 1
    assert all(cols[t][i]*sol[0][i] % r == table[t][i]*exps[i] % r
               for t in range(len(ts)) for i in range(3))
    print(f'CRT: all three prime powers recovered at N={N}; max list size '
          f'{max((ell-1)//prod(marks) for ell, marks in rows)}; weight divisible by 3 checked')


def quad_sign(a, p):
    h = pow(a % p, (p-1)//2, p)
    return -1 if h == p-1 else h


def conic_and_order():
    a, N = 17, 77
    data = (-1, 2, 37, 17)
    code = f'for(i=1,{len(data)},d=Vec({list(data)})[i];K=nfinit(y^2-d);print(nfhilbert(K,{a},{N})))\n'
    gp = run(['gp', '-fq'], input=code, text=True, capture_output=True, check=True)
    assert not gp.stderr.strip(), gp.stderr
    pari = list(map(int, gp.stdout.split()))
    assert len(pari) == len(data)
    # Standard quaternion orders in (a,N) and (1,aN) have exactly the same determinant.
    def trace_det(b, c):
        return prod((2, 2*b, 2*c, -2*b*c))
    assert trace_det(a, N) == trace_det(1, a*N) == -(4*a*N)**2
    for p in (7, 11):
        for b in (a, 1):
            lam = quad_sign(b, p)
            # Normalize the projective points on the special fibre y=1 or (0:0:1).
            points = 1 + sum((x*x-b) % p == 0 for x, z in product(range(p), repeat=2))
            assert points == 1+p*(1+lam)
            v = sum((x*x-b*y*y-1) % p == 0 for x, y in product(range(p), repeat=2))
            assert p*p*v == p*p*(p-lam)  # two free nilpotent coordinates
            chars = [(i, j) for i, j in product(range(p), repeat=2)
                     if (i*i-b)%p == j*j%p == (2*i*j)%p == 0]
            assert len(chars) == 1+lam
    counts = []
    for delta, answer in zip(data, pari):
        # All four quadratic fields are unramified at 7 and 11.
        places = [(p, f) for p in (7, 11) for f in
                  ((1, 1) if quad_sign(delta, p) == 1 else (2,))]
        bad = [p**f for p, f in places if quad_sign(a, p)**f < 0]
        counts.append(len(bad))
        assert (not bad) == (answer == 1) and len(bad)%2 == 0
        s = 1 + 1/(2*N.bit_length())
        def ratio(t):
            return prod((1-q**(1-t))/(1+q**(1-t)) for q in bad)
        assert abs(ratio(2-s)-ratio(s)) < 1e-12
        assert (ratio(s) == 1 if answer == 1 else 0 < ratio(s) <= 1/3)
        # Independent Euler count at s=2: normalized norm-one group orders.
        lhs = prod(Fraction(p**f-1, p**f-quad_sign(a, p)**f) for p, f in places)
        assert lhs == prod(Fraction(q-1, q+1) for q in bad)
        assert abs(float(lhs)-ratio(2)) < 1e-12
    assert counts == [0, 2, 4, 0]
    print(f'quaternion: matching discriminants; PARI agrees on all fields; ramified counts {counts}')


def product_cycles(first, second):
    return [lcm(a, b) for a in first for b in second for _ in range(gcd(a, b))]


def finite_log_zeta(cycles, p, s):
    return -sum(log1p(-p**(-s*f)) for f in cycles)


def root_ratio():
    x = sp.Symbol('x')
    cubic = x**3+x**2-2*x-1  # real cubic subfield of Q(zeta_7)
    count = 0
    for e, f in ((1, 1), (2, 1), (1, 3)):
        N = 13**e*17**f
        n = N.bit_length()
        for u, torsor, want in ((2, cubic, True), (3, cubic, False),
                                (2, x*x-4, True), (2, x*x-5, False)):
            d = int(sp.degree(torsor, x))
            A = x*x-u
            # Translate one factor to enforce the discriminant promise. Root bits are unchanged.
            for shift in range(13):
                T = torsor.subs(x, x+shift)
                if gcd(int(sp.discriminant(A*T, x)), N) == 1:
                    break
            else:
                raise AssertionError('no admissible translate')
            coeff = tuple(map(int, sp.Poly(A*T, x).all_coeffs()))
            def has_root(m):
                for j in range(m):
                    value = 0
                    for c in coeff:
                        value = (value*j + c) % m
                    if value == 0:
                        return True
                return False
            assert (has_root(13**e) and has_root(17**f)) == want
            s = 1/n
            value = 0.
            for p in (13, 17):
                def cycles(poly):
                    return [int(v.degree()) for v, mult in sp.Poly(poly, x, modulus=p).factor_list()[1]
                            for _ in range(mult)]
                ca, ct = cycles(A), cycles(T)
                assert len(set(ca)) == len(set(ct)) == 1
                value += (d*finite_log_zeta(ca, p, s) + 2*finite_log_zeta(ct, p, s)
                          - 2*d*finite_log_zeta([1], p, s)
                          - finite_log_zeta(product_cycles(ca, ct), p, s))
            z = exp(value)
            assert (abs(z-1) < 1e-12 if want else z <= exp(-d))
            count += 1
    print(f'congruence zeta: {count} separated dense polynomial fixtures, including prime powers')


if __name__ == '__main__':
    gp_version = run(['gp', '--version-short'], capture_output=True, text=True, check=True).stdout.strip()
    print(f'Python {python_version()}, fpylll {fpylll.__version__}, SymPy {sp.__version__}, PARI {gp_version}')
    degree_check()
    conic_and_order()
    root_ratio()
    print('all checks passed')
