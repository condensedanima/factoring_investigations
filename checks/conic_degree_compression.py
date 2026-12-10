"""Run: python3 checks/conic_degree_compression.py (stdlib and PARI/GP).

Fixed seeds. The global Hilbert symbols below are actual PARI decisions. The
larger adaptive fixture instead implements a factored local reference oracle;
the column decoder gets bits, public units, conductor rows and aggregates,
not the factorization. The finite conductor band tests partial characters,
not the asymptotic AGP estimate. Expected final line: all checks passed.
"""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb, gcd, isqrt, prod
from platform import python_version
from random import Random
from subprocess import run


def prime(x):
    return x >= 2 and all(x % d for d in range(2, isqrt(x) + 1))


def sign(x, p):
    assert x % p
    return pow(x, (p - 1) // 2, p) != 1  # 1 = nonsquare


def unit(rng, n):
    while True:
        a = rng.randrange(1, n)
        if gcd(a, n) == 1:
            return a


def crt(a, m, b, n):
    return a + m * ((b-a) * pow(m, -1, n) % n)


def qi_mul(x, y, p):
    a, b = x
    c, d = y
    return ((a*c-b*d) % p, (a*d+b*c) % p)


def qi_pow(x, n, p):
    z = (1, 0)
    while n:
        if n & 1:
            z = qi_mul(z, x, p)
        x = qi_mul(x, x, p)
        n //= 2
    return z


def quartic_translation(a, b, p):
    """Actual Kummer orbit symbol for v=a+ib, all units, including p=3 mod 4."""
    if p % 4 == 1:
        i = next(t for t in range(1, p) if t*t % p == p-1)
        u = (a+b*i)*pow((a-b*i) % p, 3, p) % p
        return [pow(i, j, p) for j in range(4)].index(pow(u, (p-1)//4, p))
    z = qi_pow((a, b), (p*p-1)//4, p)
    return [qi_pow((0, 1), j, p) for j in range(4)].index(z)


def global_controls():
    seeds = []
    hist = []
    for p, want in ((3, 1), (7, 2), (13, 0), (17, 3)):
        counts = Counter()
        keep = None
        for a, b in product(range(p), repeat=2):
            if (a*a+b*b) % p == 0:
                continue
            j = quartic_translation(a, b, p)
            counts[j] += 1
            if keep is None and j == want and a*b % p:
                keep = (a, b)
        assert len(counts) == 4 and len(set(counts.values())) == 1
        assert keep is not None
        hist.append(counts[0])
        seeds.append((p, *keep))
    a = b = 0
    modulus = 1
    for p, av, bv in seeds:
        a = crt(a, modulus, av, p)
        b = crt(b, modulus, bv, p)
        modulus *= p
    t = a*a+b*b
    f = f'x^4-4*{t}*x^2+4*{t}*{b}^2'
    # This polynomial is the invariant generator Y+gamma(Y) of the dyadic
    # descent. At 3 the Frobenius is a 4-cycle, forcing a global field.
    gp = [f'P={f}; print("group ",polgalois(P)[1])']
    for p, *_ in seeds:
        gp.append(f'print("cyc{p} ",getlocal(P,{p}))')
    gp.insert(0, 'getlocal(P,p)={my(v=factormod(P,p)[,1]);Vec(vecsort(vector(#v,i,poldegree(v[i]))))}')
    gp += ['F=polcyclo(5); K=nfinit(F)',
           'test(A,D)={my(E=if(D==1,K,nfinit(polcompositum(F,x^2-D)[1])));nfhilbert(E,2,A)}']
    expected = {'group': '4', 'cyc3': '[4]', 'cyc7': '[2, 2]',
                'cyc13': '[1, 1, 1, 1]', 'cyc17': '[4]'}
    for name, A, signs in (('collision', 11**3*61**5*7, (-1, -1, -1)),
                           ('single', 11**3*7*13, (-1, 1, -1)),
                           ('empty', 7*13*19, (1, 1, 1))):
        # D=-1; sqrt(D) tests +, sqrt(2D) tests -. F already kills nuisance at 2.
        for i, (delta, val) in enumerate(zip((1, -1, -2), signs)):
            gp.append(f'print("{name}{i} ",test({A},{delta}))')
            expected[name+str(i)] = str(val)
    # B^2 has valuations 2,4,6 at 11,61,31. At scale 2 beta=+/-B.
    B = 11*61**2*31**3
    gp += [f'B={B}', 'print("baseline ",nfhilbert(K,2,B^2))']
    expected['baseline'] = '1'
    for slot, ans in ((2, -1), (3, -1), (67, 1)):
        for s in (1, -1):
            key = f'm2_{slot}_{s}'
            gp.append(f'print("{key} ",nfhilbert(K,{slot},{s}*B))')
            expected[key] = str(ans)
    # At scale 4, c=1 or 4, beta=61*31*sqrt(+/-sqrt(c)*341).
    # 67 is square at 11,31 and nonsquare at 61. F has local degree 4
    # at both 2 and 67, killing nuisance even after the intermediate quadratic.
    gp.append('m4(d)={my(v=polcompositum(F,x^2-d,1)[1]);nfhilbert(nfinit(v[1]),67,61*31*v[3])}')
    for d, ans in ((341, -1), (-341, -1), (682, 1), (-682, 1)):
        gp.append(f'print("m4_{d} ",m4({d}))')
        expected['m4_'+str(d)] = str(ans)
    # This time there really is nuisance ramification. At A=25, a0=129
    # is square at 5; the raw rational symbol (129,5) is negative at 3,43.
    # The cleanup u=0 mod a0, 1 mod 25 splits those places, but for a0=17
    # it preserves the genuine negative symbol at 5.
    gp += ['print("raw3 ",hilbert(129,5,3))', 'print("raw43 ",hilbert(129,5,43))']
    expected.update(raw3='-1', raw43='-1')
    for a0, u, ans in ((129,2451,1), (17,51,-1)):
        assert a0 % 8 == 1 and u % a0 == 0 and u % 25 == 1
        for beta in (5,-5):
            S = beta + u*(1-beta)
            gp.append(f'print("clean{a0}_{beta} ",nfhilbert(nfinit(x^2-({S})),{a0},{beta}))')
            expected[f'clean{a0}_{beta}'] = str(ans)
    res = run(['gp', '-fq'], input=';\n'.join(gp)+';\n', text=True, capture_output=True, check=True)
    assert not res.stderr.strip(), res.stderr
    got = dict(line.split(' ', 1) for line in res.stdout.splitlines())
    assert got == expected, (got, expected)
    print(f'C4 Kummer symbol: {hist} seeds per translation at 3,7,13,17; '
          f'global group order 4; {len(expected)-5} PARI Hilbert decisions')


def bitmap_solution(words, rhs, width, rng):
    """Uniform random solution (unknown bits on nonpivot coordinates are free)."""
    base = {}
    for w, bit in zip(words, rhs):
        while w:
            i = (w & -w).bit_length()-1
            if i not in base:
                base[i] = (w, bit)
                break
            v, c = base[i]
            w, bit = w ^ v, bit ^ c
        else:
            assert not bit, 'inconsistent fingerprints'
    x = rng.getrandbits(width)
    for i in sorted(base, reverse=True):
        w, bit = base[i]
        x ^= (((w & x).bit_count() % 2) ^ bit) << i
    assert all((w & x).bit_count() % 2 == b for w, b in zip(words, rhs))
    return x


def choose_slot(A, units, words, rhs, rng):
    x = bitmap_solution(words, rhs, len(units), rng)
    return prod(v for j, v in enumerate(units) if x >> j & 1) % A


class Reference:
    """Factored test instrument. Every call considers *all* primes, including earlier layers."""
    def __init__(self, primes, exps, rng):
        self.ps, self.es, self.rng = primes, exps, rng
        self.A = prod(p**e for p, e in zip(primes, exps))

    def field(self, D):
        return tuple(self.rng.randrange(D) for _ in self.ps)

    def visible(self, F, a, m, cs):
        ans = []
        for i, (p, e) in enumerate(zip(self.ps, self.es)):
            d = e & -e
            if F[i] or not sign(a, p) or m < d:
                continue
            unitpart = self.A // p**e
            if any(pow(c*unitpart, (p-1)//gcd(d, p-1), p) == 1 for c in cs):
                ans.append(i)
        return ans

    def bit(self, mask, selector=1, relation=None):
        for i in mask:
            if sign(selector, self.ps[i]):
                continue
            if relation is not None:
                r, row = relation
                if row[i] % r:
                    continue  # one Frobenius orbit; the deck norm sign is even
                signs = self.rng.getrandbits(r)
                if signs in (0, (1 << r)-1):
                    continue  # split r-cycle: no adjacent unequal signs
            return True
        return False


def discover(ref, rng):
    A = ref.A
    width, tags = 18, 8
    U = [unit(rng, A) for _ in range(width)]
    # The fixture primes exceed 4. Thus B is a public upper bound on sum e.
    B = (A.bit_length()+1)//2
    known = {}
    m = 1
    while m <= B:
        D = max(2, 1 << ((B+m-1)//m-1).bit_length())
        old = list(known)
        for _ in range(14*D+25):
            a = choose_slot(A, U, old, [0]*len(old), rng)
            cs = [unit(rng, A) for _ in range(6*m+4)]
            mask = ref.visible(ref.field(D), a, m, cs)
            if not ref.bit(mask):
                continue
            bits = []
            for j, u in enumerate(U):
                plus = ref.bit(mask, u)
                minus = ref.bit(mask, a*u)
                if j < tags and plus and minus:
                    break
                assert plus != minus  # names separate on this seeded fixture
                bits.append(minus)
            if len(bits) == width:
                w = sum(int(b) << j for j, b in enumerate(bits))
                assert w not in known or known[w] == m
                known[w] = m
        assert m*D <= 2*B
        m *= 2
    return U, known


def rlog(t, r, x):
    xi = next(v for u in range(2, t) if (v := pow(u, (t-1)//r, t)) != 1)
    return [pow(xi, j, t) for j in range(r)].index(pow(x, (t-1)//r, t))


def solve(rows, rhs, r):
    a = [list(v)+[b] for v, b in zip(rows, rhs)]
    k = len(rows[0])
    for j in range(k):
        i = next(i for i in range(j, len(a)) if a[i][j] % r)
        a[j], a[i] = a[i], a[j]
        inv = pow(a[j][j], -1, r)
        a[j] = [x*inv % r for x in a[j]]
        for i in range(len(a)):
            if i != j:
                c = a[i][j]
                a[i] = [(x-c*y) % r for x, y in zip(a[i], a[j])]
    assert not any(any(v) for v in a[k:])
    return [v[-1] for v in a[:k]]


def arithmetic_fixture(ps, es, seed):
    rng = Random(seed)
    ref = Reference(ps, es, rng)
    U, names = discover(ref, rng)
    actual = {sum(int(sign(u, p)) << j for j, u in enumerate(U)): (p, e) for p, e in zip(ps, es)}
    assert set(names) == set(actual) and len(actual) == len(ps)
    assert all(d == (actual[w][1] & -actual[w][1]) for w, d in names.items())
    masks = []
    for w, m in names.items():
        a = choose_slot(ref.A, U, names, [int(x == w) for x in names], rng)
        cs = [unit(rng, ref.A) for _ in range(16*m+8)]
        mask = ref.visible((0,)*len(ps), a, m, cs)
        assert len(mask) == 1
        masks.append(mask)
    targets = (151, 181, 211)
    powers = [actual[w][0]**actual[w][1] for w in names]
    observations = {t: [dict() for _ in names] for t in targets}
    for r in (3, 5):
        pool = [t for t in range(7, 212) if prime(t) and t not in ps and (t-1) % r == 0]
        table = [[rlog(t, r, p) for p in ps] for t in pool]  # instrument's private translations
        y = [rlog(t, r, ref.A) for t in pool]  # public
        if es == (2, 6, 4, 1):
            assert any((v[-1]-b) % r for v, b in zip(table, y))  # odd-only aggregate is wrong
        def zero(mask, row):
            return any(ref.bit(mask, relation=(r, row)) for _ in range(18))
        cols = []
        for mask in masks:
            pivot = next(v for v in table if not zero(mask, v))
            col = []
            for v in table:
                js = [j for j in range(r) if zero(mask, [(b-j*c) % r for b, c in zip(v, pivot)])]
                assert len(js) == 1
                col.append(js[0])
            cols.append(col)
        scales = solve(list(zip(*cols)), y, r)
        for j, t in enumerate(pool):
            for i, W in enumerate(powers):
                value = cols[i][j]*scales[i] % r
                assert value == rlog(t, r, W)
                if t in targets:
                    xi = next(z for u in range(2, t) if (z := pow(u, (t-1)//r, t)) != 1)
                    observations[t][i][r] = pow(xi, value, t)
    for t, per_prime in observations.items():
        c = (t-1)//15
        for obs, W in zip(per_prime, powers):
            h = prod(pow(v, pow(15//r, -1, r), t) for r, v in obs.items()) % t
            possible = [x for x in range(1, t) if pow(x, c, t) == h]
            assert len(possible) == c > 1 and W % t in possible
    print(f'layers: e={es}, m={tuple(names[w] for w in actual)}; '
          f'weighted degree-3/5 logs and three partial target cosets correct')


def fixed_conic_support():
    ps = (7, 11, 13, 31)
    A = 7**3*11*13*31**5
    # Actual CRT representatives for all sixteen local character words.
    bank = []
    for bits in product((0,1), repeat=len(ps)):
        x, mod = 0, 1
        for p, bit in zip(ps,bits):
            v = next(t for t in range(1,p) if sign(t,p) == bit)
            x, mod = crt(x,mod,v,p), mod*p
        bank.append(x)
    a, = [x for x in bank if all(sign(x,p) for p in ps)]
    def nonsplit(*rad):
        # Exact local decision for this *one* rational (a,A) after cleanup.
        return any(sign(a,p) and all(not sign(v,p) for v in rad) for p in ps)
    labels = {}
    for v in bank:
        if not nonsplit(v):
            continue
        signs = [(nonsplit(v,z), nonsplit(v,a*z)) for z in bank]
        if any(plus and minus for plus,minus in signs):
            continue
        labels[tuple(minus for _,minus in signs)] = v
    assert len(labels) == len(ps) and gcd(A,a) == 1
    for p in ps:
        V = labels[tuple(sign(z,p) for z in bank)]
        assert [q for q in ps if not sign(V,q)] == [p]
    print('one fixed rational conic: four names from all 16 quadratic selectors')


def cycles(g):
    unseen = set(range(len(g)))
    lens = []
    while unseen:
        x, n = next(iter(unseen)), 0
        while x in unseen:
            unseen.remove(x)
            x, n = g[x], n+1
        lens.append(n)
    return lens


def burnside():
    def count(G):
        D = len(G[0]); cs = [cycles(g) for g in G]
        fix = [c.count(1) for c in cs]
        fp = Fraction(sum(x > 0 for x in fix), len(G))
        odd = Fraction(sum(any(f % 2 for f in c) for c in cs), len(G))
        assert sum(fix) == len(G) and Fraction(1, D) <= fp <= 1-Fraction(1, D)
        assert odd >= fp and (D % 2 == 0 or odd == 1)
        return fp, odd
    C8 = [tuple((i+j)%8 for i in range(8)) for j in range(8)]
    S4 = list(permutations(range(4)))
    A4 = [g for g in S4 if (4-len(cycles(g))) % 2 == 0]
    affine = [tuple((a*x+b)%5 for x in range(5)) for a in range(1,5) for b in range(5)]
    counts = [count(G) for G in (C8, S4, A4, affine)]
    assert counts == [(Fraction(1,8), Fraction(1,8)), (Fraction(5,8), Fraction(5,8)),
                      (Fraction(3,4), Fraction(3,4)), (Fraction(4,5), 1)]
    D, k = 4, 5
    tuples = product(range(D), repeat=k)
    assert sum(t.count(0) == 1 for t in tuples) == k*(D-1)**(k-1)
    special = (5, 3, 7, 11, 19, 23, 31, 43, 47, 59)
    assert sum(p % 4 == 1 for p in special) == 1  # fixed quadratic, correlated input
    print('fixed/odd densities: C8=1/8,1/8; S4=5/8,5/8; A4=3/4,3/4; AGL(1,5)=4/5,1')


def quadring_mul(x, y, d, p):
    a, b = x; c, e = y
    return ((a*c+d*b*e)%p, (a*e+b*c)%p)


def low_degrees():
    nc = nq = 0
    for p in (5, 7, 11, 13):
        for b, c in product(range(p), repeat=2):
            d = (c*c-b**3) % p
            if not d:
                continue
            has_root = any((x**3-3*b*x-2*c) % p == 0 for x in range(p))
            if not b:
                cube = (2*c % p) in {x**3 % p for x in range(p)}
            else:
                norm_inv = pow(b**3, -1, p)
                w = ((c*c+d)*norm_inv % p, 2*c*norm_inv % p)
                cube = any(quadring_mul(quadring_mul(v, v, d, p), v, d, p) == w
                           for v in product(range(p), repeat=2) if (v[0]**2-d*v[1]**2)%p == 1)
            assert has_root == cube
            nc += 1
    types = set()
    for p in (5, 7):
        for P, Q, R in product(range(p), repeat=3):
            if not Q:
                continue
            A, B, C = 2*P % p, (P*P-4*R) % p, -Q*Q % p
            disc = A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C
            if not disc % p:
                continue
            types.add(sum((x**3+A*x*x+B*x+C) % p == 0 for x in range(p)))
            # Y^3=-A Y^2-B Y-C and Y^4=(A²-B)Y²+(AB-C)Y+AC.
            square = any((a*a-2*b*c*C+c*c*A*C) % p == 0 and
                         (2*a*b-2*b*c*B+c*c*(A*B-C)) % p == 1 and
                         (b*b+2*a*c-2*b*c*A+c*c*(A*A-B)) % p == 0
                         for a, b, c in product(range(p), repeat=3))
            root = any((x**4+P*x*x+Q*x+R)%p == 0 for x in range(p))
            assert square == root
            nq += 1
    assert types == {0,1,3}
    def cube2(p): return any(x**3 % p == 2 for x in range(p))
    h = [p for p in range(5, 300) if prime(p) and p % 12 == 1]
    a, b = next(p for p in h if cube2(p)), next(p for p in h if not cube2(p))
    # Repeated composite moduli: independent direct polynomial search, not an oracle implementation.
    for n, pol in ((5**2*7, lambda x: x**3-2), (5*7**2, lambda x: x**3+2*x+1),
                   (7**2*5, lambda x: x**4+2*x+1), (5**2*7, lambda x: x**4+x+2)):
        for p in (5,7):
            roots = [x for x in range(p) if pol(x)%p == 0]
            # Simple-root fixtures only. For integer polynomials this difference is f'(x) mod p.
            assert all((pol(x+p)-pol(x))//p % p for x in roots)
        assert any(pol(x)%n == 0 for x in range(n)) == all(any(pol(x)%p == 0 for x in range(p)) for p in (5,7))
    print(f'low degrees: {nc} cubics, {nq} quartics, all three cubic-resolvent types; '
          f'X^3-2 has a root at {a} but not {b} (both 1 mod 12)')


def weighted_control():
    # Heavy-layer decoder: 48 tuples of shared orientations, not a guess per
    # target. Every residue list is non-singleton. Only the instrument knows p.
    p, modulus, H, T = 83, 83**4*89**2, 91, 20
    marks = (3, 5, 7)
    rows = []
    for ell in range(9,81):
        if not prime(ell):
            continue
        parts = [r for r in marks if (ell-1) % r == 0]
        s = prod(parts)
        a = (ell-1)//s
        if a <= T:
            rows.append((ell, parts, s, a, T//a))
    ref = {r: next(v for ell, rr, *_ in rows if r in rr and (v := rlog(ell, r, p))) for r in marks}
    normalized = {(ell, r): rlog(ell,r,p)*pow(ref[r],-1,r) % r for ell, rr, *_ in rows for r in rr}
    P = prod(ell**mu for ell, _, _, _, mu in rows)
    det = prod(ell**(a*mu*(mu+1)//2) for ell, _, _, a, mu in rows)
    b = [prod(ell**max(0, mu-j//a) for ell, _, _, a, mu in rows) for j in range(T+1)]
    assert min(a for _, _, _, a, _ in rows) > 1 and prod(b) == det
    assert ((T+1)**(2*(T+1))*H**(4*T*(T+1))*2**(T*(T+1))*det**4 < P**(4*(T+1)))
    tape = []
    for guesses in product(*(range(1,r) for r in marks)):
        scale = dict(zip(marks, guesses))
        matrix = [[0]*(T+1) for _ in b]
        for j, lead in enumerate(b):
            matrix[j][j] = lead
        for ell, rr, s, a, mu in rows:
            q = ell**mu
            idempotent = (P//q)*pow(P//q,-1,q)
            h = 1
            for r in rr:
                xi = next(z for u in range(2,ell) if (z := pow(u, (ell-1)//r,ell)) != 1)
                value = pow(xi,normalized[ell,r]*scale[r] % r,ell)
                h = h * pow(value,pow(s//r,-1,r),ell) % ell
            for j, lead in enumerate(b):
                n, v = divmod(j,a)
                for k in range(n):
                    coeff = lead*comb(n,k)*pow(-h,n-k,q) % q
                    matrix[j][v+a*k] += idempotent*coeff
        for j in range(T+1):
            for i in range(j):
                matrix[j][i] = (matrix[j][i]+P//2) % P-P//2
        M = '['+';'.join(','.join(map(str,row)) for row in matrix)+']'
        tape.append(f'M=({M})~;print(Vec(M*qflll(M)[,1]));')
    res = run(['gp','-fq'], input='\n'.join(tape)+'\n', capture_output=True, text=True, check=True)
    assert not res.stderr.strip(), res.stderr
    factors = set()
    lines = res.stdout.splitlines()
    assert len(lines) == len(tape) == 48
    for line in lines:
        coeff = [int(x) for x in line.strip('[]').split(',')]
        assert len(coeff) == T+1 and any(coeff)
        assert (T+1)*H**(2*T)*sum(x*x for x in coeff) < P**2
        # Finite independent integer-root check; theorem uses rational factorization.
        factors.update(x for x in range(2,H+1) if modulus % x == 0 and prime(x)
                       and sum(v*x**j for j,v in enumerate(coeff)) == 0)
    assert p in factors
    print(f'weighted jets: 48 orientation tuples, rank {T+1}, multis {sorted({mu for *_,mu in rows})}; '
          f'certified prime divisors {sorted(factors)}')


if __name__ == '__main__':
    version = run(['gp', '--version-short'], capture_output=True, text=True, check=True).stdout.strip()
    print(f'Python {python_version()}, PARI {version}')
    global_controls()
    for es, seed in (((1,5,3,1), 72), ((2,6,4,1), 412), ((2,4,6,2), 863)):
        arithmetic_fixture((11,31,61,7), es, seed)
    arithmetic_fixture((11,), (4,), 101)
    fixed_conic_support()
    burnside()
    low_degrees()
    weighted_control()
    print('all checks passed')
