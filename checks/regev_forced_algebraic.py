"""Exact finite checks for log/2026-12-04-regev-forced-algebraic.md.
Run: python3 checks/regev_forced_algebraic.py

Six arithmetic probes; none uses a factorization of N to select data.
  1. REVERSAL at exponent 1: bases that are residues of designed smooth
     rationals give a rank gain equal to dim R; the word is 1 mod every N.
  2. RING: one known norm representation N | x^2+D y^2 forces r^2 = -D;
     squaring returns the same root; a second representation splits;
     the Euclidean gcd in Z[i] or Z[sqrt(-2)] has norm N (same class).
     Fermat number F_5 = 65536^2+1 is the infinite-class illustration.
  3. DESCENT ON ROUGH COFACTORS: the forced smooth cell restates its own
     lift row (kernel = the definition of the cell).
  4. WIDTH CENSUS: classes with denominator <= W and Y-smooth numerator,
     against the bound 2 W Psi(N, Y) and against unrestricted convergents.
  5. REVERSAL inside the pooled schedule (needs SymPy via pooled_regev_rank):
     designed lifts are not convergents of a^(2^n); kernel words whose tag
     lies in span{(1,1,1)} are the T1 tautology.
  6. Evaluation of those kernel words at the actual K.
Sections 1-4 use the CPython standard library only.
"""
from fractions import Fraction
from math import gcd, isqrt, prod
from sys import version

PRIMES = []


def sieve(n):
    global PRIMES
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\0\0"
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i:: i] = bytearray(len(s[i * i:: i]))
    PRIMES = [i for i in range(n + 1) if s[i]]


def factor_small(m, bound):
    """Return (exponent dict over primes <= bound, cofactor)."""
    f = {}
    for p in PRIMES:
        if p > bound:
            break
        while m % p == 0:
            f[p] = f.get(p, 0) + 1
            m //= p
    return f, m


def rank_rows(rows):
    rows = [list(r) for r in rows]
    rk = 0
    for c in range(len(rows[0])):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                a, b = Fraction(rows[i][c], rows[rk][c]), rows[rk]
                rows[i] = [x - a * y for x, y in zip(rows[i], b)]
        rk += 1
        if rk == len(rows):
            break
    return rk


def bezout(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = bezout(b, a % b)
    return g, y, x - (a // b) * y


def inverse(a, m):
    g, x, _ = bezout(a % m, m)
    assert g == 1
    return x % m


# ---------------------------------------------------------------- 1. reversal
def reversal():
    print("== 1. reversal of base choice ==")
    # designed smooth rationals with an exact rational relation
    U, V, W = 2 * 3, 5 * 7, 11 * 13
    L = [Fraction(U, V), Fraction(V, W), Fraction(W, U)]
    assert L[0] * L[1] * L[2] == 1
    for N in (101 * 103, 263 * 419):
        bases = [(l.numerator * inverse(l.denominator, N)) % N for l in L]
        # pooled level 0: each base has ONE designed lift; valuation rows
        vals = sorted({p for l in L for p in (2, 3, 5, 7, 11, 13)})
        rows = [[0] * len(L) for _ in vals]
        for j, l in enumerate(L):
            f, c = factor_small(l.numerator, 100)
            assert c == 1
            g, c = factor_small(l.denominator, 100)
            assert c == 1
            for p, e in f.items():
                rows[vals.index(p)][j] += e
            for p, e in g.items():
                rows[vals.index(p)][j] -= e
        tag = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        rv, rvj = rank_rows(rows), rank_rows(rows + tag)
        # modular exponent word of the kernel vector
        w = [1, 1, 1]
        word = 1
        for b, e in zip(bases, w):
            word = word * pow(b, e, N) % N
        print(f"N={N} rankV={rv} rank[V;J]={rvj} gain={rvj - rv} "
              f"prod bases^w mod N={word} (1 for every N: tautology)")
    print("integer relation lattice R = {(w): prod L_i^w_i = +-1} has dim 1;"
          " the gain equals dim R.")


# -------------------------------------------------------------------- 2. ring
def gauss_reduce(a, b, D):
    """Euclidean gcd in Z[sqrt(-D)], D in {1,2} (norm-Euclidean)."""
    def norm(z):
        return z[0] * z[0] + D * z[1] * z[1]

    x, y = a, b
    for _ in range(4 * norm(a).bit_length() + 100):
        if norm(y) == 0:
            return x
        n = norm(y)
        q = (round(Fraction(x[0] * y[0] + D * x[1] * y[1], n)),
             round(Fraction(x[1] * y[0] - x[0] * y[1], n)))
        x, y = y, (x[0] - q[0] * y[0] + D * q[1] * y[1],
                   x[1] - q[0] * y[1] - q[1] * y[0])
    raise AssertionError("no termination")


def ring():
    print("== 2. algebraic ring ==")
    for D in (1, 2):
        # N = product of two split primes; representation obtained from the
        # prime factorization ONLY to manufacture the input class; the
        # algorithm below uses N, x, y and nothing else.
        ps = [p for p in PRIMES if p > 200 and pow(-D, (p - 1) // 2, p) == 1][:2]
        p, q = ps
        N = p * q
        # find x, y with x^2 + D y^2 = N (exists for these D by theory)
        rep = None
        for y in range(1, isqrt(N // D) + 1):
            t = N - D * y * y
            x = isqrt(t)
            if x * x == t:
                rep = (x, y)
                break
        assert rep, (D, N)
        x, y = rep
        r = x * inverse(y, N) % N
        assert (r * r + D) % N == 0
        # (a) squaring composition returns the same root
        x2, y2 = x * x - D * y * y, 2 * x * y
        r2 = x2 * inverse(y2, N) % N
        # (b) a second representation of a multiple of N, by brute search
        second = None
        for k in range(1, 60):
            for v in range(1, 400):
                t = k * N - D * v * v
                u = isqrt(t)
                if t > 0 and u * u == t and gcd(u * v, N) == 1:
                    s = u * inverse(v, N) % N
                    if s != r % N and s != (-r) % N:
                        second = (u, v, s, k)
                        break
            if second:
                break
        assert second, (D, N)
        u, v, s, k = second
        # (c) Brahmagupta composition (x+ys)(u+vs): coordinates
        c0, c1 = x * u - D * y * v, x * v + y * u
        g0, g1 = gcd(c0, N), gcd(c1, N)
        gs = gcd((r - s) % N, N)
        # (d) independent root: Euclidean algorithm on (N, r + s)
        z = gauss_reduce((N, 0), (r, 1), D)
        nz = z[0] * z[0] + D * z[1] * z[1]
        print(f"D={D} N={N} (x,y)=({x},{y}) r={r}; second k={k} (u,v)=({u},{v}) "
              f"s={s}; sqrt-composition root==r: {r2 == r}; "
              f"gcd(N,r-s)={gs}; composite coords gcds=({g0},{g1}); "
              f"Euclidean gcd norm={nz} (factors {sorted((p, q))})")
    # (e) the forced class on N = m^2 + 1: Fermat number F_5
    m = 65536
    Nf = m * m + 1
    rf = m % Nf
    second = None
    for v in range(2, isqrt(Nf // 2) + 1):
        t = Nf - v * v
        u = isqrt(t)
        if u * u == t:
            second = (u, v)
            break
    u, v = second
    sf = u * inverse(v, Nf) % Nf
    zf = gauss_reduce((Nf, 0), (rf, 1), 1)
    nzf = zf[0] * zf[0] + zf[1] * zf[1]
    print(f"N=m^2+1 with m={m}: forced root r=m, r^2+1=0 mod N holds: "
          f"{(rf * rf + 1) % Nf == 0}; other class (u,v)=({u},{v}); "
          f"gcd(N,r-s)={gcd((rf - sf) % Nf, Nf)}, gcd(N,r+s)="
          f"{gcd((rf + sf) % Nf, Nf)}; Euclidean gcd(N, r+i) norm={nzf} "
          f"(= N: same class)")


# ------------------------------------------------------------------- 3. descent
def convergents(z, N):
    """Convergents h/k of z/N with 1 <= k < N: (A, B) = (k z - h N, k)."""
    out = []
    hm, km, h, k = 1, 0, 0, 1
    a, b = N, z  # the partial quotient a0 = 0 has already been consumed
    while True:
        if 0 < k < N:
            A = k * z - h * N
            assert abs(A) * k <= N and z * k % N == A % N
            out.append((A, k))
        if b == 0 or k >= N:
            break
        q = a // b
        h, k, hm, km = q * h + hm, q * k + km, h, k
        a, b = b, a - b * q
    return out


def descent():
    print("== 3. descent on rough cofactors ==")
    for (p, q, a) in ((263, 419, 12068831), (101, 103, 2), (7, 11, 2),
                      (1543, 1031, 42883069)):
        N = p * q
        Y = 50
        z = pow(a, 2 ** N.bit_length(), N)
        found = None
        for A, B in convergents(z, N):
            fa, ra = factor_small(abs(A), Y)
            fb, rb = factor_small(B, Y)
            if ra > 1 and rb > 1 and gcd(ra, rb) == 1:
                found = (A, B, fa, fb, ra, rb)
                break
        if not found:
            print(f"N={N} a={a}: no lift with two coprime rough cofactors at Y={Y}")
            continue
        A, B, fa, fb, ra, rb = found
        s, s2 = abs(A) // ra, B // rb
        cell = z * rb % N * inverse(ra, N) % N
        assert cell == s * inverse(s2, N) % N
        # four block columns: lift L of z, forced smooth cell C = s/s',
        # and the two public rough integers ra, rb. Rows are signed block
        # valuations; small primes <= Y are individual blocks.
        blocks = sorted(set(fa) | set(fb)) + [ra, rb]

        def val(fnum, fden):
            r = [0] * len(blocks)
            for k, v in fnum.items():
                r[blocks.index(k)] += v
            for k, v in fden.items():
                r[blocks.index(k)] -= v
            return r

        colL = val(fa, fb)
        colC = val(fa, fb)
        colRa = [0] * len(blocks)
        colRa[blocks.index(ra)] = 1
        colRb = [0] * len(blocks)
        colRb[blocks.index(rb)] = 1
        # L = s*ra/(s'*rb), C = s/s': so L - C - ra + rb = 0 in valuations
        colL[blocks.index(ra)] += 1
        colL[blocks.index(rb)] -= 1
        cols = [colL, colC, colRa, colRb]
        rowsT = [[cols[c][r] for c in range(4)] for r in range(len(blocks))]
        rk = rank_rows(rowsT)
        w = [1, -1, -1, 1]
        assert all(sum(w[c] * cols[c][r] for c in range(4)) == 0
                   for r in range(len(blocks)))
        print(f"N={N} a={a} lift |A|={abs(A)} B={B} smooth s={s} s'={s2} "
              f"rough ra={ra} rb={rb}; block rank of [L,C,ra,rb]={rk}, "
              f"nullity {4 - rk}; kernel word (1,-1,-1,1) is the definition "
              f"C=z*rb/ra; exponent of a after substitution: 0")


# -------------------------------------------------------------------- 4. width
def psi(x, Y):
    """# of Y-smooth integers in [1,x] (direct count)."""
    return sum(1 for m in range(1, x + 1) if factor_small(m, Y)[1] == 1)


def width():
    print("== 4. restricted denominator widths ==")
    for (p, q, Y, W) in ((101, 103, 7, 1), (101, 103, 7, 4), (101, 103, 13, 4),
                         (263, 419, 13, 1), (263, 419, 13, 6)):
        N = p * q
        units = (p - 1) * (q - 1)
        ok = set()
        for B in range(1, W + 1):
            for A in range(1, N // B + 1):
                if factor_small(A, Y)[1] == 1 and gcd(B, N) == 1:
                    z = A * inverse(B, N) % N
                    if gcd(z, N) == 1:
                        ok.add(z)
                        ok.add((-z) % N)
        both = set()
        for z0 in range(1, N):
            if gcd(z0, N) != 1:
                continue
            for A, B in convergents(z0, N):
                if factor_small(abs(A), Y)[1] == 1 and factor_small(B, Y)[1] == 1:
                    both.add(z0)
                    break
        bound = 2 * W * psi(N, Y)
        print(f"N={N} Y={Y} W={W}: width-restricted classes {len(ok)}/{units} "
              f"= {len(ok) / units:.4f}; bound 2W*Psi(N,Y)={bound} "
              f"({bound / N:.2f} N); unrestricted two-sided smooth lifts "
              f"{len(both)}/{units} = {len(both) / units:.4f}")



# ------------------------------------------------- 5. reversal inside the pooled test
def reversal_pooled():
    print("== 5. reversal bases inside the pooled rank test ==")
    import os
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import pooled_regev_rank as pr
    print("SymPy", pr.sympy.__version__)
    L = [Fraction(6, 35), Fraction(35, 143), Fraction(143, 6)]
    for name, N, primecf in (("b8", 110197, "96/77/43/3"), ("b10", 1590833, "110/109/22/1")):
        bases = [l.numerator * pow(l.denominator, -1, N) % N for l in L]
        assert prod(bases) % N == 1
        res = pr.analyze("reversal-" + name, N, bases, 3)
        if res is None:
            continue
        cells, cols, V = res
        designed = [h for h, c in enumerate(cols)
                    if c.j == 0 and Fraction(c.A, c.B) in L]
        # the bases themselves with their designed lifts, appended as cells
        extra = [pr.Lift(i, 0, 0, l.numerator, l.denominator) for i, l in enumerate(L)]
        assert all((bases[i] * l.denominator - l.numerator) % N == 0
                   for i, l in enumerate(L))
        ws_all, _ = pr.kernel(range(len(cols)), V)
        ws_x, _ = pr.kernel(range(len(cols) + 3), V + pr.valuations(extra))

        def taut(ws, cl):
            """# of independent kernel words whose tag lies in span{(1,1,1)}."""
            ys = pr.images(ws, cl, 3, 3)
            rows = [[y[0][j] - y[2][j] for j in range(3)]
                    + [y[1][j] - y[2][j] for j in range(3)] for y in ys]
            return len(ys) - (pr.sympy.Matrix(rows).rank() if rows else 0)

        t_all, t_x = taut(ws_all, cols), taut(ws_x, cols + extra)
        print(f"  designed lifts among pooled level-0 convergents: {len(designed)} "
              f"(level 0 is a^(2^n), not a); pooled CF columns/rankV="
              f"{len(cols)}/{len(cols) - len(ws_all)}; prime-base reference "
              f"columns/rankV/core/rankC={primecf}; tautological (T1) words: "
              f"{t_all} of {len(ws_all)}; with the three designed exponent-1 "
              f"cells appended: nullity {len(ws_all)} -> {len(ws_x)}, T1 words "
              f"{t_all} -> {t_x}; word (1,1,1) is 1 mod N for every N")


# ------------------------------------------- 6. evaluation of the reversal kernel words
def reversal_words():
    print("== 6. evaluation of the reversal kernel words at N=110197 ==")
    import os
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import pooled_regev_rank as pr
    L = [Fraction(6, 35), Fraction(35, 143), Fraction(143, 6)]
    N = 110197
    n = N.bit_length()
    K = 1 << pr.spacing(n, 3, 3)
    P = 1 << n
    bases = [l.numerator * pow(l.denominator, -1, N) % N for l in L]
    cells, cols, V = pr.analyze("words", N, bases, 3)
    ws, _ = pr.kernel(range(len(cols)), V)
    for t, w in enumerate(ws):
        y = pr.images([w], cols, 3, 3)[0]
        ghost = all(y[0] == y[i] for i in range(3))
        g = 1
        for i in range(3):
            e = P * sum(y[i][j] * K ** j for j in range(3))
            g = g * pow(bases[i], e, N) % N
        print(f"  word {t}: {'ghost (T1)' if ghost else 'surviving'}; "
              f"prod b_i^(P v_i(K)) == 1 mod N: {g == 1}; gcd(g-1,N)={gcd(g - 1, N)}; "
              f"max|coefficient|={max(abs(v) for v in w.values())}")

if __name__ == "__main__":
    print("CPython", version.split()[0])
    sieve(200000)
    reversal()
    ring()
    descent()
    width()
    reversal_pooled()
    reversal_words()
