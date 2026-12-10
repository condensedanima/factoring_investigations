#!/usr/bin/env python3
"""Finite checks for log/quantum-wave-galactic.md.  Run: python3 checks/quantum_wave_galactic.py

Written under CPython 3.14.8, numpy 2.5.4, sympy 1.14.0.  Standard output is the record.
Nothing here is a general theorem; each block is a finite verification or a finite table.

A  Shor's first register: signed-digit Heisenberg expansion against a statevector simulation
   (exact), the first semiclassical qubit, the weight-w truncation and its public blind flag.
B  Two-register abelian hidden-subgroup circuit on two small-prime bases (the ideal-QFT core
   of Regev-type order finding): same expansion, same blindness.
C  The same circuit inside a form class group with public Gauss composition: order of a split
   prime class, its parity against the local Legendre signs, blind flags.
D  Berlekamp-Massey over a prime field: the membership sequence [r | m] has linear complexity r.
"""
import itertools, math, sys
import subprocess
from functools import cache
import numpy as np
import sympy
from sympy import kronecker_symbol, legendre_symbol, primerange

def ord_of(N, a):
    r, x = 1, a % N
    while x != 1:
        x = x * a % N
        r += 1
    return r

def v2(r):
    return (r & -r).bit_length() - 1

def ladder_sv(perms, n, W):
    """|0>|1>, Hadamards on the n control qubits, controlled permutations perms[k] on the work
    register, QFT_{2^n} on the controls, work register traced out."""
    M = 2 ** n
    psi = np.zeros((M, W), dtype=complex)
    psi[:, 1 % W] = 1 / math.sqrt(M)
    for k, perm in enumerate(perms):
        rows = np.nonzero((np.arange(M) >> k) & 1)[0]
        psi[np.ix_(rows, perm)] = psi[rows]      # |y> -> |perm[y]>
    phi = np.fft.ifft(psi, axis=0) * math.sqrt(M)
    P = (abs(phi) ** 2).sum(axis=1)
    psi2 = psi[np.arange(M) ^ (1 << (n - 1))]
    return P, (psi.conj() * psi2).sum()

def paths(n, w=None):
    for wt in range(min(n, n if w is None else w) + 1):
        for bits in itertools.combinations(range(n), wt):
            for signs in itertools.product((-1, 1), repeat=wt):
                yield sum(sign << k for sign, k in zip(signs, bits)), wt

def ladder_sd(oracle, n, w=None):
    M = 1 << n
    coeff = np.zeros(M)
    for D, wt in paths(n, w):
        if D == 0 or oracle(D):
            coeff[D % M] += 2.0 ** -wt
    return np.fft.ifft(coeff)

def min_weight(oracle, n):
    return min((wt for D, wt in paths(n) if wt >= 1 and oracle(D)), default=None)

def flag(oracle, n, w):
    return any(wt and oracle(D) for D, wt in paths(n, w))

def close(x, y, tol=1e-12):
    return np.max(np.abs(np.asarray(x) - np.asarray(y))) < tol

def block_A():
    print("== A. Shor first register, signed-digit Heisenberg expansion ==")
    for N, a, n in [(115, 6, 5), (21, 2, 6), (35, 2, 6), (143, 7, 8), (143, 5, 8), (21, 20, 5), (35, 2, 3)]:
        r = ord_of(N, a)
        M = 2 ** n
        perms = [ [(pow(a, 1 << k, N) * y) % N for y in range(N)] for k in range(n) ]
        P, first = ladder_sv(perms, n, N)
        orc = lambda D: pow(a, D, N) == 1
        S = ladder_sd(orc, n)
        wstar = min_weight(orc, n)
        assert abs(P.sum() - 1) < 1e-12 and close(P, S), "exact formula failed"
        p_first = [(1 + s * first.real) / 2 for s in (1, -1)]
        expect = [(1 + s * ((1 << (n - 1)) % r == 0)) / 2 for s in (1, -1)]
        assert all(abs(x - y) < 1e-12 for x, y in zip(p_first, expect))
        line = []
        for w in range(0, 4):
            Pw = ladder_sd(orc, n, w)
            uniform = close(Pw, 2.0 ** -n)
            assert uniform == (not flag(orc, n, w)), "blindness flag failed"
            line.append("w=%d:%s" % (w, "uniform" if uniform else "informed"))
        # Marginals. c mod 2^k (index l*2^k+t) keeps deltas divisible by 2^(n-k): uniform iff
        # r >> min(v2(r), n-k) >= 2^k.  The top k bits (index t*2^(n-k)+l) pass every delta not
        # divisible by 2^k through a Fejer kernel, so they are uniform iff 2^k | r or r >= 2^n.
        marg = []
        for k in range(1, n):
            top = close(P.reshape(2 ** k, 2 ** (n - k)).sum(axis=1), 2.0 ** -k)
            low = close(P.reshape(2 ** (n - k), 2 ** k).sum(axis=0), 2.0 ** -k)
            pt = (r % 2 ** k == 0) or r >= 2 ** n
            pl = (r >> min(v2(r), n - k)) >= 2 ** k
            marg.append((k, int(top), int(pt), int(low), int(pl)))
        assert all(t == pt and lo == pl for _, t, pt, lo, pl in marg), "marginal prediction failed"
        print("N=%d a=%d n=%d r=%d w*=%s exact=yes" % (N, a, n, r, wstar))
        print("   truncation:", " ".join(line))
        print("   k:(top uniform, predicted, low uniform, predicted):", " ".join("%d:(%d,%d,%d,%d)" % m for m in marg))

def block_B():
    print("== B. two registers, two small-prime bases, ideal QFT core ==")
    for N, bases, m in [(143, (2, 3), 4), (143, (2, 5), 4), (323, (2, 3), 4), (323, (5, 7), 4), (143, (3, 5), 5)]:
        M = 2 ** m
        psi = np.zeros((M, M, N), dtype=complex)
        psi[:, :, 1] = 1 / M          # Hadamards on both exponent registers, work register |1>
        for i, a in enumerate(bases):
            for k in range(m):
                t = np.moveaxis(psi, i, 0)
                rows = np.nonzero((np.arange(M) >> k) & 1)[0]
                perm = np.array([(pow(a, 1 << k, N) * y) % N for y in range(N)])
                t[np.ix_(rows, np.arange(M), perm)] = t[rows]
                psi = np.moveaxis(t, 0, i)
        phi = psi
        assert all(abs(psi[x1, x0, pow(bases[0], x1, N) * pow(bases[1], x0, N) % N] - 1 / M) < 1e-15 for x1 in range(M) for x0 in range(M))
        for i in range(2):
            phi = np.fft.ifft(phi, axis=i) * math.sqrt(M)
        P = (abs(phi) ** 2).sum(axis=-1).reshape(-1)
        orc = lambda D: pow(bases[0], D[0], N) * pow(bases[1], D[1], N) % N == 1
        v = np.indices((M, M)).reshape(2, -1)
        def terms(w):
            """(weight, phase vector) over signed-digit paths holding a relation; weight <= w."""
            for s in itertools.product((0, 1, -1), repeat=2 * m):
                wt = sum(d != 0 for d in s)
                if w is not None and wt > w:
                    continue
                D = [sum(s[i * m + k] << k for k in range(m)) for i in range(2)]
                if orc(D):
                    yield wt, np.exp((2j * math.pi / M) * (v * np.array(D)[:, None]).sum(axis=0))
        def value(w):
            return sum(2.0 ** (-2 * m - wt) * ph.reshape(M, M) for wt, ph in terms(w))
        S = value(None)
        assert abs(P.sum() - 1) < 1e-12 and close(P, S.reshape(-1)), "two-register formula failed"
        wstar = min((wt for wt, _ in terms(None) if wt >= 1), default=None)
        out = []
        for w in range(0, 4):
            uniform = close(value(w), 2.0 ** (-2 * m))
            assert uniform == (wstar is None or wstar > w)
            out.append("w=%d:%s" % (w, "uniform" if uniform else "informed"))
        print("N=%d bases=%s m=%d exact=yes w*=%s  %s" % (N, bases, m, wstar, " ".join(out)))


def normalize(a, b, c, D):
    """b' = b mod 2a chosen in (-a, a]; c follows from the discriminant."""
    r = (b + a) % (2 * a)
    b = a if r == 0 else r - a
    return a, b, (b * b - D) // (4 * a)

def reduce_form(f, D):
    a, b, c = normalize(*f, D)
    while a > c or (a == c and b < 0):
        a, b, c = normalize(c, -b, a, D)
    return (a, b, c)

def class_products(red):
    forms = ",".join("Qfb(%d,%d,%d)" % f for f in red)
    command = f'F=[{forms}];for(i=1,#F,for(j=1,#F,z=Vec(qfbcomp(F[i],F[j]));print(z[1]," ",z[2]," ",z[3])))\n'
    run = subprocess.run(["gp","-fq"], input=command, text=True, capture_output=True, check=True)
    if run.stderr.strip():
        raise RuntimeError(run.stderr)
    values = (tuple(map(int,line.split())) for line in run.stdout.splitlines())
    return dict(zip(itertools.product(red, repeat=2), values, strict=True))

def classes(D):
    red = set()
    for a in range(1, math.isqrt(abs(D) // 3) + 1):
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a) == 0:
                c = (b * b - D) // (4 * a)
                if a < c or (a == c and b >= 0):
                    red.add((a, b, c))
    return sorted(red)

def block_C():
    print("== C. the same circuit in a form class group (public Gauss composition) ==")
    for N in [21, 33, 35, 39, 65, 85, 91]:
        ps = [p for p in range(2, N) if N % p == 0 and all(p % q for q in range(2, p))]
        p, q = ps[0], ps[1]
        assert p * q == N
        D = -N if N % 4 == 3 else -4 * N
        red = classes(D)
        ident = reduce_form((1, 1, (1 - D) // 4), D) if D % 2 else reduce_form((1, 0, -D // 4), D)
        idx = {f: i for i, f in enumerate(red)}
        assert len(red) == len(idx) and ident in idx and all(reduce_form(f, D) == f for f in red)
        print("N=%d D=%d h=%d reduced forms: %s" % (N, D, len(red), red))
        table = class_products(red)
        squares = {table[f,f] for f in red}
        for f in red:
            inv = reduce_form((f[0],-f[1],f[2]),D)
            assert table[f,inv] == ident and table[f,ident] == f
            for g in red:
                assert table[f,g] == table[g,f] and table[f,g] in idx
                for h in red:
                    assert table[table[f,g],h] == table[f,table[g,h]]
        @cache
        def fpow(g, e):
            res, base = ident, (g if e > 0 else reduce_form((g[0],-g[1],g[2]),D))
            e = abs(e)
            while e:
                if e & 1:
                    res = table[res,base]
                base, e = table[base,base], e >> 1
            return res
        rows, converse_fail, odd_ok = [], 0, True
        for l in primerange(3, 68):
            if kronecker_symbol(D, l) != 1:
                continue
            b = next(b for b in range(4 * l) if (b * b - D) % (4 * l) == 0)
            g = reduce_form((l, b, (b * b - D) // (4 * l)), D)
            e, t = 1, g
            while t != ident:
                t, e = table[t,g], e + 1
            sp, sq = legendre_symbol(l, p), legendre_symbol(l, q)
            genus_plus = bool(sp == 1 and sq == 1 and (D % 2 or l % 4 == 1))
            assert genus_plus == (g in squares) and (e % 2 == 0 or genus_plus)
            if (N,l) == (39,61):
                assert g == (3,3,4) and e == 2 and genus_plus
            odd_ok &= (e % 2 == 0 or genus_plus)
            converse_fail += (e % 2 == 0) and genus_plus
            rows.append("%d:%d%s" % (l, e, "o" if e % 2 else "e"))
        print("N=%d D=%d h=%d order-odd => genus+ : %s ; even order inside 2Cl: %d" % (N, D, len(red), odd_ok, converse_fail))
        print("   split prime l : order of [l] (o/e) ->", " ".join(rows))
        # the circuit itself, for the first split prime class of even and of odd order
        for want in (0, 1):
            cand = [(l, e) for l, e in ((int(t.split(":")[0]), int(t.split(":")[1][:-1])) for t in rows) if e % 2 == want]
            if not cand:
                continue
            l = cand[0][0]
            b = next(b for b in range(4 * l) if (b * b - D) % (4 * l) == 0)
            g = reduce_form((l, b, (b * b - D) // (4 * l)), D)
            n = 8
            perms = [[idx[table[f,fpow(g, 1 << k)]] for f in red] for k in range(n)]
            P, _ = ladder_sv(perms, n, len(red))
            S = ladder_sd(lambda d: fpow(g, d) == ident, n)
            assert close(P, S), "class-group formula failed"
            print("   circuit for l=%d: exact=yes w*=%s" % (l, min_weight(lambda d: fpow(g, d) == ident, n)))

def bm(seq, p):
    C, B, L, m, b = [1], [1], 0, 1, 1
    for i in range(len(seq)):
        d = seq[i]
        for j in range(1, L + 1):
            d = (d + C[j] * seq[i - j]) % p
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = d * pow(b, -1, p) % p
        C = C + [0] * (len(B) + m - len(C))
        for j in range(len(B)):
            C[j + m] = (C[j + m] - coef * B[j]) % p
        if 2 * L <= i:
            L, B, b, m = i + 1 - L, T, d, 1
        else:
            m += 1
    return L

def block_D():
    print("== D. Berlekamp-Massey on the membership sequence ==")
    out = []
    for r in [5, 8, 9, 12, 16, 21, 25]:
        for p in (2, 3, 5, 1000003):
            L = bm([int(m % r == 0) for m in range(2 * r)], p)
            assert L == r
        out.append("r=%d:L=%d" % (r, L))
    print(" ".join(out))

if __name__ == "__main__":
    print(sys.version.split()[0], "numpy", np.__version__, "sympy", sympy.__version__)
    print("PARI/GP", subprocess.check_output(["gp", "--version-short"], text=True).strip())
    for block in (block_A, block_B, block_C, block_D):
        block()
    print("ALL FOUR BLOCKS PASS")
