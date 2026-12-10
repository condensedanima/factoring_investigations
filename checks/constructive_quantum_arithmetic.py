#!/usr/bin/env python3
"""Constructive quantum arithmetic: nonlocal clocks, lattice clocks, polynomial-power oracle,
native one-qubit records.

Standalone check for log/constructive-quantum-arithmetic.md.  The factors of the displayed
moduli are used only to *verify* statements; no routine receives them as an algorithmic input.

    python3 checks/constructive_quantum_arithmetic.py [quick]

CPython 3.14, NumPy.  Expected last line: ALL PASS
"""
import math
import random
import sys
import time
from collections import Counter

import numpy as np

TAU = 2.0 * math.pi
FAILS = []
PASSES = 0


def check(cond, label):
    global PASSES
    if cond:
        PASSES += 1
    else:
        FAILS.append(label)
        print("FAIL  " + label)


def par(x):
    return x.bit_count() & 1


def v2(n):
    return 0 if n == 1 else (n & -n).bit_length() - 1


def factor_small(n):
    fs = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fs[d] = fs.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        fs[n] = fs.get(n, 0) + 1
    return fs


def order(g, n):
    r = 1
    v = g % n
    while v != 1:
        v = v * g % n
        r += 1
    return r


def fib_len(j0, r, Q):
    """Number of elements j0 + l*r below Q."""
    return (Q - 1 - j0) // r + 1


def fwht_py(v):
    n = len(v)
    h = 1
    while h < n:
        for i in range(0, n, 2 * h):
            for j in range(i, i + h):
                a, b = v[j], v[j + h]
                v[j] = a + b
                v[j + h] = a - b
        h *= 2
    return v


def fwht_np(a):
    a = np.array(a, dtype=np.int64)
    n = a.shape[-1]
    h = 1
    while h < n:
        a = a.reshape(a.shape[:-1] + (n // (2 * h), 2, h))
        x = a[..., 0, :].copy()
        y = a[..., 1, :].copy()
        a[..., 0, :] = x + y
        a[..., 1, :] = x - y
        a = a.reshape(a.shape[:-3] + (n,))
        h *= 2
    return a


def min_period(t, m, q=2):
    """Smallest p with digit i = digit i+p whenever i+p<m, or m."""
    def dig(i):
        return (t // q ** i) % q
    for p in range(1, m + 1):
        if all(dig(i) == dig(i + p) for i in range(m - p)):
            return p
    return m


def pstar(r, q=2):
    """Least p>=1 with q^p = +-1 (mod r)."""
    for p in range(1, r + 2):
        v = pow(q, p, r)
        if v == 1 % r or v == r - 1:
            return p
    return None


def order_small(a, r):
    k, v = 1, a % r
    while v != 1:
        v = v * a % r
        k += 1
    return k


def dist_code(t, m, p):
    """Hamming distance from the m-bit label t to the nearest p-periodic bit pattern."""
    best = m
    for pat in range(1 << p):
        full = 0
        for i in range(m):
            if (pat >> (i % p)) & 1:
                full |= 1 << i
        best = min(best, (t ^ full).bit_count())
        if best == 0:
            break
    return best


def dist_code_q(t, h, p, q):
    """Same for h base-q digits."""
    d = [(t // q ** i) % q for i in range(h)]
    best = h
    for pat in range(q ** p):
        pd = [(pat // q ** i) % q for i in range(p)]
        best = min(best, sum(1 for i in range(h) if d[i] != pd[i % p]))
        if best == 0:
            break
    return best


def dist_all_np(m, p):
    """Hamming distance to the nearest p-periodic pattern for every m-bit label at once."""
    Q = 1 << m
    d = np.full(Q, m, dtype=np.int64)
    for pat in range(1 << p):
        full = 0
        for i in range(m):
            if (pat >> (i % p)) & 1:
                full |= 1 << i
        d = np.minimum(d, np.bitwise_count(np.arange(Q, dtype=np.int64) ^ np.int64(full)))
    return d


# =====================================================================
# [A] Shor's work graph with a digit clock (Hadamard for base 2)
# =====================================================================
def had_law_np(Q, r):
    """Integer numerators of Pr[t]; the probability is law[t]/Q^2."""
    M = np.zeros((r, Q), dtype=np.int64)
    for j0 in range(r):
        L = fib_len(j0, r, Q)
        M[j0, j0:r * L:r] = 1
    W = fwht_np(M)
    return (W * W).sum(axis=0)


def had_law_py(Q, r):
    law = [0] * Q
    for j0 in range(r):
        L = fib_len(j0, r, Q)
        v = [0] * Q
        for l in range(L):
            v[j0 + l * r] = 1
        fwht_py(v)
        for t in range(Q):
            law[t] += v[t] * v[t]
    return law


def digit_law_np(Q, r, q):
    """Same graph, digit clock in base q (Q = q^h).  Float numerators of Pr[t]."""
    h = round(math.log(Q, q))
    M = np.zeros((r, Q), dtype=np.int64)
    for j0 in range(r):
        L = fib_len(j0, r, Q)
        M[j0, j0:r * L:r] = 1
    T = np.exp(TAU * 1j * np.arange(q)[:, None] * np.arange(q)[None, :] / q)
    X = M.astype(complex)
    for d in range(h):
        X = X.reshape(r, q ** d, q, q ** (h - d - 1))
        X = np.einsum("ij,rajl->rail", T, X).reshape(r, Q)
    return (np.abs(X) ** 2).sum(axis=0)


def had_record_from_modulus(Q, N, g):
    """Pr[y,t] numerators straight from the measured record |sum_{c: g^c=y} chi_t(c)|^2."""
    cols = {}
    val = 1
    for c in range(Q):
        cols.setdefault(val, []).append(c)
        val = val * g % N
    law = [0] * Q
    for pts in cols.values():
        v = [0] * Q
        for c in pts:
            v[c] = 1
        fwht_py(v)
        for t in range(Q):
            law[t] += v[t] * v[t]
    return law


def amp_brute(t, j0, r, Q):
    s = 0
    for l in range(fib_len(j0, r, Q)):
        s += 1 if par(t & (j0 + l * r)) == 0 else -1
    return s


def amp_res(t, j0, r, Q):
    """Theorem A1: the amplitude from residues modulo 2^(I+1) only."""
    L = fib_len(j0, r, Q)
    if t == 0:
        return L
    I = t.bit_length() - 1
    T = 2 << I
    v = v2(r)
    if I < v:
        return L if par(t & j0) == 0 else -L
    P = 1 << (I + 1 - v)
    rT = r % T
    n = j0 % T
    s = 0
    for _ in range(L % P):
        s += 1 if par(t & n) == 0 else -1
        n = (n + rT) % T
    return s


def qft_law_np(Q, r):
    k = np.arange(Q)
    th = (k * r) % Q
    law = np.zeros(Q)
    for j0 in range(r):
        L = fib_len(j0, r, Q)
        d = np.where(th == 0, float(L * L),
                     (np.sin(np.pi * th * L / Q) / np.where(th == 0, 1.0, np.sin(np.pi * th / Q))) ** 2)
        law += d
    return law / (Q * Q)


def xor_kernel(Q, r):
    """W[s] = number of ordered pairs in a common fiber with n XOR n' = s."""
    W = [0] * Q
    for j0 in range(r):
        pts = [j0 + l * r for l in range(fib_len(j0, r, Q))]
        for a in pts:
            for b in pts:
                W[a ^ b] += 1
    return W


def part_a(quick):
    print("\n[A] Digit (Hadamard) clock on Shor's work graph   Pr[t] = Q^-2 sum_{j0<r} |A_t(j0)|^2")
    for (m, r) in [(3, 1), (3, 3), (3, 5), (4, 6), (4, 7), (4, 9), (4, 11), (4, 16), (5, 12)]:
        Q = 1 << m
        law = had_law_np(Q, r)
        check(law.tolist() == had_law_py(Q, r), f"A0 pure/numpy law m={m} r={r}")
        check(int(law.sum()) == Q * Q, f"A0 normalization m={m} r={r}")
    N, g = 15, 2
    lawN = had_record_from_modulus(32, N, g)
    check(lawN == had_law_py(32, order(g, N)) == [256] * 4 + [0] * 28,
          "A0 actual modulus N=15 g=2 (order 4): uniform on [0,4)")

    # A1 carry periodicity
    cases = [(4, 1), (4, 3), (4, 5), (4, 6), (4, 7), (4, 8), (4, 9), (4, 12), (5, 11), (5, 13),
             (5, 20), (5, 24), (5, 25), (6, 21), (6, 35), (6, 36), (6, 42), (6, 32), (6, 45)]
    for (m, r) in cases:
        Q = 1 << m
        v = v2(r)
        ok = okb = okf = True
        for t in range(1, Q):
            I = t.bit_length() - 1
            for j0 in range(r):
                a = amp_brute(t, j0, r, Q)
                if a != amp_res(t, j0, r, Q):
                    ok = False
                if I >= v and abs(a) > (1 << (I + 1 - v)):
                    okb = False
                if I < v and abs(a) != fib_len(j0, r, Q):
                    okf = False
        check(ok, f"A1 residue formula m={m} r={r}")
        check(okb, f"A1 |A_t| <= 2^(I+1-v) m={m} r={r}")
        check(okf, f"A1 |A_t| = L below 2^v m={m} r={r}")
    Q, r = 1024, 45
    ok = True
    for t in range(1, 16):
        ok = ok and amp_brute(t, 0, r, Q) == amp_brute(t, 16, r, Q) == amp_brute(t, 32, r, Q)
    for t in range(16, 32):
        ok = ok and amp_brute(t, 0, r, Q) == amp_brute(t, 32, r, Q)
    check(ok, "A1 equal (j0 mod 2^(I+1), L mod 2^(I+1)) give equal amplitudes")
    ok = True
    for t in range(32, 64):
        extra = 1 if par(t & ((22 * 45) % 64)) == 0 else -1
        ok = ok and amp_brute(t, 0, r, Q) - amp_brute(t, 64, r, Q) == extra
    check(ok, "A1 one extra period term: amplitude differs by exactly that term")

    # A2 band bounds
    for (m, r) in [(4, 1), (4, 3), (4, 6), (4, 7), (4, 8), (4, 10), (4, 11), (4, 13), (5, 12),
                   (5, 18), (5, 24), (6, 33), (6, 48), (6, 52)]:
        Q = 1 << m
        law = had_law_np(Q, r)
        v = v2(r)
        rp = r >> v
        Lmax = fib_len(0, r, Q)
        for I in range(m):
            mass = int(law[1 << I:(2 << I)].sum()) / float(Q * Q)
            bound = 2.0 ** I / Q if I >= v else (2.0 ** I) * Lmax / Q
            check(mass <= bound + 1e-12, f"A2 band bound m={m} r={r} I={I}")
        for I0 in range(m + 1):
            cum = int(law[:1 << I0].sum()) / float(Q * Q)
            check(cum <= 2.0 ** I0 / Q + 1.0 / rp + 2.0 ** v / Q + 1e-12,
                  f"A2 cumulative bound m={m} r={r} I0={I0}")
    # A2' the band index follows the universal law 2^I/Q up to 5/(2r') + 3*2^v/Q at every clock length
    for (m, r) in [(4, 3), (4, 6), (4, 7), (4, 11), (5, 12), (5, 18), (5, 30), (6, 33), (6, 48), (6, 52)]:
        Q = 1 << m
        law = had_law_np(Q, r)
        v = v2(r)
        rp = r >> v
        bandlaw = np.array([int(law[1 << I:(2 << I)].sum()) for I in range(m)]) / float(Q * Q)
        tv = 0.5 * float(np.abs(bandlaw - np.array([2.0 ** I / Q for I in range(m)])).sum())
        check(tv <= 2.5 / rp + 3.0 * (1 << v) / Q + 1e-12,
              f"A2 band-index law within 5/(2r')+3*2^v/Q of the universal one, m={m} r={r}")
    # A3 orders that are powers of two
    for (m, v) in [(3, 1), (4, 2), (5, 3), (6, 3), (6, 6), (7, 4)]:
        Q = 1 << m
        law = had_law_np(Q, 1 << v)
        check(law.tolist() == [int(Q * Q >> v)] * (1 << v) + [0] * (Q - (1 << v)),
              f"A3 r=2^{v}: uniform on [0,2^v), m={m}")
    N = 17 * 31
    g16 = next(h for h in range(2, N) if math.gcd(h, N) == 1 and order(h, N) == 16)
    lawN = had_record_from_modulus(256, N, g16)
    check(lawN == [4096] * 16 + [0] * 240,
          "A3 actual modulus 17*31, base of order 16: uniform on [0,16)")
    # A4 exact band masses
    for (m, r) in [(4, 3), (4, 5), (4, 6), (4, 7), (4, 10), (4, 11), (4, 12), (4, 13), (5, 17),
                   (5, 20), (5, 24), (5, 30), (6, 33), (6, 36), (6, 48), (6, 63)]:
        Q = 1 << m
        law = had_law_np(Q, r)
        check(int(law[Q // 2:].sum()) == Q * Q // 2, f"A4 top band exactly 1/2, m={m} r={r}")
        v = v2(r)
        Lmax = fib_len(0, r, Q)
        for I in range(m):
            if I >= v and (1 << (I - v)) >= Lmax:
                check(int(law[1 << I:(2 << I)].sum()) == (1 << I) * Q,
                      f"A4 band mass exactly 2^I/Q, m={m} r={r} I={I}")
    for (m, v) in [(4, 2), (5, 3), (6, 4)]:
        Q = 1 << m
        check(int(had_law_np(Q, 1 << v)[Q // 2:].sum()) == 0, f"A4 top band empty for r=2^{v}, m={m}")
    # A5 collision-kernel identity
    for (m, r) in [(3, 3), (3, 5), (4, 6), (4, 7), (4, 9), (4, 12)]:
        Q = 1 << m
        check(fwht_py(xor_kernel(Q, r)) == had_law_py(Q, r), f"A5 law = Walsh transform of XOR kernel m={m} r={r}")

    Q = 256
    print("    XOR-collision kernel at Q=256:  W(s)=#{n: n-(n XOR s)=0 mod r}.  Its total mass is the density of the")
    print("    hidden set a classical proposal has to hit; the QFT kernel is supported on the multiples of r only.")
    for r in [3, 7, 12, 16]:
        W = xor_kernel(Q, r)
        sup = sum(1 for x in W if x)
        off = sum(W[1:])
        print(f"      r={r:2d}: nonzero on {sup:3d} of {Q} labels; mass of the diagonal {float(W[0])/(Q*Q):.5f},"
              f" of the rest {float(off)/(Q*Q):.5f} (Q/r = {Q/float(r):.1f}); QFT support {2*(Q//r)-1} labels")
        check(abs(float(sum(W)) / (Q * Q) - sum(fib_len(j, r, Q) ** 2 for j in range(r)) / float(Q * Q)) < 1e-12,
              f"A5 kernel mass equals sum of squared fiber lengths r={r}")
    # A6 what the digit clock sees: a noisy codeword of a repetition code
    m = 10 if quick else 12
    Q = 1 << m
    odd = [3, 5, 7, 9, 11, 13, 15, 17, 21, 23, 25, 27, 29, 31, 33, 35, 39, 45, 51, 55, 63, 65, 85]
    even = [6, 10, 12, 14, 20, 24, 28, 30, 60]
    print(f"    census at m={m} (Q={Q}).  heavy := Pr[t] >= 4/Q.")
    print("    p2 := least p with 2^p = +-1 (mod odd part);  d(t) := Hamming distance to the nearest p2-periodic pattern")
    print("      r   v2   p2  heavy  mass    Pr[0]*r   TV1   max d for Pr>=30/Q, >=20/Q, >=12/Q, >=8/Q  (tested only if 2*p2<=m)")
    oks = [True, True, True, True]
    oktop = True
    for r in odd + even:
        law = had_law_np(Q, r) / float(Q * Q)
        heavy = [t for t in range(1, Q) if law[t] >= 4.0 / Q]
        mass = float(sum(law[t] for t in heavy) + law[0])
        tv1 = 0.5 * float(np.abs(law[1:] - 1.0 / Q).sum())
        p2 = pstar(r >> v2(r))
        check(law[0] >= law.max() - 1e-15, f"A6 t=0 is a maximizer, r={r}")
        if r in even:
            check(all(law[t] == law[0] for t in range(1 << v2(r))),
                  f"A6 all labels below 2^v carry exactly the mass of t=0, r={r}")
        note = "      (period too long to test at this m)"
        if r in odd and 2 * p2 <= m:
            dmax = [max([dist_code(t, m, p2) for t in heavy if law[t] * Q >= thr], default=0)
                    for thr in (30.0, 20.0, 12.0, 8.0)]
            for k, bound in enumerate((1, 2, 2, 3)):
                oks[k] = oks[k] and dmax[k] <= bound
            top = int(np.argmax(law[1:])) + 1
            oktop = oktop and dist_code(top, m, p2) == 0
            note = f"      {dmax[0]}  {dmax[1]}  {dmax[2]}  {dmax[3]}     top nonzero label {top}, Pr*Q = {law[top]*Q:.1f}"
        print(f"      {r:4d}  {v2(r):2d}  {p2:3d}  {len(heavy):5d}  {mass:.3f}  {law[0]*r:8.4f}  {tv1:.3f}{note}")
    check(oks[0], "A6 every label with Pr>=30/Q is within Hamming distance 1 of the p2-periodic code")
    check(oks[1], "A6 every label with Pr>=20/Q is within Hamming distance 2 of the p2-periodic code")
    check(oks[2], "A6 every label with Pr>=12/Q is within Hamming distance 2 of the p2-periodic code")
    check(oks[3], "A6 every label with Pr>=8/Q is within Hamming distance 3 of the p2-periodic code")
    check(oktop, "A6 the most likely nonzero label is a p2-periodic codeword")
    law = had_law_np(Q, 13) / float(Q * Q)
    byd = [0.0] * 6
    for t in range(Q):
        byd[min(dist_code(t, m, 6), 5)] += law[t]
    print("    r=13: mass at Hamming distance 0,1,2,3,4,>=5 from the 6-periodic code: " + "  ".join(f"{x:.3f}" for x in byd))
    if not quick:
        m2 = 16
        Q2 = 1 << m2
        print(f"    persistence at m={m2}: most likely nonzero label, max code distance for Pr>=30/Q and >=20/Q, mean distance of a nonzero sample")
        for r in [3, 7, 13, 21]:
            law = had_law_np(Q2, r) / float(Q2 * Q2)
            p2 = pstar(r)
            top = int(np.argmax(law[1:])) + 1
            hv = [t for t in range(1, Q2) if law[t] * Q2 >= 20.0]
            dmax = [max([dist_code(t, m2, p2) for t in hv if law[t] * Q2 >= thr], default=0) for thr in (30.0, 20.0)]
            dall = dist_all_np(m2, p2)
            mean_d = float((law[1:] * dall[1:]).sum() / (1.0 - law[0]))
            print(f"      r={r:3d} p2={p2}: label {top}, Pr*Q = {law[top]*Q2:.1f}, period {min_period(top, m2)};"
                  f" max distance {dmax}; mean distance {mean_d:.2f} = {mean_d/m2:.3f} m;"
                  f" {len(hv)} labels carry mass {float(sum(law[t] for t in hv)):.3f}")
            check(dist_code(top, m2, p2) == 0 and mean_d <= m2 / 4.0, f"A6 top label is a codeword and mean distance <= m/4 at m=16, r={r}")
    print("    TV1 (labels t!=0 against 1/Q) as the clock grows, fixed odd order:")
    ms = [8, 10, 12] if quick else [8, 10, 12, 14]
    for r in [3, 7, 15, 31, 45, 51]:
        row = []
        for mm in ms:
            Qm = 1 << mm
            law = had_law_np(Qm, r) / float(Qm * Qm)
            row.append(0.5 * float(np.abs(law[1:] - 1.0 / Qm).sum()))
        print(f"      r={r:3d}: " + "   ".join(f"m={mm}: {x:.4f}" for mm, x in zip(ms, row)))
    print("    contrast, QFT clock: TV distance of the outcome law from uniform")
    for r in [3, 7, 31, 45]:
        lq = qft_law_np(Q, r)
        print(f"      r={r:3d}: QFT {0.5*float(np.abs(lq-1.0/Q).sum()):.4f}")

    # A7 the period is read from a polynomial number of samples
    m = 14 if not quick else 12
    Q = 1 << m
    s = 6000 if not quick else 3000
    rng = np.random.default_rng(3)
    print(f"    sampling the Hadamard outcome at m={m}, {s} samples.  Decoder: the smallest period p<=m/2 whose total Hamming")
    print("    distance from the 12 most frequent nonzero labels to p-periodic patterns is at most the minimum + 3  (costs for p=1,2,..):")
    for r in [3, 5, 7, 9, 11, 13, 15, 17, 21, 31, 33, 63, 65]:
        law = had_law_np(Q, r) / float(Q * Q)
        draws = rng.choice(Q, size=s, p=law)
        cnt = Counter(draws.tolist())
        del cnt[0]
        top = [t for t, _ in cnt.most_common(12)]
        costs = {p: sum(dist_code(t, m, p) for t in top) for p in range(1, m // 2 + 1)}
        best = min(costs.values())
        got = min(p for p, c in costs.items() if c <= best + 3)
        p2 = pstar(r)
        print(f"      r={r:3d} p2={p2:2d} decoded={got:2d}  costs " + " ".join(str(costs[p]) for p in range(1, m // 2 + 1)))
        check(p2 % got == 0, f"A7 decoded period divides p2, r={r}")

    # A8 ternary digit clock: the code has period ord_r(3)
    h = 8 if quick else 10
    q = 3
    Q = q ** h
    print(f"    base-3 digit clock at Q=3^{h}: distance of heavy labels to the code of ord_r(3)-periodic digit patterns")
    ok3 = ok3b = True
    for r in [5, 7, 11, 13, 17, 19, 23, 31]:
        law = digit_law_np(Q, r, q) / float(Q * Q)
        check(abs(float(law.sum()) - 1.0) < 1e-9, f"A8 normalization r={r}")
        p3 = order_small(3, r)
        note = "   (period too long to test at this h)"
        if 2 * p3 <= h:
            heavy = [t for t in range(1, Q) if law[t] >= 4.0 / Q]
            dmax = [max([dist_code_q(t, h, p3, q) for t in heavy if law[t] * Q >= thr], default=0) for thr in (60.0, 30.0, 20.0)]
            top = int(np.argmax(law[1:])) + 1
            ok3 = ok3 and dmax[0] <= 2 and dmax[1] <= 2 and dmax[2] <= 3
            ok3b = ok3b and dist_code_q(top, h, p3, q) == 0
            note = f"   max d for Pr>=60/Q,30/Q,20/Q: {dmax}   top nonzero label {top}, Pr*Q = {law[top]*Q:.1f}"
        print(f"      r={r:3d} ord_r(3)={p3:2d}{note}")
    check(ok3, "A8 ternary clock: heavy labels lie within distance 2 (Pr>=30/Q) and 3 (Pr>=20/Q) of the ord_r(3)-periodic code")
    check(ok3b, "A8 ternary clock: the most likely nonzero label is a codeword")


# =====================================================================
# [B] One-qubit short-log circuit with a Walsh clock: borrow-chain evaluation
# =====================================================================
def kw_brute(A, u, t):
    """K_w(t) = sum_{b<A-u} chi_t(b) chi_t(b+u)."""
    return sum(1 if par(t & b) == par(t & (b + u)) else -1 for b in range(A - u))


def kw_chain(A, u, t):
    """(final carry 0, final carry 1) components: 2x2 integer matrices along the bits of u."""
    a, b = 1, 0
    for i in range(A.bit_length() - 1):
        s = -1 if (t >> i) & 1 else 1
        if (u >> i) & 1:
            a, b = a, a + 2 * s * b          # [[1,1],[0,2s]]
        else:
            a, b = 2 * a + s * b, s * b      # [[2,0],[s,s]]
    return (a if par(t & u) == 0 else -a), (b if par(t & u) == 0 else -b)


def kw_matrix(A, u, t):
    return kw_chain(A, u, t)[0]


def corr_full(A, u, t):
    return sum(1 if par(t & b) == par(t & ((b + u) % A)) else -1 for b in range(A))


def kw_all_u(A, t):
    """K_w(t; u') for all u' at once by the same two-state chain."""
    U = np.arange(A, dtype=np.int64)
    a = np.ones(A, dtype=np.int64)
    b = np.zeros(A, dtype=np.int64)
    for i in range(A.bit_length() - 1):
        s = -1 if (t >> i) & 1 else 1
        ui = ((U >> i) & 1).astype(bool)
        a, b = np.where(ui, a, 2 * a + s * b), np.where(ui, a + 2 * s * b, s * b)
    sign = 1 - 2 * (np.bitwise_count(np.int64(t) & U).astype(np.int64) & 1)
    return a * sign


def part_b():
    print("\n[B] Walsh clock on the one-qubit short-log circuit")
    rng = random.Random(7)
    ok = okf = okc = True
    for h in [1, 2, 3, 4, 5, 6, 7]:
        A = 1 << h
        for _ in range(15):
            u = rng.randrange(A)
            t = rng.randrange(A)
            c0, c1 = kw_chain(A, u, t)
            if c0 != kw_brute(A, u, t):
                ok = False
            if c0 + c1 != corr_full(A, u, t):
                okf = False
            if abs(c1) > u:
                okc = False
    check(ok, "B1 chain value equals brute force (h<=7, 105 random (u,t))")
    check(okf, "B1 carry-0 plus carry-1 components equal the full-range correlation")
    check(okc, "B1 excluded range contributes at most u")
    A = 256
    us = [0, 1, 2, 3, 5, 16, 63, 64, 100, 127, 128, 200, 255]
    ts = [1, 2, 4, 8, 16, 32, 64, 128, 3, 5, 85, 170, 255, 141, 60]
    ok = ok1 = ok2 = True
    for u in us:
        for t in ts:
            if kw_matrix(A, u, t) != kw_brute(A, u, t):
                ok = False
            if t in (1, 2, 4, 8, 16, 32, 64, 128):
                i = t.bit_length() - 1
                up = u % (2 << i)
                closed = A * (1 - 2 * min(up, (2 << i) - up) / float(1 << i))
                if abs(corr_full(A, u, t) - closed) > 1e-9:
                    ok1 = False
                if abs(kw_matrix(A, u, t) - corr_full(A, u, t)) > u:
                    ok2 = False
    check(ok, "B1 chain equals brute force at A=256 on a 13x15 grid")
    check(ok1, "B2 closed form of the full-range single-bit correlation")
    check(ok2, "B2 circuit coherence within u of the full-range correlation")
    for t in [1, 3, 17, 255]:
        arr = kw_all_u(A, t)
        check(all(int(arr[u]) == kw_matrix(A, u, t) for u in range(A)), f"B1 vectorized chain t={t}")
    # actual circuit with a real modulus
    N = 1019 * 1031
    g = 2
    r = order(g, N)
    A = 64
    U = np.arange(A)
    tab = np.exp(TAU * 1j * ((U[:, None] * U[None, :]) % A) / A)     # tab[j, d] = e_A(j d)
    ok = okt = okq = True
    for u in [0, 1, 7, 30, 63]:
        check(r >= A + u, "B3 injective window r >= A+u")
        pw = [1]
        for _ in range(A - 1):
            pw.append(pw[-1] * g % N)
        x = pw[u]
        xpw = [x * v % N for v in pw]
        for t in range(A):
            s = 0
            for a in range(A):
                for b in range(A):
                    if pw[a] == pw[b] and a != b:
                        okt = False
                    if pw[a] == xpw[b]:
                        s += 1 if par(t & a) == par(t & b) else -1
            if s != kw_matrix(A, u, t):
                ok = False
        for j in range(A):
            s = 0j
            for a in range(A):
                for b in range(A):
                    if pw[a] == xpw[b]:
                        s += tab[j][(a - b) % A]
            if abs(s / A - (1 - u / A) * tab[j][u]) > 1e-9:
                okq = False
    check(ok, "B3 actual circuit: sum_{a,b} chi_t(a)chi_t(b)1[g^a=xg^b] equals the chain value, all labels")
    check(okt, "B3 the clock label is uniform (only a=b collides)")
    check(okq, "B3 control: the QFT clock gives the pure tone (1-u/A)e_A(ju)")
    A = 256
    print("    K_w(2^i)/A for u=100, A=256, i=0..7: "
          + "  ".join(f"{kw_matrix(A, 100, 1 << i) / A:+.4f}" for i in range(8)))
    print("    (A-3u)/A = %+.4f for the top bit;  mean_t (K_w(t)/A)^2, the coin energy per random label, against (1-u/A)^2 for the QFT:"
          % ((A - 3 * 100) / A))
    for u in [1, 10, 50, 100, 127]:
        e = sum(kw_matrix(A, u, t) ** 2 for t in range(A)) / float(A ** 3)
        print(f"      u={u:3d}: Walsh {e:.4f}   QFT {(1 - u / A) ** 2:.4f}")


# =====================================================================
# [C] Two-register lattice clock: f(a,b) = g^a x^{-b}, work register read
# =====================================================================
def part_c():
    print("\n[C] Lattice clock  (a,b) -> g^a x^{-b} on Z_A x Z_A, work register read")
    N = 1019 * 1031
    g = 2
    r = order(g, N)
    A = 32
    U = np.arange(A)
    E1 = np.exp(TAU * 1j * ((U[:, None] * U[None, :]) % A) / A)      # E1[k, a] = e_A(k a)
    for u in [2, 3, 8, 16, 31]:
        x = pow(g, u, N)
        xi = pow(x, -1, N)
        fib = {}
        xb = 1
        for b in range(A):
            for a in range(A):
                fib.setdefault(pow(g, a, N) * xb % N, []).append((a, b))
            xb = xb * xi % N
        pos = {pow(g, c, N): c for c in range(A)}
        lens = [len(p) for p in fib.values()]
        kappa = sum(L * L for L in lens) / float(A * A)
        ok = True
        for y, pts in fib.items():
            if y in pos:
                c = pos[y]
                pts_set = set(pts)
                b = 0
                while c + u * b < A:
                    ok = ok and (c + u * b, b) in pts_set
                    b += 1
                ok = ok and all((a - u * b - c) % r == 0 for (a, b) in pts)
            else:
                ok = ok and all((a - u * b) % r >= A for (a, b) in pts)
        check(ok, f"C2 fiber through (c,0) contains the segment c+ub; every point has a=ub+c (mod r), u={u}")
        law = np.zeros((A, A))
        for pts in fib.values():
            F = np.zeros((A, A), dtype=complex)
            for (a, b) in pts:
                F += np.outer(E1[:, a], E1[:, b])
            law += np.abs(F) ** 2
        law /= float(A) ** 4
        check(abs(law.sum() - 1) < 1e-9, f"C0 normalization u={u}")
        M = np.zeros(A, dtype=complex)
        for up in range(A):
            vals = (up * U[:, None] + U[None, :]) % A
            M[up] = (law * np.exp(TAU * 1j * vals / A)).sum()
        others = np.delete(np.abs(M), u)
        check(abs(abs(M[u]) - (1 - len(fib) / float(A * A))) < 1e-9 and others.max() < 1e-9,
              f"C1 ridge filter: |M(u')| = 1-#fibers/A^2 at u'=u and 0 elsewhere, u={u}")
        w = int(math.ceil(0.38 * A / kappa)) + 1
        cnt = np.zeros((A, A))
        for k1 in range(A):
            vals = (U[:, None] + (k1 * U)[None, :]) % A             # [k2, u']
            d = np.minimum(vals, A - vals)
            cnt[k1, :] = (d <= w).sum(axis=1)
        mean_cand = float((law * cnt).sum())
        vals = (u * U[:, None] + U[None, :]) % A                     # [k1, k2]
        d = np.minimum(vals, A - vals)
        strip = float(law[d <= w].sum())
        info = math.log2(max(mean_cand, 1.0))
        print(f"      u={u:2d}: mean fiber length={kappa:6.3f}  |M(u)|={abs(M[u]):.3f}  half-maximum strip half-width w={w:2d}"
              f"  mass in true strip={strip:.3f}  mean candidates after one sample={mean_cand:6.1f}"
              f"  ({info:.2f} bits)")
        check(mean_cand >= 2 * w - 1, f"C1 at least 2w-1 candidates survive a sample, u={u}")


# =====================================================================
# [D] Explicit modular powers: g^{P(E)} = g^{P(d)} for every polynomial P
# =====================================================================
def part_d():
    print("\n[D] Polynomial-power oracle of the Fermat midpoint")
    rng = random.Random(11)
    for (p, q) in [(1019, 1031), (1009, 1013), (1013, 1019)]:
        N = p * q
        E = (N - 1) // 2
        d = (p + q - 2) // 2
        check(E - d == (p - 1) * (q - 1) // 2, f"D0 E-d=phi(N)/2, N={N}")
        ok = True
        for _ in range(150):
            gg = rng.randrange(2, N)
            if math.gcd(gg, N) != 1:
                continue
            P = [rng.randrange(-40, 41) for _ in range(rng.randrange(0, 5) + 1)]

            def ev(c):
                z = 0
                for coef in reversed(P):
                    z = z * c + coef
                return z
            if pow(gg, ev(E), N) != pow(gg, ev(d), N):
                ok = False
        check(ok, f"D1 g^P(E)=g^P(d) for 150 random (g,P), N={N}")
    p, q = 1009, 1013
    N, E, d = p * q, (p * q - 1) // 2, (p + q - 2) // 2
    print(f"      bits: N {N.bit_length()}, E {E.bit_length()}, d {d.bit_length()}, E^2 {(E*E).bit_length()},"
          f" E^3 {(E**3).bit_length()}, (E-1000)(E-2000) {((E-1000)*(E-2000)).bit_length()}")
    worst = 0.0
    degenerate = tested = 0
    squarefree = [r for r in range(2, 160) if all(e == 1 for e in factor_small(r).values())]
    ok = True
    for r in squarefree:
        w = len(factor_small(r))
        for _ in range(25):
            k = rng.randrange(1, 6)
            c = rng.randrange(r)
            P = [rng.randrange(-6, 7) for _ in range(k + 1)]
            if any(all(coef % ell == 0 for coef in [P[0] - c] + P[1:]) for ell in factor_small(r)):
                degenerate += 1
                continue
            tested += 1
            n = sum(1 for x in range(r) if sum(coef * pow(x, i, r) for i, coef in enumerate(P)) % r == c)
            worst = max(worst, n / float(k ** w))
            if n > k ** w:
                ok = False
    check(ok, f"D2 root count <= deg(P)^omega(r) on squarefree r<160 ({tested} nondegenerate instances)")
    print(f"      largest observed roots/deg^omega: {worst:.3f}  (degenerate P=0 mod a prime skipped: {degenerate})"
          f";  tabulation cost lower bound 2*sqrt(D*k^(w+1)) at D=2^20, w=1:  k=1: {2*math.sqrt(2**20):.0f}"
          f"  k=2: {2*math.sqrt(2**20*8):.0f}  k=4: {2*math.sqrt(2**20*32):.0f}")


# =====================================================================
# [E] Native random-label records of the one-qubit circuit carry the short log
# =====================================================================
def decode_rate(A, kind, m, trials, seed, both=True):
    """Fraction of trials where the exhaustive matched filter peaks strictly at the true u
    among the candidates u' < A/2 (the short logarithm is known to lie there)."""
    rng = random.Random(seed)
    U = np.arange(A, dtype=np.int64)
    good = 0
    for _ in range(trials):
        u = rng.randrange(A // 2)
        if kind == "qft":
            rho = 1 - u / A
            j = np.array([rng.randrange(A) for _ in range(m)], dtype=np.int64)
            th = TAU * ((j * u) % A) / A
            xi = np.where(np.array([rng.random() for _ in range(m)]) < (1 + rho * np.cos(th)) / 2, 1, -1)
            eta = np.where(np.array([rng.random() for _ in range(m)]) < (1 + rho * np.sin(th)) / 2, 1, -1)
            if not both:
                eta = np.zeros(m, dtype=int)
            S = np.zeros(A)
            for i in range(m):
                ang = TAU * ((int(j[i]) * U) % A) / A
                S += xi[i] * np.cos(ang) + eta[i] * np.sin(ang)
        else:
            j = [rng.randrange(A) for _ in range(m)]
            bias = [kw_matrix(A, u, t) / float(A) for t in j]
            xi = np.where(np.array([rng.random() for _ in range(m)]) < (1 + np.array(bias)) / 2, 1, -1)
            S = np.zeros(A)
            cache = {}
            for i in range(m):
                t = j[i]
                if t not in cache:
                    cache[t] = kw_all_u(A, t) / float(A)
                S += xi[i] * cache[t]
        S = S[:A // 2]
        good += int(S[u] > np.delete(S, u).max())
    return good / float(trials)


def part_e(quick):
    print("\n[E] Random-label records: exhaustive matched filter recovers u (success rate, search over u<A/2)")
    for A in ([1024] if quick else [1024, 4096]):
        h = A.bit_length() - 1
        trials = 15 if quick else 25
        plans = [("qft", True, [0.5, 1, 2, 4, 8], "h/2,h,2h,4h,8h"),
                 ("qft", False, [0.5, 1, 2, 4, 8], "h/2,h,2h,4h,8h"),
                 ("walsh", False, [4, 8, 16, 32, 64] if not quick else [4, 8, 16], "4h,8h,16h,32h,64h")]
        for kind, both, mults, tag in plans:
            row = []
            for mult in mults:
                m = max(1, int(round(mult * h)))
                row.append(decode_rate(A, kind, m, trials, seed=A + m, both=both))
            print(f"      A=2^{h} {kind:5s}{' X and -Y' if both else ' X only  '}: m={tag} -> "
                  + "  ".join(f"{x:.2f}" for x in row))


def main():
    quick = "quick" in sys.argv[1:]
    t0 = time.time()
    print("constructive quantum arithmetic check  (CPython %s, NumPy %s)%s"
          % (sys.version.split()[0], np.__version__, "  QUICK" if quick else ""))
    part_a(quick)
    part_b()
    part_c()
    part_d()
    part_e(quick)
    print("\n%d PASS, %d FAIL, %.1f s" % (PASSES, len(FAILS), time.time() - t0))
    print("ALL PASS" if not FAILS else "FAILURES: " + ", ".join(FAILS[:10]))


if __name__ == "__main__":
    main()
