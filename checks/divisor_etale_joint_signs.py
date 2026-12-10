"""Deterministic finite-algebra sign control for claims/strict-sequential-factorization-pzk.md.
Run: python3 checks/divisor_etale_joint_signs.py
CPython >= 3.8, stdlib only, no randomness.  Reduce the explicit etale algebra
at odd p|N to A_p=prod F_{p^d}; compute the b^(p^d)-b ideals, annihilators,
identity idempotents and quadratic signs without factoring f.  Hardcoded
irreducible factors are only the oracle; p=3 with 3^2|45 is the repeated case.
Inputs (little-endian coefficients over F_p):
  p=5,N=385, f=(x+1)(x^2+2)(x^2+3)(x^3+x+1), units=(x^2+1,x+2,x-1), degrees (1,2,2,3); the two quadratic rows agree after x^2+1, split after x+2.
  p=3,N=45, f=(x+1)(x+2)(x^2+1), units=(x,2,x^2), degrees (1,1,2); x^2 is a square, so all its signs are +1.
Expected output after the interpreter version line:
  case p=5 N=385 r=8 degrees=(1, 2, 2, 3) units=3
    ideals/annihilators/identities/exact supports {1: 1, 2: 2, 3: 1}: OK; degree-2 1->2; final=4 rows=4 oracle OK
  case p=3 N=45 r=4 degrees=(1, 1, 2) units=3
    ideals/annihilators/identities/exact supports {1: 2, 2: 1}: OK; final=3 rows=3 oracle OK
    square x^2 has all +1 signs: OK
  all checks passed
"""

from platform import python_version
def trim(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and not a[-1]: a.pop()
    return tuple(a)
def mul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): c[i + j] = (c[i + j] + x * y) % p
    return trim(c, p)
def mod(a, f, p):
    a, d = list(a), len(f) - 1
    while len(a) > d:
        c = a.pop()
        for i in range(d): a[len(a) - d + i] = (a[len(a) - d + i] - c * f[i]) % p
    return trim(a, p)
def pad(v, r): return tuple(v) + (0,) * (r - len(v))
def add(a, b, p): return tuple((x + y) % p for x, y in zip(a, b))
def sub(a, b, p): return tuple((x - y) % p for x, y in zip(a, b))
def scale(a, c, p): return tuple(c * x % p for x in a)
def mulmod(a, b, m, p): return pad(mod(mul(a, b, p), m, p), len(m) - 1)
def powmod(a, e, m, p):
    r, a = pad((1,), len(m) - 1), mod(a, m, p)
    while e:
        if e & 1: r = mulmod(r, a, m, p)
        a = mulmod(a, a, m, p); e >>= 1
    return r

def rref(rows, p):
    a, piv, row = [list(r) for r in rows], [], 0
    if not a: return a, piv
    for col in range(len(a[0])):
        q = next((i for i in range(row, len(a)) if a[i][col] % p), None)
        if q is None: continue
        a[row], a[q] = a[q], a[row]; z = pow(a[row][col], -1, p)
        a[row] = [x * z % p for x in a[row]]
        for i, o in enumerate(a):
            if i != row and o[col] % p:
                z = o[col]; a[i] = [(x - z * y) % p for x, y in zip(o, a[row])]
        piv.append(col); row += 1
        if row == len(a): break
    return a[:row], piv
def nullspace(eqs, n, p):
    red, piv = rref(eqs, p); out = []
    for j in (j for j in range(n) if j not in piv):
        v = [0] * n; v[j] = 1
        for row, c in zip(red, piv): v[c] = -row[j] % p
        out.append(tuple(v))
    return out
def solve(eqs, rhs, n, p):
    red, piv = rref([list(e) + [b % p] for e, b in zip(eqs, rhs)], p)
    if any(not any(r[:n]) and r[n] for r in red): return None
    known = {c: r[n] for r, c in zip(red, piv) if c < n}
    return tuple(known.get(i, 0) for i in range(n))
def monomials(f, p, r):
    x, out = mod((0, 1), f, p), [pad((1,), r)]
    for _ in range(r - 1): out.append(mulmod(out[-1], x, f, p))
    return out
def frobenius_ideal(f, p, r, d):
    x, rows = mod((0, 1), f, p), []
    for b in monomials(f, p, r):
        g, h = sub(powmod(b, p ** d, f, p), b, p), pad((1,), r)
        for _ in range(r): rows.append(mulmod(h, g, f, p)); h = mulmod(h, x, f, p)
    return rref(rows, p)[0]
def annihilator(I, f, p, r):
    if not I: return monomials(f, p, r)
    bs, eqs = monomials(f, p, r), []
    for g in I:
        cols = [mulmod(b, g, f, p) for b in bs]
        eqs += [[c[t] for c in cols] for t in range(r)]
    return nullspace(eqs, r, p)
def identity_on(B, f, p, r):
    if not B: return (0,) * r
    m = len(B); prods = [[mulmod(B[l], j, f, p) for l in range(m)] for j in B]
    eqs = [[prods[k // r][l][k % r] for l in range(m)] for k in range(m * r)]
    c = solve(eqs, [B[k // r][k % r] for k in range(m * r)], m, p); assert c is not None
    e = (0,) * r
    for coef, row in zip(c, B): e = add(e, scale(row, coef, p), p)
    assert mulmod(e, e, f, p) == e and all(mulmod(e, j, f, p) == j for j in B)
    return e
def split_signs(blocks, units, f, p):
    inv2 = pow(2, -1, p)
    for u in units:
        cache = {d: powmod(u, (p ** d - 1) // 2, f, p) for d in {d for d, _ in blocks}}
        blocks = [(d, y) for d, e in blocks for ev in [mulmod(e, cache[d], f, p)] for y in
                  (scale(add(e, ev, p), inv2, p), scale(sub(e, ev, p), inv2, p)) if any(y)]
    return blocks
def support(e, factors, p):
    vals = [mod(e, g, p) for g in factors]
    assert all(v in ((0,), (1,)) for v in vals)
    return tuple(j for j, v in enumerate(vals) if v == (1,))
def oracle_rows(factors, units, p):
    def sign(g, u):
        v = powmod(mod(u, g, p), (p ** (len(g) - 1) - 1) // 2, g, p)
        assert not any(v[1:]) and v[0] in (1, p - 1)
        return 1 if v[0] == 1 else -1
    return [tuple(sign(g, u) for u in units) for g in factors]
def oracle_partition(factors, rows, k):
    return {tuple(j for j, g in enumerate(factors) if (len(g) - 1, rows[j][:k]) == key)
            for key in {(len(g) - 1, rows[j][:k]) for j, g in enumerate(factors)}}

def check_case(p, N, factors, units):
    deg = [len(g) - 1 for g in factors]; r = sum(deg); f = (1,)
    for g in factors: f = mul(f, g, p)
    assert len(f) - 1 == r and p % 2 == 1
    exact, blocks, total, supp, seen, x = {}, [], (0,) * r, {}, set(), mod((0, 1), f, p)
    for d in range(1, r + 1):
        I = frobenius_ideal(f, p, r, d); J = annihilator(I, f, p, r)
        assert all(len(rref(list(I) + [mulmod(x, g, f, p)], p)[0]) == len(I) for g in I)
        assert all(not any(mulmod(a, g, f, p)) for a in J for g in I) and len(I) + len(J) == r
        e = identity_on(J, f, p, r)
        assert set(support(e, factors, p)) == {j for j in range(len(factors)) if d % deg[j] == 0}
        for q in range(1, d):
            if d % q == 0: e = sub(e, exact[q], p)
        exact[d] = e
        if any(e):
            blocks.append((d, e)); total = add(total, e, p); inds = support(e, factors, p)
            assert all(deg[j] == d for j in inds) and not seen & set(inds)
            seen.update(inds); supp[d] = len(inds)
    assert seen == set(range(len(factors))) and total == pad((1,), r)
    assert all(mulmod(e, e, f, p) == e for _, e in blocks)
    assert all(not any(mulmod(e1, e2, f, p)) for i, (_, e1) in enumerate(blocks)
               for _, e2 in blocks[i + 1:])
    rows = oracle_rows(factors, units, p); splits = [split_signs(blocks, units[:k], f, p) for k in range(len(units) + 1)]
    for k, got in enumerate(splits):
        assert {support(e, factors, p) for _, e in got} == oracle_partition(factors, rows, k)
    if sum(d == 2 for d in deg) > 1:
        coarse = [len(support(e, factors, p)) for d, e in splits[1] if d == 2]
        fine = [len(support(e, factors, p)) for d, e in splits[2] if d == 2]
        assert coarse == [2] and fine == [1, 1]
    final, keys = splits[-1], []
    assert all(mulmod(e, e, f, p) == e for _, e in final)
    assert all(not any(mulmod(e1, e2, f, p)) for i, (_, e1) in enumerate(final) for _, e2 in final[i + 1:])
    for d, e in final:
        row = []
        for u in units:
            w = mulmod(e, powmod(u, (p ** d - 1) // 2, f, p), f, p)
            assert w in (e, scale(e, -1, p)); row.append(1 if w == e else -1)
        keys.append((d, tuple(row)))
        assert all(rows[j] == tuple(row) and deg[j] == d for j in support(e, factors, p))
    want = {(deg[j], rows[j]) for j in range(len(factors))}
    assert len(keys) == len(set(keys)) == len(want) and set(keys) == want
    print(f'case p={p} N={N} r={r} degrees={tuple(deg)} units={len(units)}')
    tag = '; degree-2 1->2' if sum(d == 2 for d in deg) > 1 else ''
    print(f'  ideals/annihilators/identities/exact supports {supp}: OK{tag}; final={len(final)} rows={len(set(keys))} oracle OK')
    return final

def main():
    print('Python ' + python_version())
    check_case(5, 385, [(1, 1), (2, 0, 1), (3, 0, 1), (1, 1, 0, 1)],
               [(1, 0, 1), (2, 1), (4, 1)])
    final = check_case(3, 45, [(1, 1), (2, 1), (1, 0, 1)], [(0, 1), (2,), (0, 0, 1)])
    f3, x2 = (2, 0, 0, 0, 1), (0, 0, 1); assert 45 % 9 == 0 and all(mod(x2, g, 3) != (0,) for g in [(1, 1), (2, 1), (1, 0, 1)])
    for d, e in final:
        assert mulmod(e, powmod(x2, (3 ** d - 1) // 2, f3, 3), f3, 3) == e
    print('  square x^2 has all +1 signs: OK\n  all checks passed')
if __name__ == '__main__': main()
