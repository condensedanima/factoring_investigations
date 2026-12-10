"""CPython 3.14; stdlib. Run python3 checks/cubic_quartic_compression.py.
Expected: all four split square classes and both inert orientations pass;
12 preimages/t for the planted map, 4 of 16 index pairs miss the factor.
The small-prime enumerations are diagnostics, not an inversion algorithm.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd
from shanks_cubic_readouts import Shanks
from shanks_unselected_graph import params, torus


def add(A, *xs):
    return tuple(sum(row) % A.r for row in zip(*xs))


def scale(A, n, x):
    return tuple(n*v % A.r for v in x)


def norm(A, x):
    y = A.deck(x)
    t = A.mul(x, A.mul(y, A.deck(y)))
    assert t[1:] == (0, 0)
    return t[0]


def inv(A, x):
    y = A.deck(x)
    return scale(A, pow(norm(A, x), -1, A.r), A.mul(y, A.deck(y)))


def good(r, t):
    return (t*t+3*t+9) % r != 0


@cache
def roots(r, t):
    return tuple(y for y in range(r) if ((y*y-t)**2-8*y+4*t+12) % r == 0)


def projective(r):
    for i, j in product(range(r), repeat=2):
        yield 1, i, j
    for j in range(r):
        yield 0, 1, j
    yield 0, 0, 1


def mixed_classes(r, kind):
    t0 = params(r, kind)[0]
    A = Shanks(t0, r)
    T, squares = torus(r, t0)
    left = set(T)
    reps = []
    for b in projective(r):
        if not norm(A, b):
            continue
        u = A.mul(b, inv(A, A.deck(b)))
        if u not in left:
            continue
        left.difference_update(A.mul(u, s) for s in squares)
        reps.append((u, b))
        if not left:
            break
    assert not left and len(reps) == (1 if kind else 4)
    for u, b in reps:
        witness = {z for z in T if A.mul(z, z) == u}
        images = Counter()
        # The linear Hilbert-90 formula works even when the first trial is zero.
        hits = 0
        for h in (A.one, A.x, A.mul(A.x, A.x)):
            hh = A.deck(h)
            B = add(A, h, A.mul(u, hh), A.mul(A.mul(u, A.deck(u)), A.deck(hh)))
            assert B == A.mul(u, A.deck(B))
            hits += bool(norm(A, B))
        assert hits and b == A.mul(u, A.deck(b))
        conic_size = 0
        for w in projective(r):
            bw = A.mul(b, A.mul(w, w))
            if A.tr(bw):
                continue
            conic_size += 1
            if not norm(A, w):
                continue
            f = A.mul(w, inv(A, A.deck(w)))
            x = A.mul(u, A.mul(f, f))
            t = A.tr(x)
            if not good(r, t):
                continue
            images[t] += 1
            assert {A.tr(A.mul(z, f)) for z in witness} == set(roots(r, t))
            for y in roots(r, t):
                den = add(A, scale(A, y*y-t, A.one), scale(A, 2, x))
                v = A.mul(scale(A, 2, add(A, A.one, scale(A, y, x))), inv(A, den))
                assert A.mul(v, v) == x and A.tr(v) == y
                assert A.mul(v, inv(A, f)) in witness
                z = (t+2-y*y)*pow(2, -1, r) % r
                assert ((y-1)**2+z*z+1) % r == 0
        assert conic_size == r+1 and sum(images.values()) >= r+1-14
        matching = (s for s in params(r, kind) if len(roots(r, s)) == len(witness))
        assert images == Counter({s: {4: 12, 0: 4, 1: 3}[len(witness)] for s in matching})
        assert len(witness) == (1 if kind else (4 if u in squares else 0))
    return len(reps)


def scalar_pencils(r):
    # The actual scalar-to-scalar sampler has the public conic point 1.
    for t in range(r):
        if not good(r, t):
            continue
        A = Shanks(t, r)
        k = A.kind()
        b = add(A, A.one, A.x, A.mul(A.x, A.deck(A.x)))
        assert norm(A, b) and A.tr(b) == 0 and A.mul(A.x, A.deck(b)) == b
        out, points = Counter(), set()
        for v in [(0, 1, s) for s in range(r)]+[(0, 0, 1)]:
            bv = A.mul(b, v)
            w = add(A, scale(A, A.tr(A.mul(bv, v)), A.one), scale(A, -2*A.tr(bv), v))
            pivot = next(c for c in w if c)
            points.add(scale(A, pow(pivot, -1, r), w))
            assert A.tr(A.mul(b, A.mul(w, w))) == 0
            if norm(A, w):
                f = A.mul(w, inv(A, A.deck(w)))
                s = A.tr(A.mul(A.x, A.mul(f, f)))
                if good(r, s):
                    out[s] += 1
        c = len(roots(r, t))
        targets = [s for s in params(r, k) if len(roots(r, s)) == c]
        assert len(points) == r+1
        assert out == Counter({s: {4: 12, 0: 4, 1: 3}[c] for s in targets})


def planted(r):
    tape = defaultdict(list)
    for a, b in product(range(1, r), repeat=2):
        if (a*a+b*b+1) % r:
            continue
        v = a*pow(b, -1, r) % r, b, pow(a, -1, r)
        t = sum(x*x for x in v) % r
        if not good(r, t):
            continue
        ys = tuple((s*v[0]+h*v[1]+s*h*v[2]) % r for s, h in product((1, -1), repeat=2))
        assert set(ys) == set(roots(r, t)) and len(set(ys)) == 4
        tape[t].append(ys)
    assert set(tape) == {t for t in range(r) if good(r, t) and len(roots(r, t)) == 4}
    assert tape and all(len(rows) == 12 for rows in tape.values())
    for t, rows in tape.items():
        for y in roots(r, t):
            assert Counter(row.index(y) for row in rows) == {i: 3 for i in range(4)}
    return tape


def crt(a, p, b, q):
    return a + p*((b-a)*pow(p, -1, q) % q)


def main():
    p, q = 31, 37
    for r in (p, q):
        assert [mixed_classes(r, k) for k in range(3)] == [4, 1, 1]
        scalar_pencils(r)
        print(f'r={r}: four split cosets, both inert orientations; all scalar pencils have exact 12/4/3 class multiplicities')
    P, S = planted(p), planted(q)
    a, b = next(iter(P)), next(iter(S))
    s, h = P[a][0], S[b][0]
    known = [crt(x, p, z, q) for x, z in zip(s, h)]
    n = p*q
    result = Counter()
    for i, j in product(range(4), repeat=2):
        y = crt(s[i], p, h[j], q)
        d = {gcd(n, y-z) for z in known}
        result[any(1 < k < n for k in d)] += 1
    assert result == {True: 12, False: 4}
    # On a mixed instance distinct global roots always recover the inert factor.
    b = next(t for t in range(q) if good(q, t) and len(roots(q, t)) == 1)
    ys = [crt(z, p, roots(q, b)[0], q) for z in s]
    assert len(set(ys)) == 4 and all(gcd(n, y-z) == q for y in ys for z in ys if y != z)
    # Three-valued local behavior: include the double-transposition/no-root case.
    assert any(good(p, t) and not roots(p, t) for t in range(p))
    print('12 planted preimages/t locally; 12/16 totally split CRT alignments factor; all mixed collisions factor')


if __name__ == '__main__':
    main()
