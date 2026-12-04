"""Scaled exact checks for the progression and one-seed constructions.

Run: python3 checks/contracting_smooth_returns.py (Python 3, standard library).
No RNG. Enumerates every seed on the listed small moduli. Expected: a first-return
sum equal to the lengths of the marked cycles for every base, no false order
multiple, and the 77 progression lifting to (100,144,100) with determinant 480.
These tests do not check an asymptotic smoothness conjecture.
"""
from itertools import permutations
from math import gcd, prod
from sys import version


def valuations(x, primes):
    assert x >= 1
    out = []
    for p in primes:
        e = 0
        while x % p == 0:
            e += 1
            x //= p
        out.append(e)
    return tuple(out) if x == 1 else None


def seed_table(m, primes):
    n = m.bit_length()
    cap = n * (n - 1)
    weights = [(p**n - 1).bit_length() for p in primes]
    table = [[1] * (cap + 1)]
    for w in weights:
        row = table[-1].copy()
        for t in range(w, cap + 1):
            row[t] += row[t-w]
        table.append(row)
    return weights, table


def unrank(primes, weights, table, rank):
    t = len(table[0]) - 1
    assert 0 <= rank < table[-1][t]
    z = 1
    for i in range(len(primes) - 1, -1, -1):
        while rank >= table[i][t]:
            rank -= table[i][t]
            t -= weights[i]
            assert t >= 0
            z *= primes[i]
    assert rank == 0
    return z


def determinant(rows):
    # Independent small-matrix Leibniz formula, not a subexponential bit algorithm.
    n = len(rows)
    return sum((-1)**sum(perm[j] < perm[i] for i in range(n) for j in range(i+1, n))
               * prod(rows[i][j] for i, j in enumerate(perm)) for perm in permutations(range(n)))


def relation_row(i, d, v):
    assert sum(map(abs, v)) < d
    return [d * (i == j) - x for j, x in enumerate(v)]


def certified(m, primes, rows):
    E = determinant(rows)
    assert E > 0 and all(pow(b, E, m) == 1 for b in primes)
    return E


def split(m, primes, E):
    u = E
    while u % 2 == 0:
        u //= 2
    for p in primes:
        x = pow(p, u, m)
        while x != 1:
            d = gcd(x-1, m)
            if 1 < d < m:
                return d
            x = x*x % m
    return None


def recovered_leaves(m, primes, E):
    d = split(m, primes, E)
    if d is not None:
        return recovered_leaves(d, primes, E) + recovered_leaves(m//d, primes, E)
    # Independent small-input check: a chain may stop only at a prime power.
    p = next(i for i in range(2, m+1) if m%i == 0)
    rest = m
    while rest%p == 0:
        rest //= p
    assert rest == 1, (m, E)
    return [m]


def seed_case(m, primes):
    assert all(gcd(m, p) == 1 for p in primes)
    weights, table = seed_table(m, primes)
    M = table[-1][-1]
    seeds = {unrank(primes, weights, table, i) for i in range(M)}
    all_smooth = {i: v for i in range(1, m) if (v := valuations(i, primes)) is not None}
    cap = len(table[0])-1
    assert len(seeds) == M
    assert seeds == {i for i, v in all_smooth.items() if sum(a*b for a,b in zip(weights,v)) <= cap}
    assert all(i in seeds for i in all_smooth if i <= 2**(m.bit_length()-2))
    Q = 2*m.bit_length()+1
    rows = {z: [] for z in seeds}
    for i, p in enumerate(primes):
        step = pow(p, Q, m)
        visited = set()
        total_return = total_hit = 0
        for z in seeds:
            w = z
            first = None
            for j in range(1, m+1):
                visited.add(w)
                w = w * step % m
                if first is None and w in all_smooth:
                    first = j
                    v = [a-b for a,b in zip(all_smooth[w], all_smooth[z])]
                    rows[z].append(relation_row(i, Q*j, v))
                if w in seeds:
                    total_return += j
                    total_hit += first
                    break
            else:
                raise AssertionError('a unit permutation missed its starting point')
        assert total_hit <= total_return == len(visited)
    for rs in rows.values():
        E = certified(m, primes, rs)
        leaves = recovered_leaves(m, primes, E)
        assert prod(leaves) == m and (len(leaves) == 1) == (m == 29)
    return M


def lifts(m, primes, H):
    Q = (m*H).bit_length()+1
    rows, witnesses = [], []
    for i, p in enumerate(primes):
        a = pow(p, Q, m)
        for t in range(H):
            w = a+t*m
            v = valuations(w, primes)
            if v is not None:
                rows.append(relation_row(i, Q, v))
                witnesses.append(w)
                break
        else:
            return None
    return witnesses, certified(m, primes, rows)


def mask_case(m, primes, H):
    Q = 2*(m*H).bit_length()+1
    group = {x for x in range(1,m) if gcd(x,m) == 1}
    cover = {}
    for w in range(1,m*H+1):
        v = valuations(w, primes)
        if v is not None and w % m in group:
            cover.setdefault(w % m, v)
    misses = len(group)-len(cover)
    assert 0 < misses < len(group)  # the control must not assume full coverage
    rows = []
    empty_pair = False
    for i, p in enumerate(primes):
        a = pow(p, Q, m)
        pairs = [s for s in cover if s*a % m in cover]
        assert len(group)-len(pairs) <= 2*misses
        assert pairs
        empty_pair |= any(s not in pairs for s in group)
        # Prefer a nontrivial denominator to exercise signed valuations.
        s = max(pairs, key=lambda s: sum(cover[s]))
        u, v = cover[s*a % m], cover[s]
        rows.append(relation_row(i, Q, [x-y for x,y in zip(u,v)]))
    assert empty_pair
    E = certified(m, primes, rows)
    assert split(m, primes, E) in (7,11)
    return len(cover), len(group)


if __name__ == '__main__':
    print('Python', version.split()[0])
    cases = ((29,(2,3,5)), (35,(2,3)), (77,(2,3,5)), (7**2*11,(2,3,5)), (11*13*17,(2,3,5,7)))
    for m, ps in cases:
        print(f'm={m} seeds={seed_case(m,ps)}: unranking, returns and all order certificates OK')
    w, E = lifts(77, (2,3,5), 4)
    assert (w, E) == ([100,144,100], 480) and split(77, (2,3,5), E) in (7,11)
    assert lifts(77, (2,3), 1) is None
    print('77: lifts [100,144,100], E=480, proper split; missing-lift control OK')
    covered, total = mask_case(77,(2,3,5),2)
    print(f'77: signed common-mask rows split with only {covered}/{total} classes covered')
