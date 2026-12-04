"""CPython 3; standard library. Exhaustive binary Walsh and CRT norm-parity checks.
Run python3 checks/dense_jacobi_graph.py; expected: all tables PASS. Not asymptotic evidence.
"""
from collections import Counter
from itertools import combinations, product
from sys import version


def parity(x):
    return x.bit_count() & 1


def table(n, edge_mask, edges):
    m = [0] * n
    terms = []
    for j, (s, t) in enumerate(edges):
        if (edge_mask >> j) & 1:
            m[s] |= 1 << t
            m[t] |= 1 << s
            terms.append((1 << s) | (1 << t))
    vs = range(1 << n)
    q = [sum((x & t) == t for t in terms) % 2 for x in vs]
    ker = [h for h in vs if not any(parity(h & row) for row in m)]
    for k in vs:
        amp = sum((-1) ** (q[x] ^ parity(k & x)) for x in vs)
        supported = all(parity(k & h) == q[h] for h in ker)
        assert amp ** 2 == ((1 << n) * len(ker) if supported else 0)
    return len(ker)


def graphs():
    for n in range(6):
        edges = list(combinations(range(n), 2))
        null = [table(n,m,edges) for m in range(1 << len(edges))]
        assert sum(x*x for x in null) <= 15 * len(null)
        # Includes the degenerate, identical, and complementary local matrices.
        for b in {0, (1 << len(edges))-1, 1 if edges else 0}:
            assert sum(x * null[m ^ b] for m,x in enumerate(null)) <= 15 * len(null)
        print(f'{n} vertices: all Walsh supports, two kernel moments PASS')


def interpolation(r):
    counts = Counter()
    for a,b,c,d in product(range(r), repeat=4):
        row = [(a+b*x+c*y+d*x*y) % r for x,y in product((-1,1), repeat=2)]
        if all(row):
            norm = row[0]*row[1]*row[2]*row[3] % r
            counts[pow(norm, (r-1)//2, r) == 1] += 1
    assert counts[True] == counts[False] == (r-1)**4 // 2
    return counts


if __name__ == '__main__':
    print('CPython', version.split()[0])
    graphs()
    p,q = interpolation(3),interpolation(7)
    for b in (0,1):
        assert p[0]*q[b] == p[1]*q[b^1]
    print('N=21: both prescribed joint parities have fair local edge bits, PASS')
