"""Finite checks for log/2026-12-06-replayed-excess-relations.md.

Run: python3 checks/replayed_excess_relations.py
Expected: graph lift: 4 kernel vectors; norm and fixed-residue checks passed
Standard library only. The tests do not measure asymptotic running times.
"""

from itertools import combinations
from math import gcd, prod


def xor_at(mask, words):
    result = 0
    for i, word in enumerate(words):
        if mask >> i & 1:
            result ^= word
    return result


def connected(source, target, edges):
    seen = {source}
    changed = True
    while changed:
        changed = False
        for u, v in edges:
            if (u in seen) != (v in seen):
                seen.update((u, v))
                changed = True
    return target in seen


def graph_check():
    # Vertex 0 is the omitted row: singletons, a parallel edge and a loop occur.
    edges = [(0, 1), (1, 2), (0, 2), (1, 2), (0, 0), (2, 3)]
    core = [1, 2, 2, 3, 1, 0]
    incidence = [((1 << u) ^ (1 << v)) >> 1 for u, v in edges]
    forest = [i for i, (u, v) in enumerate(edges)
              if not connected(u, v, edges[:i])]
    cycles = []
    for i, (u, v) in enumerate(edges):
        if i not in forest:
            path = [j for j in forest
                    if not connected(u, v, [edges[k] for k in forest if k != j])]
            cycles.append((1 << i) | sum(1 << j for j in path))
    labels = [xor_at(cycle, core) for cycle in cycles]
    assert labels == [1, 1, 1]  # Individual fundamental cycles all fail.
    lifted = {xor_at(mask, cycles) for mask in range(1 << len(cycles))
              if xor_at(mask, labels) == 0}
    direct = {mask for mask in range(1 << len(edges))
              if xor_at(mask, incidence) == xor_at(mask, core) == 0}
    assert lifted == direct and len(direct) == 4
    return len(direct)


def norm_check():
    n, r, s = 77, 13, 5
    c, rem = divmod(r*r + s*s - n, r)
    assert rem == 0 and c == 9 and c*c - 4*s*s == -19
    assert r*(c+2*s) == (r+s)**2 - n and c+2*s == 19
    assert r*(c-2*s) == (r-s)**2 - n and c-2*s == -1
    assert pow(8, 2, n) == -r % n
    # In Q(cuberoot(2)), theta-1 has norm 2-1 and a nonsquare image at 5.
    assert 3**3 % 5 == 2 and pow(3-1, 2, 5) == 4

    n, m, q = 31*43, 4, 5
    def f(x):
        return (x-m)**3 + 2*(x-m) + n
    assert all(f(x) % 3 != 0 for x in range(3))
    assert f(m) == n and gcd(2, n) == 1  # f'(m)=2
    norms = [f(m+q*j) for j in range(1, 9)]
    assert len(set(norms)) == len(norms)
    for length in range(1, len(norms)+1, 2):
        assert all(pow(prod(subset), 2, q) == q-1
                   for subset in combinations(norms, length))


if __name__ == '__main__':
    count = graph_check()
    norm_check()
    print(f'graph lift: {count} kernel vectors; norm and fixed-residue checks passed')
