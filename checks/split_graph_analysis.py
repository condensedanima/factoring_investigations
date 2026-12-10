"""CPython 3.14, stdlib. Run: python3 checks/split_graph_analysis.py

Exact split sign laws at (r,q)=(3,5),(29,43),(43,29),(227,317),(317,227).
The square law has no unit outcomes at r=3. The last pair comes from two
nearby products, 5*317=1585 and 7*227=1589. Independently enumerate every
width-5 bin collision for primes in (200,400] and multipliers in [5,10].
This diagnostic uses the primes, not just N=r*q. No inferred asymptotics.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from platform import python_version


def shortest(m, k):
    # The pigeonhole bound is ceil(sqrt(m)); centered residues minimize |j|.
    return min((max(h, abs(j)), h, j)
               for h in range(1, isqrt(m) + 2)
               for j in [(h * k + m // 2) % m - m // 2])


def split(r, q):
    m = r - 1
    chi = [0] + [1 if pow(x, m // 2, r) == 1 else -1 for x in range(1, r)]
    inv = [0] + [pow(x, -1, r) for x in range(1, r)]
    aq = [pow(x, q, r) for x in range(r)]
    classes = {(a, b): Counter() for a, b in product((-1, 1), repeat=2)}
    edge = Counter()
    for a, b in product(range(1, r), repeat=2):
        c = inv[a * b % r]
        first = (1 + a + aq[a] * inv[b]) % r
        second = (1 + b + aq[b] * inv[c]) % r
        third = (1 + c + aq[c] * inv[a]) % r
        key = chi[a], chi[b]
        classes[key][chi[first] * chi[second] * chi[third]] += 1
        if first == 0:
            edge[key] += 1
    for (a, b), law in classes.items():
        assert sum(law.values()) == m * m // 4
        assert 4 * edge[a, b] == r - 2 - chi[-1] * (a + b + a*b)
    assert classes[-1, -1] == classes[-1, 1] == classes[1, -1]
    all_points = sum(classes.values(), Counter())
    squares = classes[1, 1]

    def unit_mean(law):
        units = law[1] + law[-1]
        return Fraction(law[1] - law[-1], units) if units else None

    return shortest(m, q), (all_points[0], squares[0]), (unit_mean(all_points), unit_mean(squares))


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def bin_pairs(X, H):
    assert 5 * H * H < X - 1
    bins = defaultdict(list)
    for h in range(H, 2 * H + 1):
        if prime(h):
            for q in range(X + 1, 2 * X + 1):
                if prime(q):
                    bins[h*q // H].append((h, q))
    pairs = set()
    for bucket in bins.values():
        for (h, q), (l, r) in combinations(bucket, 2):
            pair = tuple(sorted((r, q)))
            assert q != r and h != l and pair not in pairs
            assert abs(h*q - l*r) < H and 2*H*abs(q-r) > X - H
            for p, s in (pair, pair[::-1]):
                assert H <= shortest(p-1, s)[0] <= 3 * H
            pairs.add(pair)
    return sorted(pairs)


if __name__ == '__main__':
    pairs = bin_pairs(200, 5)
    assert (227, 317) in pairs
    print(f'CPython {python_version()}; X=200 H=5 bin pairs: {pairs}')
    for r, q in ((3, 5), (29, 43), (43, 29), (227, 317), (317, 227)):
        triple, zeros, means = split(r, q)
        print(f'r={r} q={q}: (lambda,h,j)={triple}, zeros T,T^2={zeros}, '
              f'unit means T,T^2={means[0]},{means[1]}')
