"""Finite exact control for claims/strict-sequential-factorization-pzk.md.
Run: python3 checks/strict_factor_witness_spine.py (Python >=3.8, stdlib).
Expected: strict spine, witness recognition and transcript weights: OK.
A verifier node can accept neither, one or both challenges, or halt before
issuing one. Counter keys include the actual challenges and answers.
"""
from collections import Counter
from itertools import product
from math import isqrt
from platform import python_version


def prime(x):
    return x >= 2 and all(x % p for p in range(2, isqrt(x) + 1))


def canonical_byte(N, w):
    # Two slots: 2 bits each for a prime and its exponent.
    previous = 0
    value = 1
    ended = False
    for shift in (4, 0):
        base = (w >> (shift + 2)) & 3
        exponent = (w >> shift) & 3
        if (base, exponent) == (0, 0):
            ended = True
        elif ended or not prime(base) or base <= previous or not exponent:
            return False
        else:
            value *= base ** exponent
            previous = base
    return value == N


def reply(tree, node, bit, secret):
    # Valid response z(b) = r + b e mod 7; the two answers extract e.
    # Terminal strings are observable, including a verifier that just halts.
    mask = tree[node - 1]
    if mask < 0:
        return ('halt', node)
    if not (mask >> bit) & 1:
        return ('reject', node, bit, (3 * node + bit + 1) % 7)
    return ('ok', node, bit, (3 * node + bit * secret) % 7)


def real(tree, K, bits, secret, label):
    node = 1
    view = []
    for j in range(K):
        b = (bits >> (K - 1 - j)) & 1
        ans = reply(tree, node, b, secret)
        view.append(ans)
        if ans[0] != 'ok':
            return tuple(view)
        node = 2 * node + b
    return tuple(view) + (('continue', label),)


def walk(tree, K, secret):
    node, prefix = 1, ()
    rejections = []
    for _ in range(K):
        a = [reply(tree, node, j, secret) for j in (0, 1)]
        good = [j for j in (0, 1) if a[j][0] == 'ok']
        if len(good) == 2:
            return ('normal', (a[1][-1] - a[0][-1]) % 7)
        if not good:
            return ('normal', None)
        b, = good
        rejections.append(prefix + (a[1 - b],))
        prefix += (a[b],)
        node = 2 * node + b
    return ('single', (prefix, rejections))


def count_views(tree, K, N=45, q=5, c=11):
    # Small exactly-one-word predicate: p^2*q=N. The canonical-record
    # predicate used in the theorem is checked separately, below.
    M = 1 << K
    # Independent real-branch reference: binding case c = 11*w^2 mod 45.
    # Its bit = the nonsquare sign at 3. A valid word gives the same label.
    secret = int(pow(c, (3 - 1) // 2, 3) != 1)
    target = Counter(real(tree, K, x, secret, secret) for x in range(M))
    mode, data = walk(tree, K, secret)
    simulated = Counter()
    for W in range(M):
        for U in range(M):
            if not U:
                key = 'FAIL'
            elif mode == 'normal':
                key = real(tree, K, W, secret, data)
            elif W * W * q == N and prime(W):
                passing, _ = data
                label = int(pow(c, (W - 1) // 2, W) != 1)
                key = passing + (('continue', label),)
            else:
                _, rejects = data
                key = rejects[K - U.bit_length()]
            simulated[key] += 1
    assert simulated.pop('FAIL') == M
    assert simulated == Counter({view: mass * (M - 1)
                                 for view, mass in target.items()})
    return mode, target, simulated


def check_two_rounds():
    # The second verifier tree changes with the first-round messages. The
    # STOP transcript is deliberately unrelated to any rejected GO prefix.
    K, L = 2, 2
    M, J = 1 << K, 1 << L
    first = (1, 2, -1)
    _, target, simulated = count_views(first, K)
    genuine, accepted = Counter(), Counter()
    for hist, weight in target.items():
        nxt = (3, 0, 2) if hist[-1][0] == 'continue' else (2, 2, 1)
        _, t2, s2 = count_views(nxt, K)
        for end in t2:
            genuine[(hist, end)] += weight * t2[end]
            accepted[(hist, end)] += simulated[hist] * s2[end] * (J - 1)**2
    denominator = (M * M * J)**2
    go = ((M - 1) * (J - 1))**2
    assert all(w * go == accepted[v] for v, w in genuine.items())
    accepted['STOP-before-first-message'] = denominator - sum(accepted.values())
    assert accepted['STOP-before-first-message'] == denominator - M**2 * go


if __name__ == '__main__':
    for N in (1, 2, 3, 6, 8, 9, 12, 18, 27, 72):
        assert sum(canonical_byte(N, w) for w in range(256)) == 1
    # Exhaust every labelled two-round challenge tree, including a verifier
    # that halts early or selectively rejects based on the chosen challenge.
    for tree in product(range(-1, 4), repeat=3):
        count_views(tree, 2)
    # Every possible singleton prefix at greater depth; every first reject
    # must retain its original transcript, not just its total probability.
    for path in range(16):
        tree, node = [3] * 15, 1
        for j in range(4):
            b = (path >> (3-j)) & 1
            tree[node - 1] = 1 << b
            node = 2 * node + b
        assert count_views(tree, 4)[0] == 'single'
    check_two_rounds()
    print('strict spine, witness recognition and transcript weights: OK',
          '(Python ' + python_version() + ')')
