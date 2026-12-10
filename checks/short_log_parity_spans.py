"""Exact GF(2) short-log span tests. Reproduce: python3 checks/short_log_parity_spans.py

Linux, CPython 3, NumPy and SageMath/M4RI for --case toy; --case scale uses only
stdlib and the adjacent Jacobi routine. All displacements, including test labels,
are known. The two tests use different dimensions and windows; see the dated log.
"""
import argparse
import json
import struct
import subprocess
import sys
import zlib
from itertools import chain, combinations
from math import gcd, isqrt
from random import Random
from tempfile import TemporaryFile

from paired_torus_gap import jac


def is_prime(n):
    return n == 2 or n > 2 and n % 2 == 1 and all(n % d for d in range(3, isqrt(n) + 1, 2))


def certify_order(h, modulus, r, prime_divisors):
    left = r
    for f in prime_divisors:
        assert is_prime(f) and left % f == 0 and pow(h, r // f, modulus) != 1
        while left % f == 0:
            left //= f
    assert left == 1 and pow(h, r, modulus) == 1


def orbit_rank(modulus, h, r, s):
    """Rank of [1; raw bits; all square-free bit pairs] on a whole unit orbit.

    Store one bit per orbit point in each feature plane. Sage's public 1-bit
    PNG reader transfers packed rows to M4RI without constructing scalar entries.
    Both constant planes make the rank independent of the PNG reader's polarity.
    """
    import numpy as np
    import sage.all  # initialize the Sage matrix parents
    from sage.matrix.matrix_mod2_dense import from_png

    n = modulus.bit_length()
    shifts = [0] + [1 << j for j in range(n)]
    labels = np.empty(r, dtype=np.uint64)
    y = s
    for t in range(r):
        labels[t] = y
        y = h * y % modulus
    assert y == s and modulus.bit_length() * 2 < 64
    planes = []
    for j in shifts:
        high = (((labels * pow(h, j, modulus)) % modulus) << n) // modulus
        for k in range(n):
            bits = (high >> (n - 1 - k)) & 1
            planes.append(int.from_bytes(np.packbits(bits, bitorder="big").tobytes(), "big"))
    width = (r + 7) // 8
    one = ((1 << r) - 1) << (8 * width - r)
    d = len(planes) * (len(planes) + 1) // 2
    rows = chain((0, one), planes, (a & b for a, b in combinations(planes, 2)))
    with TemporaryFile() as image:
        def chunk(kind, data):
            image.write(struct.pack(">I", len(data)))
            image.write(kind)
            image.write(data)
            image.write(struct.pack(">I", zlib.crc32(data, zlib.crc32(kind))))

        image.write(b"\x89PNG\r\n\x1a\n")
        chunk(b"IHDR", struct.pack(">IIBBBBB", r, d + 2, 1, 0, 0, 0, 0))
        compressor = zlib.compressobj(0)
        for row in rows:
            data = compressor.compress(b"\0" + row.to_bytes(width, "big"))
            if data:
                chunk(b"IDAT", data)
        chunk(b"IDAT", compressor.flush())
        chunk(b"IEND", b"")
        image.flush()
        matrix = from_png(f"/proc/self/fd/{image.fileno()}")
    assert matrix.dimensions() == (d + 2, r)
    return int(matrix.rank())


def toy():
    import numpy
    from sage.version import version as sage_version

    p, q, g = 311, 419, 3
    nmod, h = p * q, g * g
    n = nmod.bit_length()
    m = n * (n + 1)
    d = m * (m + 1) // 2
    l = d // 3
    r = (p - 1) * (q - 1) // 4
    assert is_prime(p) and is_prime(q) and p % 4 == q % 4 == 3 and 2 * l < r
    certify_order(h, nmod, r, (5, 11, 19, 31))
    assert jac(2, nmod) == -1
    ranks = [orbit_rank(nmod, h, r, s) for s in (1, 2)]
    assert ranks == [r, r], (ranks, r)  # this rank, not the dimension count, is the certificate
    # H is all squares; H, -H, 2H, -2H are the four cosets. Negating y
    # complements all interval bits, preserving affine dependencies after the lift.
    # Thus exact counts below follow for EVERY unit anchor with no sample draws.
    held = r - 2 * l
    counts = [[(held + 1) // 2, 0, 0, 0], [held // 2, 0, 0, 0]]
    return dict(p=p, q=q, N=nmod, g=g, i=1, h=h, order=r, n=n, m=m, D=d, L=l,
                T=r, rank_anchors=[1, 2], homogeneous_orbit_ranks=ranks,
                unit_anchors=(p - 1) * (q - 1), nonunit_anchors=p + q - 1,
                held_interval=[2 * l, r], held_per_unit_anchor=counts,
                numpy=numpy.__version__, sage=sage_version,
                m4ri=subprocess.check_output(['pkg-config', '--modversion', 'm4ri'], text=True).strip())


def lift(x, m):
    """Raw bits followed by distinct pair products, packed into one Python int."""
    v, shift = x, m
    for j in range(m - 1):
        if x >> j & 1:
            v |= (x >> (j + 1)) << shift
        shift += m - j - 1
    return v


class AffineSpan:
    def __init__(self, first):
        self.origin = first
        self.pivots = {}

    def remainder(self, x):
        x ^= self.origin
        while x:
            pivot = self.pivots.get(x.bit_length())
            if pivot is None:
                break
            x ^= pivot
        return x

    def add(self, x):
        x = self.remainder(x)
        if x:
            self.pivots[x.bit_length()] = x


def classify(values, test_start, l):
    spans = [AffineSpan(values[0]), AffineSpan(values[1])]
    seen = [set(), set()]
    for t in range(2 * l):
        seen[t % 2].add(values[t])
        if t >= 2:
            spans[t % 2].add(values[t])
    hits, counts = [], [[0] * 4 for _ in (0, 1)]
    same_copies = other_copies = 0
    for i in range(test_start, len(values)):
        x = values[i]
        b = (i - test_start) % 2  # tests arrive in known even/odd pairs
        pair = (spans[0].remainder(x) == 0, spans[1].remainder(x) == 0)
        hits.append(pair)
        correct, wrong = pair[b], pair[1 - b]
        category = int(correct) if correct == wrong else (2 if correct else 3)
        counts[b][category] += 1
        same_copies += x in seen[b]
        other_copies += x in seen[1 - b]
    return dict(L=l, affine_ranks=[len(a.pivots) for a in spans], held=counts,
                identical_training_feature=dict(correct=same_copies, wrong=other_copies),
                signed_sum=sum(row[2] - row[3] for row in counts)), hits


def experiment(N, h, r, anchor, js, ks, ts, ls, seed, even):
    # ts is the ordered held set. Trained labels are a contiguous prefix; the
    # matched permutation assigns labels consistently whenever shifted views coincide.
    prefix = list(range(2 * max(ls)))
    positions = prefix + ts
    assert min(ts) >= len(prefix) and max(ts) < r and len(set(ts)) == len(ts)
    training_views = {(t + j) % r for t in prefix for j in js}
    held_views = {(t + j) % r for t in ts for j in js}
    assert training_views.isdisjoint(held_views)
    queried = sorted(training_views | held_views)
    actual = {t: anchor * pow(h, t, N) % N for t in queried}
    assert len(set(actual.values())) == len(queried)
    perm = list(actual.values())
    Random(seed).shuffle(perm)
    n, m = N.bit_length(), len(js) * len(ks)
    result = []
    for mode, labels in [('arithmetic', actual), ('shuffle', dict(zip(queried, perm)))]:
        bits = {}
        for t, y in labels.items():
            high = (y << n) // N
            bits[t] = sum((high >> (n - 1 - k) & 1) << a for a, k in enumerate(ks))
        raw = [sum(bits[(t + j) % r] << (a * len(ks)) for a, j in enumerate(js)) for t in positions]
        quadratic = [lift(x, m) for x in raw]
        tag = mode == 'arithmetic' and even
        if tag:
            parity = [(1 - jac(labels[t], N)) // 2 for t in positions]
            assert all(x == ((t & 1) ^ parity[0]) for x, t in zip(parity, positions))
            tagged = [lift(x | (b << m), m + 1) for x, b in zip(raw, parity)]
            positive, _ = classify(parity, len(prefix), 1)
            result.append(dict(mode='Jacobi_only', **positive))
        # Include a full affine-span transition, not just a single underfilled rank.
        for l in ls:
            row, hits = classify(quadratic, len(prefix), l)
            result.append(dict(mode=mode, **row))
            if tag:
                row, tagged_hits = classify(tagged, len(prefix), l)
                assert all(new[b % 2] == old[b % 2] and not new[1 - b % 2]
                           for b, (old, new) in enumerate(zip(hits, tagged_hits)))
                result.append(dict(mode='arithmetic_plus_Jacobi', **row))
    return result


def scale():
    p, q = 549755815199, 1030792152539
    N, pp, qq = p * q, (p - 1) // 2, (q - 1) // 2
    assert all(is_prime(x) for x in (p, q, pp, qq)) and p % 4 == q % 4 == 3
    n, i = N.bit_length(), 1
    S = 1 << (((p + q - 2) // 2).bit_length() - 1)
    B = 1 << ((S // (64 * n)).bit_length() - 1)
    U = B >> i
    T = 1 << ((8 * U * n - 1).bit_length())
    full_m = n * (n + 1)
    full_l = (full_m * (full_m + 1) // 2) // 3
    js, ks = [0, 1, 1 << 5, 1 << (n - 1)], [0, n // 3, 2 * n // 3, n - 1]
    m = len(js) * len(ks)
    d = m * (m + 1) // 2
    ls = [d // 3, d, d + 16]
    pairs, seed = 256, 20261204
    assert U > 2 * full_l and 2 * max(ls) < 2 * full_l < T <= pp * qq // 4
    ts = [t for a in Random(seed).sample(range(full_l, T // 2), pairs) for t in (2 * a, 2 * a + 1)]
    rng = Random(seed + 1)
    bases = [rng.randrange(1, N) for _ in range(3)]
    trials = []
    for index, g in enumerate(bases + [2]):
        even = index == len(bases)
        h, r = (g, 2 * pp * qq) if even else (g * g % N, pp * qq)
        assert gcd(g, N) == 1
        certify_order(h, N, r, ((2,) if even else ()) + (pp, qq))
        if even:
            assert jac(h, N) == -1
        anchors = [1] if even else [1, rng.randrange(N)]
        for j, s in enumerate(anchors):
            assert gcd(s, N) == 1
            perm_seed = seed + 100 * (index + 1) + j
            rows = experiment(N, h, r, s, js, ks, ts, ls, perm_seed, even)
            trials.append(dict(g=g, h=h, order=r, anchor=s, jacobi_control=even,
                               permutation_seed=perm_seed, rows=rows))
    return dict(p=p, q=q, N=N, n=n, S=S, B=B, U=U, T=T, i=i, eta=f'1/{n}',
                full_L=full_l, shifts=js, bit_indices=ks, m=m, D=d, training=ls,
                held_interval=[2 * full_l, T], even_odd_pairs=pairs, seed=seed, trials=trials)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', choices=['toy', 'scale', 'both'], default='both')
    case = parser.parse_args().case
    out = dict(python=sys.version.split()[0], held_count_order=['neither', 'both', 'correct_only', 'wrong_only'],
               parity_order=['even', 'odd'], interval_convention='[start,end)')
    if case != 'scale':
        out['toy'] = toy()
    if case != 'toy':
        out['scale'] = scale()
    print(json.dumps(out, indent=2))
