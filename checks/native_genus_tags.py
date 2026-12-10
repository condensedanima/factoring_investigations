"""Run python3 checks/native_genus_tags.py (stdlib). Joint native bit tags on a
promised mixed opposite pair. The generator receives no primes, genus labels,
QR oracle, or actual J. Smaller examples exhaust every relevant native residue.
"""
from math import gcd
from platform import python_version
from random import Random

from common_scale_bit_calibration import common_scale
from paired_torus_gap import jac, leg


def unit(n, rng):
    while True:
        z = rng.randrange(1, n)
        if gcd(z, n) == 1:
            return z


def tag_words(n, d1, d2, words, rng, inverse=False):
    v1 = -d1 % n
    minus = v1*(-d2) % n
    e = (n-1)//2
    bits = 5 if n % 8 == 7 else 4
    m = 1 << bits
    inv0 = pow(e, -1, m)
    inv1 = pow(e-8*(1+(n+1)//4), -1, m) if bits == 5 else inv0
    out = []
    for u in words:
        z0, z1 = u*inv0 % m, u*inv1 % m
        signed_flip = z0 ^ (-z0 % m)
        genus_flip = z0 ^ z1
        base = (-z0 % m) if inverse else z0
        tags = []
        for bit in range(bits):
            mask = 1 << bit
            v = unit(n, rng)**2 % n
            if base & mask:
                v = v*minus % n
            if genus_flip & mask:
                v = 2*v % n
            if signed_flip & mask:
                v = v*v1 % n
            tags.append(v)
        out.append(tuple(tags))
    return tuple(out)


def tagged_batch(n, d1, d2, work, a, b, h, shots, rng, inverse=False):
    """`work` supplies the marked public target's actual forward operation."""
    ys = tuple(work(rng.randrange(a), rng.randrange(b)) for _ in range(shots))
    words = tuple(rng.randrange(a) for _ in range(shots))
    return (ys, common_scale(words, a), tuple((b//h)*u//a for u in words),
            tag_words(n, d1, d2, words, rng, inverse))


def controls():
    rng = Random(813)
    raw_words = tuple(range(64))
    total = 0
    for p, q in ((5, 3), (5, 11), (17, 7), (17, 71), (5, 7), (17, 19)):
        n, gap = p*q, (q-p)//2
        ds = [next(d for d in range(1, n) if jac(d, n) == -1 and leg(d, p) == s)
              for s in (1, -1)]
        square = {z*z % n for z in range(1, n) if gcd(z, n) == 1}
        for d1, d2 in (ds, ds[::-1]):
            for inverse in (False, True):
                log = (-1 if inverse else 1)*leg(d1, p)*gap
                words = tuple(log*j % 64 for j in raw_words)
                tags = tag_words(n, d1, d2, words, rng, inverse)
                for j, row in zip(raw_words, tags):
                    assert all(jac(t, n) == 1 for t in row)
                    assert sum((t not in square) << i for i, t in enumerate(row)) == j % (1 << len(row))
                    total += len(row)
                seed = 210
                ref = Random(seed)
                ys = tuple((ref.randrange(64)+log*ref.randrange(4)) % 2053 for _ in range(7))
                native = tuple(ref.randrange(64)*pow(log, -1, 64) % 64 for _ in range(7))
                batch = tagged_batch(n, d1, d2, lambda x, y: (x+log*y) % 2053,
                                     64, 4, 2, 7, Random(seed), inverse)
                assert batch[0] == ys
                assert all(sum((t not in square) << i for i, t in enumerate(row)) == j % (1 << len(row))
                           for row, j in zip(batch[3], native))
        # Verify uniformity of random-square masking separately from a sign test.
        non = next(t for t in range(1, n) if jac(t, n) == 1 and t not in square)
        for rep in (1, non):
            from collections import Counter
            mult = Counter(rep*z*z % n for z in range(1, n) if gcd(z, n) == 1)
            assert set(mult.values()) == {4} and len(mult) == len(square)
    print(f'Python {python_version()}: {total} native bit tags, 24 same-batch controls, 12 exact coset laws OK')


if __name__ == '__main__':
    controls()
