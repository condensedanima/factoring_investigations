"""Small controls for coarse quartic-root decoding; no external packages.

All fields, searches, and the certified three-dimensional LLL basis are fixed
toy fixtures. No general factorer or lattice-reduction package is used.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd


def quartic(t, y, r):
    return ((y * y - t) ** 2 - 8 * y + 4 * t + 12) % r


def local(r):
    fibers = defaultdict(list)
    differences = Counter()
    # Unit coordinates put the projective conic in the unique chart C=1.
    for a, b in product(range(1, r), repeat=2):
        if (a * a + b * b + 1) % r:
            continue
        u, v, w = a * pow(b, -1, r) % r, b, pow(a, -1, r)
        t = (u * u + v * v + w * w) % r
        if not (t * t + 3 * t + 9) % r:
            continue
        ys = tuple(y % r for y in (u + v + w, u - v - w,
                                    -u + v - w, -u - v + w))
        assert len(set(ys)) == 4 and all(quartic(t, y, r) == 0 for y in ys)
        slope = (ys[0] - ys[1]) % r
        assert slope == 2 * (a * b + 1) * pow(a, -1, r) % r != 0
        differences[slope] += 1
        fibers[t].append(ys)

    split = {t: {x for x in range(r) if not quartic(t, x, r)} for t in range(r)
             if (t * t + 3 * t + 9) % r}
    assert set(fibers) == {t for t, roots in split.items() if len(roots) == 4}
    for t, tapes in fibers.items():
        assert len(tapes) == 12
        for j in range(4):
            assert Counter(ys[j] for ys in tapes) == {x: 3 for x in split[t]}
    assert max(differences.values()) <= 4
    print(f"r={r}: parameters={len(fibers)}, tapes={sum(differences.values())}, "
          f"difference values={len(differences)}, max fiber={max(differences.values())}")
    return fibers


def nearest_plane_fixture(rows):
    nmod = 3901
    slopes = [row[0] for row in rows]
    inv = pow(slopes[0], -1, nmod)
    basis = ((-4, 88, 231), (170, 161, -65), (185, -169, 44))
    dot = lambda u, v: sum(x * y for x, y in zip(u, v))
    for row in basis:
        assert all((v - row[0] * inv * a) % nmod == 0 for v, a in zip(row, slopes))
    (a, b, c), (d, e, f), (g, h, j) = basis
    assert abs(a * (e*j - f*h) - b * (d*j - f*g) + c * (d*h - e*g)) == nmod ** 2

    orthogonal = []
    for row in basis:
        v = row
        for u in orthogonal:
            mu = Fraction(dot(v, u), dot(u, u))
            assert abs(mu) <= Fraction(1, 2)
            v = [x - mu*y for x, y in zip(v, u)]
        if orthogonal:
            u = orthogonal[-1]
            assert dot(v, v) >= (Fraction(3, 4) - mu*mu) * dot(u, u)
        orthogonal.append(v)

    outputs = []
    for bits in (4, 5):
        step = 1 << (nmod.bit_length() - bits)
        target = [root // step * step - y2 for _, y2, root in rows]
        residual = target
        for row, u in reversed(list(zip(basis, orthogonal))):
            coeff = round(Fraction(dot(residual, u), dot(u, u)))
            residual = [x - coeff*y for x, y in zip(residual, row)]
        s = (target[0] - residual[0]) * inv % nmod
        outputs.append((s, gcd(s, nmod)))
    assert outputs == [(3266, 1), (1411, 83)]
    print(f"nearest plane, 4/5-bit prefixes (candidate,gcd): {outputs}")


def box_fixture(left, right):
    p, q = 47, 83
    nmod = p * q
    e = q * pow(q, -1, p)  # e = 1 mod p, 0 mod q; used only to generate truth.

    def crt(i, j):
        return (j + e * (i - j)) % nmod

    bits = 2
    step = 1 << (nmod.bit_length() - bits)
    candidates = set(range(nmod))
    counts = []
    histogram = Counter()
    first_three = []
    for tl, tr in product(sorted(left), sorted(right)):
        lt, rt = left[tl], right[tr]
        target = min(crt(i, j) for i, j in product(lt[0], rt[0]))
        # This toy oracle chooses the least root from (N,t), not from the tape.
        # Count all 144 labelings. Use just one favorable tape per distinct t
        # in the replay; the reduction instead takes unconditioned fresh tapes.
        for lrow, rrow in product(lt, rt):
            histogram[lrow.index(target % p), rrow.index(target % q)] += 1
        lrow = next(row for row in lt if row[0] == target % p)
        rrow = next(row for row in rt if row[1] == target % q)
        y1, y2 = crt(lrow[0], rrow[0]), crt(lrow[1], rrow[1])
        slope = (y1 - y2) % nmod
        assert gcd(slope, nmod) == 1 and (y2 + slope * e) % nmod == target
        if len(first_three) < 3:
            first_three.append((slope, y2, target))
        if len(candidates) > 1:
            prefix = target // step
            candidates = {s for s in candidates
                          if ((y2 + slope * s) % nmod) // step == prefix}
            counts.append(len(candidates))
    assert len(histogram) == 16 and set(histogram.values()) == {9 * len(left) * len(right)}
    assert candidates == {e}
    print(f"N={nmod}: all 16 local index pairs occur {min(histogram.values())} times each")
    print(f"{bits}-bit prefix box sizes: {counts}")
    print(f"decoded idempotent={e}, gcd={gcd(e, nmod)}")
    nearest_plane_fixture(first_three)


if __name__ == "__main__":
    data = {r: local(r) for r in (31, 47, 83, 193)}
    box_fixture(data[47], data[83])
