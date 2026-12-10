"""Finite Regev QFT and projected-character controls (standard library only).

Run: python3 checks/quantum_wave_lattice.py
Fixed inputs and numerical tolerances are in main(). No factors or orders are
used in the modular readout, the Fejer filter, or the character kernel.
"""

import cmath
import math
import platform
from collections import defaultdict
from fractions import Fraction
from itertools import product
from random import Random


def phase(x):
    return cmath.exp(2j * math.pi * x)


def graph_law(N, bases, D, R):
    """Direct positive QFT of (5); d=2 in the small comparison cases."""
    zrange = range(-D // 2, D // 2)
    states = []
    norm = 0.0
    for u, v in product(zrange, repeat=2):
        a = math.exp(-math.pi * (u * u + v * v) / R**2)
        h = pow(bases[0], 2 * u, N) * pow(bases[1], 2 * v, N) % N
        states.append((u, v, a, h))
        norm += a * a
    omega = [phase(j / D) for j in range(D)]
    law = []
    for j, k in product(range(D), repeat=2):
        fibres = defaultdict(complex)
        for u, v, a, h in states:
            fibres[h] += a * omega[(j * u + k * v) % D]
        law.append(sum(abs(x) ** 2 for x in fibres.values()) / (D**2 * norm))
    assert abs(sum(law) - 1) < 1e-12
    return law


def visible(N, bases, D, row=None):
    """Independent finite search; retain ordinary signed lifts, not just residues."""
    frequencies = None if row is None else {
        (s * row[0] % D, s * row[1] % D) for s in range(D)
    }
    return {(a, b) for a, b in product(range(1 - D, D), repeat=2)
            if (a or b) and (frequencies is None or (a % D, b % D) in frequencies)
            and pow(bases[0], 2 * a, N) * pow(bases[1], 2 * b, N) % N == 1}


def projected(law, D, row):
    out = [0.0] * D
    for i, x in enumerate(law):
        j, k = divmod(i, D)
        out[(row[0] * j + row[1] * k) % D] += x
    return out


def tv(a, b):
    return sum(abs(x - y) for x, y in zip(a, b, strict=True)) / 2


def finite_phase_law(D, R, v):
    w = [math.exp(-math.pi * (z / R) ** 2) for z in range(-D // 2, D // 2)]
    norm = D * sum(x * x for x in w)
    return [abs(sum(a * phase((j / D - v) * z)
                    for z, a in enumerate(w, -D // 2))) ** 2 / norm for j in range(D)]


def line_model(D, R, c, H):
    """Haar phase t*c/H; H large enough for the visible differences."""
    assert H > (D - 1) * sum(map(abs, c))
    out = [0.0] * (D * D)
    for t in range(H):
        first, second = (finite_phase_law(D, R, (x * t % H) / H) for x in c)
        for j, a in enumerate(first):
            for k, b in enumerate(second):
                out[D * j + k] += a * b / H
    return out


def fejer(D, M):
    if M == D:
        return [1.0] + [0.0] * (D - 1)
    return [abs(sum(phase(j * t / D) for j in range(M))) ** 2 / (D * M)
            for t in range(D)]


def circular_convolution(a, b):
    D = len(a)
    return [sum(x * b[(j - k) % D] for k, x in enumerate(a)) for j in range(D)]


def small_quotient_chain(N, bases, T, choose_root):
    """H with an exact character table, using only public powers and equality."""
    char = {1: Fraction(0)}
    powers = [b * b % N for b in bases]
    pending = list(range(len(powers)))
    while True:
        for i in pending:
            z, a = 1, powers[i]
            for s in range(1, T + 1):
                z = z * a % N
                if z in char:
                    break
            else:
                continue
            digit = choose_root(i, s)
            assert 0 <= digit < s
            angle = (char[z] + digit) / s
            enlarged = {}
            am = 1
            for m in range(s):
                for x, theta in char.items():
                    enlarged[x * am % N] = (theta + m * angle) % 1
                am = am * a % N
            assert len(enlarged) == s * len(char)
            char = enlarged
            pending.remove(i)
            break  # Retest the relative orders after enlarging H.
        else:
            return char, [powers[i] for i in pending]


def bin_integral(k, j, B):
    return 1 / B if not k else phase(k * j / B) * (phase(k / B) - 1) / (2j * math.pi * k)


def conditional_fejer_bins(N, char, powers, M, bins):
    """Exact mass formula (evaluated in double precision) for rectangular bins."""
    cells = list(product(*(range(b) for b in bins)))
    masses = [0j] * len(cells)
    hits = {}
    for k in product(range(1 - M, M), repeat=len(powers)):
        word = math.prod(pow(a, e, N) for a, e in zip(powers, k)) % N
        if word not in char:
            continue
        hits[k] = word
        coeff = phase(-float(char[word])) * math.prod(1 - abs(e) / M for e in k)
        for j, cell in enumerate(cells):
            masses[j] += coeff * math.prod(bin_integral(e, c, b)
                                           for e, c, b in zip(k, cell, bins))
    assert max(abs(m.imag) for m in masses) < 1e-12
    result = [m.real for m in masses]
    assert abs(sum(result) - 1) < 1e-12 and min(result) > -1e-12
    return result, hits


def gaussian_grid(D, ratio, v, tail=5):
    """Regev (3) in one coordinate, truncated at tail*D/R+1 labels.

    v is a Fraction. Only offsets from the exact integer centre use floats,
    so the grid size D is not a precision or enumeration limit.
    """
    center = D * v
    whole = math.floor(center)
    rem = float(center - whole)
    radius = math.ceil(tail * ratio) + 1
    offsets = range(-radius, radius + 1)
    weights = [math.exp(-2 * math.pi * ((i - rem) / ratio) ** 2) for i in offsets]
    return whole, offsets, weights


def main():
    print(platform.python_implementation(), platform.python_version())
    D, R = 16, 4
    fair = [1 / D] * D
    # Both use the published D and R range for d=2. The second relation is
    # already an identity over the positive rationals, while the first splits.
    actual_rows = []
    for N, bases, row, transverse in ((323, (2, 3), (1, 2), (-2, 1)),
                                      (10403, (2, 4), (2, -1), (1, 2))):
        rel = visible(N, bases, D)
        assert rel == {(m * row[0], m * row[1]) for m in range(-7, 8) if m}
        assert visible(N, bases, D, row) == rel
        q = graph_law(N, bases, D, R)
        gap = tv(q, line_model(D, R, transverse, 64))
        assert gap < 1e-12
        for other in ((1, 0), (0, 1), (3, 7)):
            assert not visible(N, bases, D, other)
            assert tv(projected(q, D, other), fair) < 1e-12
        p = projected(q, D, row)
        root = math.prod(pow(g, e, N) for g, e in zip(bases, row)) % N
        gcd = math.gcd(root - 1, N)
        assert (root, gcd) == ((18, 17) if N == 323 else (1, N))
        print(f'N={N} row={row} visible={len(rel)} root={root} gcd={gcd} '
              f'zero={p[0]:.9f} TV_fair={tv(p, fair):.9f} line_TV={gap:.2e}')
        actual_rows.append(p)
    assert tv(*actual_rows) < 1e-12

    # The narrow Fejer band kills a genuine non-uniform Fourier axis. An
    # integer wrap at +/-12 is just as real as the residue +/-4 here.
    N, bases = 85, (2, 3)
    ax = projected(graph_law(N, bases, D, R), D, (1, 0))
    rel = visible(N, bases, D, (1, 0))
    assert rel == {(i, 0) for i in (-12, -8, -4, 4, 8, 12)}
    blur = circular_convolution(ax, fejer(D, 4))
    assert tv(ax, fair) > .1 and tv(blur, fair) < 1e-12
    print(f'N=85 axis TV_fair={tv(ax, fair):.9f} Fejer_M4_TV={tv(blur, fair):.2e}')

    # The short subgroup has three possible characters. The remaining phase
    # sees a different coset for each one; sampling a fresh phase would erase it.
    N, M, B = 323, 16, 16
    short = pow(2, 12, N)
    orbit = [1]
    while (v := orbit[-1] * 4 % N) != 1:
        orbit.append(v)
    r = len(orbit)
    assert r == 36  # Reference only; the kernel does not receive r.
    conditioned = []
    for digit in range(3):
        char, powers = small_quotient_chain(N, (short, 2), 3, lambda i, s: digit)
        assert len(char) == 3 and powers == [4]
        out, hits = conditional_fejer_bins(N, char, powers, M, (B,))
        assert set(hits) == {(-12,), (0,), (12,)}
        # Independently integrate the squared wave over the selected character
        # extensions by midpoint quadrature. Use M terms, not modular hits.
        centres = [k / r for k in range(r) if (12 * k) % r == digit * (r // 3)]
        assert len(centres) == 12
        steps = 128
        ref = []
        for j in range(B):
            total = 0.0
            for c in centres:
                for a in range(steps):
                    x = (j + (a + .5) / steps) / B - c
                    total += abs(sum(phase(h * x) for h in range(M))) ** 2 / M
            ref.append(total / (B * steps * len(centres)))
        gap = tv(out, ref)
        assert gap < 2e-5
        print(f'condition={digit}/3 relative_order>3 hits={len(hits)-1} '
              f'bin0={out[0]:.9f} quadrature_TV={gap:.2e}')
        conditioned.append(out)
    assert tv(conditioned[0], conditioned[1]) > .05

    # A binary-size quotient-kernel draw, not a claim about an unknown L.
    # ratio=16 is the lower published D/R edge at dimension 64. Fraction
    # prevents loss of low centre bits on a grid larger than 2^53.
    D, ratio = 1 << 80, 16
    v = Fraction(2**117 + 123456789, 2**119 + 99)
    whole, offsets, weights = gaussian_grid(D, ratio, v)
    rng = Random(19)
    draws = rng.choices(offsets, weights=weights, k=4)
    assert 0 < whole < D and all(0 <= (whole + j) % D < D for j in draws)
    print(f'grid=2^80 centre={whole} terms={len(weights)} seeded_offsets={draws}')


if __name__ == '__main__':
    main()
