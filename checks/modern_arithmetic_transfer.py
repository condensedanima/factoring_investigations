"""Reciprocal Fourier readouts; run directly for small deterministic mathematical controls."""

from bisect import bisect_right
from cmath import exp
from collections import defaultdict
from fractions import Fraction
from itertools import accumulate
from math import cos, gcd, pi, sqrt, tau
from secrets import randbelow
from sys import version


def reciprocal(x, n):
    """Coordinatewise inverse with zero fixed, for squarefree n (also for prime n)."""
    d = gcd(x, n)
    if d == n:
        return 0
    if d == 1:
        return pow(x, -1, n)
    t = n // d
    return d * pow((x * d) % t, -1, t)


def four_root_bin(n, width, draw=randbelow):
    """Approximate Born bin sampler. No square, root, phase or factors are needed."""
    return draw(n) // width


def reciprocal_word(j, prime, cells, high):
    i = reciprocal(j, prime)
    return cells * i // prime if high else i % cells


def atan_unit(d, tolerance):
    x = Fraction(1, d)
    power, total, k = x, Fraction(0), 0
    while abs(power) / (2 * k + 1) > tolerance:
        total += power / (2 * k + 1)
        power *= -x * x
        k += 1
    return total


def fixed_cosines(b, q):
    """Integers at distance <1 from q*cos(2*pi*k/b), using alternating remainders."""
    tiny = Fraction(1, 256 * q)
    pi_mid = 16 * atan_unit(5, tiny) - 4 * atan_unit(239, tiny)
    table = []
    for k in range(b // 2 + 1):
        x2 = -(2 * k * pi_mid / b) ** 2
        term = total = Fraction(1)
        j = 0
        while True:
            term *= x2 / ((2 * j + 1) * (2 * j + 2))
            j += 1
            if abs(term) <= Fraction(1, 8 * q):
                break
            total += term
        table.append(round(q * total))
    return table


def second_weights(n, x, b, bits):
    """Integer weights within 2**-bits TV of the true second-register marginal."""
    z = 1
    for d in range(1, b):
        z = z * x % n
        if z == 1:
            break
    else:
        return [1] * b
    if d == 1:
        return [1] + [0] * (b - 1)
    q = 1 << (bits + b.bit_length() + 1)
    c = fixed_cosines(b, q)
    out = []
    for k in range(b):
        w = b * q
        for h in range(d, b, d):
            kh = k * h % b
            w += 2 * (b - h) * c[min(kh, b - kh)]
        out.append(max(0, w))
    # Ideal weights sum to b**2*q; each error before/after clipping is <= b**2.
    # Dividing the l1 error by the ideal total bounds TV after normalization.
    return out


def joint_report(n, x, a, b, prime, cells, *, high=True, injective_second=False,
                 y_quadrature=False, bits=32, draw=randbelow):
    """For a<=ord(g). Use the order promise or pay polynomial cost in b, not log b."""
    word = reciprocal_word(draw(a), prime, cells, high)
    if b == 1:
        return word, 0
    if y_quadrature and b != 2:
        raise ValueError('The Y quadrature is a one-bit readout.')
    if injective_second or (b == 2 and (x % n != 1 or y_quadrature)):
        return word, draw(b)
    if x % n == 1:
        return word, 0
    prefix = list(accumulate(second_weights(n, x, b, bits)))
    return word, bisect_right(prefix, draw(prefix[-1]))


def e(n, k):
    return exp(1j * tau * (k % n) / n)


def check_kernel(n):
    inv = [reciprocal(x, n) for x in range(n)]
    assert all(inv[inv[x]] == x for x in range(n))
    for a in range(n):
        for b in range(n):
            value = abs(sum(e(n, a * x + b * y) for x, y in enumerate(inv)) / n)
            da, db = gcd(a, n), gcd(b, n)
            if da != db:
                assert value < 1e-11
            else:
                d = n // da
                constant = 1 if d == 1 else (9 if d == n else 3)
                assert value <= constant / sqrt(d) + 1e-11


def square_tvs(p, q, width):
    n = p * q
    roots = [x for x in range(n) if x * x % n == 1]
    assert len(roots) == 4
    sums = [[0.] * ((n + width - 1) // width) for _ in range(2)]
    sums_full = 0.
    for k in range(n):
        delta = (abs(sum(e(n, k * x) for x in roots)) ** 2 / 4 - 1) / n
        sums[0][k // width] += delta
        sums[1][reciprocal(k, n) // width] += delta
        sums_full += abs(delta)
    return tuple(sum(map(abs, bins)) / 2 for bins in sums) + (sums_full / 2,)


def check_signed_label(r, a):
    amps = [0j] * r
    for z in range(r):
        amps[z * z % r] += e(r, a * z)
    for b in range(1, r):
        lhs = sum(abs(w) ** 2 * e(r, b * reciprocal(y, r)) for y, w in enumerate(amps))
        rhs = sum(e(r, b * z * z) for z in range(r))
        rhs += sum(e(r, b * pow(z, -2, r) + 2 * a * z) for z in range(1, r))
        assert abs(lhs - rhs) < 1e-10


def joint_gate(n, g, x, a, b, phase):
    fibers = defaultdict(list)
    for i in range(a):
        for c in range(b):
            fibers[pow(g, i, n) * pow(x, -c, n) % n].append((i, c))
    return [[sum(abs(sum(phase ** c * e(a, i * j) * e(b, c * k) for i, c in arm)) ** 2
                 for arm in fibers.values()) / (a * b) ** 2 for k in range(b)] for j in range(a)]


def check_two_register(n, g, x, a, b, prime, phase=1):
    gate = joint_gate(n, g, x, a, b, phase)
    marg = [sum(row[k] for row in gate) for k in range(b)]
    assert abs(sum(marg) - 1) < 1e-11
    lags = {h: [(t, 1 - abs(t) / a) for t in range(1 - a, a) if pow(g, t, n) == pow(x, h, n)]
            for h in range(1 - b, b)}
    for terms in lags.values():
        assert sum(w for _, w in terms) <= 1 + 1e-12
    for j, row in enumerate(gate):
        for k, prob in enumerate(row):
            density = sum((1 - abs(h) / b) * phase ** h * e(b, k * h) *
                          sum(w * e(a, j * t) for t, w in terms) for h, terms in lags.items())
            assert abs(prob * a * b - density) < 1e-10
    if phase == 1:
        w = second_weights(n, x, b, 16)
        assert sum(abs(xi - wi / sum(w)) for xi, wi in zip(marg, w)) / 2 < 2 ** -16
    for high in (False, True):
        m = 3
        word = [reciprocal_word(j, prime, m, high) for j in range(a)]
        delta = [[0.] * b for _ in range(m)]
        for j, w in enumerate(word):
            for k in range(b):
                delta[w][k] += gate[j][k] - marg[k] / a
        # Use the actual completion correlations; the asymptotic bound is trivial here.
        eps = max(abs(sum(e(a, d*j) * e(m, l*word[j]) for j in range(a))) / a
                  for d in range(1, a) for l in range(1, m))
        assert sum(sum(map(abs, row)) for row in delta) <= eps * sqrt((m-1)*b) + 1e-10
    return marg


def control_tvs():
    a, p, cells = 4096, 4099, 64
    # N=5*65537, g=x=3. Its mod-65537 order is 65536, so only lags +/-1 occur.
    assert pow(3, 32768, 65537) == 65536
    out = [[0.] * cells for _ in range(3)]
    for j in range(a):
        contrast = (1 - 1 / a) * cos(tau * j / a) / (2 * a)
        for bins, idx in zip(out, (cells*j//a, reciprocal_word(j, p, cells, True),
                                   reciprocal_word(j, p, cells, False))):
            bins[idx] += contrast
    return tuple(sum(map(abs, v)) for v in out)


def work_projection(n, g, a, j, m):
    ys = [pow(g, i, n) for i in range(a)]
    roots = [e(n, z) for z in range(n)]
    phases = [e(a, i*j) / sqrt(a) for i in range(a)]
    inv = [reciprocal(t, n) for t in range(n)]
    counts, sums = [0] * m, [0j] * m
    energy = 0.
    for s in range(n):
        for v in range(n):
            word = (inv[s] + n * inv[v]) % m
            h = sum(c * roots[(s*y + v*y*y) % n] for y, c in zip(ys, phases))
            sums[word] += h
            counts[word] += 1
            energy += abs(h) ** 2
    assert abs(energy / n ** 2 - 1) < 1e-10
    return (energy - sum(abs(z) ** 2 / k for z, k in zip(sums, counts) if k)) / n ** 2


if __name__ == '__main__':
    print('Python', version.split()[0])
    for n in (15, 35):
        check_kernel(n)
    for r, a in ((3, 1), (5, 4), (23, 7)):
        check_signed_label(r, a)
    for p, q, w in ((3, 97, 16), (101, 103, 64)):
        print(f'four roots N={p*q} H={w}, TVs native, reciprocal, full:',
              tuple(round(v, 6) for v in square_tvs(p, q, w)))
    # r=A; x has order 4<B. Other controls are an empty relation, x=1, and a quadrature.
    marginal = check_two_register(85, 2, 4, 8, 6, 11)
    print('noninjective second marginal:', tuple(round(v, 6) for v in marginal))
    for x, phase in ((3, 1), (1, 1), (1, 1j), (2, 1j)):
        check_two_register(85, 2, x, 8, 2, 11, phase)
    print('one-bit log=1 A=4096 M=64, TVs native, reciprocal high, low:',
          tuple(round(v, 6) for v in control_tvs()))
    for m in (64, 1024):
        print(f'optimal work MSE N=77 A=8 M={m}: {work_projection(77, 2, 8, 3, m):.6f}')
