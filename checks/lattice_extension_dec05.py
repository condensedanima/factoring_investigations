"""One-generator extension controls. Run: python checks/lattice_extension_dec05.py

Inputs are fixed below. The small D=16 experiment computes the full quantum law
from modular work fibers; the large-D experiment tests rational decoding on bounded
perturbations, not a full-size quantum experiment. Expected invariants: both toy
laws agree with their character mixtures to <1e-12; all 184 bounded-noise decodes
succeed; the residual-order cutoffs 4 and 5 respectively exclude and split.
Tested with CPython 3.14.8, NumPy 2.5.4, fpylll 0.6.4.
"""

import itertools
import math
import platform
import random
from fractions import Fraction as F
from importlib.metadata import version

import numpy as np
from fpylll import IntegerMatrix, LLL


def tv(x, y):
    return float(np.abs(x - y).sum() / 2)


def toy(nmod, a):
    d, width = 16, 4
    beta = (1, 4093, 8187)  # beta[2] = 2*beta[1]+beta[0] over the integers
    z, w = a * a % nmod, -a * a % nmod
    r = next(i for i in range(1, nmod) if pow(z, i, nmod) == 1)
    assert r % 2 and pow(w, r, nmod) == nmod - 1
    v = (np.arange(d) + d // 2) % d - d // 2
    g = np.exp(-np.pi * (v / width) ** 2)
    g /= np.linalg.norm(g)
    amp = np.einsum('i,j,k->ijk', g, g, g) / math.sqrt(2)
    exponent = sum(b * x for b, x in zip(beta, np.ix_(v, v, v)))
    labels = np.array([pow(w, int(t), nmod) for t in exponent.flat]).reshape(exponent.shape)
    work = np.stack((labels, -labels % nmod))
    law = np.zeros_like(work, dtype=float)
    for h in np.unique(work):
        law += np.abs(np.fft.ifftn(amp[None, ...] * (work == h), norm='ortho')) ** 2

    def labels_at(ph):
        return np.abs(np.fft.ifft(g * np.exp(-2j * np.pi * v * float(ph % 1)), norm='ortho')) ** 2

    def mixture(centers):
        out = np.zeros_like(law)
        for eta in range(2):
            for point in centers:
                kernels = [labels_at(t + F(b * eta, 2)) for t, b in zip(point, beta)]
                out[eta] += np.einsum('i,j,k->ijk', *kernels) / (2 * len(centers))
        return out

    def grid(s):
        return mixture([tuple(F(k * b, s) for b in beta) for k in range(s)])

    exact, additive, wrong = grid(r), grid(nmod), grid(r + 1)
    affine = mixture([tuple(F(k * (pow(z, b, nmod) - 1), nmod) for b in beta)
                      for k in range(nmod) if math.gcd(k, nmod) == 1])
    # The formal integer-work law: evaluate the exact difference kernel, then FFT.
    # A common sign tag is uniform since equal integer exponents force equal tags.
    differences = range(1 - d, d)
    gcenter = np.roll(g, d // 2)
    autocorr = np.correlate(gcenter, gcenter, mode='full')
    coeff = np.zeros((d,) * 3)
    for t in itertools.product(differences, repeat=3):
        if sum(b * x for b, x in zip(beta, t)) == 0:
            coeff[tuple(x % d for x in t)] += math.prod(autocorr[x + d - 1] for x in t)
    formal = np.repeat(np.fft.ifftn(coeff).real[None, ...] / 2, 2, axis=0)
    assert all(abs(mass.sum() - 1) < 1e-12 for mass in (law, exact, additive, wrong, affine, formal))
    assert tv(law, exact) < 1e-12
    print(f'N={nmod} r={r}: fiber/character agree; TV formal={tv(law, formal):.6f}, '
          f'N-grid={tv(law, additive):.6f}, r+1={tv(law, wrong):.6f}, affine={tv(law, affine):.6f}')


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def decoder(beta, modulus, d):
    m, q = len(beta), modulus * d
    basis = IntegerMatrix.from_matrix([list(beta)] + [[q * (j == i) for j in range(m)] for i in range(1, m)])
    LLL.reduction(basis, delta=0.75)
    rows = [tuple(int(basis[i, j]) for j in range(m)) for i in range(m)]
    orth, norms = [], []
    for row in rows:
        u = list(map(F, row))
        for s, norm in zip(orth, norms):
            c = dot(row, s) / norm
            u = [x - c * y for x, y in zip(u, s)]
        orth.append(u)
        norms.append(dot(u, u))

    def decode(y, eta):
        target = [(t * (q // d) - (b * eta % 2) * (q // 2)) % q for b, t in zip(beta, y)]
        residual = target[:]
        for row, s, norm in reversed(list(zip(rows, orth, norms))):
            c = round(dot(residual, s) / norm)
            residual = [x - c * v for x, v in zip(residual, row)]
        return F((target[0] - residual[0]) % q, q)

    return decode


def decoded_cases():
    nmod, n = 77, 7
    m, modulus = math.ceil(math.sqrt(n)) + 1, 1 << (2 * n)
    rng = random.Random(20261205)
    beta = (1,) + tuple(rng.randrange(modulus) for _ in range(m - 1))
    d = 1 << math.ceil(math.log2(2 * math.sqrt(m)) + 35 * m / math.log(2))
    decode = decoder(beta, modulus, d)
    checked = 0
    for s in (15, nmod, 1009):
        for k in (range(s) if s != 1009 else (1,)):
            phase = F(k, s)
            for eta in range(2):
                y = [(round(d * b * (phase + F(eta, 2))) + (i + 3 * k) % 7 - 3) % d for i, b in enumerate(beta)]
                fitted = decode(y, eta)
                snapped = fitted.limit_denominator(nmod)
                gap = abs(snapped - fitted)
                accepted = gap <= F(2, modulus * (1 << (4 * m)))
                if s == 1009:
                    assert not accepted
                else:
                    assert accepted and snapped % 1 == phase
                    checked += 1
    print(f'Folded decoder: beta={beta}, log2(D)={d.bit_length()-1}, {checked} exact phases, two off-grid rejections')


def small_order_multiple(u, bound, nmod):
    b = math.isqrt(bound - 1) + 1
    baby, x = {}, 1
    for i in range(b):
        if i and x == 1:
            return i
        baby[x] = i
        x = x * u % nmod
    stride, x = x, x
    for j in range(1, (bound + b - 1) // b + 1):
        if x in baby and (k := j * b - baby[x]) <= bound:
            return k
        x = x * stride % nmod
    return None


if __name__ == '__main__':
    print(f'CPython {platform.python_version()}, numpy {np.__version__}, fpylll {version("fpylll")}')
    toy(77, 2)
    toy(589, 2)
    decoded_cases()
    nmod, a, ell = 77, 2, 9
    u = pow(a * a, ell, nmod)
    assert small_order_multiple(u, 4, nmod) is None
    k = small_order_multiple(u, 5, nmod)
    assert k == 5
    divisor = math.gcd(pow(a, ell * k, nmod) - 1, nmod)
    assert divisor == 7
    print(f'Grid 9: residual order >4; cutoff 5 yields multiplier {k}, factor {divisor}')
