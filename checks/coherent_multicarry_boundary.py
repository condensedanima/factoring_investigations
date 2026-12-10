#!/usr/bin/env python3
"""Dense coherent arithmetic boundary checks. Run with python3 (NumPy only)."""
from math import gcd
import sys

import numpy as np


TOL = 5e-10
PAIRS = ((11, 13), (7, 11), (5, 11), (5, 7), (3, 7), (3, 5))


def near(x, y, name):
    err = float(np.max(np.abs(np.asarray(x) - y)))
    if not err < TOL:
        raise AssertionError(f"{name}: error {err}")
    return err


def mass(a):
    return np.abs(a) ** 2


def phase(t, n):
    return np.exp((2j * np.pi / n) * (np.asarray(t) % n))


def ft(a, axes=None):
    return np.fft.ifftn(a, axes=axes, norm="ortho")


def proper(x, n):
    g = np.gcd(x, n)
    return (g > 1) & (g < n)


def xor_prob(a, b):
    return a * (1 - b) + (1 - a) * b


def carry_coeff(n):
    m = 2 * n
    h = np.arange(1, m, 2)
    c = np.zeros(m, complex)
    c[h] = 2 / (n * (1 - phase(-h, m)))
    return c


def gram(r, n, hs, a, d, ell):
    # First coordinate frequency zero and unrestricted; local additive character
    # is e_r((2N/r)^(-1) * t), not in general e_r(t).
    labels = np.arange(r)
    y = labels[None, :]
    b = ((labels[:, None] + d) * y + ell) % r
    if a % r:
        z = phase(-pow(4 * int(a), -1, r) * pow(2 * n // r, -1, r) * b**2, r)
        g0 = z @ z.conj().T / r**2
    else:
        z = (b == 0).astype(float)
        g0 = z @ z.T / r
    ix = hs % r
    return g0[np.ix_(ix, ix)], np.where(ix[:, None] == ix, 1, 1 / r)


def check_closed():
    print("closed carry: N  trials  max-abs-mass  max-conditional  max-Gram-error")
    for p, q in PAIRS:
        n, m = p * q, 2 * p * q
        h = np.arange(1, m, 2)
        x = np.arange(m)
        xx, yy = x[:, None], x[None, :]
        xy = xx * yy % m
        coeff = carry_coeff(n)
        best = cond = err = 0.0
        params = [(a, b, d, e) for a, b, d in ((0, 0, 0), (0, 2, 1), (1, 1, 0), (1, 2, 2),
                                                  (2, 3, -2), (p, 1, 0), (1, 1, p - 3)) for e in (0, 1)]
        for a, b, d, ell in params:
            hs = h[(np.gcd(h, n) == 1) & (np.gcd(4 * a * b - (d + h) ** 2, n) == 1)]
            cc = np.zeros(m, complex)
            cc[hs] = coeff[hs]
            symbol = np.fft.ifft(cc) * m
            state = ft(phase(a * xx**2 + b * yy**2 + d * xx * yy + ell * xx, m) * symbol[xy] / m)
            law = mass(state).sum(axis=1)
            observed = law[proper(x, n)].sum()
            gp, ap = gram(p, n, hs, a, d, ell)
            gq, aq = gram(q, n, hs, a, d, ell)
            coef = cc[hs, None] * cc[None, hs].conj()
            predicted = np.sum(coef * (gp * aq + ap * gq - 2 * gp * gq))
            err = max(err, near(observed, predicted, "closed restricted Gram"),
                      near(law.sum(), np.sum(coef * ap * aq), "closed norm Gram"))
            if observed > abs(cc).sum() ** 2 * (1 / p + 1 / q - 2 / n) + TOL:
                raise AssertionError("flat-branch projector bound")
            if law.sum() > TOL:
                cond = max(cond, observed / law.sum())
            best = max(best, observed)
        print(f"{n:3} {len(params):6} {best:13.8f} {cond:16.8f} {err:15.2e}")


def check_diffusions():
    print("structured carries: N  max-full-axis(k=1,2,3; one global diffusion per carry)")
    for p, q in PAIRS:
        n, m = p * q, 2 * p * q
        x = np.arange(m)
        xx, yy = x[:, None], x[None, :]
        signs = 1 - 2 * (xx * yy % m >= n)
        peaks = np.zeros(3)
        for a, b in ((0, 0), (1, 1), (1, -1), (2, 3), (1, 2)):
            s = np.full((m, m), 1 / m, complex)
            chirp = phase(a * xx**2 + b * yy**2, m)
            for k in range(3):
                s = ft(s * chirp * signs)
                # D = 2|+,+><+,+| - I acts on the *joint* register.
                s = 2 * s.mean() - s
                near(mass(s).sum(), 1, "diffuser unitary")
                peaks[k] = max(peaks[k], mass(s)[proper(x, n)].sum())
        d = m * m
        near(abs(2 / d - 1) + (d - 1) * 2 / d, 3 - 4 / d, "diffuser Fourier norm")
        bad = proper(x, n)
        beta = bad.mean()
        v = np.ones(m) / np.sqrt(m)
        for j in range(4):
            near(mass(v[bad]).sum(), np.sin((2 * j + 1) * np.arcsin(np.sqrt(beta))) ** 2, "Grover benchmark")
            v[bad] *= -1
            v = 2 * v.mean() - v
        print(f"{n:3}", *(f"{v:.8f}" for v in peaks))


def product_add(state, target, scale=1):
    """Output amplitudes via the inverse permutation, on three registers."""
    n = state.shape[0]
    coords = list(np.ogrid[:n, :n, :n])
    others = [i for i in range(3) if i != target]
    coords[target] = (coords[target] - scale * coords[others[0]] * coords[others[1]]) % n
    return state[tuple(coords)]


def mult_experiments(n):
    x = np.arange(n)
    # The reduced positive Fourier convention is enough for local marginals here;
    # an arbitrary CRT scale is treated explicitly in local_laws below.
    initial = np.zeros((n, n, n), complex)
    initial[:, :, 0] = 1 / n
    pre = product_add(initial, 2)
    one = ft(pre)
    del initial
    second_pre = product_add(ft(pre, axes=(2,)), 0)
    two = ft(second_pre)
    three = ft(product_add(two, 1))
    results = [mass(s).sum(axis=(1, 2)) for s in (one, two, three)]
    for v in results:
        near(v.sum(), 1, "coherent norm")
    mid = ft(second_pre, axes=(0,))
    near(mass(product_add(mid, 0)).sum(axis=(1, 2)), (x == 0).astype(float), "coherent unmark")
    return results, two, mid


def local_laws(r, scale):
    # DFT for e_r(scale*t): permute the frequency coordinate after ordinary DFT.
    index = np.arange(r) * scale % r

    def f(v, axes=(0, 1, 2)):
        v = ft(v, axes=axes)
        for ax in axes:
            v = np.take(v, index, axis=ax)
        return v

    v = np.zeros((r, r, r), complex)
    v[:, :, 0] = 1 / r
    a = product_add(v, 2)
    b = f(product_add(f(a, axes=(2,)), 0))
    c = f(product_add(b, 1))
    return [mass(z).sum(axis=(1, 2)) for z in (f(a), b, c)]


def hyperbolic_row(n, u, v, w):
    y, k = np.ogrid[:n, :n]
    return (phase(-u**2 + v * y + w * k, n) * ((y * k + u) % n == 0)).sum() / n**2


def check_interleaved():
    print("interleaved: N  gcd-axis(t=1,2,3)  revealing-coefficient  max-CRT-error")
    for p, q in (*PAIRS[1:], (13, 1)):
        n = p * q
        x = np.arange(n)
        laws, two, mid = mult_experiments(n)
        near(laws[2], np.full(n, 1 / n), "three coherent multiplications, flat first marginal")
        for u in (0, 1, p % n, 2):
            for v, w in ((0, 0), (1, 2), (p, 0)):
                near(two[u, v % n, w], hyperbolic_row(n, u, v, w), "hyperbolic amplitude")
        advice, phi = radial_advice(n)
        u, v, w = np.ogrid[:n, :n, :n]
        bulk = np.broadcast_to((np.gcd(u, n) == 1) & (np.gcd(v, n) == 1), two.shape)
        near(mass(two)[bulk], (phi / n**3 * advice[(-u * v * w) % n])[bulk], "two-multiply public reparametrization")
        lp = local_laws(p, pow(q, -1, p))
        lq = local_laws(q, pow(p, -1, q)) if q != 1 else [np.ones(1)] * 3
        errs = [near(v, a[x % p] * b[x % q], "interleaved CRT marginals") for v, a, b in zip(laws, lp, lq)]
        for v in lp[:2]:
            near(v[0], (2 * p - 1) / p**2, "first two prime rows")
        witness = mass(product_add(mid, 0, 1 + p)).sum(axis=(1, 2))[proper(x, n)].sum()
        near(witness, (1 - 1 / q)**2 if q != 1 else 0., "factor-bearing coefficient")
        print(f"{n:3}", *(f"{v[proper(x, n)].sum():.8f}" for v in laws), f"{witness:10.8f} {max(errs):12.2e}")


def check_fibers():
    print("square fibers: N  unsigned axis mass  (closed form 2/p+2/q-8/N)")
    for p, q in PAIRS:
        n = p * q
        x = np.arange(n)
        state = ((x**2 - 4) % n == 0).astype(float) / 2
        z = mass(ft(state))[proper(x, n)].sum()
        near(z, 2 / p + 2 / q - 8 / n, "unsigned square roots")
        print(f"{n:3} {z:.8f}")
    print("conics: r  largest split/inert nonzero-tag radial TV  worst slice error")
    for r in (31, 29, 13, 11, 7, 5, 3):
        x = np.arange(r)
        X, Y = np.ogrid[:r, :r]
        nonsq = next(b for b in range(2, r) if pow(b, (r - 1) // 2, r) == r - 1)
        tv = err = 0.
        for c in range(r):
            laws = []
            for mu, sign in ((1, 1), (nonsq, -1)):
                mask = (X**2 - mu * Y**2 - c) % r == 0
                count = int(mask.sum())
                near(count, r - sign if c else r + (r - 1) * sign, "conic census")
                prob = mass(ft(mask / np.sqrt(count)))
                z = np.count_nonzero((c + mu * x**2) % r == 0)
                err = max(err, near(prob[0].sum(), (2 * count - z) / (r * count), "conic coordinate"))
                radial = (c * (X**2 - pow(mu, -1, r) * Y**2)) % r
                probs = np.bincount(radial.ravel(), weights=prob.ravel(), minlength=r)
                if c:
                    for h in range(1, r):
                        kl = sum(phase(t + h * pow(4 * t, -1, r), r) for t in range(1, r))
                        near(probs[h], abs(kl / r)**2, "Kloosterman radial law")
                laws.append(probs)
            if c:
                tv = max(tv, 0.5 * abs(laws[0] - laws[1]).sum())
        near(tv, 0, "conic radial TV")
        print(f"{r:3} {tv:30.2e} {err:18.2e}")
    # Sums of three squares, including isotropic directions and c=0.
    for r in (5, 7, 11):
        X, Y, Z = np.ogrid[:r, :r, :r]
        for c in range(r):
            mask = (X**2 + Y**2 + Z**2 - c) % r == 0
            prob = mass(ft(mask / np.sqrt(mask.sum())))
            near(prob[0].sum(), (mask.sum(axis=0)**2).sum() / (r * mask.sum()), "rank-three slice")
            if prob[0].sum() > 2 / r + TOL:
                raise AssertionError("rank-three slice bound")


def check_monomial_pair():
    print("monomial pair (x²y,xy²): N  unit (1,1) fiber size  first-coordinate gcd")
    for p, q in PAIRS:
        n = p * q
        X, Y = np.ogrid[:n, :n]
        mask = ((X**2 * Y - 1) % n == 0) & ((X * Y**2 - 1) % n == 0)
        count = int(mask.sum())
        near(count, gcd(3, p - 1) * gcd(3, q - 1), "monomial degree on units")
        law = mass(ft(mask / np.sqrt(count))).sum(axis=1)
        # For every y there is <=1 x in this *unit* joint fiber.
        near(law, np.full(n, 1 / n), "monomial coordinate is flat")
        print(f"{n:3} {count:19} {law[proper(np.arange(n), n)].sum():20.8f}")


def mixed_graph(n, q, f, block=96):
    # Direct coherent joint DFT in blocks of output labels, plus the incoherent
    # mixture of all public N modes. Never construct a Q by Q Fourier matrix.
    a, j, x = np.arange(n), np.arange(n), np.arange(q)
    ya = f(a) % n
    yx = ya[x % n]
    near_j = (x * n * 2 + q) // (2 * q) % n
    successes = proper(near_j, n)
    tv = bad = 0.
    for start in range(0, n, block):
        labels = np.arange(start, min(n, start + block))
        # exp(+2πikx/Q) convention; v_j is the native positive Fourier value.
        obs = mass(np.fft.ifft(yx[:, None] == labels, axis=0))
        weights = mass(np.fft.ifft(ya[:, None] == labels, axis=0))
        approx = np.zeros_like(obs)
        for lo in range(0, q, 512):
            k = x[lo:lo + 512, None]
            dist = (k * n - j[None, :] * q + n * q // 2) % (n * q) - n * q // 2
            # dist/(nq)=k/q-j/n; sinc quotient is stable at the removable pole.
            kernel = (np.sinc(dist / n) / np.sinc(dist / (q * n)))**2
            approx[lo:lo + len(k)] = kernel @ weights
        tv += abs(obs - approx).sum() / 2
        bad += obs[successes].sum()
    return tv, bad


def check_mixed():
    print("mixed: N Q  TV(x²,x³,x⁴,x²+x+1 to public-mode mixtures)  rounded-gcd(x²)")
    for n in (77, 55, 35, 21, 15, 13):
        for q in ((1 << (n.bit_length() - 1)), (1 << (n * n).bit_length())):
            vals = [mixed_graph(n, q, f) for f in (lambda x: x*x, lambda x: x**3, lambda x: x**4, lambda x: x*x+x+1)]
            if q >= n:
                # TV bound from L1-overlap of two offset Dirichlet kernels.
                if max(v[0] for v in vals) > 4 * n * (1 + np.log(q)) * (1 + np.log(n)) / q + TOL:
                    raise AssertionError("public-period dephasing bound")
            print(f"{n:3} {q:5}", *(f"{v[0]:.7f}" for v in vals), f"{vals[0][1]:18.7f}")
        # Exact periodic control, including both label and the whole Fourier word.
        near(mixed_graph(n, 3 * n, lambda x: x**4)[0], 0., "public-mode mixture at exact divisibility")
    for n in (899, 77, 55, 35, 21, 15, 13):
        q = 1 << n.bit_length()
        qinv, ninv = pow(q, -1, n), pow(n, -1, q)
        for b in (0, 1):
            for c in (0, 1):
                s = n - 2 + b + c
                assert (s - s % n) * ninv % q == b * c
        x = np.arange(q)
        for i in range(q.bit_length() - 1):
            w = x * (q >> (i + 1)) % q
            bit = ((w % n + q // 2 - ((w + q // 2) % q) % n) * qinv) % n
            near(bit, x >> i & 1, "two-cast exponent bit")
    print("bidirectional casts: AND and all exponent bits exact at 7 moduli")


def radial_advice(n, twisted=False):
    units = [x for x in range(1, n) if gcd(x, n) == 1]
    z = np.zeros(n, complex)
    for x in units:
        # The twisted fixtures are prime. Composite even-dimensional fixtures
        # test both CRT character scalings directly via the single global FFT.
        sign = -1 if twisted and pow(x, (n - 1) // 2, n) == n - 1 else 1
        z[pow(x, -1, n)] = sign * phase(x, n)
    dist = mass(ft(z)) / len(units)
    near(dist.sum(), 1, "universal radial law normalization")
    return dist, len(units)


def check_oriented():
    print("oriented conic: N   max N*D(h)  worst bad orientation  max joint-law error")
    for p, q in PAIRS:
        n = p * q
        a, b = np.ogrid[:n, :n]
        d, phi = radial_advice(n)
        nonsq = next(j for j in range(2, n) if pow(j, (p-1)//2, p) == p-1 and pow(j, (q-1)//2, q) == q-1)
        err = bad = 0.
        for mu in (1, nonsq):
            tag = (a**2 - mu * b**2) % n
            radius = (a**2 - pow(mu, -1, n) * b**2) % n
            good = np.gcd(radius, n) == 1
            marginal = np.zeros((n, n))
            for c in range(n):
                obs = mass(ft((tag == c) / n))
                err = max(err, near(obs[good], phi / n**3 * d[(c * pow(4, -1, n) * radius[good]) % n],
                                    "complete tagged oriented law on bulk"))
                marginal += obs
            flatp = (1-1/p) / p**2 + ((a % p == 0) & (b % p == 0)) / p
            flatq = (1-1/q) / q**2 + ((a % q == 0) & (b % q == 0)) / q
            near(marginal, flatp * flatq, "untagged full orientations exactly independent of mu")
            bad = max(bad, marginal[~good].sum())
        assert n * d.max() <= 36 + TOL and bad <= 3 * (1/p + 1/q) + TOL
        print(f"{n:3} {n*d.max():13.7f} {bad:21.7f} {err:21.2e}")
        # Native power-graph marginal, including every singular tag.
        for r in (p, q):
            x = np.arange(r)
            for e in (2, 3, 4):
                prob = mass(ft((x[:, None]**e % r == x[None, :]) / np.sqrt(r), axes=(0,)))
                near(prob[0].sum(), (1+(r-1)*gcd(e,r-1)) / r**2, "native power graph zero frequency")
    for r in (7, 11):
        a, b, c = np.ogrid[:r, :r, :r]
        f = (a**2 + b**2 + c**2) % r
        d, _ = radial_advice(r, twisted=True)
        good = f != 0
        for tag in range(r):
            obs = mass(ft((f == tag) / r**1.5))
            near(obs[good], (r-1)/r**4 * d[(tag * pow(4,-1,r) * f[good]) % r], "odd-rank oriented Salie law")
    n, p, q = 35, 5, 7
    x = np.arange(n)
    squares = np.unique(x[np.gcd(x,n) == 1]**2 % n)
    hpos = [m for m in range(1,n) if pow(m,(p-1)//2,p) in (1,p-1) and
            (pow(m,(p-1)//2,p) == 1) == (pow(m,(q-1)//2,q) == 1) and gcd(m,n) == 1]
    a, b = np.indices((n,n))
    fs = np.zeros((n,n))
    for mu in hpos:
        radius = (a**2 - pow(mu,-1,n)*b**2) % n
        g = np.gcd(radius,n) == 1
        inv = np.array([pow(int(t),-1,n) for t in radius[g]])
        tag = 4*x[:,None]*inv % n
        fs[mu] = (((tag + a[g] + 3*b[g] + mu) % n) < n//3).mean(axis=1)
    baseline = fs[hpos].mean(axis=0)
    calibration = fs[squares].mean(axis=0) - baseline
    assert abs(calibration).max() > 1e-4
    for mu in hpos:
        near(fs[mu*squares % n].mean(axis=0)-baseline,
             calibration * (1 if mu in squares else -1), "factor-free candidate calibration")
    print(f"oriented calibration: N=35 largest |c(h)| = {abs(calibration).max():.8f}; all masks exact")


def check_field_bridge():
    print("field bridge for x^3-x: r m   P(psi_1)   all-character average   point-count error")
    for r in (11, 7, 5, 3):
        ns = next(j for j in range(2, r) if pow(j, (r - 1) // 2, r) == r - 1)
        for m in (1, 2):
            size = r**m
            x = np.arange(size)
            a, b = x % r, x // r
            re = (a**3 + 3 * ns * a * b**2 - a) % r
            im = (3 * a**2 * b + ns * b**3 - b) % r
            tag = re + r * im
            u, v = (x[1:] % r)[:, None], (x[1:] // r)[:, None]
            traces = m * (u * re + ns * v * im)
            probs = mass(phase(traces, r).mean(axis=1))
            count = np.bincount(tag, minlength=size)
            h = (count @ count) / size**2 - 1 / size
            err = near((1 - 1 / size) * probs.mean(), h, "ordinary point-count bridge")
            if r == 3:
                near(probs[0], 1, "small-characteristic Artin-Schreier exception")
                near(probs.mean(), 2 / (size - 1), "averaging all extension characters")
            print(f"{r:3} {m:1} {probs[0]:11.7f} {probs.mean():23.7f} {err:19.2e}")
        z = np.arange(r)
        unitary = ft(np.eye(r), axes=(0,)) @ np.diag(phase(z**2 + 2 * z, r))
        conjugated = unitary.conj().T @ np.diag(phase(z**3 - z, r)) @ unitary
        expansion = np.zeros_like(conjugated)
        for s in z:
            weyl = unitary.conj().T @ np.diag(phase(s * z, r)) @ unitary
            expansion += phase(z**3 - z - s * z, r).sum() / r * weyl
        near(expansion, conjugated, "Weyl projector normalization")


if __name__ == "__main__":
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}; deterministic dense DFT tolerance {TOL:g}")
    check_closed()
    check_diffusions()
    check_interleaved()
    check_field_bridge()
    check_fibers()
    check_oriented()
    check_monomial_pair()
    check_mixed()
    print("PASS")
