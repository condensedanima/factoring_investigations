"""Short-log Fourier records: common-scale sampler and adaptive-interval estimator.

Run: python3 checks/joint_short_log_construction.py
     python3 checks/joint_short_log_construction.py sample N g x A B H T [--seed n]
Requires Python 3.10+; the estimator uses mpmath, finite checks use NumPy and fpylll.
The sampler uses only the standard library. A, B and bin width H are powers of two,
1 <= H <= B <= A. The functions do not take a short logarithm or a group order.
See log/joint-short-log-construction.md for guarantees and the precise readout.
"""

import argparse
import math
import random
from functools import lru_cache


def _dyadic(*xs):
    return all(x > 0 and x & (x - 1) == 0 for x in xs)


def common_scale(js, A):
    """Canonical orbit of the whole vector under multiplication by one odd unit."""
    pivot = min((j for j in js if j), key=lambda j: j & -j, default=0)
    if not pivot:
        return tuple(js)
    stride = pivot & -pivot
    inv = pow(pivot // stride, -1, A // stride)
    return tuple(j * inv % A for j in js)


def sheared_bins(js, ks, A, B, H, s, c):
    return tuple(((s * k + c * B * j // A) % B) // H for j, k in zip(js, ks))


def read_record(ys, js, ks, A, B, H, parity=None):
    """Deterministic postprocessing of actual measurements. parity is d mod 2, or None."""
    if parity is None:
        s, c = 2, 1
    else:
        s, c = 1, 1 - parity
    return tuple(ys), common_scale(js, A), sheared_bins(js, ks, A, B, H, s, c)


def projected_sample(N, g, x, A, B, H, T, rng):
    """One sample containing every work label, the primary orbit, and T secondary bins."""
    if not (_dyadic(A, B, H) and H <= B <= A and T >= 1):
        raise ValueError('expected dyadic H <= B <= A and T >= 1')
    ys = tuple(pow(g, rng.randrange(A), N) * pow(x, rng.randrange(B), N) % N
               for _ in range(T))
    us = tuple(rng.randrange(A) for _ in range(T))
    return ys, common_scale(us, A), tuple((B // H) * u // A for u in us)


def _band(B, rng):
    """Nonzero Fourier lag and size of its octave. Every octave is equiprobable."""
    m = B.bit_length() - 1
    z = rng.randrange(m)
    if z == m - 1:
        return B // 2, 1
    lo = 1 << z
    v = rng.randrange(lo, 2 * lo)
    return (v if rng.getrandbits(1) else B - v), 2 * lo


def _phase(num, den, mp):
    return mp.expjpi(2 * mp.mpf(num % den) / den)


def _interval_coeff(start, size, v, B, mp):
    """Normalized positive-sign coefficient; v is nonzero mod B."""
    if size == 0 or size == B:
        return 0
    amp = mp.sinpi(mp.mpf((v * size) % (2 * B)) / B) / (B * mp.sinpi(mp.mpf(v) / B))
    return amp * _phase(v * (2 * start + size - 1), 2 * B, mp)


def dyadic_heavy(f, A, tau, beta, rng, mp):
    """List all |fhat(h)| >= tau with failure <= beta, for |f| <= 1.

    A small domain can be listed directly: verification downstream costs O(tau^-2).
    For larger domains estimate the Fourier energy in each surviving residue class.
    """
    limit = math.ceil(2 / (tau * tau))
    if A <= limit:
        return range(A)
    depth = A.bit_length() - 1
    # Allow tau^2/8 sampling error and tau^2/8 evaluation error.
    draws = math.ceil(128 * math.log(4 * depth * limit / beta) / tau**4)
    keep = [0]
    for k in range(1, depth + 1):
        S = 1 << k
        nxt = []
        for base in keep:
            for h in (base, base + S // 2):
                acc = mp.mpf(0)
                for _ in range(draws):
                    j, m = rng.randrange(A), rng.randrange(S)
                    u = (A // S) * m
                    acc += (f(j) * mp.conj(f((j + u) % A)) * _phase(-h * m, S, mp)).real
                if acc >= draws * 3 * tau**2 / 4:
                    nxt.append(h)
        if not nxt or len(nxt) > limit:
            return []
        keep = nxt
    return keep


def _interval_trial(N, g, x, A, B, interval, tau, beta, rng, mp):
    a, b = rng.randrange(A), rng.randrange(B)
    y = pow(g, a, N) * pow(x, b, N) % N
    m = B.bit_length() - 1
    j0 = rng.randrange(A)
    baseline = mp.mpf(interval(y, j0)[1]) / B
    if not m:
        return baseline, None
    v, count = _band(B, rng)
    bp = (b - v) % B
    g_target = y * pow(x, -bp, N) % N

    def row(j):
        start, size = interval(y, j)
        return count * _interval_coeff(start, size, v, B, mp)

    for h in dyadic_heavy(row, A, tau, beta, rng, mp):
        ap = (a - h) % A
        if pow(g, ap, N) == g_target:
            j = rng.randrange(A)  # independent of the learner
            term = (row(j) * _phase(h * j, A, mp)).real
            return baseline + m * term, (a - ap, b - bp)
    return baseline, None


def interval_estimate(N, g, x, A, B, interval, epsilon, delta, rng):
    """Estimate Pr[K in I(Y,J)] for public I(y,j)=(cyclic start, integer length).

    Requires ord(g) >= A. Complexity is polynomial in log(ABN), 1/epsilon,
    log(1/delta) and the cost of the interval. No restriction on the endpoints
    as functions of the full (Y,J). Extreme accuracies need not be practical.
    """
    from mpmath import mp
    m = max(1, B.bit_length() - 1)
    tau = beta = epsilon / (8 * m)
    draws = math.ceil(8 * (m + 1)**2 * math.log(2 / delta) / epsilon**2)
    prec = 80 + 2 * (A.bit_length() + B.bit_length()) + math.ceil(8 * math.log2(1 / tau))
    with mp.workprec(prec):
        total = mp.mpf(0)
        for _ in range(draws):
            value, _ = _interval_trial(N, g, x, A, B, interval, tau, beta, rng, mp)
            total += value
        return total / draws


def _known_log_reference(N, g, d, A, B, T, rng):
    """Numerical reference for a *known*, positive, nonwrapping logarithm. Never used blind."""
    from mpmath import mp
    ys, js, ks = [], [], []
    M = A // B
    unit = 1 << (2 * B.bit_length())
    with mp.workprec(2 * A.bit_length() + 80):
        for _ in range(T):
            a, b, j = rng.randrange(A), rng.randrange(B), rng.randrange(A)
            e = a + d*b
            lo, hi = max(0, (e-A+d)//d), min(B-1, e//d)
            L = hi-lo+1
            W = (B+L-1)//L
            center = (2*d*j + M)//(2*M)
            bands = []
            def band(l, r, weight):
                l, r = max(l, -(B//2)), min(r, (B-1)//2)
                if l <= r:
                    bands.append((l, r, weight))
            # Envelopes for the conditional Born mass: 2/W centrally,
            # 1/(4^i W) on 2^i W <= |offset| < 2^(i+1) W.
            band(1-W, W-1, 2*unit)
            width, weight = W, unit
            while width <= B//2:
                band(width, 2*width-1, weight)
                band(1-2*width, -width, weight)
                width *= 2
                weight //= 4
            total = sum((r-l+1)*weight for l,r,weight in bands)
            while True:
                ticket = rng.randrange(total)
                for l,r,weight in bands:
                    mass = (r-l+1)*weight
                    if ticket < mass:
                        k = (center + l + ticket//weight) % B
                        break
                    ticket -= mass
                n = (k*M-d*j) % A
                if n:
                    amp = mp.sinpi(mp.mpf((L*n)%(2*A))/A) / mp.sinpi(mp.mpf(n)/A)
                    prob = amp**2/(B*L)
                else:
                    prob = mp.mpf(L)/B
                if rng.getrandbits(128) < (1 << 128)*prob*W*unit/weight:
                    break
            ys.append(pow(g,e,N))
            js.append(j)
            ks.append(k)
    return tuple(ys), tuple(js), tuple(ks)


def _finite_law(N, g, x, A, B):
    """Exponential reference only: positive-sign QFT of each actual measured fiber."""
    import numpy as np
    states = {}
    for a in range(A):
        for b in range(B):
            y = pow(g, a, N) * pow(x, b, N) % N
            if y not in states:
                states[y] = np.zeros((A, B))
            states[y][a, b] = 1
    return {y: abs(np.fft.ifft2(m))**2 for y, m in states.items()}


def _cvp_slope(js, bins, A, B, H, upper):
    """Verified candidate from a centered box's closest-vector problem; finite diagnostic."""
    from fpylll import CVP, IntegerMatrix, LLL
    W = A // B * H
    n = len(js) + 1
    rows = IntegerMatrix(n, n)
    rows[0, 0] = 2 * W
    for i, j in enumerate(js, 1):
        rows[0, i] = 2 * upper * j
        rows[i, i] = 2 * upper * A
    LLL.reduction(rows)
    center = [W * upper] + [upper * W * (2 * k + 1) for k in bins]
    vec = CVP.closest_vector(rows, center, method='proved')
    h = vec[0] // (2 * W)
    if 0 <= h < upper and all((h*j % A) // W == k for j, k in zip(js, bins)):
        return h
    return None


def _checks():
    import numpy as np
    from mpmath import mp
    from sys import version
    print(f'Python {version.split()[0]}; NumPy {np.__version__}')
    # Multiplying by an odd unit must preserve the whole primary record even
    # without an odd pivot. Conversely distinct canonical forms are distinct orbits.
    from itertools import product
    for A in (2, 4, 8, 16):
        for js in product(range(A), repeat=2):
            canonical = common_scale(js, A)
            orbit = {tuple(h * j % A for j in js) for h in range(1, A, 2)}
            assert canonical in orbit
            assert all(common_scale(w, A) == canonical for w in orbit)
    # Measured, not erased, work; the first case wraps at group order 16.
    # Second case uses the real semiprime target, recentered at c=46.
    for N, g, A, B, d, x in ((85, 3, 16, 4, 3, 27),
                              (485, 2, 16, 4, 4, pow(2, (485-1)//2-46, 485)),
                              (85, 3, 16, 4, 0, 1)):
        law = _finite_law(N, g, x, A, B)
        assert abs(sum(p.sum() for p in law.values()) - 1) < 1e-12
        for y, p in law.items():
            assert np.max(abs(p.sum(axis=1) - p.sum()/A)) < 1e-12
        H = 2
        err = 0.0
        unknown_err = 0.0
        for y, p in law.items():
            for j, k in product(range(A), range(B)):
                for parity in (d % 2, None):
                    _, _, (observed,) = read_record((y,), (j,), (k,), A, B, H, parity)
                    slope = d + 1 - d % 2 if parity is not None else 2*d+1
                    ideal = (B//H) * ((slope*j) % A) // A
                    if observed != ideal:
                        if parity is None:
                            unknown_err += p[j,k]
                        else:
                            err += p[j,k]
        print(f'N={N} d={d} H={H}: one-record coupling loss {err:.6f}; parity-free {unknown_err:.6f}')
        if d == 0:
            assert err < 1e-12
    # Check the row estimator against the full Born sum on a nonlinear, work-
    # dependent interval. Averaging the verified row analytically keeps this diagnostic exact up to float roundoff.
    N, g, x, A, B = 85, 3, 27, 16, 4
    law = _finite_law(N, g, x, A, B)
    def interval(y, j):
        return (3*j*B//A + (y%5 == 0) + (y%3 == 1 and j%4 == 0)) % B, 1 + (y%7 == 1)
    truth = sum(p[j,k] for y,p in law.items() for j,k in product(range(A),range(B))
                if (k-interval(y,j)[0]) % B < interval(y,j)[1])
    @lru_cache(maxsize=None)
    def coeff(y, h, v):
        return sum(_phase(h*j, A, mp) * _interval_coeff(*interval(y,j), v, B, mp)
                   for j in range(A))/A
    exact, baseline = 0j, 0.0
    for a,b in product(range(A),range(B)):
        y = pow(g,a,N)*pow(x,b,N)%N
        baseline += sum(interval(y,j)[1] for j in range(A))/(A*B)
        for v in range(1,B):
            bp = (b-v)%B
            for ap in range(A):
                if pow(g,ap,N)*pow(x,bp,N)%N == y:
                    exact += complex(coeff(y,(a-ap)%A,v))
    baseline /= A*B
    assert abs(baseline + exact/(A*B) - truth) < 1e-11
    assert abs(truth-baseline) > 0.12
    print(f'Adaptive interval: Born {truth:.6f}, arm-dephased {baseline:.6f}')
    # Each prime certificate forces its indicated prime power into ord(7)
    # at every prime divisor, which is larger than the square root of the candidate.
    p, q = 6 * 3**64 + 1, 177 * 2**100 + 1
    for z0, ell, power in ((p, 3, 3**64), (q, 2, 2**100)):
        assert power**2 > z0 and (z0-1) % power == 0
        assert pow(7, z0-1, z0) == 1 and math.gcd(pow(7, (z0-1)//ell, z0)-1, z0) == 1
    N, d = p*q, (p+q-2)//2
    M, B, H, T = 1 << d.bit_length(), 1 << 52, 1 << 20, 7
    A, x = M*B, pow(7, (N-1)//2, N)
    assert 2**100 * 3**64 >= A + B*d and d % 2 == 1 and pow(7,d,N) == x
    _, z, bins = projected_sample(N, 7, x, A, B, H, T, random.Random(73419))
    h = _cvp_slope(z, bins, A, B, H, A)
    assert h is not None and h % 2 == 1 and pow(7,h,N) != x
    # Feed two postprocessings of the *same* known-log reference shots to
    # the decoder. It sees the orbit and both bin vectors, never the raw J.
    ys, js, ks = _known_log_reference(N,7,d,A,B,T,random.Random(93741))
    _, z, bins0 = read_record(ys,js,ks,A,B,H,parity=1)
    bins2 = sheared_bins(js,ks,A,B,H,1,2)
    h0, h2 = (_cvp_slope(z, v, A, B, H, A) for v in (bins0,bins2))
    assert h0 is not None and h2 is not None and h0 % 2 == h2 % 2 == 1
    u = ((h2-h0) % A)//2
    unmasked = h0*pow(u,-1,A//2) % (A//2)
    assert unmasked == d
    mid = unmasked + 1
    gap = math.isqrt(mid*mid - N)
    assert (mid-gap, mid+gap) == (p,q)
    print(f'{N.bit_length()}-bit semiprime: blind slope {h}; paired-shear short log {unmasked}')
    # Finite strong separation: enumerate every slope in the *tiny* quotient.
    A, B, H, T = 32, 8, 2, 5
    z = common_scale((3,14,21,11,28), A)
    feasible = {tuple((B//H)*(h*j%A)//A for j in z) for h in range(1,A,2)}
    null_coverage = len(feasible)/(B//H)**T
    assert null_coverage <= (A//2)/(B//H)**T < 0.02
    print(f'Fixed primary orbit {z}: {len(feasible)} of {(B//H)**T} bin tuples feasible')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action')
    sample = sub.add_parser('sample')
    for name in ('N','g','x','A','B','H','T'):
        sample.add_argument(name, type=int)
    sample.add_argument('--seed', type=int)
    args = parser.parse_args()
    if args.action == 'sample':
        rng = random.SystemRandom() if args.seed is None else random.Random(args.seed)
        print(projected_sample(args.N,args.g,args.x,args.A,args.B,args.H,args.T,rng))
    else:
        _checks()
