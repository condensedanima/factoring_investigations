"""Statistical prime-masked sampler for arbitrary bounded fibers on [0,A).

sample_masked_graph(A, f, phase, tag, kappa, tag_bound, epsilon, rng):
  kappa bounds the mean size of the fiber of a uniform domain witness.
  f(x) is a forward query; tag(P,y,j) returns a hashable public symbol.
  phase(x,bits) gives the real and imaginary parts of the unit phase as numbers
  convertible to Fraction, each within 2**-bits of the true value. An exact
  real sign or an exact complex dyadic (e.g. 1j) also works. No inverse query.

python3 checks/sparse_masked_graph.py                # small exhaustive controls
python3 checks/sparse_masked_graph.py --shared       # also CRT and public driver
"""
from collections import Counter
from fractions import Fraction
from math import ceil

from constructive_salie_probe import cos_abs_interval
from programmable_short_log import alias_frequency, draw_prime, draw_shift, prime_parameters


def mask_cell(A, P, j):
    return (P*j % A)//P


def lag_residue(A, P, y, tag, tag_bound, tau, rng, bits):
    """A single public-DFT report on the specified fiber label, or erasure."""
    D = rng.randrange(A)//P  # PJ mod A is uniform for a uniform candidate J.
    if (D+1)*P > A:
        return None
    step = pow(P, -1, A)
    tags = [tag(P, y, (D+h*step) % A) for h in range(P)]
    present = tuple(dict.fromkeys(tags))
    if len(present) > tag_bound:
        raise ValueError('tag bound violated on a complete bin')
    symbol = rng.choice(present)
    freq = alias_frequency(A, P, D, [int(t == symbol) for t in tags],
                           draw_shift(tau, rng), rng, bits)
    return None if freq is None else -A*freq % P


def common_lags(A, y, tag, tag_bound, plan, tau, rng):
    """The witness is deliberately not an argument. Return absolute integer lags."""
    from short_log_crt_list import recover
    seen = set()
    coordinates = []
    gamma = tau**4/1000
    bits = ceil(4/gamma).bit_length()
    for _ in range(plan.probes):
        p = draw_prime(plan.Z, rng, A)
        if p in seen:
            continue
        seen.add(p)
        residue = lag_residue(A, p, y, tag, tag_bound, tau, rng, bits)
        if residue is not None:
            coordinates.append((p, [residue]))
    if not coordinates:
        return ()
    return tuple(sorted({abs(k) for k in recover(A, coordinates, plan.degree) if 0 < abs(k) < A}))


def fiber_component(A, f, y, w, lags, fiber_bound):
    """BFS over verified ordinary, not circular, edges. w is a forward witness."""
    component = [w]
    seen = {w}
    for x in component:
        for lag in lags:
            for v in (x-lag, x+lag):
                if 0 <= v < A and v not in seen:
                    seen.add(v)
                    if f(v) == y:
                        component.append(v)
                        if len(component) > fiber_bound:
                            return None
    return component


def _enumerate_fiber(A, f, y, fiber_bound):
    row = []
    for x in range(A):
        if f(x) == y:
            row.append(x)
            if len(row) > fiber_bound:
                return None
    return row


def _fixed_cos(h, n, bits):
    """Signed cosine in units of 2^-bits; fraction arithmetic with guard bits."""
    h %= n
    distance = 4*min(h, n-h)
    if distance == n:
        return 0
    lo, hi = cos_abs_interval(h, n, bits+4)
    a = round((lo+hi)*(1 << (bits-1)))
    return a if distance < n else -a


def _fixed_phase(value, bits):
    if isinstance(value, (tuple, list)):
        re, im = value
    elif isinstance(value, complex):
        re, im = value.real, value.imag
    else:
        re, im = value, 0
    d = 1 << bits
    return round(d*Fraction(re)), round(d*Fraction(im))


def component_frequency(A, component, phase, epsilon, rng):
    """QFT of a phased equal-amplitude component, no exponential DFT table."""
    s = len(component)
    if s == 1:
        return rng.randrange(A)
    bits = ceil(256*s/epsilon).bit_length()
    scale = 1 << bits
    phases = [_fixed_phase(phase(x, bits), bits) for x in component]
    denom = s*s*scale**4
    while True:
        j = rng.randrange(A)
        re = im = 0
        for x, (u, v) in zip(component, phases):
            h = j*x % A
            c = _fixed_cos(h, A, bits)
            d = _fixed_cos(4*h-A, 4*A, bits)
            re += u*c-v*d
            im += u*d+v*c
        # A comparison against denom automatically clips any upper rounding excess.
        if rng.randrange(denom) < re*re+im*im:
            return j


def sample_masked_graph(A, f, phase, tag, kappa, tag_bound, epsilon, rng):
    """One draw of (public prime, full work label, masked bin, programmed tag)."""
    epsilon = Fraction(epsilon)
    kappa = Fraction(kappa)
    if A < 1 or kappa < 1 or tag_bound < 1 or not 0 < epsilon <= 1:
        raise ValueError('positive domain and bounds, 0 < epsilon <= 1 required')
    H = min(A, ceil(8*kappa/epsilon))
    inner = epsilon/(16*H*H)
    tau = epsilon/(32*H*tag_bound)
    plan = prime_parameters(A, 2, inner, tau)
    w = rng.randrange(A)
    y = f(w)
    if H == 1 or kappa == 1:
        component = [w]
    elif A*epsilon < 32*H*plan.Z:
        component = _enumerate_fiber(A, f, y, H)
    else:
        lags = common_lags(A, y, tag, tag_bound, plan, tau, rng)
        component = fiber_component(A, f, y, w, lags, H)
    j = rng.randrange(A) if component is None else component_frequency(A, component, phase, epsilon/4, rng)
    p = draw_prime(plan.Z, rng, A)  # Fresh output prime, never a preprocessing coordinate.
    return p, y, mask_cell(A, p, j), tag(p, y, j)


def _controls():
    from cmath import exp
    from math import pi
    from random import Random

    A = 23
    fibers = {'chain': (1, 4, 10, 13), 'edge': (0, 22), 'pair': (6, 18)}
    label = {x: y for y, fiber in fibers.items() for x in fiber}
    f = lambda x: label.get(x, f'single-{x}')
    for x in range(A):
        fibers.setdefault(f(x), (x,))
    phases = ((1, 0), (0, 1), (Fraction(3, 5), Fraction(4, 5)), (0, -1))
    phase = lambda x, bits: phases[(x*x+2*x) % 5 % 4]
    z = {x: complex(*phase(x, 64)) for x in range(A)}
    tag = lambda p, y, j: (j*j+len(y)*j+p) % 3
    ps = (3, 5, 7, 11)
    lags = (3, 6)  # No listed edge of length 9 or 12.
    assert all(set(fiber_component(A, f, 'chain', w, lags, 4)) == set(fibers['chain'])
               for w in fibers['chain'])
    assert all(fiber_component(A, f, 'edge', w, lags, 4) == [w] for w in fibers['edge'])
    assert set(fiber_component(A, f, 'edge', 0, (22,), 4)) == {0, 22}
    e = [exp(2j*pi*j/A) for j in range(A)]
    born, model = Counter(), Counter()
    bound = 0.
    for p in ps:
        inv = pow(p, -1, A)
        for D in range(A//p):
            for lag in range(1-A, A):
                nu = -lag*pow(A, -1, p) % p
                assert -A*nu % p == lag % p
                assert all((p*lag*((D+h*inv) % A - D)-(A*nu+lag)*h) % (p*A) == 0
                           for h in range(p))
        for y, row in fibers.items():
            weights = {}
            for w in row:
                comp = fiber_component(A, f, y, w, lags, 4)
                for j in range(A):
                    key = p, y, mask_cell(A, p, j), tag(p, y, j)
                    if w == row[0]:
                        born[key] += abs(sum(z[x]*e[j*x % A] for x in row))**2 / (len(ps)*A*A)
                    model[key] += abs(sum(z[x]*e[j*x % A] for x in comp))**2 / (len(ps)*A*A*len(comp))
                for v in row:
                    if v in comp:
                        continue
                    lag = w-v
                    if lag not in weights:
                        bins = Counter()
                        for j in range(A):
                            bins[mask_cell(A, p, j), tag(p, y, j)] += e[lag*j % A]
                        weights[lag] = sum(map(abs, bins.values()))/A
                    bound += weights[lag]/(2*len(ps)*A)
    tv = sum(abs(born[k]-model[k]) for k in born.keys() | model.keys())/2
    assert abs(sum(born.values())-1) < 1e-12 and abs(sum(model.values())-1) < 1e-12
    assert 0.0001 < tv <= bound+1e-12
    assert all(abs(born[k]-model[k]) < 1e-12 for k in born if k[1] == 'chain')
    # Actually draw the phased component. An injective singleton is also covered.
    rng = Random(1847)
    assert 0 <= component_frequency(A, fibers['chain'], phase, Fraction(1, 8), rng) < A
    assert 0 <= component_frequency(A, [0], phase, Fraction(1, 8), rng) < A
    phase4 = lambda x, prec: (1, 1j, -1, -1j)[x]
    assert all(component_frequency(4, tuple(range(4)), phase4, Fraction(1, 8), rng) == 3
               for _ in range(8))
    # Mean bound is 4.54; a size-60 fiber must be capped at epsilon=1.
    big = lambda x: 'heavy' if x < 60 else x
    cap = ceil(8*Fraction(4540, 1000))
    assert _enumerate_fiber(1000, big, 'heavy', cap) is None
    assert fiber_component(1000, big, 'heavy', 57, (1,), cap) is None
    assert fiber_component(1000, big, 75, 75, (1,), cap) == [75]
    print(f'A=23: nonperiodic phased fibers, exact signed alias identities, transitive size 4; '
          f'partial-list TV={tv:.8f}, missing-mode bound={bound:.8f}')


def _shared_controls():
    from random import Random
    from short_log_crt_list import recover

    rng = Random(1847)
    # Negative and positive labels in a multi-output CRT list. These small
    # coordinates test the decoder interface, not the galactic recovery schedule.
    primes = (101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157)
    roots = (-25, 57)
    coords = [(p, [roots[i % 2] % p]) for i, p in enumerate(primes)]
    assert set(roots) <= set(recover(64, coords, 3))
    # With constant tag, full-bin indicators are exactly one. A displaced
    # transform centered near zero overwhelmingly returns the zero Fourier bin.
    reports = [lag_residue(23, 3, 'y', lambda p, y, j: 0, 1, Fraction(1, 4), rng, 12)
               for _ in range(20)]
    assert 0 in reports
    A = 7
    def tag(p, y, j):
        return (j+p+len(y)) % 3
    root_phase = lambda x, bits: ((1, 0), (0, 1), (-1, 0), (0, -1))[x % 4]
    record = sample_masked_graph(A, lambda x: 'even' if x % 2 == 0 else 'odd', root_phase,
                                 tag, 4, 3, Fraction(1, 4), rng)
    p, y, D, t = record
    assert any(D == mask_cell(A, p, j) and t == tag(p, y, j) for j in range(A))
    print('Shared DFT, signed two-value CRT and public end-to-end sampler passed')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--shared', action='store_true')
    args = parser.parse_args()
    _controls()
    if args.shared:
        _shared_controls()
