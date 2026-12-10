"""Finite identities for three Fourier readout claims, not implementations of AGS.

Run: python3 checks/full_center_fourier_readouts.py (CPython 3.14, stdlib).
Inputs: 15, 35, 77, 129; quadratic Gauss boxes at 3, 5, 11; small graphs below.
Expected: three lines ending 'passed'. No random seed, external data or factors
are used to construct readout spectra. Enumerated roots define the reference DFT.
"""
from cmath import exp
from collections import defaultdict
from math import gcd, isqrt, pi

TOL = 2e-9


def chars(n):
    return [exp(2j * pi * k / n) for k in range(n)]


def close(x, y):
    assert abs(x - y) < TOL, (x, y)


def tv(x, y):
    return sum(abs(x.get(k, 0) - y.get(k, 0)) for k in x.keys() | y.keys()) / 2


def spectrum(table):
    n = len(table)
    e = chars(n)
    return [sum(val * e[k*h % n] for k, val in enumerate(table)) / n for h in range(n)]


def push_noise(prob, width):
    n = len(prob)
    return {k: sum(prob[(k-j) % n] for j in range(width)) / width for k in range(n)}


def projected_laws(n, t, a, roots, phase, tag, width, slope, e):
    cells = defaultdict(list)
    for w in roots:
        cells[tag(w)].append(w)
    born, model = defaultdict(float), defaultdict(float)
    for c, subset in cells.items():
        for k in range(n):
            bin_id = (c, ((slope*k + 3*a + c) % n) // width)
            amplitude = sum(phase[w] * e[k*w % n] for w in subset)
            born[bin_id] += abs(amplitude)**2 / (4*n)
            for w in subset:
                v = -w % n
                wave = (phase[w] * phase[v].conjugate() * e[2*w*k % n]).real
                model[bin_id] += (1 + (wave if tag(v) == c else 0)) / (4*n)
    upper = 0
    for x in roots:
        for y in roots:
            if y in (x, -x % n) or tag(x) != tag(y):
                continue
            h = (x-y) * pow(slope, -1, n) % n
            d = gcd(h, n)
            assert 1 < d < n
            r, b = n//d, h//d
            assert ((slope*d*b)**2 - 4*t*a) % r == 0
            upper += min(1, 2*r/(width*min(b, r-b))) / 8
    close(sum(born.values()), 1)
    close(sum(model.values()), 1)
    assert tv(born, model) <= upper + TOL
    if width == n or len(cells) == 4:
        close(tv(born, model), 0)


def native_bins():
    for n, twist in [(15, 1), (35, 3), (77, 1), (129, 5)]:
        e = chars(n)
        slope = 2
        all_roots = [w for w in range(n) if gcd(w, n) == 1]
        labels = {a: [w for w in all_roots if (w*w-twist*a) % n == 0]
                  for a in range(1, isqrt(n)+1, 2)}
        eligible = [(a, roots) for a, roots in labels.items() if roots]
        assert eligible
        for a, roots in eligible:
            assert len(roots) == 4
            for phase in [{w: 1 for w in roots}, {w: e[(w*w+w//3) % n] for w in roots}]:
                for tag in [lambda z: 0, lambda z: z % 3, lambda z: min(z, n-z) % 2, lambda z: z]:
                    for width in {1, 2, 5, n//2+1, n}:
                        projected_laws(n, twist, a, roots, phase, tag, width, slope, e)
            pure = {k: abs(sum(e[k*w % n] for w in roots))**2/(4*n) for k in range(n)}
            sign = {k: sum(1+e[2*k*w % n].real for w in roots)/(4*n) for k in range(n)}
            gap = tv(pure, sign)
            assert gap >= 0.25-TOL
            for b in [1, 2, 5]:
                smooth = [tv(push_noise(pure, j), push_noise(sign, j)) for j in (b, b+1)]
                assert gap <= b*smooth[0] + (b+1)*smooth[1] + TOL
    for r in (3, 5, 11):
        e = chars(r)
        for c in (1, r-1):
            for h in range(1, r):
                for k in range(r):
                    close(abs(sum(e[(h*c*x*x+k*x) % r] for x in range(r)))**2, r)
            for H in (r-2, r+2, 3*r+1):
                I = spectrum([sum(a % r == j for a in range(1, H+1)) for j in range(r)])
                Jset = {0, 1, r-1}
                J = spectrum([int(j in Jset) for j in range(r)])
                direct = sum((a-c*b*b) % r == 0 for a in range(1, H+1) for b in Jset)
                expanded = sum(I[h]*J[k]*sum(e[(-h*c*b*b-k*b) % r] for b in range(r))
                               for h in range(r) for k in range(r))
                close(expanded, direct)
                assert abs(direct-H*len(Jset)/r) <= r**0.5 * sum(map(abs, I[1:])) * sum(map(abs, J)) + TOL
    print('Native bins, tags, smoothing and proper-conductor Gauss boxes: passed')


def prescribed():
    routes = set()
    for n, a in ((15, 4), (35, 4), (77, 9), (129, 4)):
        e = chars(n)
        roots = [w for w in range(n) if w*w % n == a]
        phase = {w: e[(2*w + (w % 3)**2) % n] for w in roots}
        d = min(gcd(x-y, n) for x in roots for y in roots if 1 < gcd(x-y, n) < n)
        for mode in (0, 1, 2*roots[0], d, n-d):
            base = [0.6 * e[k*mode % n].real + 0.4 * e[k*mode % n].imag for k in range(n)]
            # A small dense readout perturbation exercises an actually discarded tail.
            test = [0.9*v + 0.012*((k % 4)-1.5) for k, v in enumerate(base)]
            coeff = spectrum(test)
            threshold = 0.025
            keep = [h for h in range(1, n) if abs(coeff[h]) >= threshold]
            got = coeff[0]
            for h in keep:
                div = gcd(h, n)
                if div > 1:
                    routes.add('divisor')
                    # With this actual divisor enumerate roots locally and CRT them.
                    p, q = div, n//div
                    local = [(x + p*((y-x)*pow(p, -1, q) % q)) % n
                             for x in range(p) if x*x % p == a % p
                             for y in range(q) if y*y % q == a % q]
                    matches = [(x, (x-h) % n) for x in local if (x-h) % n in local]
                elif h*h % n == 4*a % n:
                    routes.add('unit pair')
                    x = h*pow(2, -1, n) % n
                    matches = [(x, -x % n)]
                else:
                    routes.add('unit miss')
                    matches = []
                got += coeff[h]*sum(phase[x]*phase[y].conjugate() for x, y in matches)/4
            true = sum(test[k]*abs(sum(phase[w]*e[w*k % n] for w in roots))**2/(4*n) for k in range(n))
            assert abs(got-true) <= 3*threshold + TOL
    assert routes == {'divisor', 'unit pair', 'unit miss'}
    print('Prescribed signed readouts, unit and nonunit heavy differences: passed')


def graphs():
    for q, f in [(15, lambda x: pow(2, x, 7)), (16, lambda x: pow(2, x, 5)),
                 (11, lambda x: x), (17, lambda x: 0 if x < 9 else x % 4 + 1)]:
        e = chars(q)
        fibers = defaultdict(list)
        for x in range(q):
            fibers[f(x)].append(x)
        phase = [e[(x*x+2*x) % q] for x in range(q)]
        kappa = sum(len(row)**2 for row in fibers.values()) / q
        true, restored, truncated = 0, 0j, 0j
        tau = 0.09
        for y, row in fibers.items():
            test = [0.4*e[((y+1)*k) % q].imag + 0.2*(((k+y) % 4)-1.5) for k in range(q)]
            coeff = spectrum(test)
            true += sum(test[k]*abs(sum(phase[x]*e[k*x % q] for x in row))**2/q**2 for k in range(q))
            for x in row:
                for h in range(q):
                    j = (x-h) % q
                    if f(j) == y:
                        add = phase[x]*phase[j].conjugate()*coeff[h]/q
                        restored += add
                        if abs(coeff[h]) >= tau:
                            truncated += add
        close(restored, true)
        assert abs(truncated-true) <= tau*kappa + TOL
    q, r = 48, 3
    coeff = spectrum([int(k % (q//r) == 0) for k in range(q)])
    for h, value in enumerate(coeff):
        close(value, r/q if h % r == 0 else 0)
    print('Sparse and uneven fibers, wrapped clocks and long-clock threshold: passed')


if __name__ == '__main__':
    native_bins()
    prescribed()
    graphs()
