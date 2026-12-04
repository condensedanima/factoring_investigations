"""Run: python3 checks/coarse_quartic_twists.py (CPython 3, standard library).

Exact inputs below; no randomness. Expect both formula and threshold checks to
pass for all four twist classes, both pivot orientations and both extrema of the
allowed reading errors. The two-signal Fourier mixture must put >= 1/25 on
proper gcds. Direct character sums are finite controls, not a fast evaluator.
"""

from cmath import exp
from math import gcd, sqrt, tau
from sys import version

from quartic_trace_ratio import jacobi, trace


def check(p, q):
    n = p * q
    classes = {}
    units = []
    for v in range(1, n):
        if gcd(v, n) == 1:
            signs = jacobi(v, p), jacobi(v, q)
            units.append((v, signs))
            classes.setdefault(signs, v)
    roots = [exp(1j * tau * k / n) for k in range(n)]
    terms = [(x*x % n, jacobi(x, n)) for x, _ in units]
    x = jacobi(q, p) * trace(p, 1) / (2 * sqrt(p))
    y = jacobi(p, q) * trace(q, 1) / (2 * sqrt(q))

    def model(s, t, x, y):
        return (1+x*s)*(1+y*t), (1+(2*x*x-1)*s)*(1+(2*y*y-1)*t)

    direct = {}
    # Compute all four class representatives independently of the two local formulas.
    for signs, v in classes.items():
        m = sum(w * roots[(v*k) % n] for k, w in terms)
        pair = abs(m)**2 / (4*n), trace(n, v)**2 / (4*n)
        direct[signs] = pair
        assert max(abs(a-b) for a, b in zip(pair, model(*signs, x, y))) < 1e-8

    for pivot in ((-1, 1), (1, -1)):
        a = classes[pivot]
        for v, expected in units:
            positive = jacobi(v, n) == 1
            z = v if positive else a*v
            square = jacobi(z, p) == jacobi(z, q) == 1  # supplied decision bit
            s = (1 if positive else pivot[0]) * (1 if square else -1)
            t = s if positive else -s
            assert (s, t) == expected
            rounded = model(s, t, round(x*256)/256, round(y*256)/256)
            assert max(abs(u-w) for u, w in zip(rounded, direct[expected])) < 1/8
            if not positive:
                continue
            differences = [abs(u-w) for i, j in ((1, 1), pivot)
                           for u, w in zip(direct[i, j], direct[s*i, t*j])]
            if s == 1:
                assert max(differences) + 1/4 < 1/2
            else:
                assert max(differences) - 1/4 > 1/2

    def axis_mass(i):
        # Conditioning on the residue at just one prime projects onto its
        # Fourier axis, including DC. Remove DC from each of the two axes.
        rows, cols = [0.0]*p, [0.0]*q
        energy = 0.0
        for v, signs in units:
            f = direct[signs][i]
            rows[v % p] += f
            cols[v % q] += f
            energy += f*f
        dc = sum(rows)**2/n
        return (sum(r*r for r in rows)/q + sum(c*c for c in cols)/p - 2*dc) / energy

    mass = (axis_mass(0) + axis_mass(1))/2
    assert mass >= 1/25 - 1e-10
    return mass


if __name__ == '__main__':
    print('Python', version.split()[0])
    for primes in ((5, 13), (13, 17), (17, 37), (41, 113)):
        print(f'N={primes[0]*primes[1]}: QR and calibration pass; mixture gcd mass={check(*primes):.4f}')
