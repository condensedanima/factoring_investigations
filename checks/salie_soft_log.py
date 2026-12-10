"""python3 checks/salie_soft_log.py; CPython 3, stdlib. Expect PASS for each N below.
The unit readings use the defining global sum; the nonunit extension and target
frequencies use the listed primary factors, as allowed in a finite proof check.
"""
from math import gcd, log1p, prod
from sys import version

from paired_torus_gap import jac
from salie_echo_readout import wav


def check(components):
    n = prod(components)
    roots = [wav(t, n) for t in range(n)]
    terms = [(jac(x, n), (x + pow(x, -1, n)) % n)
             for x in range(n) if gcd(x, n) == 1]
    freqs = [4*(n//p)*pow(n//p, -1, p) % n for p in components]
    clean, noisy = [], []
    for t in range(n):
        extension = prod(2 + 2*roots[(f*t) % n].real for f in freqs)
        if gcd(t, n) == 1:
            intensity = abs(sum(j * roots[(t*s) % n] for j, s in terms))**2 / n
            assert abs(intensity-extension) < 1e-9
            # An adversarial sign against the first primary coefficient, including near-zero inputs.
            err = -1e-8 if roots[(t*freqs[0]) % n].real > 0 else 1e-8
            noisy.append(log1p(max(0.0, intensity+err)))
        else:
            noisy.append(log1p(extension))
        clean.append(log1p(extension))
    assert abs(clean[0]-log1p(4**len(components))) < 1e-13
    coeffs = []
    for p, f in zip(components, freqs):
        assert gcd(f, n) == n//p
        z = sum(v*roots[(-f*t) % n] for t, v in enumerate(clean))/n
        w = sum(v*roots[(-f*t) % n] for t, v in enumerate(noisy))/n
        assert abs(z.imag) < 1e-11 and z.real > 2e-7
        assert abs(z-w) <= 1.0001e-8 and w.real > 1e-7
        coeffs.append(round(z.real, 6))
    print(f'N={n} primary={components} coefficients={coeffs} PASS')


if __name__ == '__main__':
    print('CPython', version.split()[0])
    for example in [(3, 5), (9, 5), (25, 3), (9, 25), (27, 5, 7), (3, 5, 7, 11)]:
        check(example)
