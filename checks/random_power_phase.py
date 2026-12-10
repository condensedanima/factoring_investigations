"""Run python3 checks/random_power_phase.py. Python/NumPy versions printed; seed 407.
Finite controls, not a proof of the asymptotic threshold. Expect cross moments, quadrature,
and the direction of the fixed-seed total-variation comparison to pass.
"""
from math import log, pi
from sys import version
import numpy as np


def cross_checks():
    r = 12
    z = np.array([-1, 1])[:, None, None]
    phi = (np.arange(24)/24)[None, :, None]
    for t in (np.arange(1, r), np.arange(19), np.arange(2*r)):
        for j in range(r):
            a = 1+z*np.cos(2*pi*(phi+t*j/r))
            for l in range(r):
                b = 1+z*np.cos(2*pi*(phi+t*l/r))
                expected = 1+np.cos(2*pi*t*(j-l)/r).mean()/2
                assert abs((a*b).mean()-expected) < 1e-12
    # Uniform controls in C2 x C6, including nonprimitive and trivial characters.
    group = [(x,y) for x in range(2) for y in range(6)]
    chars = np.array([[np.exp(2j*pi*(a*x/2+b*y/6)) for x,y in group] for a,b in group])
    likelihood_gram = 1+(chars @ chars.conj().T).real/(2*len(group))
    assert np.max(np.abs(likelihood_gram-(1+np.eye(len(group))/2))) < 1e-12


def stable_tv(r, k, rng):
    # TV(P,U) = E_U (1-dP/dU)_+. Settings and bits remain in the transcript.
    values = []
    for _ in range(20):
        t = rng.integers(0, 1 << 17, size=(24,k,1))
        angle = rng.integers(0, 1 << 18, size=(24,k,1))/(1 << 18)
        sign = 2*rng.integers(0, 2, size=(24,k,1))-1
        cos = np.cos(2*pi*((t*np.arange(r) % r)/r+angle))
        like = np.prod(1+sign*cos, axis=1).mean(axis=1)
        values.extend(np.maximum(0, 1-like))
    return float(np.mean(values))


if __name__ == '__main__':
    print('Python', version.split()[0], 'NumPy', np.__version__)
    x = 1+np.cos(2*pi*(np.arange(65536)+.5)/65536)
    assert abs((x*np.log(x)).mean()-(1-log(2))) < 1e-11
    cross_checks()
    rng = np.random.default_rng(407)
    lo, hi = [stable_tv(127, k, rng) for k in (4, 45)]
    assert lo < .15 and hi > .8
    print(f'I={1-log(2):.9f} nats, crossing {log(2)/(1-log(2)):.6f} probes per grid bit; r=127 TV estimates k=4: {lo:.4f}, k=45: {hi:.4f}; ALL PASS')
