"""Factor-free signed-square Born samplers; deterministic certificates and fixtures.
Run: python3 checks/constructive_salie_probe.py (Python 3, NumPy for references only).
The sampling paths use integer arithmetic, Fraction and random bits, not NumPy.
"""
from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt
from platform import python_version
from random import Random


def weight(x, profile):
    """x = |cos(theta)| in [0,1]; all three profiles have mean one."""
    if profile == 'square':
        return 1
    if profile == 'pair':
        return 2*x*x
    if profile == 'two':
        t = x*x
        return (4 + t*(43 + 12*t))/30
    raise ValueError(profile)


@cache
def pi_interval(bits):
    # Machin's identity; consecutive alternating sums bracket arctan(1/d).
    def atan(d):
        s, term, k = F(0), F(1, d), 0
        while True:
            t = term/(2*k + 1)
            if abs(t) < F(1, 1 << (bits + 5)):
                return min(s, s+t), max(s, s+t)
            s += t
            term /= -d*d
            k += 1
    a, b = atan(5)
    c, d = atan(239)
    return 16*a - 4*d, 16*b - 4*c


def cos_abs_interval(z, n, bits):
    i = 4*z % (2*n)
    i = min(i, 2*n-i)
    pl, ph = pi_interval(bits)
    scale = 1 << (bits+4)
    lo = F((pl*i*scale//(2*n)), scale)
    delta = F(1, scale) + (ph-pl)*i/(2*n)
    # dyadic lo <= actual angle <= lo+delta <= pi/2+delta
    term = value = F(1)
    for k in range(1, bits+10):
        term *= -lo*lo/((2*k-1)*(2*k))
        value += term
        if abs(term) <= F(1, scale):
            return max(F(0), min(value, value-term)-delta), min(F(1), max(value, value-term))
    raise ArithmeticError('cosine tail bound')


def accepts(z, n, profile, rng):
    # One uniform binary threshold, refined only on overlap. Almost-surely exact.
    u, bits = 0, 0
    while True:
        u = (u << 8) | rng.getrandbits(8)
        bits += 8
        l, h = cos_abs_interval(z, n, bits)
        if (u+1)*2 <= (1 << bits)*weight(l, profile):
            return True
        if u*2 >= (1 << bits)*weight(h, profile):
            return False


def sample_square(n, profile, rng):
    if profile == 'square':
        z = rng.randrange(n)
        return z*z % n
    while True:
        z = rng.randrange(n)
        if accepts(z, n, profile, rng):
            return z*z % n


def sample_local(p, cofactor, rng):
    a = pow(cofactor, -1, p)
    while True:
        x = rng.randrange(p)
        if (rng.getrandbits(1) if x == 0 else accepts(a*x, p, 'pair', rng)):
            return x*x % p


def guarded_sampler(n, rng, trial_limit=1 << 20):
    """Build once per distinct odd semiprime; otherwise the factor-free two-band law."""
    for p in range(3, min(isqrt(n), trial_limit)+1, 2):
        if n % p == 0:
            q = n//p
            inv = pow(p, -1, q)
            def draw():
                a, b = sample_local(p, q, rng), sample_local(q, p, rng)
                return a + p*((b-a)*inv % q)
            return draw
    return lambda: sample_square(n, 'two', rng)


def binned(n, width, rng, random_origin=True):
    """Joint shifted-bin law; j=0 gives the ordinary fixed bins."""
    y = sample_square(n, 'pair', rng)
    j = rng.randrange(n) if random_origin else 0
    return j, ((y+j) % n)//width


def cosine_grid(m, scale):
    # Outward integer enclosures, scale*cos(j*pi/(2*m)), m a power of two.
    values = [(scale, scale), (0, 0)]
    while len(values)-1 < m:
        k = len(values)-1
        nxt = [None]*(2*k+1)
        nxt[::2] = values
        for j in range(1, 2*k, 2):
            if j <= k:
                a, b = values[j]
            else:
                l, h = values[2*k-j]
                a, b = -h, -l
            nxt[j] = (isqrt(scale*(scale+a)//2), min(scale, 1+isqrt(scale*(scale+b)//2)))
        values = nxt
    return values


def fidelity_certificate(profile, m=512):
    """Integer interval for the continuum squared Bhattacharyya coefficient."""
    scale = 1 << 44
    samples = cosine_grid(2*m, scale)[1::2]
    def scaled_w(x):
        if profile == 'pair':
            return 2*x*x//scale
        return (4*scale**4+43*x*x*scale**2+12*x**4)//(30*scale**3)
    low = [scaled_w(a) for a, _ in samples]
    high = [1+scaled_w(b) for _, b in samples]
    lsum = hsum = 0
    for i, (l, h) in enumerate(samples):
        # Symmetric off-diagonal, monotone x_i: max(x_i,x_j) = x_i for i<=j.
        lsum += l*(2*sum(isqrt(scale*(low[i]+v)//2) for v in low[i:]) - isqrt(scale*low[i]))
        hsum += h*(2*sum(1+isqrt(scale*(high[i]+v)//2) for v in high[i:]) - (1+isqrt(scale*high[i])))
    den = scale*scale*m*m
    err = F(6, m*m)
    return (F(lsum, den)-err)**2, (F(hsum, den)+err)**2


def reference(p, q, widths):
    import numpy as np
    n = p*q
    z = np.arange(n, dtype=np.int64)
    y = z*z % n
    c = np.cos(2*np.pi*z/n)
    amp = np.bincount(y, weights=c, minlength=n)
    born = amp**2/((p-1)*(q-1))
    assert abs(born.sum()-1) < 2e-12
    laws = {'ring': np.full(n, 1/n)}
    for profile in ('square', 'pair', 'two'):
        w = None if profile == 'square' else weight(np.abs(c), profile)
        laws[profile] = np.bincount(y, weights=w, minlength=n)/n
    print(f'N={n} ({p}*{q}) full-word fidelity [ring,square,pair,two]:',
          ' '.join(f'{np.sqrt(born*a).sum()**2:.7f}' for a in laws.values()))
    if n <= 35:
        # Independent fourier-state experiment with the public inverse phases.
        def leg(a, r):
            symbol = pow(a % r, (r-1)//2, r)
            return -1 if symbol == r-1 else symbol
        state = np.zeros(n, dtype=complex)
        for t in range(1,n):
            if gcd(t,n) == 1:
                state[t] = leg(-t,p)*leg(-t,q)*np.exp(2j*np.pi*pow(4*t,-1,n)/n)
        actual = n*abs(np.fft.ifft(state))**2/((p-1)*(q-1))
        assert np.max(abs(actual-born)) < 2e-13
    for h in widths:
        energies, tv = [], []
        for profile in ('ring','square','pair'):
            diff = n*(born-laws[profile])
            sums = np.concatenate(([0.], np.cumsum(np.concatenate((diff, diff[:h-1])))))
            rel = (sums[h:]-sums[:-h])/h
            energies.append(h*np.mean(rel**2))
            tv.append(np.abs(np.add.reduceat(diff,np.arange(0,n,h))).sum()/(2*n))
        print(f'  H={h:<3d} H*slide-MSE', ' '.join(f'{e:.4f}' for e in energies),
              ' TV(fixed cells)', ' '.join(f'{d:.4f}' for d in tv))


if __name__ == '__main__':
    import numpy as np
    print('CPython', python_version(), '; NumPy', np.__version__)
    for p,q,hs in ((3,5,(1,4,15)),(5,7,(2,8,34)),(101,503,(1,8,32)),(1009,1013,(1,8,32))):
        reference(p,q,hs)
    for profile, floor, ceil in (('pair',F(69319,100000),F(69329,100000)),
                                 ('two',F(69419,100000),F(69430,100000))):
        l, h = fidelity_certificate(profile)
        assert floor < l <= h < ceil
        print(f'certified limiting {profile} fidelity: [{float(l):.9f},{float(h):.9f}]')
    rng = Random(173381)
    small = guarded_sampler(15, rng)
    assert all(small() in (0,1,4,6,9,10) for _ in range(12))
    n = ((1 << 61)-1)*((1 << 89)-1)
    draw = guarded_sampler(n, rng)
    print(f'{n.bit_length()}-bit public N: two-band samples', [draw() for _ in range(3)])
    print('same N, shifted-bin sample (origin,label), H=256:', binned(n,256,rng))
