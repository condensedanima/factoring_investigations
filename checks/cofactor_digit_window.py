"""Public-N semiprime splitter. python3 checks/cofactor_digit_window.py [N [bound]]

No arguments: compare a hidden-digit instance with three frozen balanced controls.
Only the fixture generator and the command-line prime guard use PARI (cypari2).
The bounded splitter can return None. Unbounded search promises two distinct odd primes.
"""
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random, SystemRandom


def multiply(a, b, n):
    """Polynomial product mod n via carry-free, byte-aligned Kronecker packing."""
    width = (2*n.bit_length() + min(len(a), len(b)).bit_length() + 7)//8
    def pack(v):
        return int.from_bytes(b''.join(x.to_bytes(width, 'little') for x in v), 'little')
    size = len(a) + len(b) - 1
    raw = memoryview((pack(a)*pack(b)).to_bytes(size*width, 'little'))
    return [int.from_bytes(raw[i:i+width], 'little') % n for i in range(0, size*width, width)]


def root_polynomial(roots, n):
    layer = [[-r % n, 1] for r in roots]
    while len(layer) > 1:
        paired = [multiply(layer[i], layer[i+1], n) for i in range(0, len(layer)-1, 2)]
        if len(layer) % 2:
            paired.append(layer[-1])
        layer = paired
    return layer[0]


def chirps(t, count, n):
    a = step = 1
    for _ in range(count):
        yield a
        a, step = a*step % n, step*t % n


def geometric_values(poly, s, t, count, n):
    # Values at s*t^i, multiplied by the harmless unit t^binom(i,2).
    degree = len(poly)-1
    sp = 1
    coeff = []
    for c, f in zip(poly, chirps(pow(t, -1, n), len(poly), n)):
        coeff.append(c*sp*f % n)
        sp = sp*s % n
    result = multiply(coeff[::-1], list(chirps(t, count+degree, n)), n)
    return result[degree:degree+count]


def split_period(n, g, e):
    """g^e=1 mod n, e positive. Test its odd part and successive doubles."""
    odd = e//(e & -e)
    w = pow(g, odd, n)
    while w != 1:
        d = gcd(w-1, n)
        if 1 < d < n:
            return d
        w = w*w % n
    return None


def trial(n, bound, g):
    """Find a factor from one base in shifts 0..bound. Never return an unchecked guess."""
    if not 0 <= bound < n or not 0 < g < n:
        raise ValueError('expected 0 <= bound < N and 0 < base < N')
    d = gcd(g, n)
    if d != 1:
        return d
    h = isqrt(bound)+1
    rows, tail = divmod(bound+1, h)
    t = pow(g, -h, n)
    s = pow(g, n, n)
    baby = [1]
    for _ in range(1, h):
        baby.append(baby[-1]*g % n)
    values = geometric_values(root_polynomial(baby, n), s, t, rows, n)
    for i in range(rows+bool(tail)):
        if i == rows or gcd(values[i], n) != 1:
            for j in range(tail if i == rows else h):
                d = gcd(s-baby[j], n)
                if d == n:
                    return split_period(n, g, n-i*h-j)
                if d != 1:
                    return d
        s = s*t % n
    return None


def split(n, bound=None, rng=None):
    if n < 4:
        return None
    if n % 2 == 0:
        return 2
    top = isqrt(n)
    if top*top == n:
        return top
    if bound is not None:
        if bound < 0:
            raise ValueError('negative bound')
        top = min(bound, top)
    if rng is None:
        rng = SystemRandom()
    size = min(1, top)
    while True:
        for _ in range(4):
            d = trial(n, size, rng.randrange(1, n))
            if d is not None:
                assert 1 < d < n and n % d == 0
                return d
        if size == top and bound is not None:
            return None
        size = min(2*size, top)


def checks():
    from importlib.metadata import version
    from platform import python_version
    from cypari2 import Pari
    pari = Pari()
    print('CPython', python_version(), 'cypari2', version('cypari2'), 'PARI', pari.version())
    # Exact chirp values over a ring with zero divisors, including repeated roots.
    n, s, t = 35, 9, 2
    roots = [0, 5, 5, 7, 11, 13]
    vals = geometric_values(root_polynomial(roots, n), s, t, 12, n)
    assert vals == [pow(t, i*(i-1)//2, n)*prod(s*pow(t, i, n)-r for r in roots) % n for i in range(12)]
    assert trial(77, 0, 7) == 7 and trial(77, 8, 1) is None
    assert split_period(35, 2, 12) in (5, 7) and split_period(65, 2, 12) is None
    # Includes the right endpoint, short final rows and global/one-prime collisions.
    for p, q in combinations((3, 5, 7, 11, 17, 19, 23), 2):
        n = p*q
        for g in range(2, min(15, n)):
            if gcd(g, n) != 1:
                continue
            def order(r):
                return next(k for k in range(1, r) if pow(g, k, r) == 1)
            a, b = order(p), order(q)
            first = min(n % a, n % b)
            if first:
                assert trial(n, first-1, g) is None
            d = trial(n, first, g)
            if (a & -a) != (b & -b):
                assert d in (p, q)
            if d is not None:
                assert d in (p, q)
    print('modular convolution, exact window boundaries and local-order cases passed')
    # Build, but do not supply to the splitter, an unknown-base instance with 13 one-digits.
    p = 4294967477
    assert pari.isprime(p) and gcd(p-1, 13) == 1
    powers = [p**i for i in range(22)]
    for places in combinations(range(1, 21), 11):
        q = 1 + powers[21] + sum(powers[i] for i in places)
        if pari.isprime(q):
            break
    else:
        raise AssertionError('no prime-valued fixture')
    n = p*q
    f = split(n, 13, Random(8391))
    assert f in (p, q)
    print(f'hidden-digit fixture: N={n}, bits={n.bit_length()}, digit sum=13, digit product=8192, factor={f}')
    for n in (32281863593197752319, 32282210733943807999,
              1324595842117342423358549857*2017842265182967257116389057):
        b = n.bit_length()**2
        f = split(n, b, Random(8391))
        print(f'balanced control: N={n}, bound={b}, factor={f}')


if __name__ == '__main__':
    import sys
    if len(sys.argv) == 1:
        checks()
    elif len(sys.argv) in (2, 3):
        from cypari2 import Pari
        n = int(sys.argv[1])
        print(None if n < 4 or Pari().isprime(n) else split(n, int(sys.argv[2]) if len(sys.argv)==3 else None))
    else:
        raise SystemExit('usage: cofactor_digit_window.py [N [bound]]')
