"""Seedless root-collision experiment; input to search(): only N, a cutoff and coins.

Run: python3 checks/seedless_public_collision.py
CLI: python3 checks/seedless_public_collision.py N [raw-trials] [seed]
Python 3, cypari2/PARI (versions printed). No class list, smoothness test, or
factorization of the input. Known primes in the default fixtures are used only
to construct them and check the returned gcd. A cutoff may legitimately miss.
"""
from hashlib import sha256
from importlib.metadata import version
from math import gcd
from platform import python_version
from random import Random
import sys

from cypari2 import Pari
from smooth_label_construction_dec07 import shortest_form

pari = Pari()


def row(n, d, ell, b):
    # The prime ideal above ell squares to the Hensel lift of b modulo 4*ell^2.
    if b % 2 == 0:
        b -= ell
    t = -((b*b-d) // (4*ell)) * pow(b, -1, ell) % ell
    lift = b + 2*ell*t
    a, x = shortest_form(d, ell*ell, lift)
    return a, (x * pow(2*ell, -1, n)) % n


def search(n, trials, rng):
    """Odd semiprime with gcd(n,6)=1; report only a unit-label collision."""
    if n <= 1 or gcd(n, 6) != 1 or trials < 0:
        raise ValueError('expected N > 1 coprime to 6 and a nonnegative raw cutoff')
    d = -n if n % 4 == 3 else -3*n
    # Random rational primes, not uniformly sampled classes. Count composites
    # and inert primes against the cutoff, and do not reward nonunit labels.
    start = n + (3-n) % 4
    slots = (2*n-1-start)//4+1
    roots = {}
    accepted = 0
    for raw in range(1, trials+1):
        ell = start + 4*rng.randrange(slots)
        if not pari.isprime(ell) or d % ell == 0:
            continue
        b = pow(d % ell, (ell+1)//4, ell)
        if (b*b-d) % ell:
            continue
        a, w = row(n, d, ell, b)
        if gcd(a, n) != 1:
            continue
        accepted += 1
        old = roots.setdefault(a, w)
        if old != w:
            f = gcd(old-w, n)
            if 1 < f < n:
                return (f, a, old, w), raw, accepted, accepted-1-len(roots)
    return None, trials, accepted, accepted-len(roots)


def fixture_prime(bits, side):
    data = f'balanced semiprime / seedless collision / {bits} / {side}'.encode()
    v = int.from_bytes(sha256(data).digest()) % (1 << (bits-1)) + (1 << (bits-1))
    return int(pari.nextprime(v))


def controls():
    assert search(35, 0, Random(0)) == (None, 0, 0, 0)
    assert search(79, 500, Random(0))[0] is None
    # Conjugating the *same* prime ideal is a deliberate same-root control.
    n, d, ell, b = 77, -231, 19, 0
    while True:
        if d % ell and (b := pow(d % ell, (ell+1)//4, ell))**2 % ell == d % ell:
            break
        ell += 4
        while not pari.isprime(ell):
            ell += 4
    a, w = row(n, d, ell, b)
    a2, w2 = row(n, d, ell, -b)
    assert a2 == a and w2 in (w, -w % n) and (w*w-a) % n == 0
    print(f'conjugate control: N={n}, ell={ell}, a={a}, roots={w},{w2}')
    hits = 0
    for bits in (11, 15, 19, 23):
        p, q = fixture_prime(bits, 0), fixture_prime(bits, 1)
        assert p != q and p.bit_length() == q.bit_length() == bits
        n = p*q
        witness, raw, accepted, repeats = search(n, 100_000, Random(1207))
        if witness is not None:
            f, a, x, y = witness
            assert f in (p, q) and x*x % n == y*y % n == a % n and gcd(x-y, n) == f
            hits += 1
        print(f'N={n}, bits={n.bit_length()}, raw={raw}, unit rows={accepted}, '
              f'earlier repeats={repeats}, (factor,label,roots)={witness}')
    assert hits > 0


if __name__ == '__main__':
    print('Python', python_version(), 'cypari2', version('cypari2'), 'PARI', pari.version())
    if len(sys.argv) == 1:
        controls()
    else:
        n = int(sys.argv[1]); trials = int(sys.argv[2]) if len(sys.argv) > 2 else 100_000
        rng = Random(int(sys.argv[3])) if len(sys.argv) > 3 else Random()
        print(search(n, trials, rng))
