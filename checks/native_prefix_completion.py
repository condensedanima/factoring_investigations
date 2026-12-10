"""Run python3 checks/native_prefix_completion.py [N prefix]. Prefix = the low
ceil(bitlength(N)/4)+2 bits of the EVEN half-sum or half-gap (either sign).
No factors or size estimates enter split(). Without arguments: exact controls,
including real unknown-divisor small-root calls. Prints dependency versions.
"""
from importlib.metadata import version
from math import gcd, isqrt, lcm
from platform import python_version
from sys import argv

from cypari2 import Pari
from paired_torus_gap import hilbert, jac, leg, norm, order, power

pari = Pari()
X = pari('x')


def prefix_bits(n):
    return (n.bit_length()+3)//4 + 2


def odd_square_roots(s, k):
    roots = [1]
    for i in range(1, k):
        h = 1 << i
        mask = 2*h-1
        roots = [v for r in roots for v in (r, r+h) if (v*v-s) & mask == 0]
    return roots


def split(n, prefix):
    """Complete a supplied prefix. Only return a verified proper factor."""
    if prefix % 2:
        return None
    t = 1 if n % 4 == 1 else -1
    k = prefix_bits(n)
    modulus = 1 << k
    inv = pow(modulus, -1, n)
    u = prefix % modulus
    roots = odd_square_roots(u*u+t*n, k)
    residues = {(s*w+j) % modulus for w in roots for s in (1, -1) for j in (u, -u)}
    for r in residues:
        factor = gcd(r, n)
        if 1 < factor < n:
            return factor
    small_max = isqrt(n)
    polys = [X+(r*inv % n) for r in sorted(residues)]
    for level in range(small_max.bit_length()-1, k-1, -1):
        lower = 1 << level
        upper = min(2*lower-1, small_max)
        radius = upper//modulus
        for f in polys:
            for w in pari.zncoppersmith(f, n, radius, lower):
                factor = gcd(int(w)+int(f.polcoef(0)), n)
                if 1 < factor < n:
                    return factor
    return None


def next_in_class(start, residue):
    p = int(pari.nextprime(start))
    while p % 4 != residue:
        p = int(pari.nextprime(p+1))
    return p


def test_tori(p, q):
    n = p*q
    t = 1 if n % 4 == 1 else -1
    u, E = (q-t*p)//2, (n-t)//2
    orders = {}
    for D in range(1, n):
        if jac(D, n) != -t:
            continue
        s = leg(D, p)
        if s in orders:
            continue
        for seed in ((1, 1), (2, 1), (1, 2), (3, 1)):
            if gcd(norm(seed, D), n) == 1:
                z = hilbert(seed, D, n)
                assert power(z, E, D, n) == power(z, s*u, D, n)
        orders[s] = max(order((x, y), D, q) for x in range(q) for y in range(q)
                        if (x*x-D*y*y) % q == 1)
    assert set(orders) == {-1, 1} and lcm(*orders.values()) == (q*q-1)//2


def controls():
    for k in (3, 5, 8):
        for s in range(1, 1 << k, 2):
            truth = {x for x in range(1 << k) if (x*x-s) % (1 << k) == 0}
            assert set(odd_square_roots(s, k)) == truth and len(truth) <= 4
    fixtures = [(3, 7), (5, 7), (17, 97), (257, 65537)]
    for a, b in ((1, 1), (3, 3), (1, 3), (3, 1)):
        fixtures.append((next_in_class(2**17+200, a), next_in_class(2**18+4000, b)))
    # Unbalanced with both factors too large for the direct-prefix gcd.
    fixtures.append((next_in_class(2**15+100, 3), next_in_class(2**22+500, 1)))
    lattice = 0
    for p, q in fixtures:
        n = p*q
        k = prefix_bits(n)
        modulus = 1 << k
        u = (q-p)//2 if n % 4 == 1 else (q+p)//2
        for d in (u, -u):
            answer = split(n, d % modulus)
            assert answer in (p, q), (p, q, k, d, answer)
            lattice += p > modulus
    for p, q in ((3, 7), (5, 11), (3, 13), (5, 17)):
        test_tori(p, q)
    assert split(5*11, 1) is None
    print(f'Python {python_version()}, cypari2 {version("cypari2")}, PARI {pari.version()}: {len(fixtures)} semiprimes, both prefix signs, {lattice} required lattice completions; all odd roots through 8 bits and 4 torus order controls OK')


if __name__ == '__main__':
    if len(argv) == 1:
        controls()
    else:
        print(split(int(argv[1]), int(argv[2])))
