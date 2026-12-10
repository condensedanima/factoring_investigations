"""One lifted sum per CRT block. Run: python3 checks/joint_box_wave.py

Use --factor N, optionally --both-scales for the additional subpower schedule
and --box A B C D for inclusive ordered ranges. Standard library only.
The fixture primes were certified with PARI 2.19.0 isprime (see the note).
"""

import argparse
from math import gcd, isqrt, lcm
from sys import version


FIXTURE = 55251074526204571749485033647993773011220829593847721541667937938217684485190701
PRIMES = (5620147479468403009459606420210717591501,
          9830894069603782968913799252414640799201)
BLOCK = 100280245065


def ceil_sqrt(x):
    t = isqrt(x)
    return t + (t * t < x)


def lifted(n, b):
    """Return a divisor, public R, and lifted sum, or None. Units only."""
    r = n % b
    if not r or gcd(r, b) != 1:
        return None
    low = ceil_sqrt(4 * n * r)
    s = low + (n + r - low) % (b * b)
    d2 = s * s - 4 * n * r
    d = isqrt(d2)
    if d * d != d2:
        return None
    for h in ((s - d) // 2, (s + d) // 2):
        g = gcd(n, h)
        if 1 < g < n:
            return g, r, s
    return None


def odd_primes(count):
    primes = []
    def prime(x):
        for p in primes:
            if p * p > x:
                break
            if x % p == 0:
                return False
        return True

    x = 3
    while len(primes) < count:
        if prime(x):
            primes.append(x)
        x += 2
    return primes


def blocks(n, both_scales=False):
    """Maximal contiguous prime products and their predecessors at each cap."""
    bits = n.bit_length()
    primes = odd_primes(2 * bits + 1)
    limits = (n, 1 << (7 * isqrt(bits))) if both_scales else (n,)
    for cap_to_seventh in limits:
        product, end = 1, 0
        for start in range(bits):
            while end < len(primes) and (product * primes[end]) ** 7 <= cap_to_seventh:
                product *= primes[end]
                end += 1
            if start == end:  # Subsequent starting primes are still larger.
                break
            yield product
            prev = product // primes[end - 1]
            if prev > 1:
                yield prev
            product //= primes[start]


def factor(n, box=None, *, both_scales=False):
    """One verified split; on a semiprime a supplied box fixes the orientation."""
    if n < 2:
        raise ValueError('N must be at least 2')

    def accept(d):
        if not 1 < d < n:
            return None
        q = n // d
        if box is None:
            return tuple(sorted((d, q)))
        lo, hi, left, right = box
        for a, b in ((d, q), (q, d)):
            if lo <= a <= hi and left <= b <= right:
                return a, b
        return None

    if n % 2 == 0:
        return accept(2)
    for b in blocks(n, both_scales):
        d = gcd(n, b)
        if d == 1:
            hit = lifted(n, b)
            if hit is None:
                continue
            d = hit[0]
        answer = accept(d)
        if answer is not None:
            return answer
    return None


def controls():
    primes = odd_primes(42)
    cases = hits = 0
    for i, p in enumerate(primes):
        for q in primes[i + 1:]:
            n = p * q
            for b in range(2, min(65, p)):
                if gcd(n, b) != 1:
                    continue
                u, v = p % b, q % b
                r = n % b
                expected = (u * v == r and
                            p * v + q * u < ceil_sqrt(4 * n * r) + b * b)
                hit = lifted(n, b)
                assert (hit is not None) == expected, (n, b, u, v, hit)
                if hit is not None:
                    assert hit[0] in (p, q) and hit[2] == p * v + q * u
                    hits += 1
                cases += 1
    print(f'complete small certificate: {cases} (semiprime, radix) pairs, {hits} hits')

    # Both interval projections fill every unit prefix, including on a prime N.
    n, b = 1000003, lcm(3, 5, 7)
    left, right = range(650, 901), range((n + 899) // 900, n // 650 + 1)
    a_mod, b_mod = {a % b for a in left}, {c % b for c in right}
    states = [(t, n * pow(t, -1, b) % b) for t in range(b) if gcd(t, b) == 1]
    assert all(x in a_mod and y in b_mod for x, y in states)
    assert not any(n % a == 0 and n // a in right for a in left)
    print(f'prefix of modulus {b}: all {len(states)} unit states pass; exact rectangle empty')

    p, q = PRIMES
    n, b = FIXTURE, BLOCK
    assert p * q == n and b in blocks(n)
    assert factor(n) == PRIMES
    assert factor(n, box=(q, q, p, p)) == (q, p)
    assert factor(n, box=(p + 1, q - 1, p, q)) is None
    g, r, s = lifted(n, b)
    u, v = p % b, q % b
    assert g in PRIMES and u * v == r and s == p * v + q * u
    carry = ((p // b) * v + (q // b) * u) // b
    plain = s // 2 - ceil_sqrt(n * r)
    assert (u, v, r) == (39601, 69271, 2743200871)
    assert (carry, plain) == (77428062463038376476609, 4910218529536825823)
    # A closer split would require |i*u-j*v|<1 (j <= 2*max(u,v)).
    assert abs(p * v - q * u) * (u + 2 * max(u, v)) < p
    print(f'{n.bit_length()}-bit public split: {p} * {q}')
    print(f'B={b}, R={r}, residues={u},{v}, middle carry={carry}')
    print(f'ordinary Fermat increments on NR={plain}; on N={(p + q) // 2 - ceil_sqrt(n)}')
    assert lifted(101, 15) is None and factor(1009) is None

    # The public multiplier in this input is itself the product of two primes.
    n = 37417232324933738638371919714417323191585894409768421645648985451663822447331109750460251264917175771613717383194511918940768836738536765804165149423351242478156480860794974886805045532180699533672425961933
    b = 20364840299624512075310661735
    p, q = factor(n)
    assert (p, q) == (
        4623989145141273208892784063109046251605977800742502265599977498763957411810809122531579003529168110573,
        8091981003945578794312908245684087440583316784060204609630093412006982717614718594290469881181132116321,
    )
    u, v, r = p % b, q % b, n % b
    assert (u, v) == (17838178990183, 31216813232621) and u * v == r
    assert lifted(n, b)[2] == p * v + q * u
    print(f'{n.bit_length()}-bit public split and residual factorization: {r} = {u} * {v}')

    n = 4425665255600119180319040002310239505379791958065705104624507877776453835681491300061675371326537734944442888488891
    assert factor(n) is None
    p, q = factor(n, both_scales=True)
    assert (p, q) == (1619897222035272455183429528569720365445769146958471089027,
                      2732065464029638618443694679900099977064376181494547613033)
    assert (p % 255255, q % 255255) == (67, 113)
    print(f'{n.bit_length()}-bit second-scale-only split; residual = 67 * 113')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--factor', type=int, metavar='N')
    parser.add_argument('--box', type=int, nargs=4, metavar=('A', 'B', 'C', 'D'))
    parser.add_argument('--both-scales', action='store_true')
    args = parser.parse_args()
    if args.factor is not None:
        print(factor(args.factor, args.box, both_scales=args.both_scales))
    elif args.box is not None or args.both_scales:
        parser.error('--box and --both-scales require --factor N')
    else:
        print('Python', version.split()[0], '(standard library)')
        controls()
