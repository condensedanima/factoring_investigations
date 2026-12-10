"""Input-only curve-address factoring; see claims/elementary-balanced-seed-transport.md.

python3 checks/balanced_elliptic_address.py           # finite controls
python3 checks/balanced_elliptic_address.py 30611     # bounded polynomial attempt
Pass --power C (C>=16) or --quasi for the two asymptotic bounds. The menu
and sieve are theoretical, not practical RSA parameters. A miss returns None.
Uses Python 3.10+, cypari2 and fpylll through smooth_curve_cardinality_readout.
Controls exercise the binary small-bias step and link an actual inverse-menu
address to a generator and a verified split. Only the oracle in the control
knows either prime. Its narrow menu is not evidence for the asymptotic count.
"""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import islice
from math import isqrt, prod
from platform import python_version
from random import Random
from secrets import randbits

from balanced_seed_transport import rank, toeplitz, unit
from smooth_curve_cardinality_readout import local_orders, prime_tree, trial


AXES = (2, 3, 5, 7, 11, 13, 17, 19)


def remainder(a, f):
    while a.bit_length() >= f.bit_length():
        a ^= f << (a.bit_length() - f.bit_length())
    return a


def polynomial_gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


def multiply(a, b, f):
    value = 0
    while b:
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
        if a.bit_length() == f.bit_length():
            a ^= f
    return value


@lru_cache(maxsize=6)
def field(h):
    # A reducible degree-h polynomial has a factor of degree i <= h/2,
    # hence shares a factor with X^(2^i)-X at one of the tested i.
    for f in range((1 << h) + 1, 2 << h, 2):
        u = remainder(2, f)
        for _ in range(h // 2):
            u = multiply(u, u, f)
            if polynomial_gcd(u ^ 2, f) != 1:
                break
        else:
            return f
    raise ArithmeticError('no irreducible binary polynomial')


def step_word(a, c, d, f):
    value, power = 0, 1
    for i in range(d):
        value |= ((a & power).bit_count() & 1) << i
        power = multiply(power, c, f)
    return value


def offsets(seed, m, ell, size, b, h):
    t = (size - 1).bit_length()
    d = 2*t + b - 1
    if m < d:
        yield 1
        return
    source = seed % (1 << m)
    vertex = source % (1 << d)
    labels = source >> d
    mask = (1 << h) - 1
    steps = (m - d) // (2*h)
    for i in range(steps + 1):
        for z in range(1 << b):
            yield unit(toeplitz(vertex, t, b, z) % size, ell)
        if i != steps:
            vertex ^= step_word(labels & mask, (labels >> h) & mask, d, field(h))
            labels >>= 2*h


def menu_at(n, s, b, h):
    # L_i is the first prime power >= 4*(2^s)^(1/8). Work with eighth powers.
    threshold = 1 << (16 + s)
    mods = []
    for ell in AXES:
        modulus = ell
        while modulus**8 < threshold:
            modulus *= ell
        mods.append(modulus)
    sizes = tuple(v - v//ell for v, ell in zip(mods, AXES))
    total = prod(sizes)
    widths = tuple((total // g).bit_length()-1 for g in sizes)
    row = [n % v for v in mods]

    def invert(i):
        if i < 0:
            yield rank(row, AXES, sizes)
            return
        before = row[i]
        seed = rank(row, AXES, sizes, skip=i)
        for u in offsets(seed, widths[i], AXES[i], sizes[i], b, h):
            row[i] = (before * pow(u, -1, mods[i])) % mods[i]
            yield from invert(i-1)
        row[i] = before

    yield from invert(len(AXES)-1)


def addresses(n):
    k = (n.bit_length()-1)//2
    for s in range(max(0, k-2), k+4):
        y = 1 << s
        if 16*y*y >= n and y*y <= 16*n:
            width = max(1, s.bit_length())
            yield from menu_at(n, s, 5*width, 4*width)


def split(n, power=16, quasi=False, *, bits=randbits):
    if n < 2 or power < 16:
        raise ValueError('requires N >= 2 and power >= 16')
    for ell in AXES:
        if n % ell == 0:
            return ell if ell < n else None
    root = isqrt(n)
    if root*root == n:
        return root
    k = n.bit_length()
    bound = 1 << k.bit_length()**2 if quasi else k**power
    # No target cardinality for a counted balanced prime exceeds this cap.
    bound = min(bound, 4*root + 10)
    tree = prime_tree(bound)
    for j in addresses(n):
        for _ in range(k*k):
            outcome = trial(n, j, bound, bits(2*k) % n, tree=tree)
            if outcome.divisor is not None:
                return outcome.divisor
    return None


def controls():
    import cypari2
    import fpylll
    from importlib.metadata import version
    print(f'Python {python_version()}, cypari2 {version(cypari2.__name__)}, '
          f'fpylll {fpylll.__version__}')
    # All nontrivial Fourier coefficients of the d=4 walk equal the number
    # of roots of a corresponding polynomial divided by 8, including zero.
    f = field(3)
    words = [step_word(a, c, 4, f) for a in range(8) for c in range(8)]
    coeffs = [sum(1 if (v & i).bit_count() % 2 == 0 else -1 for v in words)
              for i in range(1, 16)]
    assert min(coeffs) == 0 and max(coeffs) == 24 and len(set(coeffs)) >= 3
    p, q = 149, 211
    n, bound = p*q, 37
    tree = prime_tree(bound)
    visited = set()
    # In this reduced finite menu, try public ranks and short x values first.
    # The generator check is post hoc and cannot change the public trial.
    for j in islice(menu_at(n, (isqrt(n)).bit_length(), 1, 2), 8192):
        if j in visited or j % p in (0, 1728 % p):
            continue
        visited.add(j)
        for x in range(24):
            out = trial(n, j, bound, x, tree=tree)
            if out.stage not in ('order', 'annihilator') or out.divisor is None:
                continue
            m, order = local_orders(p, j, x)
            if tree[0] % m == 0 and m == order:
                assert out.divisor in (p, q)
                print(f'N={n}, address={j}, x={x}, smooth generator order={m}, '
                      f'{out.stage} -> {out.divisor}')
                break
        else:
            continue
        break
    else:
        raise AssertionError('no addressed generator reached the scalar readout')
    for quasi in (False, True):
        factor = split(n, quasi=quasi, bits=Random(1301).getrandbits)
        assert factor in (p, q)
        print(f'unscaled {"quasipolynomial" if quasi else "polynomial"} menu: {n} -> {factor}')
    assert split(49) == 7 and split(23**2) == 23 and split(19) is None


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('N', type=int, nargs='?')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--power', type=int, default=16)
    mode.add_argument('--quasi', action='store_true')
    args = parser.parse_args()
    if args.N is None:
        controls()
    else:
        print(split(args.N, args.power, args.quasi))
