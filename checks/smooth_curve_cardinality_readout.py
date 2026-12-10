"""Recover a balanced hidden prime from a smooth elliptic point order.

Run `python3 checks/smooth_curve_cardinality_readout.py` for exact controls,
or append N j B [x] for one public trial (uniform x if omitted). Requires
cypari2 and fpylll. Only the controls count curves or use the prime factors.
The decoder assumes p,q > 3 and covers 1/4 <= p/q <= 4.

If a twist at p has odd squarefree B-smooth cardinality m, it is cyclic.
At each x with D nonzero in that twist class the fiber is the pair {P,-P}:
on a fixed twist D0 its X-coordinate is D0*x and Y^2=D0^3*(x^3+Ax+B).
Thus exactly phi(m)/2 choices among p residues give a generator of that
twist. No choice at q is prescribed. A zero discriminant/denominator or
an infinity mismatch at just one prime gives a divisor. Otherwise every
affine group-law branch specializes correctly at both primes. Write S for
the product of the odd primes <= B. If [S]P vanishes at both primes, the
product tree tests [S/ell]P at every leaf. Either a discrepancy splits N
or the product of the nonvanishing leaves is the SAME exact point order at
both primes. On the generator event that order is m, even if the q-curve
has a different cardinality. Cost: O(B log(2B)) ring group operations and
polynomial bit time in B and log N. Smoothness frequency is not assumed.

Hasse gives (p-(m+1))^2 <= 4m. Cover this interval inside the public
balance window by O(1) intervals of radius R=floor(N^(1/4)/16) for large
N. At center c and dimension 2k the lattice below has determinant
R^(k(2k-1)) N^(k(k+1)/2); every row evaluated at p-c is 0 modulo p^k.
Cauchy-Schwarz and LLL bound the first polynomial on [-R,R] by
sqrt(2k) 2^((2k-1)/4) R^((2k-1)/2) N^((k+1)/4). The exact integer
inequality used below makes this strictly smaller than (sqrt(N)/2)^k,
hence smaller than or equal to p^k. Its value at p-c must be zero over Z.
The bound on R gives k=O(log N), with polynomial-bit entries. This is
Coppersmith's unknown-divisor small-root method, with the constant-width
endpoint handled by subdivision, not by assuming an exponent below 1/4.
Only an actual divisor passes the final check.
"""

from dataclasses import dataclass
from math import comb, gcd, isqrt
from secrets import randbelow
from sys import argv

from cypari2 import Pari
from fpylll import IntegerMatrix, LLL


PARI = Pari()


class Split(Exception):
    """A proper divisor, certified by gcd during ring arithmetic."""


def zero(x, n):
    d = gcd(x, n)
    if 1 < d < n:
        raise Split(d)
    return d == n


def twist(n, j, x):
    """Return the coefficients and the marked affine point, or skip the draw."""
    if zero(j, n) or zero(1728 - j, n):
        return None
    k = j * pow(1728 - j, -1, n) % n
    a, b = 3 * k % n, 2 * k % n
    d = (x**3 + a*x + b) % n
    if zero(d, n):
        return None
    d2 = d*d % n
    return a*d2 % n, b*d2*d % n, (d*x % n, d2)


def add(n, a, p, q):
    """Synchronized affine addition: a mixed branch returns a proper divisor."""
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    xx, yy = q
    dx, dy = xx-x, yy-y
    if zero(dx, n):
        if not zero(dy, n) or zero(2*y, n):
            return None
        num, den = 3*x*x+a, 2*y
    else:
        num, den = dy, dx
    s = num * pow(den, -1, n) % n
    u = (s*s-x-xx) % n
    return u, (s*(x-u)-y) % n


def mul(n, a, k, p):
    result = None
    for b in bin(k)[2:]:
        result = add(n, a, result, result)
        if b == '1':
            result = add(n, a, result, p)
    return result


def prime_tree(bound):
    """Product tree of the odd primes through bound; each prime occurs once."""
    primes = [int(p) for p in PARI.primes([3, bound])] if bound >= 3 else []
    def build(lo, hi):
        if hi-lo == 1:
            return primes[lo], None, None
        mid = (lo+hi)//2
        left, right = build(lo, mid), build(mid, hi)
        return left[0]*right[0], left, right
    return build(0, len(primes)) if primes else (1, None, None)


def common_order(n, a, p, tree):
    """Here [tree.product]p is already globally infinity. Allow Split to escape."""
    if p is None:
        return 1
    product, left, right = tree
    if left is None:
        return product
    return (common_order(n, a, mul(n, a, right[0], p), left)
            * common_order(n, a, mul(n, a, left[0], p), right))


def integer_roots(row, radius):
    """Sturm isolation of integer roots without factoring polynomial coefficients."""
    f = PARI.Polrev(row)
    pending = [(-radius, radius)]
    while pending:
        lo, hi = pending.pop()
        if lo == hi:
            if f(lo) == 0:
                yield lo
        elif f.polsturm([PARI(2*lo-1)/2, PARI(2*hi+1)/2]):
            mid = (lo+hi)//2
            pending.extend(((mid+1, hi), (lo, mid)))


def short_polynomial(n, center, r, k):
    # Row i is N^(k-i)_+ (center+z)^i, with column j scaled by r^j.
    d = 2*k
    scales = [r**j for j in range(d)]
    basis = IntegerMatrix(d, d)
    for i in range(d):
        lead = n**max(k-i, 0)
        for j in range(i+1):
            basis[i, j] = lead * comb(i, j) * center**(i-j) * scales[j]
    LLL.reduction(basis, delta=0.99, eta=0.501, method='proved',
                  float_type='mpfr', precision=max(150, 8*d))
    return [int(basis[0, j]) // scales[j] for j in range(d)]


@dataclass(frozen=True)
class Root:
    divisor: int
    center: int
    offset: int
    radius: int
    rank: int


def hasse_factor(n, order):
    """List verified divisors in the Hasse window of a candidate cardinality."""
    h = isqrt(4*order)
    lo = max(2, (isqrt(n-1)+2)//2, order+1-h)
    hi = min(n-1, isqrt(4*n), order+1+h)
    if lo > hi:
        return
    if n <= 64:  # The dimension bound below uses 2^6 r^4 < N.
        for v in range(lo, hi+1):
            if n % v == 0:
                yield Root(v, v, 0, 0, 0)
        return
    r = max(1, isqrt(isqrt(n))//16)
    k = 1
    while (2*k)**2 * 2**(6*k-1) * r**(4*k-2) >= n**(k-1):
        k += 1
    for start in range(lo, hi+1, 2*r+1):
        center = min(start+r, hi)
        row = short_polynomial(n, center, r, k)
        for z in integer_roots(row, r):
            v = center+z
            if start <= v <= min(start+2*r, hi) and n % v == 0:
                yield Root(v, center, z, r, 2*k)


@dataclass(frozen=True)
class Trial:
    stage: str
    divisor: int | None = None
    point_order: int | None = None
    root: Root | None = None


def trial(n, j, bound, x=None, *, tree=None):
    """Public-input decoder. A common point order alone is not a cardinality."""
    if x is None:
        x = randbelow(n)
    stage = 'twist'
    try:
        if zero(6, n):
            return Trial('bad-characteristic')
        model = twist(n, j, x % n)
        if model is None:
            return Trial('degenerate')
        a, _, p = model
        if tree is None:
            tree = prime_tree(bound)
        stage = 'annihilator'
        if mul(n, a, tree[0], p) is not None:
            return Trial('not-annihilated')
        stage = 'order'
        order = common_order(n, a, p, tree)
    except Split as split:
        return Trial(stage, split.args[0])
    root = next(hasse_factor(n, order), None)
    if root is not None:
        return Trial('hasse', root.divisor, order, root)
    return Trial('unverified-order', point_order=order)


def local_orders(p, j, x):
    """Independent finite-field point-count and point-order controls only."""
    a, b, point = twist(p, j, x)
    curve = PARI.ellinit([a, b], p)
    assert curve.ellisoncurve(list(point))
    count = int(curve.ellcard())
    return count, int(curve.ellorder(list(point), count))


def check():
    # (local cardinality, local marked-point order): neither is a decoder input.
    cases = [
        (101, 109, 2, 3, 7, (105, 105), (92, 92), 'annihilator', None),
        (101, 109, 5, 20, 23, (115, 115), (99, 33), 'order', None),
        (37, 41, 1, 1, 7, (35, 35), (35, 35), 'hasse', 35),
        (101, 109, 10, 9, 7, (105, 15), (120, 15), 'unverified-order', 15),
        (101, 109, 5, 1, 7, (89, 89), (99, 99), 'not-annihilated', None),
    ]
    for p, q, j, x, bound, lp, lq, stage, order in cases:
        assert (local_orders(p, j, x), local_orders(q, j, x)) == (lp, lq)
        result = trial(p*q, j, bound, x)
        assert (result.stage, result.point_order) == (stage, order)
        if stage in ('annihilator', 'order', 'hasse'):
            assert result.divisor in (p, q)
        else:
            assert result.divisor is None
        print(f'{p}*{q}, j={j}, x={x}, B={bound}: {lp}/{lq} -> {result}')

    # Same point order at both primes, but the q-curve has THREE times as many
    # points. Neither a scalar-multiplication discrepancy nor gcd(x,N) helps.
    p, q = 545733532441, 1637200876631
    j, x, bound = -32768, 2, 191
    order = 37*47*67*137*179*191
    assert local_orders(p, j, x) == (order, order)
    assert local_orders(q, j, x) == (3*order, order)
    result = trial(p*q, j, bound, x)
    assert (result.stage, result.divisor, result.point_order) == ('hasse', p, order)
    root = result.root
    assert root is not None and root.rank >= 4 and 1000 < abs(root.offset) <= root.radius
    assert root.center + root.offset == p and gcd(root.center, p*q) == 1
    print(f'equal point orders, unequal cardinalities: {result}')

    assert trial(101*109, 101, 7, 1) == Trial('twist', 101)
    assert trial(101*109, 1728, 7, 1) == Trial('degenerate')
    # Check the sampler's generator count, including x=0; do not condition on
    # an affine x lying on the originally displayed twist.
    gen_x = 0
    p, j, m = 101, 2, 105
    for x in range(p):
        if twist(p, j, x) is not None and local_orders(p, j, x) == (m, m):
            gen_x += 1
    assert 2*gen_x == int(PARI.eulerphi(m))
    print(f'generator x at p={p}: {gen_x}/{p}; expected phi({m})/(2p)')


if __name__ == '__main__':
    if len(argv) == 1:
        check()
    elif len(argv) in (4, 5):
        print(trial(*map(int, argv[1:])))
    else:
        raise SystemExit('usage: smooth_curve_cardinality_readout.py [N j B [x]]')
