"""Exact controls for the dyadic mark and the conductor reflection on Blum inputs.

Run: python3 checks/wide_winding_coupling.py (standard library; CPython 3.14.8).
At conductor 5 the examples 21, 77, 209 give respectively an odd principal
lift, an inert obstruction and a split nonprincipal ideal with a true square
root. Only the finite verification uses the fixture primes or expands a Pell
unit. No output of this check is a fast principalization algorithm.
"""
from math import gcd, isqrt
from platform import python_version


def pell(n):
    a0 = isqrt(n)
    m, d, a = 0, 1, a0
    h0, h1, k0, k1 = 0, 1, 1, 0
    while True:
        h0, h1 = h1, a*h1+h0
        k0, k1 = k1, a*k1+k0
        if h1*h1-n*k1*k1 == 1:
            return h1, k1
        m = d*a-m
        d = (n-m*m)//d
        a = (a0+m)//d


def times(z, w, n, modulus):
    a, b = z
    c, d = w
    return (a*c+n*b*d) % modulus, (a*d+b*c) % modulus


def conductor_action(n, ell, eps):
    """Enumerate the projective image of the positive unit for the controls."""
    z = (1, 0)
    hit = None
    for j in range(1, ell+2):
        z = times(z, eps, n, ell)
        if z[0] == 0:
            assert z[1] and hit is None
            hit = j
        if z[1] == 0:
            return j, hit
    raise AssertionError('projective unit group bound')


def check(n, ell, eps, expect_principal):
    # The two Z-lattices have bases (1,ell*theta), (ell,theta).
    # A^2 has generators ell^2,ell*theta,N. Its rational content is one.
    assert gcd(ell*ell, n) == 1
    roots = [r for r in range(1, ell) if r*r % ell == n % ell]
    if roots:
        # An actual fractional ideal B_v with B_v^2=A. The two components
        # of v at the roots r,-r are i,1; its square is purely radical.
        r = roots[0]
        i = next(i for i in range(ell) if (i*i+1) % ell == 0)
        v = ((i+1)*pow(2, -1, ell) % ell, (i-1)*pow(2*r, -1, ell) % ell)
        square = times(v, v, n, ell)
        assert square[0] == 0 and square[1] != 0
    order, hit = conductor_action(n, ell, eps)
    assert (hit is not None) == expect_principal
    if hit is not None:
        assert order == 2*hit and hit % 2 == 1
    modulus = 4*ell*n
    # Include both signs of norm and several nonrational, nonunit principals.
    seen = 0
    for a in range(2, 2*isqrt(n)+18, 2):
        e = a*a-n
        if abs(e) == 1 or gcd(e, modulus) != 1:
            continue
        w = a % n
        assert w*w*pow(e, -1, n) % n == 1  # The formal A-mask +1 stays +1.
        if hit is not None:
            unit = (1, 0)
            for j in range(1, hit+order+1):
                unit = times(unit, eps, n, modulus)
                if j not in (hit, hit+order):
                    continue
                target = times(unit, (a, -1), n, modulus)
                ratio = target[0]*pow(w, -1, n) % n
                assert ratio == eps[0] % n and 1 < gcd(ratio-1, n) < n
                assert (unit[0] % ell, unit[1] % ell != 0) == (0, True)
                assert (unit[0] % 4, unit[1] % 4) == (3, 0)
        seen += 1
    assert seen
    return order, hit, bool(roots)


def main():
    print('Python', python_version())
    count = principal = 0
    for p, q in [(3, 7), (7, 11), (11, 19), (7, 23), (19, 23), (31, 47)]:
        n = p*q
        x, y = eps = pell(n)
        assert (x % 4, y % 4) == (3, 0) and 1 < gcd(x-1, n) < n
        for a in range(1, 2*isqrt(n)+3):
            sigma = 1 if a*a > n else -1
            # z=a+theta is primitive even when its norm is even. Conjugating
            # changes the orientation precisely for negative norm.
            lift = times(eps, (sigma*a, -sigma), n, 4)
            assert lift == (-sigma*a % 4, sigma % 4)
            assert lift != (sigma*a % 4, -sigma % 4)
        nu = (y & -y).bit_length()-1
        if p % 8 == q % 8 == 3:
            assert nu == 2
        for k in range(nu-1, nu+3):
            f = 1 << (k+1)
            z = (1, 0)
            for j in range(1, 17):
                z = times(z, eps, n, f)
                on_line = z[1]*pow(z[0], -1, f) % f == f//2
                assert on_line == (k == nu+(j & -j).bit_length()-1)
        # A positive norm-one fraction with the odd dyadic mark but trivial
        # ramified mask. Its odd denominator is neither silently discarded
        # nor a unit in the quadratic order.
        a = 1 << n.bit_length()
        m = a*a-n
        assert m > 2*a and gcd(m, 4*n) == 1
        assert (a*a+n)*pow(m, -1, 4) % 4 == 3 and 2*a % 4 == 0
        assert (a*a+n)*pow(m, -1, n) % n == 1
        for ell in [5, 13, 29, 37]:
            negative = all(pow(r, (ell-1)//2, ell) == ell-1 for r in (p, q))
            order, hit, split = check(n, ell, eps, negative)
            count += 1
            principal += hit is not None
            if ell == 5 and n in (21, 77, 209):
                print(f'N={n}: split={split}, unit image order={order}, theta-line exponent={hit}')
    print(f'{count} conductor cases, {principal} odd principal reflections')


if __name__ == '__main__':
    main()
