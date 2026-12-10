"""Analytic winding controls (default), or public divisor search: SCRIPT N."""

from decimal import Decimal, localcontext
from itertools import combinations
from math import cos, fsum, gcd, isqrt, log, log1p, pi, prod, sin, sqrt
from platform import python_version
import sys

import sympy
from sympy import Poly, Symbol, cyclotomic_poly, factorint, kronecker_symbol, n_order, primerange

from mixed_twist_pell import factor as simple_exit, menu
from paired_winding_windows import reference_unit, trial, window


x = Symbol("x")


def leg(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def reduced_period(f, p, sign, chi, c=1):
    """Literal product at a primitive (prime-to-p part of f)-th root in char p."""
    h = f
    while h % p == 0:
        h //= p
    coeffs = [1] + [0] * (h - 1)
    for a in range(1, f):
        if gcd(a, f) == 1 and chi(a) == sign:
            coeffs = [(c * v - coeffs[(j - a) % h]) % p for j, v in enumerate(coeffs)]
    poly = Poly.from_list(coeffs[::-1], x, modulus=p)
    return poly.rem(Poly(cyclotomic_poly(h, x), x, modulus=p))


def check_periods():
    count = 0
    for p, q in [(3, 7), (7, 11)]:
        n = p * q
        chi = lambda a: leg(a, p) * leg(a, q)
        for r, other in [(p, q), (q, p)]:
            for sign in (-1, 1):
                for c in (1, n + 1):
                    v = reduced_period(n, r, sign, chi, c)
                    assert v.is_ground and int(v.nth(0)) % r == leg(other, r) % r
                    count += 1
                for m, psi in [(5, lambda a: leg(a, 5)), (8, lambda a: 1 if a % 8 in (1, 7) else -1)]:
                    for twist in [lambda a: 1, psi]:
                        v = reduced_period(n * m, r, sign, lambda a: chi(a) * twist(a))
                        assert v.is_one
                        count += 1
        for c in (2, 5, n + 1):
            # Conjugate pairs, with their common degree times log(c) canceled.
            direct = fsum(chi(a) * log1p(1 / c**2 - 2 * cos(2 * pi * a / n) / c)
                          for a in range(1, (n + 1) // 2))
            series = -sqrt(n) * fsum(chi(j) / (j * c**j) for j in range(1, 65))
            assert abs(direct - series) < 2e-13
            if c == n + 1:
                assert abs(direct) <= 1 / sqrt(n)
    return count


def check_primitive_divisors():
    p, q, c = 3, 7, 2
    n = p * q
    chi = lambda a: leg(a, p) * leg(a, q)
    minus = next(a for a in range(1, n) if chi(a) == -1)
    result = []
    for k in range(1, 5):
        primes = factorint(int(cyclotomic_poly(k * n, x).subs(x, c)))
        ell = int(min(r for r in primes if n_order(c, r) == k * n))
        assert all(int(cyclotomic_poly(n, x).subs(x, c**j)) % ell for j in range(1, k))
        for h, expected_sign in [(1, 1), (minus, -1)]:
            z = pow(c, k * h, ell)
            for sign in (-1, 1):
                value = prod((c**k - pow(z, a, ell)) % ell for a in range(1, n) if chi(a) == sign) % ell
                assert (value == 0) == (sign == expected_sign)
        result.append(ell)
    return result


def check_pair_moment():
    primes = [p for p in primerange(60, 120) if p % 4 == 3]
    m = len(primes)
    for t in range(1, 501):
        vals = [leg(t, p) for p in primes]
        pair_sum = 2 * sum(a * b for a, b in combinations(vals, 2))
        assert pair_sum == sum(vals)**2 - sum(a * a for a in vals)
        assert pair_sum >= -m


def analytic_index(n, t, cutoff):
    d = n * t
    u = 2 * (1 + t * (isqrt(d) // t + 1))
    with localcontext() as ctx:
        ctx.prec = 2 * (d.bit_length() + cutoff.bit_length()) + 20
        y = Decimal(cutoff)
        denom = y * y.ln()
        total = Decimal(0)
        for r in primerange(3, cutoff + 1):  # chi_{4D}(2) = 0
            s = leg(d, r)
            if not s:
                continue
            bias = Decimal(r).ln() / denom
            power, k, sign = r, 1, s
            while power <= cutoff:
                total += sign * (Decimal(1) / (k * power) - bias)
                power, k, sign = power * r, k + 1, sign * s
        root = Decimal(d).sqrt()
        omega = ((u + root) / (u - root)).ln()
        return round(root * total.exp() / omega)


def analytic_factor(n):
    if n < 4:
        return None
    hit = simple_exit(n, 0, 0)
    if hit:
        return hit[0]
    bound = max(10**9, (40 * (4 * n).bit_length() + 100)**2)
    b = 2
    while b < isqrt(n):
        for t, hit in menu(n, min(bound, 2 * b + 1)):
            if hit:
                return hit
            d = t * n
            center = analytic_index(n, t, b)
            for j in range((4 * d).bit_length() + 1):
                start = max(0, (center >> j) - b * b * d.bit_length() // 2)
                g, _ = window(n, t, start, b)
                if g:
                    return g
        b *= 2
    return trial(n)


def check_dyadic_centers():
    rows = []
    for d, fundamental in [(105, 105), (357, 357), (525, 21), (585, 65)]:
        # Independent reference from the primitive finite log-sine sum, with
        # the conductor Euler factors restored. Only the test knows the field.
        f0 = -fsum(int(kronecker_symbol(fundamental, a)) * log(2 * sin(pi * a / fundamental))
                   for a in range(1, fundamental)) / sqrt(fundamental)
        h_times_r = sqrt(d) * f0 * prod(
            1 - int(kronecker_symbol(fundamental, r)) / r
            for r in factorint((4 * d) // fundamental))
        ux, uy = reference_unit(d)
        reg = log(ux + uy * sqrt(d))
        h = round(h_times_r / reg)
        assert h > 0 and abs(h_times_r - h * reg) < 1e-8
        h2 = h & -h
        u = 2 * (isqrt(d) + 2)
        omega = log((u + sqrt(d)) / (u - sqrt(d)))
        # The proposed center itself uses only d, not the reference quantities.
        start = max(0, analytic_index(d, 1, 256) // h2 - d.bit_length() // 2)
        assert start <= h // h2 * reg / omega <= start + d.bit_length()
        g, how = window(d, 1, start, 1)
        assert g and 1 < g < d and d % g == 0
        rows.append((d, h, g, how))
    return rows


if __name__ == "__main__":
    if len(sys.argv) == 2:
        print(analytic_factor(int(sys.argv[1])))
        raise SystemExit
    print(f"Python {python_version()}, SymPy {sympy.__version__}")
    print(f"{check_periods()} ramified products; 6 direct Abel sums")
    print("primitive primes, N=21, c=2, k=1..4:", check_primitive_divisors())
    check_pair_moment()
    print("500 off-diagonal moment identities")
    print("dyadic window controls (D, h, divisor, readout):", check_dyadic_centers())
