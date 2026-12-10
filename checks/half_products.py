"""Controls for log/2026-12-08-half-products.md. Run with python3."""

from functools import cache
from math import gcd, prod
from platform import python_version

import mpmath as mp
import sympy as sp


def units(n):
    return [u for u in range(n) if gcd(u, n) == 1]


def jacobi(a, n):
    return int(sp.jacobi_symbol(a, n))


def half_factorials():
    pairs = [(3, 7), (7, 11), (11, 19), (5, 13), (17, 29)]
    for p, q in pairs:
        n = p * q
        parts = [prod(a for a in range(1, (n + 1) // 2) if jacobi(a, n) == d) % n
                 for d in (1, -1)]
        assert all(x * x % n == 1 for x in parts)
        f = prod(a for a in range(1, (n + 1) // 2) if gcd(a, n) == 1) % n
        assert f == parts[0] * pow(parts[1], -1, n) % n
        assert f % p == (-1)**((q - 1) // 2) * jacobi(q, p) % p
        assert f % q == (-1)**((p - 1) // 2) * jacobi(p, q) % q
    return len(pairs)


def fourth_marks():
    pairs = [(3, 7), (3, 11), (7, 23), (7, 11)]
    for p, q in pairs:
        n = p * q
        k = 1
        while not sp.isprime(1 + 4 * k * n):
            k += 1
        ell = 1 + 4 * k * n
        z = pow(int(sp.primitive_root(ell)), k, ell)
        i, z_n = pow(z, n, ell), pow(z, 4, ell)
        e = (1 - jacobi(2, n)) // 2
        sign = (-1)**((p - 3) // 4) * jacobi(q, p)**e
        for delta in (1, -1):
            orbit = [pow(z_n, a, ell) for a in units(n) if jacobi(a, n) == delta]
            period = prod(1 - w for w in orbit) % ell
            assert prod(1 - i * w for w in orbit) % ell == sign * i * period**e % ell
        half = [a for a in units(n) if 2 * a < n]
        phase = prod(1 - pow(z_n, a, ell) for a in half) % ell
        conjugate = prod(1 - pow(z_n, -a, ell) for a in half) % ell
        assert pow(phase * pow(conjugate, -1, ell), 8, ell) == pow(z_n, -(p-1)*(q-1), ell)
    return len(pairs)


def base_marks():
    x = sp.Symbol('x')
    count = 0
    for p, q in [(3, 7), (7, 11), (13, 17)]:
        n = p * q
        phi_n = sp.Poly(sp.cyclotomic_poly(n, x), x, domain=sp.QQ)
        for r in (2, 3, 5, 7, 11):
            if n % r == 0:
                continue
            mod = sp.Poly(sp.cyclotomic_poly(r, x), x, domain=sp.QQ)
            numerator = sp.Poly((1 - x) * (1 - x**(n % r)), x, domain=sp.QQ)
            rhs = (numerator * phi_n.rem(mod).invert(mod)).rem(mod)
            c = [rhs.nth(j) for j in range(r)]
            avg = sum(c) / r
            residues = [u for u, a in enumerate(c) for _ in range(int(max(0, avg - a)))]
            assert residues == sorted([p % r, q % r])
            count += 1
    return count


def distribution():
    n, m = 77, 360
    k = 1
    while not sp.isprime(1 + k * n * m):
        k += 1
    ell = 1 + k * n * m
    z = pow(int(sp.primitive_root(ell)), k, ell)
    z_n = pow(z, m, ell)
    sets = {s: [a for a in units(n) if jacobi(a, n) == s] for s in (1, -1)}

    @cache
    def mark(d, u, s):
        xi = pow(z, n * (m // d) * u, ell)
        return prod((1 - xi * pow(z_n, a, ell)) % ell for a in sets[s]) % ell

    count = 0
    for d in map(int, sp.divisors(m)):
        for r in map(int, sp.factorint(d)):
            e = d // r
            for u in units(e):
                lifts = [v for v in units(d) if v % e == u]
                for s in sets:
                    left = prod(mark(d, v, s) for v in lifts) % ell
                    if e % r:
                        left = left * mark(e, u * pow(r, -1, e) % e, s) % ell
                    assert left == mark(e, u, s * jacobi(r, n))
                    count += 1
    return count, ell


def fourier_controls():
    mp.mp.dps = 40
    n = 77
    signs = [(a, jacobi(a, n)) for a in units(n)]
    fourth = [0, 1, 1j, -1j, -1]  # primitive character mod 5 with psi(2)=i
    characters = [(8, lambda a: (1 if a % 8 in (1, 7) else -1) if a % 2 else 0),
                  (15, lambda a: (0, 1, -1)[a % 3] * fourth[a % 5])]
    for d, psi in characters:
        def e(t, k):
            return mp.expjpi(mp.mpf(2 * t) / k)

        orbit = units(d)
        tau = sum(mp.conj(psi(v)) * e(v, d) for v in orbit)
        conductor = n * d
        # L(1,theta) from the finite digamma formula, independent of period products.
        l_value = -sum(jacobi(j, n) * psi(j) * mp.digamma(mp.mpf(j) / conductor)
                       for j in units(conductor)) / conductor
        u = orbit[-1] if d == 8 else 2
        actual = sum(mp.conj(psi(v)) * sum(s * mp.log(abs(1 - e(u * v * n + a * d, n * d)))
                                            for a, s in signs) for v in orbit) / len(orbit)
        target = -mp.sqrt(n) * tau * psi(u) * l_value / len(orbit)
        assert abs(actual - target) < mp.mpf('1e-32')
    return len(characters)


def root_at_one(a, bits):
    # r = 1 mod 4 and r^2 = a mod 2^(bits+1), returning r mod 2^bits.
    assert a % 8 == 1
    r = 1
    for k in range(3, bits + 1):
        if (r * r - a) >> k & 1:
            r += 1 << (k - 1)
    return r


def valuation(z):
    assert z
    return (z & -z).bit_length() - 1


def digit_controls():
    x = sp.Symbol('x')
    count = 0
    for p, q in [(3, 7), (7, 11), (13, 17)]:
        cyclotomic = sp.Poly(sp.cyclotomic_poly(p * q, x), x)
        for b in (8, 16, -24):
            a = int(cyclotomic.eval(b))
            t = p * valuation(b)
            assert valuation(a - (1 - b)) == t
            assert valuation(root_at_one(a, t + 3) - root_at_one(1 - b, t + 3)) == t - 1
            count += 1
    return count


if __name__ == '__main__':
    print(f'Python {python_version()}, SymPy {sp.__version__}, mpmath {mp.__version__}')
    print(f'half factorials: {half_factorials()} semiprimes')
    print(f'fourth marks and half-orbit phases: {fourth_marks()} semiprimes')
    print(f'base-field coefficient readouts: {base_marks()}')
    count, ell = distribution()
    print(f'conductor descent: {count} identities in F_{ell}')
    print(f'primitive Fourier projections: {fourier_controls()}')
    print(f'exact 2-adic digit thresholds: {digit_controls()}')
