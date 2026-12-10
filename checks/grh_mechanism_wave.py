"""Finite controls for log/grh-proof-mechanism-wave.md (Python 3, stdlib).

Run: python3 checks/grh_mechanism_wave.py
The public sample_height_tilt(N) function samples reduced forms with exact
mass proportional to 1/a in expected polynomial bit time. The jet and gamma
controls are small-input references; the noisy phase test checks only decoding.
"""

import cmath
import math
import platform
import secrets
from collections import Counter
from fractions import Fraction
from random import Random


def primes(limit):
    return [v for v in range(2, limit + 1) if all(v % d for d in range(2, math.isqrt(v) + 1))]


def legendre(a, p):
    z = pow(a % p, (p - 1) // 2, p)
    return -1 if z == p - 1 else z


def jet_polynomial(order, modulus):
    """D^order x / y on y^2=1-x^4; exact coefficients modulo modulus."""
    if order < 1 or not order & 1:
        raise ValueError('positive odd order required')
    coeff = [1]
    for _ in range((order - 1) // 2):
        out = [0] * (len(coeff) + 2)
        for k, c in enumerate(coeff):
            if c:
                if k >= 2:
                    out[k - 2] = (out[k - 2] + c * k * (k - 1)) % modulus
                out[k + 2] = (out[k + 2] - c * (k + 2) * (k + 3)) % modulus
        coeff = out
    return coeff


def quadratic_evaluate(coeff, u, v, d, modulus):
    """Evaluation at u+v*T in (Z/modulus)[T]/(T*T-d)."""
    a = b = 0
    for c in reversed(coeff):
        a, b = (a * u + b * v * d + c) % modulus, (a * v + b * u) % modulus
    return a, b


def check_jets():
    count = 0
    for r in primes(61)[1:]:
        hc = 0 if r % 4 == 3 else (-1) ** ((r - 1) // 4) * math.comb((r - 1) // 2, (r - 1) // 4) % r
        coeff = jet_polynomial(r, r)
        assert coeff[0] == hc and not any(coeff[1:])
        for a in range(1, 68, 2):
            assert (not any(jet_polynomial(a, r))) == (r % 4 == 3 and r <= a)
            count += 1
    assert jet_polynomial(101, 157)[0] == 0 and any(jet_polynomial(101, 157))
    splits = []
    for inert, ordinary in ((3, 5), (7, 13), (11, 5), (19, 17), (31, 13)):
        N = inert * ordinary
        coeff = jet_polynomial(N, N)
        assert coeff[0] == 0  # the scalar jet at zero is useless for mixed N
        assert math.gcd(N, *coeff) == inert
        # A known nonsquare defines the test field, only in this exhaustive control.
        d = next(a for a in range(2, ordinary) if legendre(a, ordinary) == -1)
        short = jet_polynomial(1 + (N - 1) % (ordinary - 1), ordinary)
        failures = sum(quadratic_evaluate(short, a, b, d, ordinary) == (0, 0)
                       for a in range(ordinary) for b in range(ordinary))
        assert failures <= len(short) - 1
        # A public-input instance: no test of irreducibility and no hidden prime in the gate.
        u, v = quadratic_evaluate(coeff, 1, 1, 2, N)
        splits.append((N, math.gcd(N, u, v)))
    print(f'jet support: {count} index/prime pairs; public evaluation gcds: {splits}')


def reduced_forms(N):
    """Reduced representatives of fundamental discriminant -N (N=3 mod 4)."""
    for a in range(1, math.isqrt(N // 3) + 1):
        for b in range(-a, a + 1):
            c, rem = divmod(N + b * b, 4 * a)
            if rem or c < a or ((a == c or abs(b) == a) and b < 0):
                continue
            if math.gcd(a, b, c) == 1:
                yield a, b, c


def prime_exact(n):
    """Exact primality: bounded small-input trial division, otherwise AKS."""
    if n < 65536:
        return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))
    k = n.bit_length()
    for e in range(2, k + 1):
        lo, hi = 1, 1 << ((k + e - 1) // e)
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if mid ** e >= n:
                hi = mid
            else:
                lo = mid
        if hi ** e == n:
            return False
    r = 2
    while r < n:
        if math.gcd(r, n) != 1:
            return False
        power = 1
        for _ in range(k * k):
            power = power * n % r
            if power == 1:
                break
        else:
            break
        r += 1
    if r == n:
        return True

    # Pack residue coefficients in digits larger than any cyclic convolution
    # coefficient. Wrap X**r to 1, then reduce each digit modulo n.
    width = ((r * n * n).bit_length() + 7) // 8
    radix = 1 << (8 * width)
    wrap = (1 << (8 * width * r)) - 1

    def multiply(f, g):
        digits = ((f * g) % wrap).to_bytes(r * width, 'little')
        return int.from_bytes(b''.join(
            (int.from_bytes(digits[i:i + width], 'little') % n).to_bytes(width, 'little')
            for i in range(0, len(digits), width)), 'little')

    # (floor(sqrt(r))+1)*k is an upper bound for the AKS test count.
    for a in range(1, (math.isqrt(r) + 1) * k + 1):
        power = n
        f, g = 1, a % n + radix
        while power:
            if power & 1:
                f = multiply(f, g)
            power >>= 1
            if power:
                g = multiply(g, g)
        target = a % n + (1 << (8 * width * (n % r)))  # gcd(n,r)=1, so n%r>0
        if f != target:
            return False
    return True


def uniform_factored(top, randbelow):
    """Kalai's exact uniform factored integer in [1,top], no factoring oracle."""
    while True:
        x, value, factors = randbelow(top) + 1, 1, {}
        while x > 1:
            if prime_exact(x):
                value *= x
                if value > top:
                    break
                factors[x] = factors.get(x, 0) + 1
            x = randbelow(x) + 1
        else:
            if randbelow(top) < value:
                return value, factors


def harmonic_attempt(bound, randbelow):
    """Raw mass 1/(bound.bit_length()*t) on every factored t <= bound."""
    lower = 1 << randbelow(bound.bit_length())
    while True:
        value, factors = uniform_factored(2 * lower - 1, randbelow)
        if value >= lower:
            break
    if value <= bound and randbelow(value) < lower:
        return value, factors
    return None


def prime_sqrt(x, p, randbelow):
    """Tonelli–Shanks at a known odd prime; None for a nonsquare."""
    x %= p
    if not x or p % 4 == 3:
        y = pow(x, (p + 1) // 4, p) if x else 0
        return y if y * y % p == x else None
    if legendre(x, p) != 1:
        return None
    odd, m = p - 1, 0
    while not odd & 1:
        odd //= 2
        m += 1
    while True:
        z = 1 + randbelow(p - 1)
        if legendre(z, p) == -1:
            break
    c, t, y = pow(z, odd, p), pow(x, odd, p), pow(x, (odd + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2, i = t2 * t2 % p, i + 1
        b = pow(c, 1 << (m - i - 1), p)
        c, m = b * b % p, i
        y, t = y * b % p, t * c % p
    return y


def oriented_form(N, left, right, randbelow):
    """Map a factored pair to its canonical reduced form, or reject."""
    u, fu = left
    v, fv = right
    a, constant = u * v, (N + 1) // 4
    if 3 * a * a > N or math.gcd(u, v) != 1:
        return None
    root, modulus = 0, 1
    for side, factors in enumerate((fu, fv)):
        for p, exp in factors.items():
            if N % p == 0:  # odd ramified: a unique root, only to the first power
                if side or exp != 1:
                    return None
                t = (p + 1) // 2
            elif p == 2:
                if constant & 1:
                    return None
                t = side
            else:
                z = prime_sqrt(-N, p, randbelow)
                if z is None:
                    return None
                t = ((1 + z) * ((p + 1) // 2)) % p
                t = sorted((t, (1 - t) % p))[side]
            power = p
            for _ in range(1, exp):
                correction = -((t * (t - 1) + constant) // power) * pow(2 * t - 1, -1, p)
                t += power * (correction % p)
                power *= p
            root += modulus * (((t - root) * pow(modulus, -1, power)) % power)
            modulus *= power
    b = a - ((a - (2 * root - 1)) % (2 * a))  # unique -a < b <= a
    c = (b * b + N) // (4 * a)
    return None if c < a or (c == a and b < 0) else (a, b, c)


def sample_height_tilt(N, randbelow=secrets.randbelow):
    """Exact law proportional to 1/a. Input promise: -N odd fundamental, N>=7."""
    bound = math.isqrt(N // 3)
    while True:
        left = harmonic_attempt(bound, randbelow)
        if left is not None:
            right = harmonic_attempt(bound, randbelow)
            if right is not None:
                form = oriented_form(N, left, right, randbelow)
                if form is not None:
                    return form


def check_tilt():
    def fixture_factors(x):
        f, d = {}, 2
        while d * d <= x:
            while x % d == 0:
                f[d], x = f.get(d, 0) + 1, x // d
            d += 1
        if x > 1:
            f[x] = 1
        return f

    random_below = Random(20261207).randrange
    total = 0
    for N in (15, 35, 39, 55, 91, 187, 303, 391, 10403):
        bound = math.isqrt(N // 3)
        pairs = [(x, fixture_factors(x)) for x in range(bound + 1)]
        seen = Counter()
        for u in range(1, bound + 1):
            for v in range(1, bound // u + 1):
                if (form := oriented_form(N, pairs[u], pairs[v], random_below)) is not None:
                    seen[form] += Fraction(1, bound.bit_length() ** 2 * u * v)
        classes = list(reduced_forms(N))
        assert seen == {form: Fraction(1, bound.bit_length() ** 2 * form[0]) for form in classes}
        mass = sum(seen.values())
        principal = (1, 1, (1 + N) // 4)
        assert seen[principal] / mass >= Fraction(1, bound.bit_length() ** 2)
        if N == 39:
            assert (3, 3, 4) in seen  # ramified, including the |b|=a tie
        if N == 55:
            assert (4, 3, 4) in seen and (4, -3, 4) not in seen  # 2-adic lift; a=c tie
        total += len(classes)
    draws = [sample_height_tilt(55, random_below) for _ in range(64)]
    assert set(draws) == set(reduced_forms(55))
    print(f'1/a proposal: all {total} reduced forms across 9 discriminants; '
          f'64 seeded runtime draws at N=55: {sorted(Counter(draws).items())}')


def class_stat(N, a, b):
    y = math.sqrt(N) / (2 * a)
    q = cmath.exp(complex(-math.tau * y, math.pi * b / a))
    # Reduced forms have y >= sqrt(3)/2; the omitted log-product tail is < 1e-23.
    return -0.25 * math.log(a) - math.pi * y / 12 + math.fsum(
        math.log(abs(1 - q ** k)) for k in range(1, 11))


def genus_control(p, q):
    """Factor-aware reference for genus labels and independent exact L(1) formulas."""
    N = p * q
    assert p % 4 == 1 and q % 4 == 3
    classes = list(reduced_forms(N))
    h = len(classes)
    vals = {1: [], -1: []}
    for a, b, c in classes:
        sign = legendre(a if a % p else c, p)
        vals[sign].append(class_stat(N, a, b))
    assert len(vals[1]) == len(vals[-1]) == h // 2
    mean = math.fsum(vals[1] + vals[-1]) / h
    obs = (math.fsum(vals[-1]) - math.fsum(vals[1])) / h
    lp = -math.fsum(legendre(a, p) * math.log(2 * math.sin(math.pi * a / p))
                    for a in range(1, p)) / math.sqrt(p)
    lq = -math.pi * sum(a * legendre(a, q) for a in range(1, q)) / q ** 1.5
    chars = [legendre(a, p) * legendre(a, q) for a in range(1, N)]
    ld = -math.pi * sum(a * c for a, c in enumerate(chars, 1)) / N ** 1.5
    expected = lp * lq / (4 * ld)
    gamma_mean = -math.log(2 * math.pi * N) / 4 + math.fsum(
        c * math.lgamma(a / N) for a, c in enumerate(chars, 1) if c) / (4 * h)
    assert abs(obs - expected) < 5e-11 and abs(mean - gamma_mean) < 5e-11
    print(f'N={N} h={h} genus displacement={obs:.9f} all-class mean={mean:.9f}')


def masked_gamma(N):
    """chi_4 masked by gcd(a,N)=1. Uses only N; run only for small N."""
    return math.fsum((1 if a % 4 == 1 else -1) * math.lgamma(a / (4 * N))
                     for a in range(1, 4 * N, 2) if math.gcd(a, N) == 1)


def phase_decoder(N, quotients):
    """Input-only phase unwrapping of the two normalized quotients."""
    K = (16 * N * N.bit_length()).bit_length()
    theta = 0.125
    for k in range(K + 1):
        e0, e1 = quotients(k)
        raw = -cmath.phase(1 - (e0 + e1) / 2) / math.tau
        theta = (raw + round(2 ** k * theta - raw)) / 2 ** k
    return round(math.exp(4 * theta * math.log(N)))


def check_quotients(r, b):
    N = r * b
    # Only this adapter knows the factors. The alternating complex perturbations
    # are deliberately nonzero even if the two exact quotients vanish.
    def replies(k):
        z = complex(1, math.tau * 2 ** k / 4) / math.log(N)
        u, v = cmath.exp(-z * math.log(r)), cmath.exp(-z * math.log(b))
        return ((1 - u) * (1 - v) + 0.025 * (1j ** k),
                (1 - u) * (1 + v) + 0.025 * (1j ** (k + 1)))
    assert phase_decoder(N, replies) == r


if __name__ == '__main__':
    print(platform.python_implementation(), platform.python_version())
    check_jets()
    check_tilt()
    for p, q in ((5, 3), (5, 7), (13, 3), (13, 7), (17, 11), (101, 103)):
        genus_control(p, q)
        if p * q < 1000:
            assert abs(masked_gamma(p * q) - math.log(p)) < 5e-11
    for r, b in ((3, 1009), (1009, 3), (101, 103), (103, 101)):
        check_quotients(r, b)
    print('masked gamma products: 5; dyadic noisy decodes: 4')
