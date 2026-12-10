"""CM formal coefficients and ordinary big Witt coordinates. Python 3.14, stdlib.

Run: python3 checks/padic_hodge_attack.py
All public extractors below are dense finite controls, not fast sparse oracles.
The default run must end with 'all controls passed'. Seeds and inputs are fixed.
"""

from math import comb, gcd, isqrt
from random import Random


def multiply(a, b, mod, size=None):
    length = len(a) + len(b) - 1 if size is None else size
    c = [0] * length
    for i, x in enumerate(a[:length]):
        if x:
            for j in range(min(len(b), length - i)):
                c[i + j] += x * b[j]
    return [x % mod for x in c]


def reduce_monic(a, h, mod):
    a = a.copy()
    d = len(h) - 1
    for j in range(len(a) - 1, d - 1, -1):
        b = a[j] % mod
        if b:
            for i in range(d):
                a[j - d + i] -= b * h[i]
    return [(a[i] if i < len(a) else 0) % mod for i in range(d)]


def quotient_series(a, b, mod, size):
    assert b[0] == 1
    out = [0] * size
    for i in range(size):
        out[i] = ((a[i] if i < len(a) else 0)
                  - sum(b[j] * out[i - j] for j in range(1, min(i + 1, len(b))))) % mod
    return out


def square_root_one(a, mod):
    assert a[0] == 1 and mod % 2
    r = [1] + [0] * (len(a) - 1)
    half = pow(2, -1, mod)
    for i in range(1, len(a)):
        r[i] = (a[i] - sum(r[j] * r[i - j] for j in range(1, i))) * half % mod
    return r


def b_polynomial(m, mod):
    # B_m(A) in increasing powers of A. This formula is not logarithmic in m.
    out = [0] * m
    fourth = pow(4, -1, mod)
    for v in range((m - 1) // 4 + 1):
        j = 4 * v + 1
        out[m - j] = comb(m, j) * comb(2 * v, v) * pow(fourth, v, mod) % mod
    return out


def b_direct(m, a, mod):
    # Coefficient in 1/sqrt((1-aT)^4-T^4), independent of binomial formula.
    d = [comb(4, j) * (-a) ** j for j in range(5)]
    d[4] -= 1
    return square_root_one(quotient_series([1], d, mod, m), mod)[m - 1]


def cm_gcd(n, h):
    return gcd(n, *reduce_monic(b_polynomial(n, n), h, n))


def formal_first_degree(m, r, bound):
    # sl(u+v)=(x sqrt(1-y^4)+y sqrt(1-x^4))/(1+x^2 y^2).
    size = bound + 1
    one = [1] + [0] * bound
    zero = [0] * size
    t = [0, 1] + [0] * (bound - 1)

    def mul(x, y):
        return multiply(x, y, r, size)

    def add(x, y):
        xx, yy = mul(x, x), mul(y, y)
        sx = square_root_one([(a-b) % r for a, b in zip(one, mul(xx, xx))], r)
        sy = square_root_one([(a-b) % r for a, b in zip(one, mul(yy, yy))], r)
        num = [(a+b) % r for a, b in zip(mul(x, sy), mul(y, sx))]
        den = [(a+b) % r for a, b in zip(one, mul(xx, yy))]
        return quotient_series(num, den, r, size)

    ans = zero
    for bit in bin(m)[2:]:
        ans = add(ans, ans)
        if bit == '1':
            ans = add(ans, t)
    return next((i for i, x in enumerate(ans) if x), None)


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def binary_mod(f, h):
    while f.bit_length() >= h.bit_length():
        f ^= h << (f.bit_length() - h.bit_length())
    return f


def binary_square(f, h):
    z = sum(1 << (2*i) for i in range(f.bit_length()) if (f >> i) & 1)
    return binary_mod(z, h)


def binary_irreducible(f, e):
    # e is prime: divisors of X^(2^e)-X have degrees 1 or e in each factor.
    assert prime(e)
    if not f & 1 or f.bit_count() % 2 == 0:
        return False
    x = 2
    for _ in range(e):
        x = binary_square(x, f)
    return x == 2


def rational_probe(n, rng):
    e = 2 * n.bit_length() + 4
    while not prime(e):
        e += 1
    while True:
        f = (1 << e) | rng.getrandbits(e) | 1
        if binary_irreducible(f, e):
            break
    den = [(f >> i) & 1 for i in range(e, -1, -1)]
    # g_1=0 exactly: the numerator and denominator have the same linear term.
    return [1, den[1]], den


def power_sums_at(den, n, mod):
    # If den=prod(1-beta*T), return sum beta^n using a size-deg(den) algebra.
    d = len(den) - 1
    if d == 0:
        return 0
    traces = [d % mod]
    for j in range(1, d):
        traces.append((-j*den[j] - sum(den[i] * traces[j-i] for i in range(1, j))) % mod)
    h = list(reversed(den))
    x = reduce_monic([0, 1], h, mod)
    a = [1] + [0] * (d-1)
    while n:
        if n & 1:
            a = reduce_monic(multiply(a, x, mod), h, mod)
        n >>= 1
        if n:
            x = reduce_monic(multiply(x, x, mod), h, mod)
    return sum(u*v for u, v in zip(a, traces)) % mod


def ghost(z, m, mod):
    a, b = z
    return (power_sums_at(b, m, mod) - power_sums_at(a, m, mod)) % mod


def poly_power(p, e, mod):
    x = [1]
    for _ in range(e):
        x = multiply(x, p, mod)
    return x


def z_power(z, e, mod):
    return tuple(poly_power(p, e, mod) for p in z)


def actual_witt_coordinate(z, n, mod):
    # No divisors, factorization, or division by n. Peel (1-a_m*T^m)^(-1)
    # off the series. O(n^2 + n*deg(z)) ring operations; for controls only.
    s = quotient_series(*z, mod, n+1)
    for m in range(1, n):
        b = s[m]
        if b:
            for j in range(n, m-1, -1):
                s[j] = (s[j] - b*s[j-m]) % mod
    return s[n]


def principal_log(x, ell, k):
    t = 2 if ell == 2 else 1
    base = 1 + ell**t
    a = 0
    for j in range(k-t):
        mod = ell**(t+j+1)
        a = next(b for v in range(ell) if pow(base, b := a + v*ell**j, mod) == x % mod)
    return a


def witt_readout(n, z, ell, k):
    mod = ell**k
    c = 5 if ell == 2 else 1+ell
    g = ghost(z, n, mod)
    u = (g - n*actual_witt_coordinate(z, n, mod)) % mod
    if u % ell == 0:
        return None
    v = (c*g - n*actual_witt_coordinate(z_power(z, c, mod), n, mod)) % mod
    factor = principal_log(v*pow(u, -1, mod) % mod, ell, k)
    return factor if 1 < factor < n and n % factor == 0 else None


def necklace_reference(n, b, mod):
    # Count primitive words by dense period subtraction, then divide by n.
    whole = n * mod
    w = [0] + [pow(b, j, whole) for j in range(1, n+1)]
    for j in range(1, n):
        for m in range(2*j, n+1, j):
            w[m] = (w[m] - w[j]) % whole
    assert w[n] % n == 0
    return w[n] // n


def cm_controls():
    rng = Random(1728)
    for p, q in [(5, 3), (5, 7), (13, 7), (5, 47), (17, 11), (13, 19)]:
        n = p*q
        b = b_polynomial(n, n)
        for r, s in ((p, q), (q, p)):
            tr = -sum(0 if (u := (x**3-x) % r) == 0 else
                      (1 if pow(u, (r-1)//2, r) == 1 else -1) for x in range(r))
            h = b_polynomial(r, r)[0]
            assert h == tr % r and bool(h) == (r == p)
            bs = b_polynomial(s, r)
            assert all(a % r == (h*bs[i//r] % r if i % r == 0 else 0)
                       for i, a in enumerate(b))
        for a in (0, 1, 2):
            assert b_direct(n, a, n) == sum(v*pow(a, i, n) for i, v in enumerate(b)) % n
        d = n.bit_length() + 2
        factors = {cm_gcd(n, [rng.randrange(n) for _ in range(d)] + [1]) for _ in range(4)}
        assert q in factors and factors <= {q, n}
        print(f'CM N={n}: polynomial probe gcds {sorted(factors)}')
    depths = tuple(formal_first_degree(35, r, 49) for r in (5, 7))
    assert depths == (5, 49)
    print(f'[35](T) first degrees at 5,7: {depths}')


def witt_controls():
    z = ([1, -3], [1, -3, 2])
    for n in (7*13, 11*17, 19*29):
        k = 2
        while 5**(k-1) <= n:
            k += 1
        f = witt_readout(n, z, 5, k)
        assert f and f % 4 == 1
        print(f'fixed 5-adic Witt N={n}: ordinary factor {f}')
    rng = Random(20261209)
    for n in (13*17, 17*19, 19*23):
        k = n.bit_length()+2
        for attempt in range(1, 33):
            f = witt_readout(n, rational_probe(n, rng), 2, k)
            if f:
                break
        assert f and n % f == 0
        print(f'dyadic Witt N={n}: factor {f}, probes {attempt}')
    # Checking actual Witt != primitive necklace != ghost, including dyadic torsion.
    for n in (4, 9, 15):
        assert actual_witt_coordinate(([1], [1, -2]), n, 16) == 0
        assert ghost(([1], [1, -2]), n, 16) == pow(2, n, 16)
    for p, q in ((3, 5), (7, 19), (11, 31)):
        n = p*q
        for h in (3, 5, 7, 11):
            m = (1 << h)-1
            a = (pow(2, n, m)+2-n*necklace_reference(n, 2, m)) % m
            bits = [i for i in range(h) if a >> i & 1]
            rowsum = sum(bits) if len(bits) == 2 else 2*((bits[0]-1) % h)
            assert rowsum % h == (p+q) % h
    for n in (9, 15, 45, 77, 105):
        k = n.bit_length()
        m = 1 << (2*k)
        a = n*necklace_reference(n, 1+(1 << k), m) % m
        assert a == (1 << k)*sum(gcd(n, j) == 1 for j in range(n))
    print('primitive necklace residues and totient controls passed')


def tate_and_l_controls():
    from fractions import Fraction

    bern = [Fraction(1)]
    for m in range(1, 91):
        bern.append(-sum(comb(m+1, j)*v for j, v in enumerate(bern)) / (m+1))
    for p, q in ((5, 7), (7, 13), (11, 19), (13, 17)):
        n = p*q
        # Only this reference constructs the hidden local Frobenius by CRT.
        pi = p + p*p * ((q-p)*pow(p*p, -1, q*q) % (q*q))
        assert pi % n == 0 and pow(pi//n, -1, n) == p+q
        six_b2 = sum(6*a*a - 6*a*n + n*n for a in range(1, n+1) if gcd(a, n) == 1)
        assert six_b2 == n*(p-1)*(q-1)
    assert gcd(bern[34].denominator, 35) == 1
    assert gcd(bern[90].denominator, 91) == 7
    print('Tate scalar at N=35: 105; Bernoulli denominator gcds at 35,91: 1,7')


if __name__ == '__main__':
    tate_and_l_controls()
    # Run the independent dense formal-series and rational-Witt controls too.
    cm_controls()
    witt_controls()
    print('all controls passed')
