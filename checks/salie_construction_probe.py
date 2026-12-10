"""python3 checks/salie_construction_probe.py; CPython 3, stdlib only, no seed.

Finite controls for log/2026-12-04-salie-construction-brainstorm.md. Left
sides are computed from the defining sum over units with the Jacobi symbol;
the factorization of n is used only on the right-hand sides that the note
claims are explicit in the primes. Expect PASS on every line.

  A  complete Fourier spectrum of the Salié intensity on all of Z/N
  B  unit-scale product formula; vanishing at nonunits (squarefree n)
  C  signed Salié data h(s) on the trace fibre equals prod_p (chi_p(s+2)+chi_p(s-2))
  E  Galois moments: the public pattern formula holds up to degree min(p,q)-1
  F  the non-Gauss factor E(t) of the signed sum has Galois norm +1 (a unit)
  G  total mass = prod (2p-4); for a semiprime it recovers p+q
  H  R(k) = (-4)^omega exactly at the generic frequencies
"""
from cmath import exp, pi
from math import comb, cos, gcd
from sys import version


def jacobi(a, n):
    """Jacobi symbol (a/n), odd n > 1; 0 off units."""
    a %= n
    if gcd(a, n) != 1:
        return 0
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result


def factorize(n):
    out, d = [], 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def units(n):
    return [x for x in range(1, n) if gcd(x, n) == 1]


def phi(n):
    return len(units(n))


def mobius(n):
    fs = factorize(n)
    if len(fs) != len(set(fs)):
        return 0
    return -1 if len(fs) % 2 else 1


def ramanujan(n, z):
    """c_n(z) = sum over units a of e_N(a z), squarefree n."""
    d = gcd(z, n)
    if d == n:
        return phi(n)
    m = n // d
    return mobius(m) * phi(n) // phi(m)


def e_n(z, n):
    return exp(2j * pi * (z % n) / n)


def signed(n, t):
    return sum(jacobi(x, n) * e_n(t * (x + pow(x, -1, n)), n) for x in units(n))


def intensity(n):
    return [abs(signed(n, t)) ** 2 / n for t in range(n)]


def slope(n, p):
    return pow(n // p, -1, p)


def spectrum(n, primes):
    return [eval_coeff(n, primes, k) for k in range(n)]


def eval_coeff(n, primes, k):
    value = 1
    for p in primes:
        kappa = k % p
        value *= -4 + p * (2 * (kappa == 0) + (kappa in (4 % p, (-4) % p)))
    return value


def run(primes):
    n = 1
    for p in primes:
        n *= p
    us, table = units(n), intensity(n)
    # A, B
    for k in range(n):
        direct = sum(table[t] * e_n(-k * t, n) for t in range(n))
        assert abs(direct - eval_coeff(n, primes, k)) < 1e-7 * n, (n, k)
    for t in range(n):
        if gcd(t, n) != 1:
            assert abs(table[t]) < 1e-9
            continue
        value = 1.0
        for p in primes:
            value *= 2 + 2 * cos(8 * pi * ((t * slope(n, p)) % p) / p)
        assert abs(table[t] - value) < 1e-8, (n, t)
    heavy = sum(1 for k in range(n) if all(k % p in (0, 4 % p, (-4) % p) for p in primes))
    assert heavy == 3 ** len(primes)
    print(f'A/B n={n}: spectrum = prod_p(-4+p*(2[k=0 mod p]+[k=+-4 mod p])), {heavy} fully exceptional '
          f'frequencies; unit product formula; zero off units PASS')
    # C: h(s) = sum over the trace fibre, and D: signed sum is its Fourier transform
    h = [0] * n
    for x in us:
        h[(x + pow(x, -1, n)) % n] += jacobi(x, n)
    for s in range(n):
        value = 1
        for p in primes:
            value *= jacobi(s + 2, p) + jacobi(s - 2, p)
        assert h[s] == value, (n, s)
    squares = {x*x % n for x in us}
    for u in us:
        if gcd(1-u, n) == 1:
            s = 2*(1+u)*pow(1-u, -1, n) % n
            assert h[s] == (2**len(primes)*jacobi(s+2, n) if u in squares else 0), (n, u, s)
    for t in range(n):
        assert abs(sum(h[s] * e_n(t * s, n) for s in range(n)) - signed(n, t)) < 1e-7 * n
    print(f'C/D n={n}: h(s) = prod_p (chi_p(s+2)+chi_p(s-2)); Sigma(t) = sum_s h(s) e_N(ts) PASS')
    # E: Galois moments  M_{r,s} = sum_a Sigma(at)^r conj(Sigma(at))^s
    #    = tau^r conj(tau)^s sum_{R,S} binom(r,(r+R)/2) binom(s,(s+S)/2) G_{r+s}(2(R+S u)),
    #    G_k(z) = c_N(z) for even k and J(z) tau_N for odd k; c_N is the Ramanujan sum.
    roots = [a for a in us if a * a % n == 1]
    assert len(roots) == 2 ** len(primes)
    tau = sum(jacobi(x, n) * e_n(x, n) for x in range(n))
    assert abs(tau - (1 if n % 4 == 1 else 1j) * n ** 0.5) < 1e-7, (n, tau)
    sums = [signed(n, a) for a in us]
    for a, v in zip(us, sums):  # Sigma(a) = J(a) tau_N sum_{w^2=1} e_N(2 a w)
        assert abs(v - jacobi(a, n) * tau * sum(e_n(2 * a * w, n) for w in roots)) < 1e-7 * n
    moments = {}
    u = roots[2] if len(roots) > 2 else 1
    for r in range(5):
        for s in range(5 - r):
            if r + s == 0:
                continue
            direct = sum(v ** r * v.conjugate() ** s for v in sums)
            terms = {0: 1}  # (sum of chosen roots) mod n -> multiplicity
            for _ in range(r + s):
                nxt = {}
                for key, m in terms.items():
                    for w in roots:
                        nxt[(key + w) % n] = nxt.get((key + w) % n, 0) + m
                terms = nxt
            formula = 0j
            for key, weight in terms.items():
                z = 2 * key
                formula += weight * (ramanujan(n, z) if (r + s) % 2 == 0 else jacobi(z, n) * tau)
            formula *= tau ** r * tau.conjugate() ** s
            assert abs(direct - formula) < 1e-6 * max(1, abs(direct)), (n, r, s, direct, formula)
            moments[r, s] = direct
    if len(primes) == 2:  # two primes: E = e(2a)+e(-2a)+e(2au)+e(-2au); gcd pattern below min(p,q)
        u = roots[2]
        small, large = min(primes), max(primes)
        one_mod = small if u % small == 1 else large
        for degree in range(1, min(primes)):
            terms = {(0, 0): 1}
            for _ in range(degree):
                nxt = {}
                for (R0, S0), m in terms.items():
                    for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                        nxt[R0 + a, S0 + b] = nxt.get((R0 + a, S0 + b), 0) + m
                terms = nxt
            for (R, S) in terms:
                d = gcd(2 * (R + S * u), n)
                predicted = n if R == S == 0 else (one_mod if R == -S else (n // one_mod if R == S else 1))
                assert d == predicted, (n, R, S, d, predicted)
    mass = 1
    for p in primes:
        mass *= 2 * p - 4
    assert abs(moments[1, 1] - n * mass) < 1e-6 * n, moments[1, 1]
    linear = tau ** 2 * jacobi(2, n) * sum(jacobi(w, n) for w in roots)
    assert abs(moments[1, 0] - linear) < 1e-6 * n, (moments[1, 0], linear)
    print(f'E n={n}: moment formula verified to degree 4 (all {len(roots)} roots of 1); '
          f'sum_a|Sigma(at)|^2 = n*prod(2p-4) = {n * mass}; '
          f'sum_a Sigma(at) = tau^2 J(2) sum_w J(w) = {linear.real:+.0f} PASS')
    # F: unit (two primes, where E has exactly the four terms +-2, +-2u) and full-root norm otherwise
    for t in (1, 2):
        if gcd(t, n) != 1:
            continue
        norm = 1 + 0j
        for a in us:
            at = a * t
            full = sum(e_n(2 * at * w, n) for w in roots)
            assert abs(full.real) > 1e-9 and abs(full.imag) < 1e-9
            if len(primes) == 2:
                four = e_n(2 * at, n) + e_n(-2 * at, n) + e_n(2 * at * u, n) + e_n(-2 * at * u, n)
                assert abs(full - four) < 1e-9
            norm *= full
        assert abs(norm - 1) < 1e-6, (n, t, norm)
        if len(primes) == 2:
            factored = e_n(2 * t * u, n) * (1 + e_n(2 * t * (1 - u), n)) * (1 + e_n(-2 * t * (1 + u), n))
            assert abs(factored - (e_n(2 * t, n) + e_n(-2 * t, n) + e_n(2 * t * u, n)
                                   + e_n(-2 * t * u, n))) < 1e-9
    print(f'F n={n}: prod_a E(at) = {norm.real:+.0f} over the Galois group, so E(t) is a unit'
          + ('; E(t) = zeta^(2tu)(1+zeta^(2t(1-u)))(1+zeta^(-2t(1+u)))' if len(primes) == 2 else '')
          + ' PASS')
    # G
    total = sum(table)
    formula = 1
    for p in primes:
        formula *= 2 * p - 4
    assert abs(total - formula) < 1e-7 * n, (n, total, formula)
    extra = ''
    if len(primes) == 2:
        p, q = primes
        extra = f'; 4(n-2(p+q)+4) = {4 * (n - 2 * (p + q) + 4)} = total, so p+q is readable'
    print(f'G n={n}: total mass = prod(2p-4) = {formula}{extra} PASS')
    # H
    for k in range(n):
        generic = gcd(k * (k * k - 16), n) == 1
        assert (eval_coeff(n, primes, k) == (-4) ** len(primes)) == generic, (n, k)
        if all(k % p in (0, 4 % p, (-4) % p) for p in primes) and k not in (0, 4 % n, (-4) % n):
            assert gcd(k*(k*k-16), n) == n
            assert any(1 < gcd(a, n) < n for a in (k, k-4, k+4))
    print(f'H n={n}: R(k) = (-4)^omega iff gcd(k(k^2-16), n) = 1 PASS')


if __name__ == '__main__':
    print('CPython', version.split()[0])
    for primes in [(3, 5), (3, 7), (5, 7), (11, 13), (3, 5, 7)]:
        run(primes)
    print('ALL PASS')
