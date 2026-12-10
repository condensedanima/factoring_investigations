"""Small fixed CFRAC controls. Standard library only; run with Python 3.10+.

No arguments, randomness, number-field packages or assertions about prime density.
The accompanying note gives the exact expected stdout.
"""

from itertools import combinations
from math import gcd, isqrt


def prime(n):
    if n % 2 == 0:
        return n == 2
    return n > 1 and all(n % d for d in range(3, isqrt(n) + 1, 2))


def convergents(n):
    root = isqrt(n)
    assert root * root != n
    m, d, digit = 0, 1, root
    prev_x, x, prev_t, t = 0, 1, 1, 0
    while True:
        prev_x, x = x, digit * x + prev_x
        prev_t, t = t, digit * t + prev_t
        if t**5 > n:
            return
        yield x, t
        m = digit * d - m
        d = (n - m * m) // d
        digit = (root + m) // d


def hits(n):
    for x, t in convergents(n):
        r = x * x - n * t * t
        if r > 0 and (e := isqrt(r)) ** 2 == r:
            g = gcd(n, x - e)
            if 1 < g < n:
                yield x, t, e, g


def check_fixed_windows():
    primes = [n for n in range(11, 258, 2) if prime(n)]
    cases = successes = odd = even = forced = 0
    for p, q in combinations(primes, 2):
        if q > 4 * p:
            continue
        n = p * q
        found = list(hits(n))
        cases += 1
        successes += bool(found)
        certs = {(x, t) for x, t, _, _ in found}
        # Reverse direction: recover coprime square coefficients, without
        # assuming that a square on this short CF is one of the planted rows.
        for x, t, e, g in found:
            h = gcd(x - e, x + e)
            assert h == (1 if t % 2 else 2)
            v, w = (x - e) // (h * g), (x + e) // (h * (n // g))
            assert v * h * g == x - e and w * h * (n // g) == x + e
            a, b = isqrt(v), isqrt(w)
            assert (a * a, b * b) == (v, w) and gcd(a, b) == 1
            assert h * a * b == t and abs(g * v - (n // g) * w) == 2 * e // h
            odd += t % 2
            even += (t % 2 == 0)
        # Independently enumerate every reduced small square slope with the
        # sufficient error bound. Opposite parities require denominator 2ab.
        a = 1
        while a**5 <= n:
            b = 1
            while (a * b) ** 5 <= n:
                h = 1 if (a % 2 and b % 2) else 2
                if (gcd(a, b) == 1 and (h * a * b) ** 5 <= n
                        and (a * a * p - b * b * q) ** 2 <= p):
                    num = h * (a * a * p + b * b * q) // 2
                    assert (num, h * a * b) in certs
                    forced += 1
                b += 1
            a += 1
    print(f"small primes: {cases} pairs, {successes} hits, "
          f"{odd} odd and {even} even denominators, {forced} forced slopes")


def check_hidden_slope():
    # Fixed 52-bit semiprime, within the stated 9/8 window. The splitter
    # sees n only. The expected denominator is not a search parameter.
    p, q = 50_000_347, 56_244_647
    assert prime(p) and prime(q) and p % 8 == 3 and q % 8 == 7
    assert 50_000_000 < p < q <= 9 * 50_000_000 // 8
    assert 35**2 * p - 33**2 * q == 4492
    n = p * q
    result = list(hits(n))
    assert result == [(61_250_422_829, 1155, 2246, q)]
    assert not list(hits(101 * 211))
    print(f"hidden slope: N={n}, (x,t,e,g)={result[0]}; no hit for 21311")


if __name__ == "__main__":
    check_fixed_windows()
    check_hidden_slope()
