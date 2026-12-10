"""Public bounded Pell factor search for composite integers; CPython stdlib.

python3 checks/mixed_twist_pell.py : all congruence classes, repeated primes,
aligned native units, opposite-sign period products and an aligned product.
python3 checks/mixed_twist_pell.py N prime_cutoff CF_steps : divisor or miss.
Finite cutoffs test arithmetic, not the size of the least useful regulator.
"""
from itertools import combinations
from math import gcd, isqrt
import platform
import sys


def jacobi(a, n):
    sign = 1
    while a := a % n:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n, a
    return sign if n == 1 else 0


def prime3(limit):
    for r in range(3, limit+1, 4):
        if all(r % v for v in range(3, isqrt(r)+1, 2)):
            yield r


def menu(n, bound):
    if n % 4 == 1:
        yield 1, None
    first = None
    for r in prime3(bound):
        if n % r == 0:
            if r < n:
                yield None, r
                return
            continue
        if jacobi(r, n) != -1:
            continue
        if n % 4 == 3:
            yield r, None
        elif first is None:
            first = r
        else:
            yield first*r, None


def pell_residue(n, d, steps):
    """Residue of the first positive Pell unit, or None after budget exhaustion."""
    a0 = isqrt(d)
    assert a0*a0 != d
    m, q, a, prev, cur = 0, 1, a0, 0, 1
    for i in range(steps):
        prev, cur = cur, (a*cur+prev) % n
        m = q*a-m
        q = (d-m*m)//q
        if q == 1 and i % 2:
            return cur
        a = (a0+m)//q
    return None


def factor(n, bound, steps):
    if n < 4:
        return None
    if not n % 2:
        return 2, 1
    r = isqrt(n)
    if r*r == n:
        return r, 1
    for exponent in range(3, n.bit_length(), 2):
        lo, hi = 2, 1 << ((n.bit_length()+exponent-1)//exponent)
        while lo <= hi:
            mid = (lo+hi)//2
            value = mid**exponent
            if value == n:
                return mid, 1
            if value < n:
                lo = mid+1
            else:
                hi = mid-1
    for t, hit in menu(n, bound):
        if hit:
            return hit, 0
        x = pell_residue(n, n*t, steps)
        if x is not None and 1 < (g := gcd(x-1, n)) < n:
            return g, t
    return None


def cyclotomic_trace(p, q):
    """Exact slow reference for the Gauss factors at 1 via Newton power sums.

    The coefficient pair (a,b) denotes (a+b*sqrt(pq))/2. Ramanujan and
    quadratic Gauss sums give the power sums of the positive-Jacobi roots.
    p,q are supplied to the reference, not to menu() or factor().
    """
    n = p*q
    assert n % 4 == 1
    degree = (p-1)*(q-1)//2
    sums = [(1-p*(k%p == 0)-q*(k%q == 0)+n*(k%n == 0), jacobi(k, n))
            for k in range(1, degree+1)]
    coefs = [(2, 0)]
    for k in range(1, degree+1):
        a = b = 0
        for (s, t), (c, d) in zip(sums, reversed(coefs)):
            a -= s*c + n*t*d
            b -= s*d + t*c
        assert a % (2*k) == b % (2*k) == 0
        coefs.append((a//(2*k), b//(2*k)))
    a, b = map(sum, zip(*coefs))
    assert a*a-n*b*b == 4
    return a


def controls():
    print('Python', platform.python_version())
    for p, q in ((3, 7), (7, 11), (7, 19), (11, 19), (5, 17)):
        a = cyclotomic_trace(p, q)
        assert a % p == 2*jacobi(q, p) % p and a % q == 2*jacobi(p, q) % q
        g = gcd(a-2, p*q)
        assert (1 < g < p*q) == (p % 4 == q % 4 == 3)
        print('period trace', p*q, a, 'gcd', g)
    for p, q in combinations((17, 29, 37, 41, 53, 61, 67, 71, 73, 79, 83, 89, 97), 2):
        n = p*q
        # This reference uses the known factors to select a required profile.
        # The factor search below receives only n, a prime bound and a budget.
        retained = [r for r in prime3(251) if jacobi(r, n) == -1]
        if p % 4 == q % 4 == 3:
            t = 1
        elif n % 4 == 3:
            good = p if p % 4 == 1 else q
            t = next(r for r in retained if jacobi(r, good) == -1)
        else:
            r = retained[0]
            t = r*next(s for s in retained if jacobi(s, p) != jacobi(r, p))
        x = pell_residue(n, n*t, 20000)
        assert x is not None and (x*x-1) % n == 0
        assert 1 < gcd(x-1, n) < n, (n, t, x)
        g, _ = factor(n, 251, 20000)
        assert g in (p, q)
    print('78 semiprimes: all forced unit residues and public factor searches passed')
    from math import prod
    for atoms in ((3, 3, 5), (5, 5, 17), (7, 7, 11), (5, 5, 7),
                  (7, 11, 19), (5, 13, 17), (5, 7, 11), (5, 13, 19),
                  (11, 11, 11, 17, 17)):
        n = prod(atoms)
        primes = set(atoms)
        odd = {v for v in primes if atoms.count(v) % 2}
        retained = [r for r in prime3(251) if jacobi(r, n) == -1]
        if n % 4 == 1 and any(v % 4 == 3 for v in primes):
            t = 1
        elif n % 4 == 1:
            v = next(v for v in sorted(primes) if {v} != odd)
            r = retained[0]
            t = r*next(s for s in retained if jacobi(r*s, v) == -1)
        elif any(v % 4 == 1 for v in primes):
            v = next(v for v in sorted(primes) if v % 4 == 1)
            t = next(r for r in retained if jacobi(r, v) == -1)
        else:
            v = next(v for v in sorted(primes) if {v} != odd)
            t = next(r for r in retained if jacobi(r, v) == 1)
        x = pell_residue(n, n*t, 20000)
        assert x is not None and (x*x-1) % n == 0 and 1 < gcd(x-1, n) < n
        g, _ = factor(n, 251, 20000)
        assert 1 < g < n and n % g == 0
    print('9 conductor and multifactor cases: mixed residues and public divisors passed')
    # Both native negative-Pell units square to the aligned residue -1.
    for n, primes in ((65, (5, 13)), (4097, (17, 241))):
        assert pell_residue(n, n, 1) is None and pell_residue(n, n, 2) == n-1
        assert factor(n, 1, 100) is None
        hit = factor(n, 127, 5000)
        assert hit and hit[0] in primes and hit[1] > 1
        print('aligned native', n, 'public twisted split:', hit)
    assert factor(49, 1, 0) == (7, 1) and factor(11**3, 1, 0) == (11, 1)
    assert factor(15**5, 1, 0) == (15, 1) and factor(46, 0, 0) == (2, 1)
    assert factor(103, 19, 100) is None


if __name__ == '__main__':
    if len(sys.argv) == 4:
        print(factor(*map(int, sys.argv[1:])))
    else:
        controls()
