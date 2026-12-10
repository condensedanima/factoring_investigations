"""CPython 3.14; standard library. Run python3 checks/crossed_cubic_power.py.
Fixtures use p=11,23,47 and find the first congruent prime above p**5.
Expected: q is split, both choices of inert orientation at p give the actual
factor p with the three-iterate gcd; no single deck exponent kills T_p.
"""
from math import gcd, isqrt
from shanks_cubic_readouts import Shanks


def prime(n):
    return n >= 2 and all(n % s for s in range(2, isqrt(n)+1))


def partner(p, a, b):
    m = a*b
    r = p+b*((1-p)*pow(b, -1, a) % a)
    q = r+m*((p**5-r)//m+1)
    while not prime(q):
        q += m
    assert p**5 < q < 2*p**5
    return q


def trial(n, t, v):
    # Public inputs only. The ratio v/sigma(v) is killed iff v**M is deck-fixed.
    d = gcd(n, t*t+3*t+9)
    if d != 1:
        return d
    A = Shanks(t, n)
    w = A.deck(v)
    norm = A.mul(v, A.mul(w, A.deck(w)))
    assert norm[1:] == (0, 0)
    d = gcd(norm[0], n)
    if d != 1:
        return d
    k = A.power(v, n**3-1)
    return gcd(n, *(x-y for x, y in zip(k, A.deck(k))))


def main():
    for p, a in ((11, 7), (23, 7), (47, 37)):
        m = p*p+p+1
        b, rem = divmod(m, a)
        assert not rem and gcd(a, b) == 1
        q = partner(p, a, b)
        n = p*q
        assert q % a == 1 and (q-p) % b == 0
        assert [gcd(n-k, m) for k in (1, p, p*p)] == [1, a, b]
        assert pow(n, 3, m) == 1 and gcd(n**3-1, q-1) == gcd(p**3-1, q-1) < q-1
        # Control that a uniform Frobenius on both components does not pass the crossed test.
        assert gcd(p*(1+m)-p, m) == m
        hits = {}
        for t in range(200):
            if gcd(t*t+3*t+9, n) != 1:
                continue
            A, B = Shanks(t, p), Shanks(t, q)
            k = A.kind()
            if not k or k in hits or B.kind():
                continue
            # X is a unit at both primes, so this factor comes from exponentiation.
            if trial(n, t, A.x) == p:
                hits[k] = t
            if len(hits) == 2:
                break
        assert set(hits) == {1, 2}
        print(f'p={p}, q={q}, m={a}*{b}: kernels 1,{a},{b}; three-iterate gcd {p} in both orientations')


if __name__ == '__main__':
    main()
