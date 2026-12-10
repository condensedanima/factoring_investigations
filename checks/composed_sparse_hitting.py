"""Composed shifted-sparse identity test over the reals; Python 3, stdlib.

Public entry points: points(n,s,t), identity(zero_oracle,n,s,t). No degree
or support data. Running the file checks the enumerator, cancellation at
hidden centers, a nonzero polynomial vanishing on the entire first ray, an
identically zero oracle, and a modular witness for a 258-bit exponent.
"""
from itertools import count, product
from math import comb, isqrt
from random import Random
import platform


def points(n, s, t):
    if min(n, s, t) < 1:
        raise ValueError('use positive bounds n,s,t')
    primes = []
    for p in count(2):
        if all(p % q for q in primes if q <= isqrt(p)):
            primes.append(p)
            if len(primes) == n:
                break
    u, h = s * (n*s*t + 1) + t, s+t
    zmax = 1 + (2*n*h**3 + 2)//3 + 4*h*n + h
    v = (1,) * n
    for _ in range(u):
        for z in range(1, zmax + 1):
            yield tuple(z*a for a in v)
        v = tuple(a*p for a,p in zip(v, primes))


def identity(zero_oracle, n, s, t):
    return all(zero_oracle(x) for x in points(n, s, t))


def evaluate(terms, x, center):
    total = 0
    for powers, coeff in terms:
        for v, e, a in zip(x, powers, center):
            coeff *= (v+a)**e
        total += coeff
    return total


def expanded(terms, center):
    out = {}
    for powers, coeff in terms:
        for v in product(*(range(e+1) for e in powers)):
            c = coeff
            for e, k, a in zip(powers, v, center):
                c *= comb(e,k) * a**(e-k)
            out[v] = out.get(v, 0) + c
    return {v:c for v,c in out.items() if c}


def checks():
    # X=Y on the first ray, so a single line is not a hitting set.
    assert not identity(lambda x: x[0] == x[1], 2, 1, 1)
    assert identity(lambda x: (x[0]+2)**2 == x[0]**2+4*x[0]+4, 1, 1, 3)
    assert not identity(lambda x: (x[0]+2)**2 == x[0]**2+4*x[0]+5, 1, 1, 3)
    # Points really are independent of the exponent. A nonzero modular
    # evaluation is also a nonzero integer evaluation, not conversely.
    huge = (1<<257) + 21
    assert any((pow(x+7,huge,101)-pow(x+8,huge,101))%101 for x, in points(1,1,1))
    rng = Random(417)
    for _ in range(70):
        n = rng.randint(1,3)
        a = tuple(rng.randint(-2,2) for _ in range(n))
        b = tuple(rng.randint(-2,2) for _ in range(n))
        c = tuple(ai-bi for ai,bi in zip(a,b))
        f = [(tuple(rng.randrange(3) for _ in range(n)),rng.choice([-2,-1,1,2]))
             for _ in range(rng.randint(1,3))]
        fc = expanded(f,c)
        if not fc:
            continue
        cutoff = rng.randrange(max(map(sum,fc)) + 1)
        # Cancel every degree above cutoff at a second, generally unknown origin.
        g = [(v,k) for v,k in fc.items() if sum(v)>cutoff]
        h = expanded(f,a)
        for v,k in expanded(g,b).items():
            h[v] = h.get(v,0)-k
        h = {v:k for v,k in h.items() if k}
        if not h:
            continue  # exact zero separately above, without an enormous oracle grid
        degree = max(map(sum,h))
        top = [(v,k) for v,k in h.items() if sum(v)==degree]
        s,t = len(f),max(1,len(g))
        assert len(top) <= s*(n*s*t+1)+t
        assert not identity(lambda x: evaluate(f,x,a)==evaluate(g,x,b),n,s,t)
    print(f'Python {platform.python_version()}: two-center oracle, cancellations, rays, and 258-bit exponent passed')


if __name__ == '__main__':
    checks()
