"""Even native logarithm, quartic norm, and N-only trace splitter (Python 3, stdlib).
Default: exact small-prime controls.  --panel: first eight unfiltered 23-bit
prime pairs from SystemRandom; prints every success/miss and the splitter seed.
--split N [seed]: replay one trial budget (B=4096, 48 raw charts).
--digit N [seed]: numeric joint eighth-power certificate when (2/N)=-1.
"""
from itertools import combinations, product
from math import gcd, isqrt
from platform import python_version
from random import Random, SystemRandom
from sys import argv

from paired_torus_gap import hilbert, jac, leg, mul, norm, power


def sign4(n):
    return 1 if n % 4 == 1 else -1


def chebyshev(s, k, n):
    """Trace of the kth power from the trace of a norm-one element."""
    a, b = 2, s
    for bit in bin(k)[2:]:
        c = (a*b-s) % n
        if bit == '0':
            a, b = (a*a-2) % n, c
        else:
            a, b = c, (b*b-2) % n
    return a


def odd_prime_powers(bound):
    primes = bytearray(b'\1') * (bound+1)
    for p in range(2, isqrt(bound)+1):
        if primes[p]:
            primes[p*p::p] = bytes((bound-p*p)//p+1)
    result = []
    for p in range(3, bound+1, 2):
        if primes[p]:
            k = p
            while k <= bound//p:
                k *= p
            result.append(k)
    return result


def split(n, powers, trials, rng):
    """Only n, an exponent schedule, a raw-chart budget and fresh coins enter."""
    for small in (2, 3):
        if n > small and n % small == 0:
            return small, 'small'
    required = -sign4(n)
    for _ in range(trials):
        d1 = rng.randrange(n)
        d2 = (-1-d1) % n
        g = gcd(d1*d2, n)
        if 1 < g < n:
            return g, 'chart-gcd'
        if g != 1 or jac(d1,n) != required or jac(d2,n) != required:
            continue
        delta = -d2*pow(d1,-1,n) % n
        while True:
            w = rng.randrange(n), rng.randrange(n)
            g = gcd(norm(w,delta), n)
            if g == 1:
                break
            if g < n:
                return g, 'norm-gcd'
        a, b = mul((1,1), hilbert(w,delta,n), delta, n)
        s = -2*(d1*a*a-d2*b*b) % n
        for k in powers:
            s = chebyshev(s,k,n)
        for v in (s-2,s+2):
            g = gcd(v,n)
            if 1 < g < n:
                return g, 'trace'
    return None, 'miss'


def prime(v):
    return v >= 2 and (v == 2 or v % 2 and all(v % d for d in range(3,isqrt(v)+1,2)))


def residue_check(n, k):
    h, t = 1 << (k+1), sign4(n)
    return {jac(-2,x)*((n*pow(x,-1,h) % h-t*x)//2) % (h//2)
            for x in range(1,h,2)}


def joint_witness(n, seed):
    if jac(2,n) != -1:
        raise ValueError('the marked eighth-power certificate requires (2/N)=-1')
    rng = Random(seed)
    e, d1 = (n-sign4(n))//2, -2
    while True:
        z = rng.randrange(n), rng.randrange(n)
        h = norm(z,d1) % n
        if jac(h,n) == 1:
            break
    d2 = d1*h % n
    while True:
        z2 = rng.randrange(n), rng.randrange(n)
        if gcd(norm(z2,d2),n) == 1:
            break
    b = e % 8
    assert residue_check(n,3) == {b}
    w1, v2 = hilbert(z,d1,n), hilbert(z2,d2,n)
    w2 = mul(v2,v2,d2,n)
    out = []
    for disc,w,x,y in ((d1,w1,power(w1,e,d1,n),power(w1,(e-b)//8,d1,n)),
                       (d2,w2,power(w2,-e,d2,n),power(v2,-(e+b)//4,d2,n))):
        assert norm(y,disc) % n == 1
        assert x == mul(power(w,b,disc,n),power(y,8,disc,n),disc,n)
        out.append((w,x,y))
    return b, d2, z, out


def controls():
    primes = [p for p in range(5,128,2) if prime(p)]
    for p,q in combinations(primes,2):
        n, t = p*q, sign4(p*q)
        u, e = (q-t*p)//2, (n-t)//2
        assert (u-e) % 4 == 0
        if jac(2,n) == -1:
            assert (leg(-2,p)*u-e) % 8 == 0
        else:
            assert (u-e) % 8 == (4 if leg(2,p) == -1 else 0)
    for p,q in ((5,7),(5,13),(7,11),(11,13),(13,17)):
        n, t = p*q, sign4(p*q)
        e, u = (n-t)//2, (q-t*p)//2
        marks = [x for x in range(n) if jac(x,n) == jac(-1-x,n) == -t
                 and leg(x,p) == -leg(-1-x,p)]
        assert 8*len(marks) == (p-2+sign4(p))*(q-2+sign4(q))
        for pos,neg in ((p,q),(q,p)):
            bad = [x for x in range(n) if jac(x,n) == jac(-1-x,n) == -t
                   and leg(x,pos) == leg(-1-x,pos) == sign4(pos)]
            assert 16*len(bad) == (pos-4-sign4(pos))*(neg-sign4(neg))
            if not bad:
                continue
            x = bad[0]
            for r in (pos,neg):
                h = r-sign4(r)
                ss = [-2*(x*a*a+(1+x)*b*b) % r for a,b in product(range(r),repeat=2)
                      if (x*a*a-(1+x)*b*b+1) % r == 0]
                assert len(ss) == h
                for k in (1,3,5,15):
                    hits = sum(chebyshev(s,k,r) in (2,r-2) for s in ss)
                    assert hits == (4*gcd(k,h) if r == pos else 0)
        d1, d2 = marks[0], -1-marks[0]
        d = leg(d1,p)*u
        for r in (p,q):
            h = r + sign4(r)
            o = h//2
            expected_sign = leg(-d1,r)
            points = [(a,b) for a,b in product(range(r),repeat=2)
                      if (d1*a*a+d2*b*b+1) % r == 0]
            assert len(points) == h
            delta = -d2 * pow(d1,-1,r) % r
            ss = []
            for a,b in points:
                root = (d1*a*a-d2*b*b) % r
                s = -2*root % r
                assert (root*root - (1-4*d1*d2*a*a*b*b)) % r == 0
                assert s == 2*hilbert((a,b),delta,r)[0] % r
                ss.append(s)
            for k in (1,3,5,15,105):
                vals = [chebyshev(s,k,r) for s in ss]
                assert vals.count(2*expected_sign % r) == 2*gcd(k,o)
                assert -2*expected_sign % r not in vals
            for disc, exponent in ((d1,e),(d2,-e)):
                size = r-leg(disc,r)
                group = [(a,b) for a,b in product(range(r),repeat=2)
                         if norm((a,b),disc) % r == 1]
                for w in group:
                    correction = power(w,(exponent-d)//2,disc,r)
                    assert correction == (power(w,size//2,disc,r) if size % 4 == 0 else (1,0))
    for p,q in ((5,7),(11,17)):
        n, e = p*q, (p*q-sign4(p*q))//2
        for seed in range(64):
            b,d2,_,rows = joint_witness(n,seed)
            if leg(-2,p) == -leg(d2,p):
                break
        else:
            raise AssertionError('no good finite-control chart')
        r = p if leg(2,p) == 1 else q
        w = tuple(c % r for c in rows[0][0])
        eighths = {power(z,8,-2,r) for z in product(range(r),repeat=2) if norm(z,-2) % r == 1}
        assert [j for j in range(8) if power(w,e-j,-2,r) in eighths] == [b]
    print(f'Python {python_version()}: signed digit, halving correction, quartic roots, mark counts and exact trace-hit counts OK')


def random_prime(rng, bits=23):
    while True:
        p = rng.randrange((1 << (bits-1))+1,1 << bits,2)
        if prime(p):
            return p


def run(n, seed):
    g, how = split(n, odd_prime_powers(4096), 48, Random(seed))
    if g is not None:
        assert 1 < g < n and n % g == 0
    print(f'N={n} seed={seed} {how}:', f'{g} * {n//g}' if g else 'no factor')


if __name__ == '__main__':
    if len(argv) == 1:
        controls()
    elif argv[1] == '--panel':
        rng = SystemRandom()
        for _ in range(8):
            p, q = random_prime(rng), random_prime(rng)
            while q == p:
                q = random_prime(rng)
            run(p*q,rng.getrandbits(64))
    elif argv[1] == '--digit':
        n = int(argv[2])
        print('admissible residues mod 8 and mod 16:', sorted(residue_check(n,3)), sorted(residue_check(n,4)))
        print('b, D2, z, [(G,X,R), ...] =', joint_witness(n, int(argv[3]) if len(argv) > 3 else 0))
    elif argv[1] == '--split':
        run(int(argv[2]),int(argv[3]) if len(argv) > 3 else SystemRandom().getrandbits(64))
    else:
        raise SystemExit(__doc__)
