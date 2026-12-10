"""Independent bounded conic search for a proper divisor of an odd semiprime.

Run: python3 checks/bounded_reciprocal_conic.py
CLI: python3 checks/bounded_reciprocal_conic.py N B
Python >=3.8, standard library. The search takes only N and B, not the prime
factors or a square root. Its finite box is exhaustive, not a global conic
solver. Default controls include the 9883801 independent-root fixture and
new SHA-256-derived balanced prime pairs. Fixture primality is by trial
only on the separate small prime candidates, never on the input product.
"""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt
from platform import python_version
import sys


@lru_cache(maxsize=1)
def box(bound):
    return [(s, s*s, [(y, y*y) for y in range(3*bound+1) if gcd(s,y) == 1])
            for s in range(1, bound+1)]


def conic(n, value, bound):
    """x^2 = N y^2 + value s^2; no transported root or orientation here."""
    squares = {0, 1, 4, 9, 16, 17, 25, 33, 36, 41, 49, 57}  # squares mod 64
    for s, ss, ys in box(bound):
        add = value*ss
        for y, yy in ys:
            t = n*yy + add
            if t < 0 or t % 64 not in squares:
                continue
            x = isqrt(t)
            if x*x == t:
                yield x,y,s


def search(n, bound, shifts=2):
    """Return witness and counts. Ignore nonunit preprocessing hits on purpose."""
    if n < 3 or n % 2 == 0 or isqrt(n)**2 == n or bound < 1 or shifts < 1:
        raise ValueError('expected odd nonsquare N and positive bounds')
    start = isqrt(n)+2
    start += start % 2
    counts = Counter()
    answer = None
    for m in range(start, start+2*shifts, 2):
        a, mp = m*m-n, m+2
        c = mp*mp-n
        if gcd(m*mp, n) != 1:
            continue
        for r in range(1, bound+1):
            u, rem = divmod(a,r)
            if rem or gcd(u,r) != 1 or gcd(r,n) != 1:
                continue
            k = (-2*m*pow(u,-1,r)) % r if r > 1 else 0
            h = (m+k*u+a//2) % a - a//2
            k = (h-m)//u
            b,rem = divmod(h*h-n,a)
            assert not rem
            if gcd(b*h,n) != 1:
                continue
            value = b*c
            # Compare only *after* constructing each solution from (n,value).
            old = (h*mp*pow(m,-1,n)) % n
            planted = False
            counts['branches'] += 1
            for x,y,s in conic(n,value,bound):
                if gcd(s,n) != 1:
                    continue
                root = x*pow(s,-1,n) % n
                assert root*root % n == value % n
                counts['solutions'] += 1
                if root == old or root == -old % n:
                    planted = True
                    continue
                f = gcd(root-old,n)
                assert 1 < f < n and n % f == 0
                if answer is None:
                    answer = dict(factor=f, m=m, r=r, h=h, value=value, x=x, y=y, s=s)
            # (k*(a+2*m)+r*mp, 2*k-r, r) is a transported solution;
            # after primitive normalization its signs do not matter in this box.
            assert abs(2*k-r) <= 3*r and planted
    return answer, counts


def fixture_prime(bits, index, side):
    tag = f'bounded reciprocal conic / {bits} / {index} / {side}'.encode()
    x = (1 << (bits-1)) + int.from_bytes(sha256(tag).digest(),'big') % (1 << (bits-1))
    x |= 1
    while any(x % d == 0 for d in range(3,isqrt(x)+1,2)):
        x += 2
    return x


def controls():
    for n in (9_883_801,11_706_151):
        answer,counts = search(n,32)
        if n == 9_883_801:
            assert answer and n % answer['factor'] == 0
            assert (11849,1,25) in conic(n,8*26103,32)
        print(f'fixed N={n}: witness={answer}, {dict(counts)}')
    for bits in (12,20,28):
        hits = total = branches = solutions = 0
        for i in range(16):
            p,q = fixture_prime(bits,i,0), fixture_prime(bits,i,1)
            if p == q:
                continue
            assert p.bit_length() == q.bit_length() == bits
            answer, counts = search(p*q,32)
            if answer is not None:
                assert answer['factor'] in (p,q)
                hits += 1
            total += 1; branches += counts['branches']; solutions += counts['solutions']
        print(f'{bits}-bit factors: {hits}/{total} split, {branches} branches, '
              f'{solutions} primitive solutions, B=32, two shifts')


if __name__ == '__main__':
    print('Python', python_version())
    if len(sys.argv) == 1:
        controls()
    else:
        witness, counts = search(int(sys.argv[1]),int(sys.argv[2]))
        print(witness,dict(counts))
