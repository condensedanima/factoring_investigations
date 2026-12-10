"""Run python3 checks/shor_informative_coin.py. Fixed modular inputs below, seed 731.
Standard library, version printed. Expect all QFT, clock, path and decoder checks to pass.
The reference coin is constructed by a small direct QFT, not a fast unknown-order oracle.
"""
from cmath import exp
from collections import defaultdict
from math import cos, gcd, pi
from random import Random
from sys import version


def order(b, n):
    w = b % n
    r = 1
    while w != 1:
        w = w*b % n
        r += 1
    return r


def entry(n, a):
    b = pow(a, 1 << n.bit_length(), n)
    r = order(b, n)
    if r == 1:
        return b, 1, 1, 1
    h = 1 << (r.bit_length()-1)
    return (b, r, 1, h) if 2*r <= 3*h else (b, r, 3, 4*h)


def control(n, a):
    b, r, s, h = entry(n, a)
    if r == 1:
        assert b == 1
        return None
    q, R = 2*h, s*r
    assert h < R and 2*R <= 3*h
    orbit = [(pow(b, u//s, n), u % s) for u in range(q)]
    buckets = defaultdict(list)
    for u, key in enumerate(orbit):
        buckets[key].append(u)
    assert len(buckets) == R
    roots = [exp(2j*pi*j/q) for j in range(q)]
    probs = [sum(abs(sum(roots[(u*y) % q] for u in us))**2 for us in buckets.values()) / q**2 for y in range(q)]
    coin = [h*(probs[x]-probs[x+h]) for x in range(h)]
    alpha = 1-R/q
    assert max(abs(probs[x]+probs[x+h]-1/h) for x in range(h)) < 1e-12
    fair_tv = sum(abs(p-1/q) for p in probs)/2
    assert abs(fair_tv-2*alpha*(1+roots[1].real)/(q*roots[1].imag)) < 1e-12 and fair_tv < 1/pi
    assert max(abs(v-2*alpha*cos(2*pi*R*x/q)) for x, v in enumerate(coin)) < 1e-12
    gaps = [u-v for u in range(0, q, 2) for v in range(1, q, 2) if orbit[u] == orbit[v]]
    assert len(gaps) == q-R and all(abs(t) == R for t in gaps)
    for x, y in enumerate(coin):
        assert abs(sum(cos(2*pi*t*x/q) for t in gaps)/h - y) < 1e-12
    for k in range(1, q, 2):
        excess = sum(v*cos(2*pi*k*x/q) for x, v in enumerate(coin))/(2*h)
        assert abs(excess-(alpha/2 if k in (R, q-R) else 0)) < 1e-12
    assert abs(sum(v*v for v in coin)/(2*h)-alpha**2) < 1e-12
    return b, r, s, h, coin


def learn_from_pairs(n, b, s, h, coin):
    q = 2*h
    rng = Random(731)
    def noisy(y):
        sign = 1 if 2*rng.random() < 1+coin[y % h] else -1
        return -sign if y >= h else sign
    live = [0]
    m = 1
    while m < q:
        children = [j for c in live for j in (c, c+m)]
        m *= 2
        live = []
        for c in children:
            phase = [cos(2*pi*c*j/m) for j in range(m)]
            total = 0.
            for _ in range(12000):
                y, j = rng.randrange(q), rng.randrange(m)
                total += noisy(y)*noisy((y+j*(q//m)) % q)*phase[j]
            if total/12000 >= .04:
                live.append(c)
    return [k//s for k in live if k > 0 and k % s == 0 and pow(b, k//s, n) == 1]


if __name__ == '__main__':
    print('Python', version.split()[0])
    for n, a in ((15, 2), (35, 2), (49, 3), (77, 2), (143, 2), (209, 3), (391, 3)):
        data = control(n, a)
        if data:
            b, r, s, h, coin = data
            print(f'N={n} a={a}: odd order {r}, clock {s}, H={h}, direct collision fraction {(2*h-s*r)}/{h*h}')
        else:
            print(f'N={n}: no odd part')
    b, r, s, h, coin = control(77, 2)
    assert s == 3 and r % 3 == 0
    recovered = learn_from_pairs(77, b, s, h, coin)
    assert r in recovered
    factors = {gcd(pow(2, r << j, 77)-1, 77) for j in range((77).bit_length()+1)} - {1, 77}
    assert factors == {7}
    print('paired queries to the direct-QFT reference:', recovered, '; verified factor', min(factors), '; ALL PASS')
