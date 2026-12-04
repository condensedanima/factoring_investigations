"""Finite census, not an asymptotic test: Python 3 with decimal logarithms (>=3.11).
Run python3 checks/friable_cover_census.py. Fixed inputs include prime and composite
moduli. Enumerate the entire smooth support, not just lifts on successful rows.
Expected invariants: smooth count >= covered classes; a mask pair is a true signed
rewriting; independent brute-force support check at m=77. Prints counts and version.
"""
from decimal import Decimal, ROUND_CEILING, localcontext
from math import gcd, isqrt
from sys import version


def schedule(m, digits):
    with localcontext() as ctx:
        ctx.prec = digits
        L = Decimal(m).ln()
        S = (L*L.ln()).sqrt()
        return tuple(int((S*v/10).exp().to_integral_value(rounding=ROUND_CEILING)) for v in (4,13))


def census(m):
    Y,H = schedule(m,60)
    assert (Y,H) == schedule(m,80)
    primes = [p for p in range(2,Y+1) if all(p%d for d in range(2,isqrt(p)+1))]
    assert all(m%p for p in primes)
    cap = m*H
    cover = {}
    count = 0

    def enumerate_words(i,x):
        nonlocal count
        if i == len(primes):
            count += 1
            cover.setdefault(x%m,x)
            return
        p = primes[i]
        while x <= cap:
            enumerate_words(i+1,x)
            x *= p

    enumerate_words(0,1)
    if m == 77:
        independent = set()
        for x in range(1,cap+1):
            n = x
            for p in primes:
                while n%p == 0:
                    n //= p
            if n == 1:
                independent.add(x%m)
        assert independent == cover.keys()
    units = sum(gcd(m,i)==1 for i in range(1,m))
    assert len(cover) <= min(count,units)
    Q = cap.bit_length()+1
    raw = sum(pow(b,Q,m) in cover for b in primes)
    Q2 = 2*cap.bit_length()+1
    power = [pow(b,Q2,m) for b in primes]
    # Evaluate the first ten positive integer units, a fixed deterministic proposal.
    small_masks = []
    s = 1
    while len(small_masks)<10:
        if gcd(m,s)==1:
            small_masks.append(s)
        s += 1
    masked = 0
    for a in power:
        for s in small_masks:
            if s in cover and s*a%m in cover:
                assert (a*cover[s]-cover[s*a%m])%m == 0
                masked += 1
                break
    return Y,H,count,len(cover),units,raw,masked,len(primes)


if __name__ == '__main__':
    print('Python',version.split()[0])
    print('m Y H smooth covered units direct_rows first_ten_mask_rows target_rows')
    for modulus in (77,1009,10007,101*103,251*257):
        print(modulus,*census(modulus))
