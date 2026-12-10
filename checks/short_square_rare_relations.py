"""Run: python3 checks/short_square_rare_relations.py (CPython 3.14, stdlib).
Fixed moduli 77, 245, 1155 and 1009*1013. Expected: reduced-class and
square-coset counts, rational dependencies and batch smooth tests passed.
Finite exact identities; this does not measure the asymptotic rates.
"""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, prod


def primes(n):
    return [j for j in range(2, n + 1) if all(j % d for d in range(2, isqrt(j) + 1))]


def factors(n):
    f = Counter()
    d = 2
    while d*d <= n:
        while n % d == 0:
            f[d] += 1
            n //= d
        d += 1
    if n > 1:
        f[n] += 1
    return f


def sign(a, p):
    j = pow(a % p, (p-1)//2, p)
    return -1 if j == p-1 else j


def forms_and_genus(n,k):
    d = -k*n
    assert d % 4 == 1
    ps = list(factors(n))
    for a in range(1, isqrt(n)+1, 2):
        if gcd(a,k*n) != 1:
            continue
        # b in (-a,a]; the non-leading sides of the reduced inequalities are strict.
        forms = [b for b in range(1-a,a+1) if (b*b-d) % (4*a) == 0]
        assert all((b*b-d)//(4*a)>a and gcd(a,gcd(b,(b*b-d)//(4*a)))==1 for b in forms)
        assert len(forms) == prod(1+sign(d,r) for r in factors(a))
        roots = [w for w in range(n) if w*w % n == a]
        assert len(roots) == (2**len(ps) if all(sign(a,p)==1 for p in ps) else 0)
    return 2**len(ps)


def check():
    for n,k,g in [(77,19,4),(245,11,4),(1155,13,16)]:
        assert forms_and_genus(n,k)==g
    n=1009*1013
    k=7
    H=isqrt(n)
    ps=list(factors(n))
    blocks=defaultdict(list)
    for m in range(1,isqrt(H)+1,2):
        if gcd(m,k*n)==1 and all(sign(-k*n,r)==1 for r in factors(m)):
            blocks[tuple(sign(m,p) for p in ps)].append(m)
    counts=Counter(a*b for block in blocks.values() for a in block for b in block)
    total=sum(map(len,blocks.values()))
    assert 4*sum(counts.values())>=total*total
    assert len(blocks)>1 and any(v>1 for v in counts.values())
    assert all(all(sign(a,p)==1 for p in ps) and c<=2**sum(factors(a).values()) for a,c in counts.items())
    # Two distinct rows whose product is an ordinary square.
    n=7*17
    def roots(a):
        return [x for x in range(n) if x*x % n==a]
    extracted=Counter(gcd(x*y*pow(4,-1,n)-1,n) for x,y in product(roots(2),roots(8)))
    assert extracted==Counter({1:4,7:4,17:4,n:4})
    # Two distinct odd labels in the actual square-root window.
    n=73*97
    assert isqrt(n)>=27
    first,second=roots(3),roots(27)
    assert len(first)==len(second)==4
    ratios=Counter(x*y*pow(9,-1,n)%n for x,y in product(first,second))
    assert ratios==Counter({x:4 for x in roots(1)})
    y=13
    packet=[1,9,25,27,3**8,17,17*3,13**3,11*7,2**6*23]
    multiple=prod(primes(y))**max(packet).bit_length()
    assert [a for a in packet if multiple%a==0]==[1,9,25,27,3**8,13**3,11*7]
    print('Reduced-class and square-coset counts, rational dependencies and batch smooth tests passed')


if __name__=='__main__':
    check()
