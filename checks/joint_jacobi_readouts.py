"""CPython 3.14, standard library. Run: python3 checks/joint_jacobi_readouts.py.

Expected: an affine relation with negative offset; mixed square-class profiles
split 187; the generic projection detects a planted cubic coordinate; all
nontrivial local and CRT Fourier biases in the final example agree exactly.
The CRT planting constructs a hostile fixture, not a general choice of features.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod


class Factor(Exception):
    pass


def norm(f, n):
    a = [v % n for v in f]
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def inverse(v, n):
    d = gcd(v, n)
    if d != 1:
        assert 1 < d < n
        raise Factor(d)
    return pow(v, -1, n)


def monic(f, n):
    if not f:
        return ()
    c = inverse(f[-1], n)
    return norm((c * v for v in f), n)


def mul(f, g, n):
    ans = [0] * (len(f) + len(g))
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            ans[i + j] += x * y
    return norm(ans, n)


def divrem(f, g, n):
    c = inverse(g[-1], n)
    q = [0] * max(0, len(f) - len(g) + 1)
    while f and len(f) >= len(g):
        j = len(f) - len(g)
        q[j] = f[-1] * c % n
        a = list(f)
        for i, x in enumerate(g):
            a[j + i] -= q[j] * x
        f = norm(a, n)
    return tuple(q), f


def quotient(f, g, n):
    q, r = divrem(f, g, n)
    assert not r
    return q


def pgcd(f, g, n):
    while g:
        f, g = g, divrem(f, g, n)[1]
    return monic(f, n)


def parity_rows(polys, n):
    # Extract squarefree strata. Each member is (monic stratum, bit mask of
    # features in which its divisors have odd multiplicity). Only the latter
    # strata are needed, but all input Euclidean pivots are actually tested.
    blocks = []
    for i, raw in enumerate(polys):
        f = monic(norm(raw, n), n)
        assert f, 'fixture uses nonzero polynomials'
        d = pgcd(f, norm((j * f[j] for j in range(1, len(f))), n), n)
        w = quotient(f, d, n)
        e = 1
        while w != (1,):
            h = pgcd(w, d, n)
            v = quotient(w, h, n)
            if e % 2 and v != (1,):
                blocks.append((v, 1 << i))
            w, d, e = h, quotient(d, h, n), e + 1
        assert d == (1,)
    while True:
        for j, (a, v) in enumerate(blocks):
            for k in range(j):
                b, u = blocks[k]
                h = pgcd(a, b, n)
                if h == (1,):
                    continue
                blocks.pop(j)
                blocks.pop(k)
                blocks.extend((t, m) for t, m in ((h, v ^ u),
                              (quotient(a, h, n), v), (quotient(b, h, n), u))
                              if t != (1,) and m)
                break
            else:
                continue
            break
        else:
            return [m for _, m in blocks]


def kernel(rows, k):
    return {v for v in range(1 << k) if all((v & m).bit_count() % 2 == 0 for m in rows)}


def crt(a, b, p, q):
    return (a + p * ((b - a) * pow(p, -1, q) % q)) % (p*q)


def label(x, p):
    v = pow(x % p, (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def planted_cubic_reading():
    # Simultaneously present the period algebra of conductor 91 at 11 and 17
    # by f=T^3-T^2-30T-27 (unit discriminant at both). At 11 the first
    # evaluation x -> x(3) is a component. At 17 take the scalar coefficient.
    p, q, n = 11, 17, 187
    f = (-27, -30, -1, 1)
    assert [i for i in range(p) if not sum(c*i**j for j,c in enumerate(f)) % p] == [3, 4, 5]
    assert all(sum(c*i**j for j,c in enumerate(f)) % q for i in range(q))
    ell = tuple(crt(a,b,p,q) for a,b in zip((1,3,9),(1,0,0)))
    # w(T)=1+T*theta; applying ell to w(T)^2 gives a square over F_11
    # and the constant 1 over F_17. The mismatched pivot yields a divisor.
    P = (ell[0], 2*ell[1], ell[2])
    try:
        parity_rows([P], n)
    except Factor as hit:
        assert hit.args == (17,)
    else:
        raise AssertionError('expected a factor')
    # Same degree at both primes. For w(T)=theta+T*(1+theta^2),
    # its squared scalar coefficient is 54T+28T^2, by the cubic equation.
    Q = tuple(crt(v, c, p, q) for v,c in zip((9,60,100),(0,54,28)))
    assert len(norm(Q,p)) == len(norm(Q,q)) == 3
    assert kernel(parity_rows([Q],p),1) == {0,1}
    assert kernel(parity_rows([Q],q),1) == {0}
    try:
        parity_rows([Q],n)
    except Factor as hit:
        assert hit.args == (11,)
    else:
        raise AssertionError('equal degrees concealed unequal square multiplicity')


def main():
    p,q = 11,17
    n = p*q
    a,b=(0,1),(1,1)
    c = crt(2,1,p,q)  # nonsquare at p, square at q
    ab = tuple(c*x % n for x in mul(a,b,n))
    polys=[a,b,ab,mul(a,a,n),(c,)]
    assert kernel(parity_rows(polys,n),5) == {v for v in range(32) if (v&7) in (0,7)}
    # Local and CRT sign laws, including two constant affine offsets.
    def word(x,r):
        vals=[sum(c*x**j for j,c in enumerate(f)) for f in polys]
        return tuple(label(y,r) for y in vals)
    local=[]
    for r in (p,q):
        local.append(Counter(w for x in range(r) if 0 not in (w:=word(x,r))))
    both=Counter()
    for x in range(n):
        w=tuple(a*b for a,b in zip(word(x,p),word(x,q)))
        if 0 not in w:
            both[w]+=1
    assert all(w[2] == -w[0]*w[1] and w[3:] == (1,-1) for w in both)
    def moment(law, mask):
        return Fraction(sum(count*prod(v for j,v in enumerate(w) if mask>>j&1)
                            for w,count in law.items()),sum(law.values()))
    for m in range(32):
        assert moment(both,m) == moment(local[0],m)*moment(local[1],m)
    planted_cubic_reading()
    print('Affine offsets and 32 CRT Fourier products exact; cubic coefficient gcds: 17 and 11.')


if __name__ == '__main__':
    main()
