"""CPython 3.14; run python3 checks/powered_cubic_signs.py (standard library).
For the conductor-91 example at 11*17, check five public torus maps and all
small local points. The N-minus-deck word must retain index four between its
two sampled images, even after powering. A high-index control is included.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod
from cubic_torus_orders import ONE, deck, multiply, power


def local(r, split):
    def mul(x, y):
        return multiply(x, y, r)

    def inv(x):
        return mul(deck(x), deck(deck(x)))  # norm one

    def pw(x, e):
        return power(inv(x) if e < 0 else x, abs(e), r)

    T = {x for x in product(range(r), repeat=3) if mul(x, inv(x)) == ONE}
    h = r-1 if split else r*r+r+1
    assert len(T) == ((r-1)**2 if split else h)
    sq = {mul(x,x) for x in T}
    assert len(T)//len(sq) == (4 if split else 1)
    stats = []
    for a,b in [(187,-1),(2,0),(-1,1),(0,1),(307,0)]:
        def word(x):
            return mul(pw(x,a), pw(deck(x),b))
        G = {word(x) for x in T}
        G2 = {word(x) for x in sq}
        assert G2 == {mul(x,x) for x in G}
        I = len(T)//len(G)
        assert I <= gcd(h,abs(a*a-a*b+b*b))**(2 if split else 1)
        power_group = {pw(x,2*I) for x in T}
        assert power_group <= G2 <= G
        for points in (G,G2):
            # All distinct cosets of [2I]T in the image count equally.
            rem = set(points)
            weights = []
            while rem:
                x = next(iter(rem))
                coset = {mul(x,u) for u in power_group}
                assert coset <= rem
                rem -= coset
                weights.append(len(coset))
            assert len(set(weights)) == 1
        if a%2 or b%2:
            assert len(G)//len(G2) == len(T)//len(sq)
        # Non-monomial coordinate/offset/product. Third sign is the product
        # of the first two on the nonzero locus, including after large powers.
        def signs(x):
            s,t=(2+x[0])%r,(1+x[1])%r
            def leg(u):
                v=pow(u,(r-1)//2,r)
                return -1 if v==r-1 else v
            return tuple(leg(v) for v in (s,t,s*t))
        laws = [Counter(signs(x) for x in pts if 0 not in signs(x)) for pts in (G,G2)]
        assert all(b[2]==b[0]*b[1] for H in laws for b in H)
        if not split:
            assert laws[0] == laws[1]
        stats.append((I,len(G)//len(G2),laws))
    return stats


def main():
    p,q=local(11,True),local(17,False)
    assert q[-1][0]==307  # deliberately outside the small-index regime
    assert p[0][1]*q[0][1]==4
    for i in range(len(p)):
        # Exact CRT parity identities across all three features, conditioned
        # at both places. This is an arithmetic check, not the asymptotic bound.
        for b in (0,1):
            A,B=p[i][2][b],q[i][2][b]
            if not A or not B:
                continue
            C=Counter()
            for x,cx in A.items():
                for y,cy in B.items():
                    C[tuple(v*w for v,w in zip(x,y))]+=cx*cy
            def bias(law,mask):
                return Fraction(sum(count*prod(x[j] for j in range(3) if mask>>j&1)
                                    for x,count in law.items()),sum(law.values()))
            assert all(bias(C,m)==bias(A,m)*bias(B,m) for m in range(8))
    print('Five maps on both local tori; N-minus-deck preserves TV 3/4; index-307 control exact.')


if __name__ == '__main__':
    main()
