"""python3 checks/cubic_surface_virtual_unit.py; Python 3, SymPy, fpylll.
Bounded N=145 cube pullback and N=10 direct surface fixture. The surviving
N=145 triple already has gcd(u,N)=5; it is not evidence of general factoring.
"""
from fractions import Fraction as F
from math import gcd, isqrt
from platform import python_version

import sympy
from pure_cubic_compact_split import cube, cube_fiber, norm, valuation_split


def eisen_mul(z, w):
    a,b=z; c,d=w
    return a*c-b*d, a*d+b*c-b*d


def en(z):
    a,b = z
    return a*a-a*b+b*b


def delta(n, h):
    a,b = eisen_mul(eisen_mul(h,h),h)
    return n-a,-b


def banks(n, h):
    out = []
    for _ in range(3):
        a,b=h
        out.append((en(h),b-2*a,1))
        h = -b,a-b
    return out


def surface(n, m, v, d, T, i, c, scalar, w, expected):
    h = (F(m,d),F(v,d))
    assert en(delta(n,h)) == T**3
    bs = banks(n,h)
    b = tuple(c*x for x in bs[i])
    assert b == tuple(scalar*x for x in cube(w,n))
    assert norm(b,n) == (c*T)**3
    # Consume only the integral bank and N for the projective-cube decoder.
    assert all(x.denominator == 1 for x in b)
    fiber = cube_fiber(tuple(map(int,b)),n)
    found = {valuation_split(r,n) for _,r in fiber}
    assert expected in found
    return bs


def run():
    hits = []
    for u in range(-70,71):
        for v in range(-10,11):
            for j in range(1,9):
                if not u or not v or gcd(u,v,j)!=1:
                    continue
                c,b,a = cube((u,v,j),145)
                t = 4*a*c-b*b
                if not a or t<=0 or t%3:
                    continue
                s = isqrt(t//3)
                if 3*s*s == t:
                    hits.append((u,v,j,a,b,c,s))
    assert hits == [(65,-1,7,67605,1375845,7090205,90155)]
    assert gcd(hits[0][0],145)==5
    bs = surface(145,-128569,18031,13521,F(1536796,13521),0,13521,F(1,5),(65,-1,7),5)
    roots = (10,13,15)
    wr = [tuple(sum(int(c*13521)*x**j for j,c in enumerate(b))%19 for x in roots) for b in bs]
    assert wr == [(13,0,10),(0,4,0),(0,4,0)]
    for b in bs:
        bn = norm(tuple(int(c*13521) for c in b),145)
        assert bn % 19**3 == 0 and bn % 19**4 != 0
    surface(10,137,10,57,F(127,57),1,57,F(1,4),(2,4,1),2)
    for n, m, v in ((55,2,1),(667,3,-1),(1189,5,2),(253,1,3)):
        from pure_cubic_compact_split import mul
        b0,b1,b2 = banks(n,(m,v))
        B = en(delta(n,(m,v)))
        assert mul(mul(b0,b1,n),b2,n)==(B,0,0) and all(norm(b,n)==B for b in (b0,b1,b2))
        def scale(k,b): return tuple(k*z for z in b)
        X = scale(9*m*(m-v),mul(b1,b2,n))
        ym = scale(27*m*m*(m-v),mul(b1,mul(b2,b2,n),n))
        yp = scale(27*m*(m-v)**2,mul(b2,mul(b1,b1,n),n))
        assert mul(ym,yp,n)==cube(X,n)
        assert tuple(a-b for a,b in zip(yp,ym))==(-27*m*v*(m-v)*B,0,0)
    print(f'Python {python_version()}, SymPy {sympy.__version__}; N=145 unique bounded triple (65,-1,7), '
          'pre-gcd 5; from bank alone 5; wrong rotations rejected at 19. N=10 bank gives 2. Four matched-pair identities passed.')


if __name__ == '__main__':
    run()
