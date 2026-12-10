"""Pool crossed Gauss rows across twists, then try every rational-square dependence.

python3 checks/crossed_twist_batch.py [composite-N]
Python >=3.9, standard library. No auxiliary factoring or factoring of norm
values. The default fixed inputs check the two exact rational lifts at N and
the positive-square and proportional-label extraction criterion. Finite batch
success/failure does not give a complexity estimate for factoring.
"""
from math import gcd, isqrt, prod
from platform import python_version
import sys

from paired_ideal_coupling_dec05 import shortest
from selectable_reciprocal_rows import Factor, extract, setup


def joint(n):
    # A prefix fixes the multiplier and its Hensel roots; changing it can
    # change the quadratic field. Stop if a larger prefix does not fit.
    probes, lifts, twists = [], [], set()
    singles = pairs = 0
    for limit in range(isqrt(n.bit_length())+1):
        row = setup(n,seed_limit=limit)
        if isinstance(row,Factor):
            return row, None, (len(twists),len(probes),singles,pairs)
        if len(row.primes) != limit:
            break
        mu, croot = row.D//n, row.m+2
        twists.add(mu)
        S = prod(row.primes)
        d = row.r*S
        X = row.r*croot+row.k*(row.m*row.m+2*row.m+row.D)
        Y = row.r+2*row.k*(row.m+1)
        mod = row.M//S
        top = (1 << limit)-1
        words = dict.fromkeys((0,top,top//3,*(1 << j for j in range(limit))))
        for mask in words:
            x,y = shortest(row.M,row.slope(mask),row.D)
            e,rem = divmod(x*x-row.D*y*y,row.M)
            assert not rem and e
            g = gcd(e,n)
            if g != 1:
                assert g < n
                return Factor(g,'reduced norm'),None,(len(twists),len(probes),singles,pairs)
            w = x*row.zinv % n
            A,a_rem = divmod(x*X-row.D*y*Y,mod)
            B,b_rem = divmod(y*X-x*Y,mod)
            assert not a_rem and not b_rem and A*A-row.D*B*B == e*d*d
            assert A % n == d*w % n and w*w % n == e % n
            s = isqrt(abs(e))
            if e > 0 and s*s == e:
                singles += 1
                g = gcd(w-s,n)
                if 1 < g < n:
                    return Factor(g,'positive square'),None,(len(twists),len(probes)+1,singles,pairs)
            for (v,f),(nu,C,E,den) in zip(probes,lifts):
                if (e < 0) != (f < 0):
                    continue
                G = gcd(e,f)
                av,bv = abs(e)//G,abs(f)//G
                a,b = isqrt(av),isqrt(bv)
                if a*a != av or b*b != bv:
                    continue
                pairs += 1
                g = gcd(b*w-a*v,n)
                if 1 < g < n:
                    return Factor(g,'two scaled roots'),None,(len(twists),len(probes)+1,singles,pairs)
                # Validate the small-height implication when its literal
                # inequalities hold, not by assuming an asymptotic cutoff.
                d0 = d*den//gcd(d,den)
                left,right = b*A*(d0//d),a*C*(d0//den)
                if abs(left)+abs(right) < n:
                    assert abs(left) == abs(right)
                    assert mu*(b*B*(d0//d))**2 == nu*(a*E*(d0//den))**2
            probes.append((w,e))
            lifts.append((mu,A,B,d))
    # Includes dependencies with any number of entries, even if no pair and no
    # single square matched. No shared planted extra probes among the fields.
    factor,dim = extract(n,probes)
    return factor,dim,(len(twists),len(probes),singles,pairs)


def fixture_proth(start):
    # Proth's theorem: k odd, k<2^64, and a^((p-1)/2)=-1 mod p certify p.
    for k in range(start,1 << 64,2):
        p = (k << 64)+1
        if any(pow(a,(p-1)//2,p) == p-1 for a in (3,5,7,11)):
            return p
    raise AssertionError('fixture prime not found')


def controls():
    for u,v in ((127,107),(521,607)):
        p,q = (1 << max(u,v))-1,(1 << min(u,v))-1
        n = p*q
        factor,dim,stats = joint(n)
        count,words,singles,pairs = stats
        assert factor is not None and factor.value in (p,q) and factor.source == 'positive square'
        assert n % factor.value == 0 and (count,words,singles) == (1,1,1)
        # These inputs have an ordinary continued-fraction square witness.
        # With t a power of 2, gcd(A,B)=1; 2B*T²<A implies |A-B√n|<1/(2B).
        t = 1 << (abs(u-v)//2)
        A,B,T = p+t*t*q,2*t,t*t-1
        assert gcd(A,B) == 1 and A*A-n*B*B == T*T and 2*B*T*T < A
        assert 1 < gcd(A-T,n) < n
        print(f'{n.bit_length()}-bit Mersenne product: first crossed word returned a verified '
              f'{factor.value.bit_length()}-bit factor; ordinary continued-fraction witness present')
    p = fixture_proth((1 << 49)+12345)
    q = fixture_proth((1 << 49)+(1 << 46)+98765)
    assert p != q and p.bit_length() == q.bit_length()
    n = p*q
    factor,dim,stats = joint(n)
    count,words,singles,pairs = stats
    assert count >= 2 and words >= 3
    assert factor is None or factor.value in (p,q)
    print(f'{n.bit_length()}-bit Proth product: {count} multipliers, {words} words; '
          f'{singles} squares, {pairs} matching pairs, kernel dimension {dim}; factor={factor}')
    # Neither singles nor pairs can explain this factor: the three distinct
    # nonsquare classes multiply to a square with a mixed original-prime sign.
    for i in range(3):
        values = [(13,15),(10,23),(31,345)]
        assert extract(77,values[:i]+values[i+1:]) == (None,0)
    assert extract(77,values) == (Factor(11,'square relation'),1)
    print('Cleared rational lifts and the three-label-only factor control passed.')


if __name__ == '__main__':
    print('Python',python_version())
    if len(sys.argv) == 1:
        controls()
    else:
        print(joint(int(sys.argv[1])))
