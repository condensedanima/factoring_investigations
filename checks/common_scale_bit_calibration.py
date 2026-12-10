"""One native bit on the common-scale short-log readout. Run this file for controls.

`candidate_pair` is blind. `next_parity` and `peel` take only their reported input;
no true exponent or unmasked Fourier word enters either decoder. The test source
at the bottom is an explicitly KNOWN-log quantum reference, not a blind sampler.
"""
from fractions import Fraction
from math import isqrt

from joint_short_log_construction import common_scale, read_record


def candidate_pair(work, A, B, H, T, rng):
    """A coupled pair of public laws: one correct for each possible d+c (mod 4)."""
    ys=tuple(work(rng.randrange(A),rng.randrange(B)) for _ in range(T))
    U=tuple(rng.randrange(A) for _ in range(T))
    common=(ys,common_scale(U,A),tuple((B//H)*u//A for u in U))
    bit=(U[0]//2)%2
    return ((*common,bit),(*common,bit^(U[0]%2)))


def next_parity(z,bins,one_bit,A,B,H,parity):
    """Decode bit 1 of d from the reported orbit, bins and bit 1 of first J."""
    from fpylll import IntegerMatrix, LLL
    if z[0]!=1:  # first J even or the no-odd case; common_scale preserves parity
        return None
    # A list with no odd entries remains even after normalization, never z[0]=1.
    T=len(z); S=A//B*H
    rows=[list(z)]+[[A*int(j==i) for j in range(T)] for i in range(1,T)]
    mat=IntegerMatrix.from_matrix(rows)
    LLL.reduction(mat,delta=0.99,eta=0.501,method='proved')
    basis=[tuple(int(x) for x in mat[i]) for i in range(T)]
    def dot(a,b): return sum(x*y for x,y in zip(a,b))
    ortho=[]; norms=[]
    for row in basis:
        v=list(row)
        for o,oo in zip(ortho,norms):
            mu=Fraction(dot(row,o),oo)
            v=[vi-mu*oi for vi,oi in zip(v,o)]
        ortho.append(v); norms.append(dot(v,v))
    # Nearest-plane on twice the target to keep the actual residual integral.
    residual=[S*(2*b+1) for b in bins]
    value0=0
    for row,o,oo in reversed(list(zip(basis,ortho,norms))):
        v=Fraction(dot(residual,o),2*oo)+Fraction(1,2)
        coeff=v.numerator//v.denominator
        value0+=coeff*row[0]
        residual=[vi-2*coeff*ri for vi,ri in zip(residual,row)]
    h=value0%A
    if not h%2 or any((h*j%A)//S!=b for j,b in zip(z,bins)):
        return None
    pivot4=1+2*one_bit
    w4=h*pivot4%4  # every odd residue is its own inverse mod 4
    return ((w4-(1-parity))%4)//2


def peel(power,mul,g,x,M,B,H,T,parity,batch,attempts):
    """One call to `batch(g,x,A,B,H,T,known_parity)` supplies one augmented record.

    `batch` must draw independently on the current input for the theorem. `attempts`
    fixes the number per digit; the proof note gives a sufficient high-confidence value.
    Group members use only `power(element,n)` (signed n) and `mul`.
    """
    nbits=M.bit_length()-1
    if M!=(1<<nbits) or nbits<1:
        raise ValueError('dyadic exponent bound >=2 required')
    partial=parity
    for level in range(nbits-1):
        A=(M>>level)*B
        balance=0
        for _ in range(attempts):
            _,z,bins,raw_bit=batch(g,x,A,B,H,T,parity)
            bit=next_parity(z,bins,raw_bit,A,B,H,parity)
            if bit is not None:
                balance+=1 if bit else -1
        if balance==0:
            return None
        x=mul(x,power(g,-parity));g=power(g,2)
        parity=int(balance>0)
        partial |= parity<<(level+1)
    return partial


def gap_split(N,d):
    if d is None or d<0:
        return None
    c=isqrt(N+d*d)
    if c*c!=N+d*d or c-d<=1:
        return None
    return c-d,c+d


def _checks():
    import math,platform,random
    from fpylll import __version__ as fv
    from short_log_line_sampler import sample_word
    p,q=6*3**64+1,177*2**100+1
    N=p*q;g=7;d=(p+q-2)//2;x=pow(g,(N-1)//2,N)
    M=1<<d.bit_length();B=1<<52;H=1<<16;T=7;A=M*B
    assert all(pow(g,s-1,s)==1 and math.gcd(pow(g,(s-1)//ell,s)-1,s)==1 and (s-1)%pp==0 and pp**2>s for s,ell,pp in [(p,3,3**64),(q,2,2**100)])
    assert 3**64*2**100>=A+B*d and pow(g,d,N)==x
    rng=random.Random(42003)
    # Both samplers use just the public forward work function. At an odd pivot,
    # reversing the single raw bit must reverse the decoded bit of the exponent.
    both=odd=0
    for _ in range(25):
        r1,r3=candidate_pair(lambda a,b:pow(g,a,N)*pow(x,b,N)%N,A,B,H,T,rng)
        assert r1[:3]==r3[:3]
        if r1[1][0]%2:
            assert r1[1][0]==1 and r1[3]!=r3[3]
            decoded=[next_parity(r[1],r[2],r[3],A,B,H,d%2) for r in (r1,r3)]
            assert decoded==[0,1]
            odd+=1
        else:
            assert r1[3]==r3[3] and next_parity(r1[1],r1[2],r1[3],A,B,H,d%2) is None
        both+=1
    # Actual raised group instances: g is squared each round, x is corrected by
    # the recovered low digit, even when the order of g has a large power of 2.
    # For fast verification only, condition the reference on first J odd (the
    # decoder discards even first J anyway). The theorem charges these erasures.
    def native(gg,xx,AA,B,H,T,parity):
        level=M.bit_length()-(AA//B).bit_length(); known=d>>level
        assert pow(gg,known,N)==xx and parity==known%2
        shots=[sample_word(N,gg,xx,AA,B,known,rng,eps=Fraction(1,1<<45)) for _ in range(T)]
        while not shots[0][1]%2:
            shots[0]=sample_word(N,gg,xx,AA,B,known,rng,eps=Fraction(1,1<<45))
        ys,js,ks=zip(*shots)
        return (*read_record(ys,js,ks,AA,B,H,parity),(js[0]//2)%2)
    recovered=peel(lambda e,k:pow(e,k,N),lambda a,b:a*b%N,g,x,M,B,H,T,d%2,native,1)
    assert recovered==d
    mid=recovered+1; gap=isqrt(mid*mid-N)
    assert (mid-gap,mid+gap)==(p,q)
    assert gap_split(N,gap)==(p,q) and gap_split(N,gap+1) is None
    assert next_parity((2,0),(0,0),1,32,8,2,0) is None
    print(f'Python {platform.python_version()}, fpylll {fv}; candidate pairs {both}, complementary odd pivots {odd}; {M.bit_length()-2} calibrated native digits, {N.bit_length()}-bit factorization verified (known-log reference).')


if __name__=='__main__':
    _checks()
