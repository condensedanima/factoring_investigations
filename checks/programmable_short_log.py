"""Classical prime-masked two-register Fourier sampler; python3 checks/programmable_short_log.py --check.

No test, short logarithm, order or factor oracle. The universal preprocessing parameters
are complexity-theoretic. The finite controls isolate the alias/CRT branch as well as
exercising the normal small-clock path. Positive Fourier convention throughout.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, gcd
from random import Random

from mpmath.ctx_iv import MPIntervalContext


@dataclass(frozen=True)
class Params:
    degree: int
    probes: int
    Z: int


def prime_parameters(A, B, eps, tau):
    eps, tau = Q(eps), Q(tau)
    if not (0 < tau < 1 and 0 < eps < 1):
        raise ValueError('positive accuracy parameters below one required')
    gamma = tau**4 / 1000
    d = ceil(16 / gamma)
    m = 100 * (d + 1)**2 * (2 + (2*A).bit_length() + (2*B).bit_length() + ceil(8/eps).bit_length())
    # For this size Z, the Rosser--Schoenfeld pi bounds give more than sqrt(Z)
    # primes in [Z,2Z]; removing primes dividing the clock costs <=log2(clock).
    Z = (ceil(100*m*m/eps) + (2*A*B).bit_length())**2
    return Params(d, m, Z)


@lru_cache(1)
def _pari():
    from cypari2 import Pari
    return Pari()


def draw_prime(Z, rng, A=1):
    """Uniform on primes coprime to A in [Z,2Z]. PARI isprime, not ispseudoprime."""
    while True:
        p = rng.randrange(Z//2, Z) * 2 + 1
        if gcd(p, A) == 1 and _pari().isprime(p):
            return p


def draw_shift(tau, rng):
    n = ceil(64/Q(tau))
    return Q(rng.randrange(2*n+1)-n, n)


def _cast(c, x):
    if isinstance(x, Q):
        return c.mpf(x.numerator)/x.denominator
    return c.mpf(x)


def _phase(c, num, den):
    angle = c.pi * (2*(num % den)) / den
    return c.mpc(c.cos(angle), c.sin(angle))


def _char(c, t, B, left, right):
    """Sum of e_B(tk)/B on an ordinary half-open interval, using reduced arguments."""
    if left == right:
        return c.mpc(0)
    t %= B
    if t == 0:
        return c.mpc(c.mpf(right-left)/B)
    if right-left == B:
        return c.mpc(0)
    n = right-left
    ratio = c.sin(c.pi*((t*n) % (2*B))/B) / c.sin(c.pi*min(t,B-t)/B)
    return _phase(c, t*(2*left+n-1), 2*B)*ratio/B


def _floor_endpoint(t, scale):
    sign, man, exp, _ = t
    num = int(man) * scale * (-1 if sign else 1)
    return num << exp if exp >= 0 else num >> -exp


def _alias_weights(A, P, D, values, shift, bits):
    """Certified lower dyadic masses of a displaced P-DFT.

    values is a length-P sequence (integers, Fractions, or (re,im) pairs) or a
    callable (h,interval_context) returning an interval complex. The exact point
    values must have modulus <=1. `bits` controls total TV loss (<=2**-bits).
    A,D identify the caller's full bin; its ordering is h=0,...,P-1.
    """
    if not 0 <= P*D <= A-P or bits < 1:
        raise ValueError('complete bin and positive precision required')
    shift = Q(shift)
    scale = 1 << (bits + P.bit_length() + 2)
    c = MPIntervalContext()
    c.prec = max(64, bits + 3*P.bit_length() + A.bit_length() + 16)
    while True:
        if callable(values):
            vv = [values(h,c) for h in range(P)]
        else:
            if len(values) != P:
                raise ValueError('the character sum needs exactly P entries')
            vv = [c.mpc(_cast(c,v[0]),_cast(c,v[1])) if isinstance(v,tuple) else c.mpc(_cast(c,v)) for v in values]
        disp = [_phase(c,shift.numerator*h,shift.denominator*P)*vv[h] for h in range(P)]
        roots = [_phase(c,k,P) for k in range(P)]
        weights = []
        for k in range(P):
            w = sum((v*roots[(k*h)%P] for h,v in enumerate(disp)), c.mpc(0))/P
            mass = w.real**2 + w.imag**2
            lo, hi = (_floor_endpoint(t,scale) for t in mass._mpi_)
            if hi - lo > 1:
                break
            weights.append(max(0,lo))
        else:
            return scale,weights
        c.prec *= 2


def _draw_weights(scale,weights,rng):
    ticket=rng.randrange(scale)
    for k,weight in enumerate(weights):
        ticket-=weight
        if ticket<0:
            return k
    return None


def alias_frequency(A, P, D, values, shift, rng, bits):
    """Draw one positive-sign displaced frequency; missing mass returns None."""
    return _draw_weights(*_alias_weights(A,P,D,values,shift,bits),rng)


@dataclass(frozen=True)
class IntervalReadout:
    """Disjoint half-open intervals per tag in k'=(slope*k+offset)%B; no wrapped pair.

    tag_count, max_intervals are public bounds. The intervals for the different
    tags together partition [0,B). Splitting a cyclic interval at zero costs two.
    """
    tag_count: int
    max_intervals: int
    intervals: object
    slope: int = 1
    offset: int = 0

    def tag(self, p, y, j, k, B):
        k = (self.slope*k+self.offset)%B
        for i in range(self.tag_count):
            if any(a <= k < b for a,b in self.intervals(p,y,j,i)):
                return i
        raise ValueError('readout intervals do not cover this word')


def _shell(B,t):
    dist = min(t,B-t)
    h = 1 << (dist.bit_length()-1)
    return 1 if h == B//2 else 2*h


def _mode(B, program, rng):
    octaves = (B-1).bit_length()
    W = min(B-1, octaves*program.max_intervals)
    if W == B-1:
        n = rng.randrange(1,B)
        size = Q(W,B-1)
    else:
        h = 1 << rng.randrange(octaves)
        n = B//2 if h == B//2 else rng.randrange(h,2*h)
        if n != B//2 and rng.getrandbits(1):
            n = B-n
        size = Q(W,octaves*_shell(B,n))
    return n, (program.slope*n)%B, size


def _report(N,g,x,A,B,program,p,tau,rng):
    a,b = rng.randrange(A),rng.randrange(B)
    y = pow(g,a,N)*pow(x,b,N)%N
    tag = rng.randrange(program.tag_count)
    D = (p*rng.randrange(A)%A)//p
    if p*(D+1)>A:
        return None
    n,t,size = _mode(B,program,rng)
    s = b-((b-t)%B)
    if s%p == 0:
        return None
    inv = pow(p,-1,A)
    def value(h,c):
        j = (inv*(p*D+h))%A
        # exp(-n*offset/B) has modulus one and is constant for this entire DFT.
        return sum((_char(c,n,B,i,k) for i,k in program.intervals(p,y,j,tag)),c.mpc(0))/_cast(c,size)
    bits = ceil(1000/tau**4).bit_length()+1
    freq = alias_frequency(A,p,D,value,draw_shift(tau,rng),rng,bits)
    return None if freq is None else (A*freq*pow(s,-1,p))%p


@dataclass(frozen=True)
class Compiled:
    N: int
    g: int
    x: int
    A: int
    B: int
    program: IntervalReadout
    Z: int
    slope: int | None
    eps: Q

    def sample(self,rng):
        return self._at_prime(draw_prime(self.Z,rng,self.A),rng)

    def _at_prime(self,p,rng):
        if self.slope is None:
            y = pow(self.g,rng.randrange(self.A),self.N)*pow(self.x,rng.randrange(self.B),self.N)%self.N
            j,k = rng.randrange(self.A),rng.randrange(self.B)
        else:
            from short_log_line_sampler import sample_word
            y,j,k = sample_word(self.N,self.g,self.x,self.A,self.B,self.slope,rng,eps=self.eps/8)
        return p,y,((p*j)%self.A)//p,self.program.tag(p,y,j,k,self.B)


def compile_readout(N,g,x,A,B,program,eps,rng):
    """No order/slope input. Requires |u|<A and ord(g)>A-1+(B-1)|u| for accuracy."""
    eps = Q(eps)
    if A < 2 or B < 2 or (A&(A-1)) or (B&(B-1)) or not program.slope%2 or min(program.tag_count,program.max_intervals)<1:
        raise ValueError('dyadic clocks >=2, invertible affine slope and nonempty readout required')
    W = min(B-1,(B-1).bit_length()*program.max_intervals)
    tau = eps / (16 * program.tag_count * W)
    plan = prime_parameters(A,B,eps,tau)
    u = None
    if A < 16*plan.Z/eps:
        # g^v=x has at most one solution here on the nonwrap promise, since
        # every other representative differs from u by >=r>=A+|u|.
        element = pow(g,1-A,N)
        for v in range(1-A,A):
            if element == x:
                u = v
                break
            element = element*g%N
    else:
        from short_log_crt_list import recover
        seen = set()
        coords = []
        for _ in range(plan.probes):
            p = draw_prime(plan.Z,rng,A)
            while p in seen:
                p = draw_prime(plan.Z,rng,A)
            seen.add(p)
            value = _report(N,g,x,A,B,program,p,tau,rng)
            if value is not None:
                coords.append((p,[value]))
        if coords:
            u = next((v for v in recover(A,coords,plan.degree) if abs(v)<A and pow(g,v,N)==x),None)
    return Compiled(N,g,x,A,B,program,plan.Z,u,eps)


def _checks():
    import cmath, math, platform
    from collections import Counter
    from itertools import product
    from mpmath import __version__ as mp_version
    from short_log_crt_list import recover
    # A known square wave calibrates the alias sign, the carry and signed CRT.
    # It is not evidence that an arbitrary unknown slope admits a biased readout.
    A,u,B=1<<22,-59003,8
    primes=[17,19,23,29,31,37,41,43,47,53,59,61]
    rng=Random(9731)
    coords=[]
    for p in primes:
        D=p%7
        s=1
        l=-u*s
        nu=(-pow(A,-1,p)*l)%p
        theta=Q(l,A)
        # Its sign is integer-valued; no desired DFT outcome is forced.
        vals=[1 if math.cos(2*math.pi*((nu*h)%p+float(theta)*h)/p)>0 else -1 for h in range(p)]
        observed=set()
        weights=_alias_weights(A,p,D,vals,theta,14)
        for _ in range(16):
            freq=_draw_weights(*weights,rng)
            if freq is not None:
                observed.add(A*freq*pow(s,-1,p)%p)
        assert u%p in observed
        coords.append((p,list(observed)))
        inv=pow(p,-1,A)
        for h in (0,1,p-1):
            j=inv*(p*D+h)%A
            # drop the separable common phase using j-j0
            z=cmath.exp(2j*math.pi*((l*(j-D))%A)/A)
            z2=cmath.exp(2j*math.pi*float((nu+theta)*h/p))
            assert abs(z-z2)<2e-12
    # The true word is not supplied to the decoder; use a majority list of the
    # two symmetry-related frequencies on a separate code with enough redundancy.
    from sympy import primerange
    primes2=list(primerange(83,300))
    noisy=[(p,[u%p,(-u)%p]) if i%7 else (p,[(u+1)%p]) for i,p in enumerate(primes2)]
    assert u in recover(80000,noisy,6)
    c=MPIntervalContext();c.prec=100
    intervals=lambda p,y,j,i: [(1,4),(6,8)] if i==1 else [(0,1),(4,6)]
    program=IntervalReadout(2,2,intervals,slope=3,offset=5)
    for t,j,i in product(range(1,B),range(2),range(2)):
        n=t*pow(3,-1,B)%B
        ref=sum(cmath.exp(2j*math.pi*t*k/B)/B for k in range(B) if program.tag(17,5,j,k,B)==i)
        q=_phase(c,-n*5,B)*sum((_char(c,n,B,a,b) for a,b in intervals(17,5,j,i)),c.mpc(0))
        assert abs(ref-complex(float(q.real.mid),float(q.imag.mid)))<2e-14
    # A fixed public interference test, followed by a small prime-list/CRT run.
    # The same tag and lists are used unchanged on all three group inputs.
    def square_wave(j):
        return int(256 <= 4*(5*j % 256) < 3*256)
    def wave_intervals(p,y,j,i):
        k=i ^ square_wave(j)
        return [(k,k+1)]
    wave=IntervalReadout(2,1,wave_intervals)
    wave_coords=[]
    for p in primes:
        coeffs=[]
        for h in range(p):
            j=pow(p,-1,256)*h%256
            k0,k1=wave.intervals(p,1,j,0)[0]
            coeffs.append(Q(1 if k0==0 else -1,2))
        _,mass=_alias_weights(256,p,0,coeffs,0,16)
        peaks=sorted(range(p),key=mass.__getitem__,reverse=True)[:2]
        wave_coords.append((p,[256*v%p for v in peaks]))
    wave_candidates=recover(256,wave_coords,4)
    for target in (5,-5,7):
        hits=[v for v in wave_candidates if pow(2,v,1019)==pow(2,target,1019)]
        assert hits==([target] if abs(target)==5 else [])
    empty=IntervalReadout(1,1,lambda p,y,j,i:[(0,2)])
    assert _report(1019,2,32,256,2,empty,7,Q(1,10),rng) is None
    real_reports=[_report(1019,2,32,256,2,wave,7,Q(1,10),rng) for _ in range(55)]
    assert 5 in real_reports
    gap=(1-5/256)*sum(abs(math.cos(2*math.pi*5*j/256)) for j in range(256))/512
    assert gap>0.30
    print(f'Public two-arm square-wave tag: Born/dephased event gap {gap:.6f}; CRT hits +5 and -5, no hit on 7')
    # Native joint example for an actual semiprime. f reads J and all of K.
    N,g,u,A,B=77,2,-2,8,4
    x=pow(g,u,N)
    def interval(p,y,j,i):
        k=(i-((j+y+p)&1)*B)
        return [(k,k+1)] if 0<=k<B else []
    joint=IntervalReadout(2*B,1,interval)
    compiled=compile_readout(N,g,x,A,B,joint,Q(1,4),rng)
    # P>A for the small fallback, hence D=0. T retains the native control and
    # a bit of J; evaluate its exact marginal with the public p parity.
    counts=Counter()
    p0,y,D,t=compiled.sample(rng)
    assert p0%2 and D==0
    counts[(y,t)]+=1
    for _ in range(219):
        p,y,D,t=compiled._at_prime(p0,rng)
        assert p%2 and D==0 and 0<=t<2*B
        counts[(y,t)]+=1
    # Conditional fiber graph, plus exact marginal probabilities, positive sign.
    cells={}
    for a,b in product(range(A),range(B)):
        y=pow(g,a,N)*pow(x,b,N)%N
        cells.setdefault(y,[]).append((a,b))
    probs=Counter()
    for y,cell in cells.items():
        for j,k in product(range(A),range(B)):
            amp=sum(cmath.exp(2j*math.pi*(j*a/A+k*b/B)) for a,b in cell)
            probs[y,joint.tag(17,y,j,k,B)]+=abs(amp)**2/(A*B)**2
    tv=sum(abs(counts[w]/220-probs[w]) for w in set(counts)|set(probs))/2
    assert tv<0.34 and abs(sum(probs.values())-1)<1e-12
    # A public verifier recovers this slope; a nearby slope really is wrong.
    assert compiled.slope==u and pow(g,u+1,N)!=x
    print(f'Python {platform.python_version()}, mpmath {mp_version}; alias phases: {len(coords)} primes, signed CRT recovery -59003; native compiled record: 220 shots, empirical TV {tv:.4f}')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true',required=True)
    parser.parse_args(); _checks()
