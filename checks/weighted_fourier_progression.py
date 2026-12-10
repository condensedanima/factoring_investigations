"""Classical prescribed-square Fourier progression algorithm, no root supplied.
The weighted-CRT solver handles the mixed differences. Numerical phases here
use mpmath with guard bits; the square/gcd/lattice decisions are exact.
"""
from fractions import Fraction
from math import gcd, isqrt
from mpmath import mp

from weighted_hidden_crt import cells, cell_radius, pari, quadratic_arc, small_mixed


def local_roots(n, a, factor):
    p,q = factor,n//factor
    u = int(pari.sqrt(pari.Mod(a,p)).lift())
    v = int(pari.sqrt(pari.Mod(a,q)).lift())
    return [i+p*((j-i)*pow(p,-1,q)%q) for i in (u,(-u)%p) for j in (v,-v)]


def progression_mean(n, a, d, start, length, v, epsilon, phase=lambda s: 1):
    """Return normalized modulated cell density and any divisor actually found.
    N is a balanced distinct odd-prime product; a is a prescribed unit square.
    """
    e = Fraction(epsilon)
    if not 0<e<=1 or not 1<=length<=n: raise ValueError('invalid precision or length')
    radius = min(n//2,(3*n*e.denominator+length*e.numerator-1)//(length*e.numerator))
    center = v % n
    lo,hi = center-radius,center+radius
    f = gcd(d,n)
    if f==n: raise ValueError('zero stride')
    with mp.workprec(n.bit_length()+e.denominator.bit_length()+32):
        angle = 2*mp.pi*mp.j/n
        def wave(z): return mp.exp(angle*(z%n))
        def kernel(z):
            z %= n
            return mp.expm1(angle*((length*z)%n))/(length*mp.expm1(angle*z)) if z else 1
        def exact(factor):
            roots = local_roots(n,a,factor)
            return sum(phase(s)*mp.conj(phase(t))*wave(start*(s-t))*kernel(d*(s-t)-v)
                       for s in roots for t in roots)/4, factor
        if f!=1: return exact(f)
        target = 4*d*d*a % n
        if center!=0 or radius>=isqrt(n//2):
            for mid,w in cells(lo,hi,cell_radius(n)):
                for z in small_mixed(n,mid,w,quadratic=(-target,0)):
                    if lo<=z<=hi: return exact(gcd(z,n))
        result = kernel(-v)
        inverse = pow(d,-1,n); half = (n+1)//2
        for z in quadratic_arc(n,lo,hi,target):
            h = z*inverse % n; s = h*half % n
            result += phase(s)*mp.conj(phase((-s)%n))*wave(start*h)*kernel(z-v)/4
        return result, None


def sample_report(n, a, modulus, epsilon, rng, phase=lambda s: 1):
    """Sample the reported K mod modulus, using only a computable cell mean."""
    if not 1<=modulus<n: raise ValueError('report modulus must be in [1,N)')
    e = Fraction(epsilon)/4
    bits = e.denominator.bit_length()+8
    while True:
        cell = rng.randrange(n)%modulus
        length = 1+(n-1-cell)//modulus
        value,_ = progression_mean(n,a,modulus,cell,length,0,e,phase)
        with mp.workprec(bits+16):
            cutoff = int((1<<bits)*max(0,min(1,mp.re(value)/4)))
        if rng.getrandbits(bits)<cutoff: return cell
