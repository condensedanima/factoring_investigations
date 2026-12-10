"""Exact, factor-free sampling of signed ordered three-square representations.

Run python3 checks/ternary_class_sampler.py. PYTHONPATH=checks permits imports.
The raw trial has unconditional polynomial expected bit cost. Normalization on
an arbitrary ternary target uses quadratic Dirichlet GRH. Controls compare
ideal classes, unit orbits and contents with direct sphere enumeration.
"""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from platform import python_version
from random import Random, SystemRandom

from aligned_class_proposal import class_proposal, sqrt_prime
from unfactored_quaternion_embedding import join, split_attempt
from uniform_hecke_shell import UNITS, mul, right_gcd


def gram_coordinates(G):
    # Integral Gram-LLL. At rank 3 and determinant 1, delta=7/8 forces the
    # first squared length <= (7/8-1/4)^(-1) < 2. It splits off integrally;
    # the dimension-two and one complements do likewise.
    V = [[1,0,0], [0,1,0], [0,0,1]]

    def gs():
        gram = [[sum(v[i]*G[i][j]*w[j] for i in range(3) for j in range(3))
                 for w in V] for v in V]
        mu = [[0]*3 for _ in V]
        d = []
        for i in range(3):
            for j in range(i):
                mu[i][j] = Fraction(gram[i][j]-sum(mu[i][l]*mu[j][l]*d[l] for l in range(j)),d[j])
            d.append(gram[i][i]-sum(mu[i][l]**2*d[l] for l in range(i)))
        return mu,d

    k = 1
    while k < 3:
        for j in range(k-1,-1,-1):
            mu,d = gs()
            t = mu[k][j]+Fraction(1,2)
            q = t.numerator//t.denominator
            if q:
                V[k] = [x-q*y for x,y in zip(V[k],V[j])]
        mu,d = gs()
        if d[k] >= (Fraction(7,8)-mu[k][k-1]**2)*d[k-1]:
            k += 1
        else:
            V[k],V[k-1] = V[k-1],V[k]
            k = max(1,k-1)
    return tuple(sum(v[i]*G[i][2] for i in range(3)) for v in V)


def primitive_start(t, rng):
    if t in (1,2,3):
        return tuple(int(i<t) for i in range(3))
    if t % 8 in (2,6):
        q,g,e = 4*t, 2*t-1, 1
    elif t % 8 == 1:
        q,g,e = 8*t, 6*t-1, 1
    elif t % 8 == 3:
        q,g,e = 4*t, (5*t-1)//2, 2
    elif t % 8 == 5:
        q,g,e = 4*t, (3*t-1)//2, 2
    else:
        raise ValueError('no primitive ternary point at this target')
    while True:
        # A geometric extra band gives positive support even at every fixed
        # small t, without requiring effective constants in the prime theorem.
        shift = q.bit_length()**2
        while rng.getrandbits(1):
            shift += 1
        factors = split_attempt(g,q,-t,1<<shift,rng,rng.getrandbits(1))
        if factors:
            return point_via_factors(t,e,factors,rng)


def point_via_factors(t,e,factors,rng):
    p = 1
    for r in factors:
        p *= r
    a22 = e*p
    d = (a22+1)//t
    b,mod = 0,1
    for r in factors:
        b,mod = join(b,mod,sqrt_prime((-d)%r,r,rng),r)
    if e == 2 and (b+d)%2:
        b += p
    if 2*b > a22:
        b -= a22
    return gram_coordinates((((d+b*b)//a22,b,1),(b,a22,0),(1,0,t)))


def point_from_class(v, form, D, unit):
    a,b,_ = form
    k = 1 if D % 4 else 2
    q = right_gcd((2*a,0,0,0),(-b,*(k*x for x in v)))
    assert sum(x*x for x in q) == 4*a
    q = mul(unit,q)
    z = mul(mul(q,(0,*(2*x for x in v))),(q[0],-q[1],-q[2],-q[3]))
    assert z[0] == 0 and all(x%(2*a)==0 for x in z)
    return tuple(x//(2*a) for x in z[1:])


def dyadic_cap(n):
    return 1 << (max(1,n)-1).bit_length()


class TernaryTrial:
    """Common unknown gamma: per-point mass at A=2^j is gamma/2^ceil(j/2)."""
    def __init__(self, cap):
        self.cap = dyadic_cap(cap)
        self.Y = 4*self.cap+4
        self.L = 8*(2*self.Y).bit_length()
        self.blocks = isqrt(self.cap).bit_length()

    def __call__(self, n, A, rng):
        if A < 1 or A&(A-1) or not 0 <= n <= A <= self.cap:
            raise ValueError('expected n <= dyadic A <= common cap')
        K = (1 << self.L) >> (9+A.bit_length()//2)
        if not n:
            # Same calibration via one distinguished point of the norm-one shell.
            return (0,0,0) if self(1,A,rng) == (1,0,0) else None
        shift = ((n & -n).bit_length()-1)//2
        m = n >> (2*shift)
        if m%8 == 7:
            return None
        h = 1 << rng.randrange(self.blocks)
        d = h+rng.randrange(h)
        if m%(d*d) or rng.randrange(d) >= h:
            return None
        t = m//(d*d)
        D, orientations = (-t,2) if t%8==3 else (-4*t,1)
        units = 4 if D == -4 else 6 if D == -3 else 2
        if rng.randrange(units) >= orientations:
            return None
        form = class_proposal(D,self.Y,d*K,rng,self.L)
        if form is None:
            return None
        v = primitive_start(t,rng)
        if orientations == 2 and rng.getrandbits(1):
            v = (v[0],-v[2],v[1])
        w = point_from_class(v,form,D,rng.choice(UNITS))
        return tuple((d*x)<<shift for x in w)


def sample_three(n, rng=None):
    if n < 0:
        return None
    if n == 0:
        return (0,0,0)
    shift = ((n & -n).bit_length()-1)//2
    m = n >> (2*shift)
    if m%8 == 7:
        return None
    rng = SystemRandom() if rng is None else rng
    # A bounded exhaustive fast path has no effect on asymptotic complexity.
    if m <= 64:
        w = rng.choice(tuple(small_points(m)))
    else:
        trial = TernaryTrial(m)
        w = None
        while w is None:
            w = trial(m,trial.cap,rng)
    return tuple(x<<shift for x in w)


def small_points(t):
    for x in range(-isqrt(t),isqrt(t)+1):
        for y in range(-isqrt(t-x*x),isqrt(t-x*x)+1):
            r = t-x*x-y*y
            z = isqrt(r)
            if z*z == r:
                yield x,y,z
                if z:
                    yield x,y,-z


def reduced_forms(D):
    for a in range(1,isqrt((-D)//3)+1):
        for b in range(1-a,a+1):
            c,r = divmod(b*b-D,4*a)
            if not r and a<=c and (a!=c or b>=0) and gcd(a,b,c)==1:
                yield (a,b,c)


def controls():
    from sage.version import version
    print('Python',python_version(),'SageMath',version)
    rng = Random(73613)
    for m in (1,2,3,5,6,9,17,25,27,33,45,49,65,75,99,147):
        masses = Counter()
        for d in range(1,isqrt(m)+1):
            if m%(d*d):
                continue
            t = m//(d*d)
            v = primitive_start(t,rng)
            assert sum(x*x for x in v)==t and gcd(*v)==1
            starts = [v,(v[0],-v[2],v[1])] if t%8==3 else [v]
            D = -t if t%8==3 else -4*t
            w = 4 if D==-4 else 6 if D==-3 else 2
            for form in reduced_forms(D):
                for start in starts:
                    for unit in UNITS:
                        z = tuple(d*x for x in point_from_class(start,form,D,unit))
                        # Remove only the common d-independent constants. The
                        # two d factors are the proposal and class calibration.
                        masses[z] += Fraction(1,d)*d*Fraction(1,len(starts)*24)*Fraction(len(starts),w)
        assert set(masses)==set(small_points(m)) and set(masses.values())=={Fraction(1,24)}
        print('m=%d signed_points=%d, common content mass' % (m,len(masses)))
    for t,e,g,q in ((5,2,7,20),(9,1,53,72)):
        factors = ()
        while not factors:
            factors = split_attempt(g,q,-t,16,rng,True)
        v = point_via_factors(t,e,factors,rng)
        assert gcd(*v)==1 and sum(x*x for x in v)==t
    for n in (0,1,2,3,7,28,60,3<<180,7<<180):
        z = sample_three(n,rng)
        if n in (7,28,60,7<<180):
            assert z is None
        else:
            assert sum(x*x for x in z)==n
    print('Nonmaximal orders, dyadic orbits, forbidden shells and very large powers of four passed.')


if __name__ == '__main__':
    controls()
