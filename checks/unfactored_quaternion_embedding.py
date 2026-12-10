"""Optimal imaginary-order embedding in some maximal order of fixed definite B.

Run python3 checks/unfactored_quaternion_embedding.py (SageMath 10.10).
Only the ramified primes of the FIXED algebra and the newly chosen prime are
supplied. Never factors the input discriminant or requests a quaternion order
maximalization. Tests independently check the entire multiplication table,
reduced discriminant, and exact lattice intersection with the quadratic field.
"""
from itertools import product
from math import prod
from platform import python_version
from random import Random, SystemRandom

from sage.all import QQ, ZZ, identity_matrix, matrix, vector
from sage.version import version
from aligned_class_proposal import prime, sqrt_prime


def ord_unit(a,p):
    e = 0
    while a%p == 0:
        a //= p
        e += 1
    return e,a


def hilbert(a,b,p):
    v,x = ord_unit(a,p)
    w,y = ord_unit(b,p)
    if p == 2:
        parity = ((x-1)//2)*((y-1)//2) + v*((y*y-1)//8) + w*((x*x-1)//8)
    else:
        parity = v*w*((p-1)//2) + w*(pow(x,(p-1)//2,p)!=1) + v*(pow(y,(p-1)//2,p)!=1)
    return -1 if parity%2 else 1


def compatible(D,p):
    v,u = ord_unit(D,p)
    if p != 2:
        return v==1 or (v==0 and pow(u,(p-1)//2,p)==p-1)
    if v%2:
        return v==3
    return (v==0 and u%8==5) or (v==2 and u%4==3)


def join(a,q,b,l):
    return a+q*((b-a)*pow(q,-1,l)%l),q*l


def split_attempt(g,q,D,blocks,rng,pair):
    """One unbiased progression search; pair factors occupy disjoint octaves."""
    lo = q*blocks
    if not pair:
        p = lo+q*rng.randrange(blocks)+g
        return (p,) if prime(p) else ()
    r = lo+rng.randrange(lo)
    if not prime(r) or pow(D%r,(r-1)//2,r)!=1:
        return ()
    p = 2*lo+q*rng.randrange(2*blocks)+(g*pow(r,-1,q)%q)
    return (r,p) if prime(p) else ()


def chart_auxiliaries(D,ram,rng):
    S = sorted({2,*ram})
    m0 = -D
    local = []
    for p in S:
        _,m0 = ord_unit(m0,p)
        if p not in ram:
            local.append((2,0,7))  # -t a square at the split dyadic place
            continue
        units = (1,3,5,7) if p==2 else (1,next(u for u in range(2,p) if pow(u,(p-1)//2,p)!=1))
        e,u = next((e,u) for e in (0,1) for u in units if hilbert(D,-p**e*u,p)==-1)
        local.append((p,e,u))
    t0 = prod(p**e for p,e,_ in local)
    g,q = 0,1
    for p,e,u in local:
        l = 8 if p==2 else p
        g,q = join(g,q,u*pow(t0//p**e,-1,l)%l,l)
    if m0>1:
        g,q = join(g,q,(-pow(t0,-1,m0))%m0,m0)
    # Bounded fast path; no least-prime search beyond this fixed prefix.
    for j in range(64):
        P = g+j*q
        if P>2 and prime(P):
            return m0,t0*P,(P,)
    while True:
        shift = q.bit_length()**2
        while rng.getrandbits(1):
            shift += 1
        factors = split_attempt(g,q,D,1<<shift,rng,rng.getrandbits(1))
        if factors:
            return m0,t0*prod(factors),factors


def mult(x,y,m,t):
    a,b,c,d = x
    w,i,j,k = y
    return vector(QQ,(a*w-m*b*i-t*c*j-m*t*d*k, a*i+b*w+t*(c*k-d*j),
                      a*j+c*w+m*(d*i-b*k), a*k+d*w+b*j-c*i))


def basis(rows):
    M = matrix(QQ,rows)
    d = M.denominator()
    return matrix(QQ,(d*M).change_ring(ZZ).hermite_form(include_zero_rows=False))/d


def root2(u,b):
    roots = [0]
    mod = 1
    for _ in range(b):
        roots = [x for r in roots for x in (r,r+mod) if (x*x-u)%(2*mod)==0]
        mod *= 2
    return roots[0]


def embedding(D,ram,rng=None):
    """Return (m,t,A) in (-m,-t) with basis rows for maximal A, or None.

    ram is the fixed list of distinct finite ramified primes (odd cardinality).
    The embedding sends the generator to ((D mod 2)+i)/2.
    """
    if D>=0 or D%4 not in (0,1):
        raise ValueError('negative quadratic-order discriminant required')
    if any(not compatible(D,p) for p in ram):
        return None
    rng = SystemRandom() if rng is None else rng
    m0,t,factors = chart_auxiliaries(D,ram,rng)
    return saturate_chart(D,ram,m0,t,factors,rng)


def saturate_chart(D,ram,m0,t,factors,rng):
    m = -D
    e,i,j,k = identity_matrix(QQ,4).rows()
    A = basis([e,i,j,(k-i)/m0,*[(-k-sqrt_prime(D%p,p,rng)*j)/p for p in factors]])
    initial = int(4*m*t*A.det())
    assert initial==4*(m//m0)*(t//prod(factors))
    for p in sorted({2,*ram}):
        exponent = ord_unit(initial,p)[0]
        goal = int(p in ram)
        if exponent==goal:
            continue
        if p not in ram:
            signed = root2(-t,exponent+2)
            u = D%2
            theta = matrix(ZZ,((0,-(u*u+m)//4),(1,u)))
            I = identity_matrix(ZZ,2)
            vi = 2*theta-u*I
            vj = signed*matrix(ZZ,((1,u),(0,-1)))
            images = [I,vi,vj,vi*vj]
        while exponent>goal:
            extra = []
            for coeff in product(range(p),repeat=4):
                if not any(coeff):
                    continue
                x = vector(QQ,coeff)*A/p
                if p in ram:
                    a,b,c,d = x
                    ok = (a*a+m*b*b+t*c*c+m*t*d*d).denominator()%p != 0
                else:
                    X = sum((c*M for c,M in zip(x,images)),matrix(QQ,2,2))
                    ok = X.denominator()%p != 0
                if ok:
                    extra.append(x)
            assert extra
            A = basis([*A.rows(),*extra])
            exponent = ord_unit(int(4*m*t*A.det()),p)[0]
    return m,t,A


def check(D,ram):
    result = embedding(D,ram,Random(273184))
    if result is None:
        return False
    m,t,A = result
    inv = A.inverse()
    assert 4*m*t*A.det()==prod(ram)
    for x,y in product(A.rows(),repeat=2):
        assert (mult(x,y,m,t)*inv).denominator()==1
    E = identity_matrix(QQ,4)
    theta = ((D%2)*E[0]+E[1])/2
    xy = matrix(QQ,[E[0]*inv,theta*inv]); assert xy.denominator()==1
    # The gcd of all 2x2 minors equals the saturation index in the order.
    import math
    assert math.gcd(*(int(s) for s in xy.minors(2)))==1
    return True


def controls():
    print('Python',python_version(),'SageMath',version)
    for disc,ram in ((2,(2,)),(3,(3,)),(11,(11,)),(30,(2,3,5))):
        valid,invalid = [],[]
        for D in (-3,-4,-7,-8,-11,-12,-15,-16,-20,-27,-35,-44,-51,-75,-99,-147,-180,-196,-363,-432,-4*25*49,-3*(35**2)):
            (valid if check(D,ram) else invalid).append(D)
        assert valid and invalid
        print('B discriminant %d: %d maximal tables with primitive intersection; %d incompatible' % (disc,len(valid),len(invalid)))
    # Split dyadic place, arbitrarily deep even conductor. Local conductor at
    # the fixed ramified prime is a different, genuinely impossible condition.
    assert check(-4*2**48,(3,)) and check(-3*5**12,(2,))
    assert not check(-4*3**2,(3,)) and not check(-3*4,(2,))
    # Both auxiliary constructions use an odd t=1 mod 4 in the Hamilton algebra.
    rng = Random(1851)
    for pair in (False,True):
        factors = ()
        while not factors:
            factors = split_attempt(1,8,-4,32,rng,pair)
        assert len(factors)==1+pair and prod(factors)%8==1
        assert all(pow(-4%p,(p-1)//2,p)==1 for p in factors)
        m,t,A = saturate_chart(-4,(2,),1,prod(factors),factors,rng)
        assert 4*m*t*A.det()==2 and all((mult(x,y,m,t)*A.inverse()).denominator()==1 for x,y in product(A.rows(),repeat=2))
    print('Split and ramified dyadic places, repeated odd conductor and incompatible local orders passed.')


if __name__=='__main__':
    controls()
