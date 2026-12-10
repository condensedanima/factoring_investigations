"""python3 checks/rank_two_cubic_gluing.py; Python 3 + SymPy.
Verify independence of isogeny characters at small known auxiliary primes,
actual rational Fermat seed and local valuations of the explicit descent
class, not that any of the surviving classes is a virtual unit.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm
from platform import python_version

import sympy
from cubic_surface_virtual_unit import delta, en, eisen_mul
from pure_cubic_compact_split import mul, norm
from prime_diagonal_cubic_attack import weighted_ryley


def bar(u): return (u[0]-u[1], -u[1])
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sc(k,a): return tuple(k*x for x in a)
def const(a): return (a,0,0)
def finv(x,n):
    a,b,c=x
    return sc(F(1,norm(x,n)), (a*a-n*b*c,n*c*c-a*b,b*b-a*c))


def rank_two(zs):
    cs = [sc(F(1,en(z)),eisen_mul((-1,-1),eisen_mul(z,z))) for z in zs]
    rows = set()
    for l in sympy.primerange(7,350):
        if l%3 != 1 or any(x.denominator%l==0 for z in cs for x in z):
            continue
        w = next(i for i in range(2,l) if (i*i+i+1)%l==0)
        vals = [sum((x.numerator*pow(x.denominator,-1,l)*w**j) for j,x in enumerate(z))%l for z in cs]
        if 0 in vals: continue
        row = tuple((1,w,w*w%l).index(pow(v,(l-1)//3,l)) for v in vals)
        assert sum(row)%3==0
        rows.add(row[:2])
    return any((i*l-j*k)%3 for (i,j),(k,l) in product(rows,repeat=2))


def local_profile(n, ell, D):
    den = lcm(*(x.denominator for x in D))
    coeff = tuple(int(x*den) for x in D)
    vden = 0
    while den % ell==0: den//=ell; vden+=1
    hits = []
    for r in range(ell):
        if (r**3-n)%ell: continue
        d = pow(3*r*r,-1,ell)
        m = ell; v = 0
        while sum(c*r**j for j,c in enumerate(coeff))%m==0:
            assert (r**3-n)%m==0
            r += m*((-(r**3-n)//m*d)%ell)
            m*=ell; v+=1
        hits.append((v-vden)%3)
    return sorted(hits)


def check(n, X,Y,Z,W,ell):
    assert X**3+Y**3==n*Z**3+n*n*W**3
    a,b,t = F(X,Z),F(Y,Z),F(Z,W)
    u = (a,a-b); H=en(u)
    assert (2*u[0]-u[1])*H == n+F(n*n,t**3)
    z0=eisen_mul((1,-1),add(sc(H,bar(u)),(-n,0)))
    zs=(z0,eisen_mul(z0,u),sc(t,eisen_mul(z0,bar(u))))
    vals=[(x+y)*en((x,y)) for x,y in zs]
    assert vals==[vals[0],n*vals[0],n*n*vals[0]] and vals[0]!=0 and rank_two(zs)
    alpha = (0,1,0); beta=(0,0,1/t); start=(H,0,-1)
    real=mul(beta,add(const(bar(u)[0]),sc(-1,alpha)),n)
    imag=sc(bar(u)[1],beta)
    def relnorm(x,y): return add(add(mul(x,x,n),mul(y,y,n)),sc(-1,mul(x,y,n)))
    m1=relnorm(add(start,real),imag)
    mw=relnorm(add(start,sc(-1,imag)),add(real,sc(-1,imag)))
    D=sc(b-a,mul(mul(finv(add(const(a),sc(-1,alpha)),n),m1,n),finv(mw,n),n))
    if n==10: assert D==sc(F(-1,4033),(24276,11284,5208))
    assert local_profile(n,ell,D)==[0,1,2]


def run():
    for n in (10,55,145,667):
        X,Y,Z=weighted_ryley(-n,n*n)
        assert X**3+Y**3==n*Z**3+n*n and X*Y*Z*(X-Y)!=0
    check(10,7,3,3,1,37)
    check(55,58,-3,3,4,3547)
    h=(F(27,13),F(56,13))
    assert en(delta(1583,h))==F(1764,13)**3 and sympy.isprime(1583)
    print(f'Python {python_version()}, SymPy {sympy.__version__}; weighted seeds at 10,55,145,667; '
          'rank-two character triples at 10 and 55, residual valuations [0,1,2] over 37 and 3547; moving target 1583 prime.')


if __name__=='__main__':
    run()
