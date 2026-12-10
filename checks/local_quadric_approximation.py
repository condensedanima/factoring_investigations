"""Finite controls for effective-weak-approximation-quadrics.md and its singular boundary.
Run python3 checks/local_quadric_approximation.py (CPython 3.9+, standard library).
Inputs: Vandermonde systems in 5, 13, 29, 61 variables; composite CRT moduli
with repeated factors; a nonsingular row without a unit minor; a singular
Newton chart; and the precise two-quadric mask at the moduli below. These
are finite local and extraction tests, not a proof of rational weak approximation.
"""
from math import comb, gcd


def det(a):
    if not a:
        return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in a[1:]])
               for j,x in enumerate(a[0]))


def solve_unit_minor(a,b,m):
    d = pow(det(a),-1,m)
    return [d*det([row[:j]+[v]+row[j+1:] for row,v in zip(a,b)])%m
            for j in range(len(a))]


def lift(x,N,k,value,jac):
    mod, goal = N, N**k
    assert all(v%mod == 0 for v in value(x))
    while mod < goal:
        mod = gcd(mod*mod,goal)
        dx = solve_unit_minor(jac(x),[-v for v in value(x)],mod)
        x = [(v+t)%mod for v,t in zip(x,dx)]
        assert all(v%mod == 0 for v in value(x))
    return x


def threshold_fixture(s):
    n = 2**(s+2)-3
    # All ones are an honest global zero, by finite differences of x^j.
    # Any s columns of the *constant* coefficient matrix are independent
    # over Q (Vandermonde). At a nonempty support of size <s no zero exists,
    # and at support >=s the projective Jacobian has full rank.
    c = [[(-1)**i*comb(n-1,i)*i**j for i in range(n)] for j in range(s)]
    assert all(sum(row) == 0 for row in c)
    p, q = 67, 71
    N = p*p*q
    switch = (1+p*p*((-2)*pow(p*p,-1,q)%q))%N
    assert switch%q == q-1 and switch%(p*p) == 1
    fixed = [1 if i%3 else switch for i in range(s,n)]
    start = [switch if i%2 == 0 else 1 for i in range(s)]
    def value(xs):
        return [sum(a*z*z for a,z in zip(row,xs+fixed)) for row in c]
    def jac(xs):
        return [[2*row[i]*x for i,x in enumerate(xs)] for row in c]
    assert gcd(det(jac(start)),N) == 1 and any(value(start))
    out = lift(start,N,9,value,jac)
    assert all((a-b)%N == 0 for a,b in zip(out,start))
    print(f's={s}, n={n}: smooth two-prime prescription lifted to N^9')


def nonunit_charts():
    # Mixed terms matter at 2. On (x,1, N,1,1), the smooth split quinary
    # F=x*y+u*v+w^2 reduces to x+N+1. Its literal x derivative is 1.
    for modulus in (2,8,72):
        value2=lambda v:[v[0]+modulus+1]
        x,=lift([modulus-1],modulus,7,value2,lambda v:[[1]])
        assert x%modulus==modulus-1 and value2([x])[0]%modulus**7==0
    # In contrast the formal Jacobian of sum(+/-x_i^2) vanishes at 2;
    # the class (1,1,0,0,0) on the Lorentzian diagonal form does not lift.
    assert all((a*a+b*b)%4==2 for a in (1,3) for b in (1,3))
    # At (t,x,y)=(1,15,0), the gradient of 3tx+5ty+x²+y² has no unit
    # coordinate mod 15. The Bezout direction (dx,dy)=(2,-1) does.
    N=15
    assert all(gcd(j,N)>1 for j in (45,33,5))
    def value(v):
        z,=v; x,y = 15+2*z,-z
        return [3*x+5*y+x*x+y*y]
    def jac(v):
        z,=v; return [[61+10*z]]
    z, = lift([0],N,8,value,jac)
    assert z%N == 0 and value([z])[0]%N**8 == 0
    # Nonprimitive scaled Newton chart: at w=N*t, d=N the normalized
    # equation is (t+z)^2 - (t^2+N). Lifting in the unscaled coordinate
    # by dividing by its original derivative is invalid modulo N.
    N,t=45,7
    root,=lift([t],N,7,lambda v:[v[0]**2-t*t-N],lambda v:[[2*v[0]]])
    assert (N*root-N*t)%N**2 == 0
    assert ((N*root)**2-N*N*(t*t+N))%N**9 == 0
    # Split supports when individual chart values are not units everywhere.
    N,C=3**3*5**2*7,3**2*5
    unassigned=N; chosen=[]
    for z in (3**4*5,5**2*7,7**2):
        b=gcd(z,N*C); bad=b//gcd(b,C)
        block=unassigned
        while (h:=gcd(block,bad))>1:
            block//=h
        if block>1:
            chosen.append(block); unassigned//=block
    assert unassigned == 1 and chosen == [5**2*7,3**3]
    print('Mixed minors, loss of a nonunit derivative, and coprime chart support passed')


def singular_mask(N,omega):
    v=next(a for a in range(2,N) if gcd(a,N)==1 and a*a%N != 1)
    M=v*v%N
    b=(1,-1,2,3,4,5,6,7,8,9,10)
    # Ratios of diagonal entries of the second form to the first, scaled by N³.
    assert len(set((2*N**3,N**3,*b))) == 13
    def value(z):
        x,w=z
        return [x*x-M+N*(1+w*w), 2*N*N*x*x-M*N*N+1-w*w]
    def jac(z):
        x,w=z
        return [[2*x,2*N*w],[4*N*N*x,-2*w]]
    roots=[h for h in range(N) if h*h%N == M]
    assert len(roots) == 2**omega
    for h in roots:
        x,w = lift([h,1],N,5,value,jac)
        X,Z=N*x,N
        assert (X*X-M*Z*Z+N**3*(1+w*w))%N**7 == 0
        assert (2*X*X-M*Z*Z+1-w*w)%N**5 == 0
        assert X%N == Z%N == 0 and w%N == 1 and x%N == h
        # No local root is selected by the public M or the published chart.
        assert sum(1 < gcd(x-private,N) < N for private in roots)==2**omega-2
    print(f'N={N}: all {len(roots)} hidden slopes lift; {len(roots)-2} proper comparisons per public slope')


if __name__=='__main__':
    for s in (1,2,3,4):
        threshold_fixture(s)
    nonunit_charts()
    for N,omega in ((25,1),(45,2),(77,2),(303,2),(3*5*7,3),(3*5*7*11,4)):
        singular_mask(N,omega)
    print('All local-approximation and extraction controls passed.')
