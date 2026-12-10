"""N-only structural factoring, with no balance or proximity input.
python3 checks/reciprocal_factor_sweep.py N [C]   # default relation q | p^2+1
python3 checks/reciprocal_factor_sweep.py --check
Uses an exact-determinant univariate lattice on modulus N^3 (fpylll, PARI). The
smallest-cost shells run first; no candidate prime or estimated size is given.
"""
from functools import lru_cache
from itertools import count
from math import gcd, isqrt
from platform import python_version
from sys import argv
from cypari2 import Pari
from fpylll import IntegerMatrix, LLL

pari=Pari(); X=pari('x')


@lru_cache(maxsize=256)
def shape(modulus,bound,w):
    for dim in count(3):
        # At fixed rank choose the multiplicity maximizing B^(dim*u)/M^(u*(u+1)).
        u=0; power=bound**dim
        while 2*u+2<=dim and modulus**(2*u+2)<power: u+=1
        if u and dim**(2*dim)*2**(dim*(dim-1))*modulus**(4*u*(u+1))*w**(2*dim*(dim-1)) < power**(4*u):
            return dim,u


def reciprocal_roots(mid,w,modulus,bound,a):
    dim,u=shape(modulus,bound,w)
    f=(X+mid)**2+a; scale=[w**j for j in range(dim)]; total=modulus**u
    matrix=IntegerMatrix(dim,dim)
    for i in range(dim):
        e=min(i//2,u); z=i-2*e; fe=f**e; lead=modulus**(u-e)
        matrix[i,i]=lead*scale[i]
        for j in range(2*e):
            v=(int(fe.polcoef(j))*lead)%total
            if 2*v>total:v-=total
            matrix[i,z+j]=v*scale[z+j]
    LLL.reduction(matrix,delta=.99,eta=.501,method='wrapper')
    row=list(matrix[0])
    if dim*sum(z*z for z in row)>=bound**(2*u):raise ArithmeticError('reciprocal short-vector certificate failed')
    f=pari.Polrev([z//s for z,s in zip(row,scale)])
    if f.poldegree()==0:return ()
    return (mid+int(t) for t in pari.nfroots(None,f) if t.denominator()==1 and abs(t)<=w)


def shells(n,c):
    b=n.bit_length(); out=[]
    # q <= p^2+|c| implies (q-|c|)^3 <= N^2 when q>|c|.
    # If p^2+c=0 the congruence is automatic; handle that one integer separately.
    max_q=min(n//2,abs(c)+(1<<((2*b+2)//3)))
    for j in range(1,b):
        q0=1<<j; last=min(2*q0-1,max_q)
        if q0>last: break
        w=max(1,min(q0//2,(1<<((3*j*j)//(2*b)))//(8*b)))
        cells=(last-q0+2*w+1)//(2*w+1)
        out.append((cells,q0,last,w))
    return sorted(out)


def split(n,c=1):
    h=gcd(c,n)
    if h!=1: return h if h!=n else None
    if c<0:
        p=isqrt(-c)
        if p>1 and p*p==-c and n%p==0 and n//p>1: return n//p
    modulus=n**3; a=(n*n*pow(c,-1,modulus))%modulus
    for _,lo,hi,w in shells(n,c):
        bound=lo**3
        for left in range(lo,hi+1,2*w+1):
            end=min(hi,left+2*w); mid=(left+end)//2
            if end-left<=n.bit_length():
                candidates=range(left,end+1)
            else:
                candidates=reciprocal_roots(mid,(end-left+1)//2,modulus,bound,a)
            for q in candidates:
                if left<=q<=end and n%q==0 and ((n//q)**2+c)%q==0: return q
    return None


def check():
    print('CPython',python_version(),'PARI',pari.version())
    primes=[p for p in range(3,44,2) if pari.isprime(p)]
    for i,p in enumerate(primes):
        for q in primes[i+1:]:
            for c in (1,2,-1):
                factors={s for s,t in ((p,q),(q,p)) if (t*t+c)%s==0}
                g=split(p*q,c)
                assert (g in factors) if factors else (g is None)
    q=1009; r=int(pari.sqrt(pari.Mod(-1,q)).lift()); p=q*q+r
    while not pari.isprime(p): p+=q
    for p,q in ((p,q),(11,61),(53171,66089)):
        n=p*q; got=split(n)
        assert got and n%got==0 and ((n//got)**2+1)%got==0
        print(f'no balance input: N={n}, relation-bearing factor={got}, complementary factor={n//got}')
    assert split(11*19,11)==11 and split(11*19,11*19) is None
    assert split(11*19,-11**2) in (11,19)
    # A supplied cell isolates the unknown-divisor lattice itself, including a
    # nonzero translated root. The calls to split above know no cell.
    p,q=53171,66089; n=p*q
    assert q in reciprocal_roots(q-21,35,n**3,(q//2)**3,n*n)
    print('complete small-prime comparison including misses, reversed relation, nonunit constant and unbalanced sweeps passed')


if __name__=='__main__':
    if argv[1:]==['--check']: check()
    else: print(split(int(argv[1]),int(argv[2]) if len(argv)>2 else 1))
