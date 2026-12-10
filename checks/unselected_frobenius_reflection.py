"""CPython 3.14, standard library. Run: python3 checks/unselected_frobenius_reflection.py.
Exact tests on the quotient of torsor types, not an algorithm for finding gaps.
The weakest detector works at only the two chosen centers. The strongest
false-positive adversary fires at every point on the opposite axis.
"""
from itertools import product
from math import gcd


def reflection(d,x,v,hit):
    for j in range(d):
        z=[(t-j*a)%d for t,a in zip(x,v)]
        if all(hit(tuple((a+sign*b)%d for a,b in zip(v,z))) for sign in (1,-1)):
            return True
    return False


def main():
    count=0
    for d in (3,4,5,8,9,25):
        c,e=d-1,next(k for k in range(2,d+1) if gcd(k,d)==1)
        v,w=(c,0),(0,e)
        def signal(t,basis):
            return (1 if basis==1 else -1 if basis==3 else 0) if t in (v,w) else 0
        assert all(sum(signal(t,b) for b in range(7))==0 for t in (v,w))
        def sparse(t): return any(signal(t,b) for b in range(7))
        def dense(t): return 0 in t
        for x in product(range(d),repeat=2):
            for hit in (sparse,dense):
                assert reflection(d,x,v,hit)==(x[1]==0)
                assert reflection(d,x,w,hit)==(x[0]==0)
            # Independent center orders model the lack of names for p and q.
            for center,other,a,j in ((v,w,c,0),(w,v,e,1)):
                candidates=[k*a%d for k in range(d) if reflection(d,
                    tuple((s-k*b)%d for s,b in zip(x,center)),other,sparse)]
                assert candidates==[x[j]]
            count+=1
    assert reflection(2,(1,1),(1,0),lambda x: x in ((1,0),(0,1)))
    assert not reflection(4,(1,0),(2,0),lambda x: x==(2,0))
    # Explicitly refute the late draft's exact monomial-class equality when
    # a nonmonomial square factor has zeros and lambda(0)=0.
    r=11
    def symbol(x):
        b=pow(x%r,(r-1)//2,r)
        return -1 if b==r-1 else b
    sums=[sum(symbol((a*u*u-1)**2) for u in range(1,r)) for a in (1,2)]
    assert sums==[r-3,r-1]
    print(f'{count} types, both orientations and both label recoveries exact; d=2 and imprimitive controls fail as predicted; square-factor zero counts {sums}.')


if __name__=='__main__':
    main()
