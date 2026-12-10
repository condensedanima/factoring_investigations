"""CPython 3.14 standard library: python3 checks/cubic_aggregate_calibration.py.
On primary numerators of rational prime norm, reciprocity computes the cubic
Jacobi symbol at (N) using N alone. Compare independently to descended local
Frobenius, over split and inert cyclotomic primes and repeated input factors.
"""
from itertools import combinations
from random_frobenius_torsors import Cyclo, exponent


def aggregate(a,b,N):
    ell=a*a-a*b+b*b
    omega=(-a*pow(b,-1,ell))%ell
    assert omega!=1 and pow(omega,3,ell)==1 and a%3==1 and b%3==0
    # Replace N by its primary associate if necessary. The sign is a cube.
    value=pow(N%ell,(ell-1)//3,ell)
    return [pow(omega,j,ell) for j in range(3)].index(value)


def translation(a,b,r):
    S=Cyclo(3,r); u=(a%r,b%r)
    inv=S.pw(u,exponent(3,r)-1)
    beta,co=S.descend(u,inv,False)
    lhs=S.pw(beta,r//3); rhs=co(r%3)
    return next(j for j in range(3) if S.mul(rhs,S.zpow[(r*j)%3])==lhs)


def main():
    seen=set(); count=0
    for a,b in ((1,3),(4,3),(1,6)):
        ell=a*a-a*b+b*b
        rs=[r for r in (5,7,11,13,17,19,23,29,31,37) if r!=ell]
        v={r:translation(a,b,r) for r in rs}
        for p,q in combinations(rs,2):
            for e,f in ((1,1),(2,1),(3,2)):
                N=p**e*q**f
                assert aggregate(a,b,N)==(e*v[p]+f*v[q])%3
                count+=1
            seen.add((v[p],v[q]))
    assert seen=={(i,j) for i in range(3) for j in range(3)}
    print(f'{count} global symbol comparisons; all nine ordered cubic types and repeated exponents covered.')


if __name__=='__main__':
    main()
